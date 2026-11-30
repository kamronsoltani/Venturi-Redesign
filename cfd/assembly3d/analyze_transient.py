#!/usr/bin/env python3
"""
analyze_transient.py <case dir> [steady csv]   -- time series of a pulsed (handpump) transient case.

Reads postProcessing (inletAvg, inletFlow, portProbes) from <case dir> (the WSL work dir while running,
or cfd/transient/<case> when finished), drops the first cycle (start-up) and reports per remaining cycle:
  * water level above the inlet centre (total head, cm): cycle mean and peak, and what the steady curve
    predicts for the same flow history (quasi-steady) and for the same MEAN flow
  * injector-port wall pressure (kPa, mean of 3 wall probes): mean, min, max, fraction of the cycle with
    suction stronger than 0.3 kPa
  * relative dose = cycle-averaged chlorine flow / cycle-averaged water flow, divided by the same at steady
    mean flow; chlorine flow ~ sqrt(suction) (needle valve + orifice, reservoir level at the port)
Writes summary.json and timeseries.png next to the data (or into <out> if given via OUT env).
"""
import csv, glob, json, math, os, sys
import numpy as np

case = sys.argv[1]
steady_csv = sys.argv[2] if len(sys.argv) > 2 else "/mnt/c/cfd/Venturi-Redesign/cfd/results/assembly_3d_stage5b.csv"
out = os.environ.get("OUT", case)
info = json.load(open(os.path.join(case, "transient_info.json")))
G, RHO = 9.81, 997.0
T = info["period_s"]


def load(func, fname):
    fs = sorted(glob.glob(os.path.join(case, "postProcessing", func, "*", fname)))
    rows = []
    for fn in fs:
        for l in open(fn):
            if l.startswith("#") or not l.strip():
                continue
            rows.append([float(v) for v in l.replace("(", " ").replace(")", " ").split()])
    a = np.array(rows)
    _, i = np.unique(a[:, 0], return_index=True)      # restarts: keep one row per time
    return a[i]


ia = load("inletAvg", "surfaceFieldValue.dat")          # t, p, Ux, Uy, Uz
fl = load("inletFlow", "surfaceFieldValue.dat")         # t, phi (half domain, negative = in)
pp = load("portProbes", "p")                            # t, p1, p2, p3, p_axis
t = ia[:, 0]
U2 = (ia[:, 2:5] ** 2).sum(1)
level_static = ia[:, 1] / G * 100
level_total = (ia[:, 1] + 0.5 * U2) / G * 100
Q = np.interp(t, fl[:, 0], np.abs(fl[:, 1])) * 2 * 60000      # L/min, full domain
p_port = np.interp(t, pp[:, 0], pp[:, 1:4].mean(1)) * RHO / 1000   # kPa

# steady curve for this assembly (medium mesh, same old mesh setting): level and port p vs Q
sq, sl, sp = [], [], []
for r in csv.DictReader(open(steady_csv)):
    if r["assembly"] == os.environ.get("STEADY_ASM", info["assembly"]) and r["mesh_level"] == "medium":
        sq.append(float(r["Q_Lpm"])); sl.append(float(r["level_inlet_centre_cm"])); sp.append(float(r["port_p_mean_kPa"]))
o = np.argsort(sq); sq, sl, sp = np.array(sq)[o], np.array(sl)[o], np.array(sp)[o]
drop = None


def steady_level(q):
    # level + drop ~ K q^n between table points (log-log interpolation of the head), linear below 6 L/min
    q = np.asarray(q, float)
    return np.interp(q, np.r_[0.0, sq], np.r_[sl[0] - (sl[1] - sl[0]) / (sq[1] - sq[0]) * sq[0], sl])


def steady_port(q):
    return np.interp(np.asarray(q, float), np.r_[0.0, sq], np.r_[0.0, sp])


chl = lambda p: np.sqrt(np.clip(-p, 0, None))               # chlorine flow ~ sqrt(suction)
# pulse-model prediction (quasi-steady + water-column inertia), if the inertance is known (env INERTANCE_JSON, key STEADY_ASM)
qs_inertia_level = qs_inertia_port = None
if os.environ.get("INERTANCE_JSON"):
    I = json.load(open(os.environ["INERTANCE_JSON"]))[os.environ.get("STEADY_ASM", info["assembly"])]
    dQdt = np.gradient(Q / 60000.0, t)
    qs_inertia_level = steady_level(Q) + I["L_total_per_m"] * dQdt / G * 100
    qs_inertia_port = steady_port(Q) + RHO * I["L_port_to_outlet_per_m"] * dQdt / 1000
cycles = []
ncyc = int(math.floor(t[-1] / T + 1e-6))
for c in range(1, ncyc):                                    # skip cycle 0 (start-up)
    m = (t >= c * T) & (t < (c + 1) * T)
    if m.sum() < 20:
        continue
    tt = t[m]; w = np.gradient(tt)                          # time weights (variable time step)
    av = lambda x: float((x[m] * w).sum() / w.sum())
    qm = av(Q)
    dose_rel = (av(chl(p_port)) / qm) / (float(chl(steady_port(qm))) / qm) if steady_port(qm) < 0 else float("nan")
    cycles.append(dict(
        cycle=c, Q_mean_Lpm=round(qm, 2), Q_peak_Lpm=round(float(Q[m].max()), 2),
        level_mean_cm=round(av(level_total), 2), level_peak_cm=round(float(level_total[m].max()), 2),
        level_min_cm=round(float(level_total[m].min()), 2),
        level_quasi_steady_mean_cm=round(av(steady_level(Q)), 2),
        level_steady_at_mean_flow_cm=round(float(steady_level(qm)), 2),
        port_mean_kPa=round(av(p_port), 3), port_min_kPa=round(float(p_port[m].min()), 3), port_max_kPa=round(float(p_port[m].max()), 3),
        port_steady_at_mean_flow_kPa=round(float(steady_port(qm)), 3),
        suction_fraction_gt_0p3kPa=round(float(((p_port[m] < -0.3) * w).sum() / w.sum()), 3),
        relative_dose_vs_steady=round(dose_rel, 3),
        **({} if qs_inertia_level is None else dict(
            model_level_mean_cm=round(av(qs_inertia_level), 2), model_level_peak_cm=round(float(qs_inertia_level[m].max()), 2),
            model_level_min_cm=round(float(qs_inertia_level[m].min()), 2),
            model_port_mean_kPa=round(av(qs_inertia_port), 3), model_port_min_kPa=round(float(qs_inertia_port[m].min()), 3),
            model_port_max_kPa=round(float(qs_inertia_port[m].max()), 3)))))
summ = dict(case=os.path.basename(os.path.normpath(case)), info=info, t_end_s=round(float(t[-1]), 4),
            cycles_complete=ncyc, per_cycle=cycles, afridev_limit_cm=5.8, im2_limit_cm=16.3,
            notes="single phase, pipe full (outlet draining not modelled); levels are total head above the inlet centre; "
                  "steady comparison uses the same mesh setting")
json.dump(summ, open(os.path.join(out, "summary.json"), "w"), indent=1)

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(10, 9), sharex=True)
    ax[0].plot(t, Q, "k"); ax[0].set_ylabel("flow, L/min")
    ax[1].plot(t, level_total, "b", label="transient CFD")
    ax[1].plot(t, steady_level(Q), "b--", lw=1, label="quasi-steady (steady curve at each instant)")
    ax[1].axhline(5.8, color="orange", ls=":", label="Afridev spout 5.8 cm"); ax[1].axhline(16.3, color="r", ls=":", label="India Mark II 16.3 cm")
    ax[1].set_ylabel("level above inlet centre, cm"); ax[1].legend(fontsize=8)
    ax[2].plot(t, p_port, "g", label="transient CFD"); ax[2].plot(t, steady_port(Q), "g--", lw=1, label="quasi-steady")
    if qs_inertia_level is not None:
        ax[1].plot(t, qs_inertia_level, "m-.", lw=1, label="pulse model (quasi-steady + inertia)")
        ax[2].plot(t, qs_inertia_port, "m-.", lw=1, label="pulse model (quasi-steady + inertia)")
        ax[1].legend(fontsize=8)
    ax[2].axhline(0, color="k", lw=0.5); ax[2].set_ylabel("port wall p, kPa"); ax[2].set_xlabel("time, s"); ax[2].legend(fontsize=8)
    for c in range(ncyc + 1):
        for a in ax: a.axvline(c * T, color="0.85", lw=0.8, zorder=0)
    fig.suptitle(f"{summ['case']}: {info['clicks_per_min']} clicks/min, {info['shape']} pulse, mean {info['Q_mean_Lpm']:.1f} L/min")
    fig.tight_layout(); fig.savefig(os.path.join(out, "timeseries.png"), dpi=110)
except Exception as e:
    print("plot skipped:", e)
print(json.dumps(cycles, indent=1) if cycles else f"no complete cycle after start-up yet (t = {t[-1]:.3f} s of {ncyc} cycles)")
