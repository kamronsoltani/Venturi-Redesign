#!/usr/bin/env python3
"""
analyze_vof.py <case dir>  -- time series of a two-phase handpump case (setup_vof_case.py).

Per pump cycle after start-up:
  * level above the inlet centre (cm), from the pressure at the pump-head bottom (hydrostatic in the 56 mm head)
  * port station: wall pressure (kPa, mean of the 3 wall probes), fraction of the cycle the port wall is wet
    (alpha > 0.5 at all three wall probes) and fraction with suction > 0.3 kPa while wet
  * outlet plane: fraction of the cycle the Venturi exit runs full (alpha > 0.9 at all 7 outlet probes)
  * fraction of the cycle the head probe is dry (the level is then clipped at the probe height, not measured) and,
    when the case has primeProbes, the fractions with the Venturi inlet station full and the spout top wet
  * dose index = cycle-mean of sqrt(suction) while wet / mean pump flow, relative to the steady single-phase
    value at the same mean flow (baseline steady curve, aligned mesh)
Writes vof_summary.json and vof_timeseries.png in the case dir.
"""
import csv, glob, json, math, os, sys
import numpy as np

case = sys.argv[1]
info = json.load(open(os.path.join(case, "vof_info.json")))
G, RHO = 9.81, 997.0
T, T0 = info["period_s"], info["startup_s"]
STEADY_ASM = os.environ.get("STEADY_ASM", "asm34_current_zfix")
STEADY_CSV = "/mnt/c/cfd/Venturi-Redesign/cfd/results/assembly_3d_stage5b.csv"


def load(func, fname, optional=False):
    # restart directories overlap the end of the previous run (e.g. 0/ runs to 0.3 s, 0.1875/ restarts at 0.1875 s):
    # sort them numerically (a string sort puts '0.1875/' before '0/') and keep each run only up to the next restart,
    # otherwise samples of both runs interleave in the overlap
    rows = []
    fns = sorted(glob.glob(os.path.join(case, "postProcessing", func, "*", fname)),
                 key=lambda f: float(os.path.basename(os.path.dirname(f))))
    if optional and not fns:
        return None
    starts = [float(os.path.basename(os.path.dirname(f))) for f in fns] + [math.inf]
    for k, fn in enumerate(fns):
        for l in open(fn):
            if l.startswith("#") or not l.strip():
                continue
            r = [float(v) for v in l.replace("(", " ").replace(")", " ").split()]
            if r[0] < starts[k + 1]:
                rows.append(r)
    a = np.array(rows)
    _, i = np.unique(a[:, 0], return_index=True)
    return a[i]


hp = load("headProbe", "p")
pp = load("portProbes", "p")
pa = load("portProbes", "alpha.water")
oa = load("outletProbes", "alpha.water")
fl = load("inletFlow", "surfaceFieldValue.dat")
wv = load("waterVolume", "volFieldValue.dat")
t = hp[:, 0]
probe_x_mm = info["head_probe_m"][0] * 1000
level = hp[:, 1] / (RHO * G) * 100 + (probe_x_mm - info["inlet_centre_x_mm"]) / 10      # cm above the inlet centre
Q = np.interp(t, fl[:, 0], np.abs(fl[:, 1])) * 2 * 60000
p_port = np.interp(t, pp[:, 0], pp[:, 1:4].mean(1)) / 1000                                  # kPa (p is in Pa in VoF)
wet = np.interp(t, pa[:, 0], pa[:, 1:4].min(1)) > 0.5
full = np.interp(t, oa[:, 0], oa[:, 1:].min(1)) > 0.9
water_L = np.interp(t, wv[:, 0], wv[:, 1]) * 2 * 1000
ha = load("headProbe", "alpha.water")
head_dry = np.interp(t, ha[:, 0], ha[:, 1]) < 0.5           # level below the head probe: 'level' is clipped, not measured
level_floor_cm = (probe_x_mm - info["inlet_centre_x_mm"]) / 10
pr = load("primeProbes", "alpha.water", optional=True)        # cases set up before 2026-11-23 have no priming probes
if pr is not None:
    vin_full = np.interp(t, pr[:, 0], pr[:, 1:5].min(1)) > 0.5  # Venturi inlet station: axis + 3 points at 0.7 r all water
    spout_wet = np.interp(t, pr[:, 0], pr[:, 5:8].min(1)) > 0.5  # top of the spout water along its length

sq, sp = [], []
for r in csv.DictReader(open(STEADY_CSV)):
    if r["assembly"] == STEADY_ASM and r["mesh_level"] == "medium":
        sq.append(float(r["Q_Lpm"])); sp.append(float(r["port_p_mean_kPa"]))
if not sq:
    sys.exit(f"no medium-mesh rows for STEADY_ASM={STEADY_ASM} in {STEADY_CSV}")
o =np.argsort(sq); sq, sp = np.r_[0.0, np.array(sq)[o]], np.r_[0.0, np.array(sp)[o]]
steady_chl = math.sqrt(max(-float(np.interp(info["Q_mean_Lpm"], sq, sp)), 0.0))

cycles = []
ncyc = int(math.floor((t[-1] - T0) / T + 1e-6))
for c in range(ncyc):
    m = (t >= T0 + c * T) & (t < T0 + (c + 1) * T)
    if m.sum() < 20:
        continue
    w = np.gradient(t[m]); av = lambda x: float((x[m] * w).sum() / w.sum())
    chl = np.sqrt(np.clip(-p_port, 0, None)) * wet
    cycles.append(dict(cycle=c, Q_mean_Lpm=round(av(Q), 2), level_mean_cm=round(av(level), 2),
                       level_max_cm=round(float(level[m].max()), 2), level_min_cm=round(float(level[m].min()), 2),
                       port_mean_kPa=round(av(p_port), 3), port_min_kPa=round(float(p_port[m].min()), 3),
                       port_wet_frac=round(av(wet.astype(float)), 3),
                       suction_gt_0p3kPa_frac=round(av(((p_port < -0.3) & wet).astype(float)), 3),
                       outlet_full_frac=round(av(full.astype(float)), 3),
                       water_in_domain_L=round(av(water_L), 3),
                       head_probe_dry_frac=round(av(head_dry.astype(float)), 3),
                       dose_index_vs_steady=round(av(chl) / steady_chl, 3) if steady_chl > 0 else None))
    if pr is not None:
        cycles[-1].update(venturi_inlet_full_frac=round(av(vin_full.astype(float)), 3),
                          spout_top_wet_frac=round(av(spout_wet.astype(float)), 3))
summ = dict(case=os.path.basename(os.path.normpath(case)), info=info, t_end_s=round(float(t[-1]), 3),
            per_cycle=cycles, afridev_limit_cm=5.8, im2_limit_cm=16.3, steady_asm=STEADY_ASM,
            level_floor_cm=round(level_floor_cm, 2),
            steady_port_at_mean_kPa=round(float(np.interp(info["Q_mean_Lpm"], sq, sp)), 3))
json.dump(summ, open(os.path.join(case, "vof_summary.json"), "w"), indent=1)
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(4, 1, figsize=(11, 11), sharex=True)
    ax[0].plot(t, Q, "k"); ax[0].set_ylabel("pump flow, L/min")
    ax[1].plot(t, level, "b"); ax[1].axhline(5.8, color="orange", ls="--", label="Afridev 5.8 cm")
    ax[1].axhline(16.3, color="r", ls="--", label="India Mark II 16.3 cm")
    ax[1].axhline((info["port_x_mm"] - info["inlet_centre_x_mm"]) / 10, color="g", ls=":", lw=0.8, label="port height")
    ax[1].axhline(level_floor_cm, color="0.5", ls=":", lw=0.8, label="head probe (lowest level it can read)")
    if "venturi_inlet_x_mm" in info:
        ax[1].axhline((info["venturi_inlet_x_mm"] - info["inlet_centre_x_mm"]) / 10, color="c", ls=":", lw=0.8,
                      label="Venturi inlet face")
    ax[1].set_ylabel("level above inlet centre, cm"); ax[1].legend(fontsize=8)
    ax[2].plot(t, p_port, "g"); ax[2].axhline(0, color="k", lw=0.5)
    ax[2].axhline(summ["steady_port_at_mean_kPa"], color="g", ls="--", lw=0.8, label="steady, same mean flow")
    ax[2].set_ylabel("port wall p, kPa"); ax[2].legend(fontsize=8)
    ax[3].plot(t, wet.astype(float) + 0.02, "g", label="port wall wet"); ax[3].plot(t, full.astype(float) - 0.02, "m", label="outlet running full")
    if pr is not None:
        ax[3].plot(t, vin_full.astype(float) + 0.06, "c", label="Venturi inlet full")
        ax[3].plot(t, spout_wet.astype(float) - 0.06, "b", lw=0.8, label="spout top wet")
    ax[3].set_ylabel("yes / no"); ax[3].set_xlabel("time, s"); ax[3].legend(fontsize=8)
    ax[3].set_ylim(-0.2, 1.2); ax[3].set_yticks([0, 1]); ax[3].set_yticklabels(["no", "yes"])
    s = t > 0.05                                    # skip the t = 0 start-up spike when scaling the axes
    for a, y, lo, hi in ((ax[1], level, min(level_floor_cm, 0), 17.5), (ax[2], p_port, None, 0.5)):
        lo = min(float(y[s].min()), lo) if lo is not None else float(y[s].min())
        hi = max(float(y[s].max()), hi)
        a.set_ylim(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo))
    for c in range(ncyc + 1):
        for a in ax: a.axvline(T0 + c * T, color="0.85", lw=0.8, zorder=0)
    fig.suptitle(f"Two-phase {info.get('assembly', '')}: {info['clicks_per_min']} clicks/min, {info['shape']} pulse, mean {info['Q_mean_Lpm']:.1f} L/min")
    fig.tight_layout(); fig.savefig(os.path.join(case, "vof_timeseries.png"), dpi=110)
except Exception as e:
    print("plot skipped:", e)
print(json.dumps(cycles, indent=1) if cycles else f"no complete cycle yet (t = {t[-1]:.3f} s)")
