#!/usr/bin/env python3
"""
setup_transient.py <assembly> <clicks_per_min> <hard|smooth> [cycles]   -- run inside WSL.

Handpump-like (pulsed) inflow on an EXISTING steady medium-mesh case: same mesh, same physics
(incompressible, k-omega SST, wall functions, half domain), now time-accurate (PIMPLE) with a periodic
inlet flow.  Single phase, pipe full: draining / air entry at the outlet is NOT modelled.

Handpump model (Afridev / India Mark II deliver on the upstroke): 2 clicks per cycle, 0.33 L per cycle
  clicks/min 80 -> 40 cycles/min, mean 13.2 L/min;  120 -> 60, 19.8;  180 -> 90, 29.7
  hard   : Q(t) = Qpk * max(0, sin(2 pi f t + phi0)), Qpk = pi * Qmean (flow stops every downstroke)
  smooth : Q(t) = Qmean * (1 + 0.8 sin(2 pi f t))  (never stops; stands in for pump-head damping)
  phi0 = asin(1/pi) so that both start at Qmean, matching the steady initial field.

Starts from the converged steady solution of the same assembly at the nearest finished flow.
Writes the case to ~/turitap_cfd/transient/<assembly>_<shape>_<clicks>c and logs, every time step:
inlet mean p (water level), inlet/outlet flow, and p at the throat wall at the injector-port station
(3 points round the wall + the axis).
"""
import glob, json, math, os, re, shutil, sys

asm, clicks, shape = sys.argv[1], int(sys.argv[2]), sys.argv[3]
cycles = float(sys.argv[4]) if len(sys.argv) > 4 else 3.0
assert shape in ("hard", "smooth", "table")   # table: env QTABLE = file of "t_s Q_full_Lpm" rows (pulse-model Venturi flow)
HOME = os.path.expanduser("~")
REPO = "/mnt/c/cfd/Venturi-Redesign"
WSTEADY = os.path.join(HOME, "turitap_cfd", "Venturi-Redesign", "cfd", asm)
V_CYCLE = 0.33e-3                       # m3 delivered per pump cycle
f = clicks / 2.0 / 60.0                 # cycles per second
T = 1.0 / f
Qm = V_CYCLE * f                        # m3/s, full domain
Qm_lpm = Qm * 60000.0
name = f"{asm}_{shape}_{clicks}c"
WORK = os.path.join(HOME, "turitap_cfd", "transient", name)

# ---------------------------------------------------------------- source steady case
def last_time(d):
    ts = [t for t in os.listdir(d) if t.isdigit() and t != "0" and os.path.isdir(os.path.join(d, t))]
    return max(ts, key=int) if ts else None

done = []
for d in glob.glob(os.path.join(WSTEADY, "Q*")):
    if re.search(r"Q\d+$", d) and last_time(d) and os.path.isdir(os.path.join(d, "constant", "polyMesh")):
        done.append((abs(int(d.rsplit("Q", 1)[1]) - Qm_lpm), d))
assert done, "no finished steady case with a mesh for " + asm
src = sorted(done)[0][1]
shutil.rmtree(WORK, ignore_errors=True)
os.makedirs(WORK)
for sub in ("constant", "system"):
    shutil.copytree(os.path.join(src, sub), os.path.join(WORK, sub))
shutil.copytree(os.path.join(src, last_time(src)), os.path.join(WORK, "0"))
shutil.rmtree(os.path.join(WORK, "0", "uniform"), ignore_errors=True)
shutil.copy(os.path.join(src, "assembly_info.json"), WORK)
info = json.load(open(os.path.join(WORK, "assembly_info.json")))

# ---------------------------------------------------------------- inlet flow table (half domain)
phi0 = math.asin(1.0 / math.pi)
QT = None
if shape == "table":
    QT = [tuple(map(float, l.split())) for l in open(os.environ["QTABLE"]) if l.strip()]
    T = QT[-1][0] / 4.0 if os.environ.get("QTABLE_CYCLES") is None else QT[-1][0] / float(os.environ["QTABLE_CYCLES"])
    Qm = sum(q for _, q in QT[:-1]) / (len(QT) - 1) / 60000.0
    Qm_lpm = Qm * 60000.0
def Q(t):
    if QT:
        import numpy as np
        return float(np.interp(t, [a for a, _ in QT], [b for _, b in QT])) / 60000.0
    if shape == "hard":
        return math.pi * Qm * max(0.0, math.sin(2 * math.pi * f * t + phi0))
    return Qm * (1.0 + 0.8 * math.sin(2 * math.pi * f * t))
n = int(round(cycles * 240)) + 1
rows = [(T * cycles * i / (n - 1), 0.5 * Q(T * cycles * i / (n - 1))) for i in range(n)]
table = "table (" + " ".join(f"({t:.6f} {q:.6e})" for t, q in rows) + ")"
# the steady fields are written in binary: edit the inlet entry with foamDictionary, which handles that
import subprocess
env = dict(os.environ, TBL=table)
r = subprocess.run(["bash", "-c", "source /opt/openfoam13/etc/bashrc >/dev/null 2>&1; cd '%s' && "
                    "foamDictionary 0/U -entry boundaryField/inlet/volumetricFlowRate -set \"$TBL\" >/dev/null && "
                    "foamDictionary 0/U -entry boundaryField/inlet/volumetricFlowRate | head -c 120" % WORK],
                   env=env, capture_output=True, text=True)
assert r.returncode == 0 and "table" in r.stdout, "could not set the inlet table: " + r.stderr[-500:]

# ---------------------------------------------------------------- probes at the injector-port station
port_x = info["port_x"] * 1e-3
depth = info["venturi_inlet_x"] - info["port_x"]
wall = info["venturi_wall"]
zs, rs = [w[0] for w in wall], [w[1] for w in wall]
r_port = next(rs[i] + (rs[i + 1] - rs[i]) * (depth - zs[i]) / (zs[i + 1] - zs[i]) for i in range(len(zs) - 1) if zs[i] <= depth <= zs[i + 1])
rp = (r_port - 0.3) * 1e-3              # 0.3 mm inside the wall: the wall-adjacent cell
pts = [(port_x, rp * math.cos(math.radians(a)), rp * math.sin(math.radians(a))) for a in (20, 90, 160)] + [(port_x, 0.0, 0.0003)]
pts_txt = " ".join(f"({x:.6f} {y:.6f} {z:.6f})" for x, y, z in pts)

hdr = lambda obj: f"FoamFile\n{{\n    format      ascii;\n    class       dictionary;\n    location    \"system\";\n    object      {obj};\n}}\n\n"
# Fixed time step tied to the pump cycle (a few tiny wall cells would otherwise force dt ~ 4e-5 s at Co 3,
# ~30 h per case); each step iterates (PIMPLE outer loop, SIMPLE-like with relaxation) until converged.
STEPS_PER_CYCLE = int(os.environ.get("STEPS_PER_CYCLE", "600"))
MAXCO = float(os.environ.get("MAXCO", "15"))      # a few sliver cells set the max Courant number; the bulk is far below 1
NOUTER = int(os.environ.get("NOUTER", "6"))
end_t = T * cycles
open(os.path.join(WORK, "system", "controlDict"), "w").write(hdr("controlDict") + f"""\
solver          incompressibleFluid;

startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {end_t:.6f};
deltaT          1e-5;
adjustTimeStep  yes;
maxCo           {MAXCO};
maxDeltaT       {T / STEPS_PER_CYCLE:.8f};

writeControl    adjustableRunTime;
writeInterval   {T / 8:.6f};
purgeWrite      8;
writeFormat     binary;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;

functions
{{
    #includeFunc patchAverage(name=inletAvg, patch=inlet, fields=(p U))
    #includeFunc patchFlowRate(name=inletFlow, patch=inlet)
    #includeFunc patchFlowRate(name=outletFlow, patch=outlet)
    #includeFunc probes(name=portProbes, points=({pts_txt}), fields=(p U))
}}
""")
fvs = open(os.path.join(WORK, "system", "fvSchemes")).read()
fvs = re.sub(r"ddtSchemes\s*\{[^}]*\}", "ddtSchemes      { default Euler; }", fvs)
open(os.path.join(WORK, "system", "fvSchemes"), "w").write(fvs)
open(os.path.join(WORK, "system", "fvSolution"), "w").write(hdr("fvSolution") + """\
solvers
{
    p
    {
        solver          GAMG;
        smoother        GaussSeidel;
        tolerance       1e-07;
        relTol          0.01;
    }
    pFinal
    {
        $p;
        relTol          0;
    }
    "(U|k|omega)"
    {
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-08;
        relTol          0.1;
    }
    "(U|k|omega)Final"
    {
        $U;
        relTol          0;
    }
}
PIMPLE
{
    momentumPredictor   yes;
    nOuterCorrectors    {NOUTER};
    nCorrectors         1;
    nNonOrthogonalCorrectors 1;
    outerCorrectorResidualControl
    {
        p
        {
            tolerance   1e-4;
            relTol      0;
        }
        "(U|k|omega)"
        {
            tolerance   1e-5;
            relTol      0;
        }
    }
}
relaxationFactors
{
    fields
    {
        p               0.3;
        pFinal          1;
    }
    equations
    {
        "(U|k|omega)"   0.7;
        "(U|k|omega)Final" 1;
    }
}
""".replace("{NOUTER}", str(NOUTER)))
json.dump(dict(assembly=asm, shape=shape, clicks_per_min=clicks, cycles_per_min=clicks / 2, period_s=T, cycles=cycles,
               V_cycle_L=V_CYCLE * 1e3, Q_mean_Lpm=Qm_lpm, Q_peak_Lpm=(max(q for _, q in QT) if QT else (math.pi if shape == "hard" else 1.8) * Qm_lpm),
               init_from=src, port_probe_points_m=pts, port_radius_mm=r_port, steps_per_cycle=STEPS_PER_CYCLE,
               note="single phase, pipe full"),
          open(os.path.join(WORK, "transient_info.json"), "w"), indent=1)
print(f"{name}: T {T:.3f} s, mean {Qm_lpm:.1f} L/min, peak {(max(q for _, q in QT) if QT else (math.pi if shape == 'hard' else 1.8) * Qm_lpm):.1f} L/min, "
      f"{cycles} cycles, init from {os.path.basename(src)}, port r {r_port:.2f} mm -> {WORK}")
