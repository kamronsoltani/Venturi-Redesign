#!/usr/bin/env python3
"""
setup_vof_case.py <case dir> <fluid dir (built with VOF=1)> <clicks_per_min> <hard|smooth|burst> [cycles] [h0_cm]  -- run in WSL.
burst: each stroke delivers VOF_STROKE_L litres (default 0.33) as a half-sine lasting VOF_BURST_S seconds (default 1.0),
then nothing until the next stroke (fast downstroke + pause, as seen at low pump rates on the bench).

Two-phase (VoF, OpenFOAM 13 incompressibleVoF) handpump case on a 3-D assembly: water + air, k-omega SST with wall
functions (as the single-phase runs), half domain, mesh without wall layers (NOLAYERS) on the aligned grid (ZALIGN).

The pump delivers into the bottom of a pump-head chamber (VOF=1 geometry): Q(t) per cycle of 0.33 L,
2 clicks per cycle (hard: half-sine on the upstroke and nothing on the downstroke; smooth: Qm(1 + 0.8 sin)).
The chamber top and an air box below the Venturi outlet are open to the atmosphere, so the run shows where the free
surface sits, whether the spout and Venturi stay full, whether the outlet drains, and when air reaches the port.

Initial state: water at rest up to h0_cm above the inlet centre (default +3: spout just full), air box empty; the first
second is start-up and is not analysed.

Logged every time step: inlet flow, pressure at the chamber bottom (-> level above the inlet centre),
volume of water in the domain, p and alpha at the port-station wall (3 points round the wall + axis), alpha across
the outlet plane, alpha at the Venturi inlet station and along the top of the spout (priming).
"""
import json, math, os, re, subprocess, sys

case, fluid_dir, clicks, shape = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
cycles = float(sys.argv[5]) if len(sys.argv) > 5 else 3.0
h0 = float(sys.argv[6]) if len(sys.argv) > 6 else 3.0
assert shape in ("hard", "smooth", "burst")
HERE = os.path.dirname(os.path.abspath(__file__))
RHO_W, NU_W, RHO_A, NU_A, SIGMA, G = 997.0, 8.9e-7, 1.2, 1.5e-5, 0.072, 9.81
T_START = float(os.environ.get("VOF_STARTUP", "1.0"))
V_CYCLE = float(os.environ.get("VOF_STROKE_L", "0.33")) * 1e-3      # water per stroke cycle (bench 2026-11-23: ~0.28 L)
T_ON = float(os.environ.get("VOF_BURST_S", "1.0"))                   # burst: delivery time per stroke (assumed, not measured)
f = clicks / 120.0
T = 1.0 / f
Qm = V_CYCLE * f

# ---------------------------------------------------------------- mesh dictionaries from the single-phase setup
env = dict(os.environ, NOLAYERS="1", ZALIGN="1")
subprocess.run([sys.executable, os.path.join(HERE, "setup_asm_case.py"), case, fluid_dir, f"{Qm * 60000:.3f}", "medium"],
               env=env, check=True)
info = json.load(open(os.path.join(case, "assembly_info.json")))
vof = info["vof"]
snap = open(os.path.join(case, "system/snappyHexMeshDict")).read()
snap = snap.replace("            outlet       { name outlet; }\n",
                    "            atmosphere   { name atmosphere; }\n            wall_head    { name wall_head; }\n")
snap = snap.replace("                outlet       { level (2 2); patchInfo { type patch; } }\n",
                    "                atmosphere   { level (1 1); patchInfo { type patch; } }\n"
                    "                wall_head    { level (1 1); patchInfo { type wall; } }\n")
assert "atmosphere" in snap and "wall_head" in snap and "name outlet" not in snap, "snappyHexMeshDict regions not replaced"
open(os.path.join(case, "system/snappyHexMeshDict"), "w", newline="\n").write(snap)


def hdr(cls, loc, obj):
    return ("FoamFile\n{\n    format      ascii;\n    class       %s;\n    location    \"%s\";\n"
            "    object      %s;\n}\n\n" % (cls, loc, obj))


def write(rel, text):
    with open(os.path.join(case, rel), "w", newline="\n") as fh:
        fh.write(text)


# ---------------------------------------------------------------- pump delivery (half domain)
phi0 = math.asin(1.0 / math.pi)
assert shape != "burst" or T_ON <= T, f"VOF_BURST_S {T_ON} s is longer than the stroke period {T:.3f} s"
t_ph = T_ON / math.pi * math.asin(min(1.0, 2 * T_ON / (math.pi * T)))   # burst: start where Q = Qm (no step after start-up)


def Qp(t):
    if t < 0:
        return Qm
    if shape == "hard":
        return math.pi * Qm * max(0.0, math.sin(2 * math.pi * f * t + phi0))
    if shape == "burst":                                             # half-sine of length T_ON, then no flow until the next stroke
        tc = (t + t_ph) % T
        return math.pi / 2 * V_CYCLE / T_ON * math.sin(math.pi * tc / T_ON) if tc < T_ON else 0.0
    return Qm * (1.0 + 0.8 * math.sin(2 * math.pi * f * t))


end_t = T_START + cycles * T
n = int(round(end_t / T * 240)) + 1
rows = [(end_t * i / (n - 1), 0.5 * (Qm if end_t * i / (n - 1) < T_START else Qp(end_t * i / (n - 1) - T_START))) for i in range(n)]
table = " ".join(f"({t:.6f} {q:.6e})" for t, q in rows)

# ---------------------------------------------------------------- fields
R_in = info["inlet_radius"] * 1e-3
A_head = math.pi * (vof["head_d_mm"] * 1e-3) ** 2 / 4
U_head = Qm / A_head
k_in = max(1.5 * (0.05 * U_head) ** 2, 1e-6)
om_in = math.sqrt(k_in) / (0.09 ** 0.25 * 0.07 * vof["head_d_mm"] * 1e-3)


def field(name, cls, dims, internal, bcs):
    body = hdr(cls, "0", name) + f"dimensions      {dims};\n\ninternalField   {internal};\n\nboundaryField\n{{\n"
    for patch, lines in bcs.items():
        body += f"    {patch}\n    {{\n" + "".join(f"        {l}\n" for l in lines) + "    }\n"
    body += "}\n"
    write(f"0/{name}", body)


def bc(inlet, atm, wall):
    return {"inlet": inlet, "atmosphere": atm, '"wall_.*"': wall, "symmetry": ["type            symmetry;"]}


field("U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)", bc(
    ["type            flowRateInletVelocity;", f"volumetricFlowRate table ({table});", "value           uniform (0 0 0);"],
    ["type            pressureInletOutletVelocity;", "value           uniform (0 0 0);"],
    ["type            noSlip;"]))
field("p_rgh", "volScalarField", "[1 -1 -2 0 0 0 0]", "uniform 0", bc(
    ["type            fixedFluxPressure;", "value           uniform 0;"],
    ["type            prghTotalPressure;", "p0              uniform 0;", "value           uniform 0;"],
    ["type            fixedFluxPressure;", "value           uniform 0;"]))
field("alpha.water.orig", "volScalarField", "[0 0 0 0 0 0 0]", "uniform 0", bc(
    ["type            fixedValue;", "value           uniform 1;"],
    ["type            inletOutlet;", "inletValue      uniform 0;", "value           uniform 0;"],
    ["type            zeroGradient;"]))
for nm, val, wall in (("k", k_in, ["type            kqRWallFunction;", f"value           uniform {k_in:.6g};"]),
                      ("omega", om_in, ["type            omegaWallFunction;", f"value           uniform {om_in:.6g};"])):
    field(nm, "volScalarField", "[0 2 -2 0 0 0 0]" if nm == "k" else "[0 0 -1 0 0 0 0]", f"uniform {val:.6g}", bc(
        ["type            fixedValue;", f"value           uniform {val:.6g};"],
        ["type            inletOutlet;", f"inletValue      uniform {val:.6g};", f"value           uniform {val:.6g};"], wall))
field("nut", "volScalarField", "[0 2 -1 0 0 0 0]", "uniform 0", bc(
    ["type            calculated;", "value           uniform 0;"], ["type            calculated;", "value           uniform 0;"],
    ["type            nutkWallFunction;", "value           uniform 0;"]))
for old in ("0/p",):
    if os.path.exists(os.path.join(case, old)):
        os.remove(os.path.join(case, old))

# initial water: everything above the outlet plane and below the level h0 (air box and the head above h0: air)
mm = 1e-3
x_level = info["inlet_centre_x"] * mm + h0 / 100.0
write("system/setFieldsDict", hdr("dictionary", "system", "setFieldsDict") + f"""\
defaultValues {{ alpha.water 0; }}
zones
{{
    water
    {{
        type        box;
        box         ({info['outlet_x'] * mm:.6f} -1 -1) ({x_level:.6f} 1 1);
        values      {{ alpha.water 1; }}
    }}
}}
""")

# ---------------------------------------------------------------- properties
write("constant/phaseProperties", hdr("dictionary", "constant", "phaseProperties") + f"phases          (water air);\n\nsigma           {SIGMA};\n")
write("constant/physicalProperties.water", hdr("dictionary", "constant", "physicalProperties.water") +
      f"viscosityModel  constant;\n\nnu              {NU_W};\n\nrho             {RHO_W};\n")
write("constant/physicalProperties.air", hdr("dictionary", "constant", "physicalProperties.air") +
      f"viscosityModel  constant;\n\nnu              {NU_A};\n\nrho             {RHO_A};\n")
write("constant/momentumTransport", hdr("dictionary", "constant", "momentumTransport") +
      "simulationType  RAS;\n\nRAS\n{\n    model           kOmegaSST;\n    turbulence      on;\n}\n")
for fn in ("constant/physicalProperties", "constant/fvModels"):
    if os.path.exists(os.path.join(case, fn)):
        os.remove(os.path.join(case, fn))

# ---------------------------------------------------------------- probes
wall = info["venturi_wall"]
depth = info["venturi_inlet_x"] - info["port_x"]
zs, rs = [w[0] for w in wall], [w[1] for w in wall]
r_port = next(rs[i] + (rs[i + 1] - rs[i]) * (depth - zs[i]) / (zs[i + 1] - zs[i]) for i in range(len(zs) - 1) if zs[i] <= depth <= zs[i + 1])
rp = (r_port - 0.3) * mm
px = info["port_x"] * mm
port_pts = [(px, rp * math.cos(math.radians(a)), rp * math.sin(math.radians(a))) for a in (20, 90, 160)] + [(px, 0.0, 0.0003)]
r_out = wall[-1][1]
ox = (info["outlet_x"] + 2.0) * mm
out_pts = [(ox, (r_out * s) * mm * math.cos(math.radians(a)), (r_out * s) * mm * math.sin(math.radians(a)) + (0.0003 if s == 0 else 0))
           for s in (0.0, 0.5, 0.85) for a in ((90,) if s == 0 else (20, 90, 160))]
head_pt = ((vof["head_bottom_x_mm"] + 5.0) * mm, vof["head_axis_y_mm"] * mm, 5.0 * mm)
# priming probes (alpha): Venturi inlet station 3 mm below the inlet face (axis + 3 points at 0.7 r), and the top of the
# inlet extension (spout) at 1/4, 1/2, 3/4 of its length -- the head probe cannot see a level below the head bottom
r_vin = next(rs[i] + (rs[i + 1] - rs[i]) * (3.0 - zs[i]) / (zs[i + 1] - zs[i]) for i in range(len(zs) - 1) if zs[i] <= 3.0 <= zs[i + 1])
vx = (info["venturi_inlet_x"] - 3.0) * mm
prime_pts = [(vx, 0.0, 0.0003)] + [(vx, 0.7 * r_vin * mm * math.cos(math.radians(a)), 0.7 * r_vin * mm * math.sin(math.radians(a)))
                                   for a in (20, 90, 160)]
prime_pts += [((info["inlet_centre_x"] + 0.8 * info["inlet_radius"]) * mm,
               (info["spigot_entry_y"] + s * (info["inlet_y"] - info["spigot_entry_y"])) * mm, 0.0003) for s in (0.25, 0.5, 0.75)]
P = lambda pts: " ".join(f"({x:.6f} {y:.6f} {z:.6f})" for x, y, z in pts)

write("system/controlDict", hdr("dictionary", "system", "controlDict") + f"""\
solver          incompressibleVoF;

startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {end_t:.6f};
deltaT          1e-5;
adjustTimeStep  yes;
maxCo           {os.environ.get('VOF_MAXCO', '1')};
maxAlphaCo      {os.environ.get('VOF_MAXALPHACO', '1')};
maxDeltaT       1e-3;

writeControl    adjustableRunTime;
writeInterval   {T / 8:.6f};
purgeWrite      0;
writeFormat     binary;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;

functions
{{
    #includeFunc patchFlowRate(name=inletFlow, patch=inlet)
    #includeFunc patchFlowRate(name=atmosphereFlow, patch=atmosphere)
    #includeFunc volIntegrate(name=waterVolume, fields=(alpha.water))
    #includeFunc probes(name=headProbe, points=({P([head_pt])}), fields=(p p_rgh alpha.water))
    #includeFunc probes(name=portProbes, points=({P(port_pts)}), fields=(p alpha.water U))
    #includeFunc probes(name=outletProbes, points=({P(out_pts)}), fields=(alpha.water U))
    #includeFunc probes(name=primeProbes, points=({P(prime_pts)}), fields=(alpha.water))
}}
""")
write("system/fvSchemes", hdr("dictionary", "system", "fvSchemes") + """\
ddtSchemes      { default Euler; }
gradSchemes     { default Gauss linear; grad(U) cellLimited Gauss linear 1; }
divSchemes
{
    default         none;
    div(rhoPhi,U)   Gauss linearUpwind grad(U);
    div(phi,alpha)  Gauss interfaceCompression vanLeer 1;
    "div\\(phi,(k|omega)\\)" Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear limited corrected 0.5; }
interpolationSchemes { default linear; }
snGradSchemes   { default limited corrected 0.5; }
wallDist        { method meshWave; }
""")
write("system/fvSolution", hdr("dictionary", "system", "fvSolution") + """\
solvers
{
    "alpha.water.*"
    {
        nCorrectors     2;
        nSubCycles      1;
        MULESCorr       yes;
        MULES { nIter 3; }
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-8;
        relTol          0;
    }
    "pcorr.*"
    {
        solver          PCG;
        preconditioner  { preconditioner GAMG; tolerance 1e-5; relTol 0; smoother GaussSeidel; }
        tolerance       1e-5;
        relTol          0;
        maxIter         50;
    }
    p_rgh
    {
        solver          GAMG;
        tolerance       1e-7;
        relTol          0.01;
        smoother        GaussSeidel;
        maxIter         50;
    }
    p_rghFinal
    {
        $p_rgh;
        relTol          0;
    }
    "(U|k|omega).*"
    {
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-7;
        relTol          0.1;
    }
}
PIMPLE
{
    momentumPredictor no;
    nOuterCorrectors 1;
    nCorrectors     3;
    nNonOrthogonalCorrectors 1;
}
relaxationFactors { equations { ".*" 1; } }
""")
json.dump(dict(assembly=info.get("upstream", "") + "/" + info.get("venturi", ""), clicks_per_min=clicks, shape=shape,
               period_s=T, cycles=cycles, startup_s=T_START, Q_mean_Lpm=Qm * 60000,
               Q_peak_Lpm=(math.pi / 2 * V_CYCLE / T_ON * 60000 if shape == "burst" else (math.pi if shape == "hard" else 1.8) * Qm * 60000),
               burst_s=T_ON if shape == "burst" else None, burst_phase_s=t_ph if shape == "burst" else None,
               stroke_L=V_CYCLE * 1000, h0_cm=h0, head=vof,
               inlet_centre_x_mm=info["inlet_centre_x"], outlet_x_mm=info["outlet_x"], port_x_mm=info["port_x"],
               venturi_inlet_x_mm=info["venturi_inlet_x"],
               port_radius_mm=r_port, head_probe_m=head_pt, port_probes_m=port_pts, outlet_probes_m=out_pts,
               prime_probes_m=prime_pts,
               note="two-phase VoF, pump delivery into the pump-head bottom, open head top and air box below the outlet"),
          open(os.path.join(case, "vof_info.json"), "w"), indent=1)
print(f"VoF case {case}: {clicks} clicks/min {shape}, T {T:.3f} s, mean {Qm * 60000:.1f} L/min, end {end_t:.2f} s, "
      f"start level +{h0:.1f} cm, port r {r_port:.2f} mm")
