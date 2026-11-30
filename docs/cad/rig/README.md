# Test-rig parts (2026-11-28; flow-meter adapters 2026-11-30)

All parts are single solids (STEP + STL), checked after export: valid solid, water path open end to end,
threads fully formed, injector port open and clear of the fitting. Script: `../make_rig_parts.py`
(threads from `../rigthreads.py`). Previews: `preview_adapters.png`, `preview_venturis_6.png`. Checks: `rig_parts_report_*.json`.

## 1-2. Flow-meter adapters (2026-11-30; replace the 11-28 3/4 NPT -> 1in adapters)

For the GRODIA 3/4in flow meter: G3/4 MALE on both ends with flat sealing rings (parallel BSPP, not tapered BSPT).
Script `make_flowmeter_adapters.py` and fit check `fm_fitcheck.py` (copies in this folder; they run from cad_threaded/), reports `flowmeter_adapters_report_*.json`.

| File | Ends | Length | Hex | Bore |
|---|---|---|---|---|
| `Coupling_3-4NPT_F_to_G3-4_F` | 3/4in NPT female (14 TPI, 60 deg, taper) <-> G3/4 female (14 TPI, 55 deg, parallel) | 35.0 mm | 36 mm AF | 22 mm |
| `Adapter_G3-4_F_to_1NPT_M` | G3/4 female -> 1in NPT male (11.5 TPI, 60 deg, taper) for the McMaster 1in NPT elbow | 37.8 mm | 36 mm AF | 24.5 mm |

- G3/4 female (= Rp3/4) 17 mm deep with a FLAT face: the meter's sealing ring seals on that face, so no tape on the G side.
  A tapered R3/4 male would also fit (ISO 7-1 Rp/R pairing, sealed with tape). PTFE tape on the NPT threads.
- 3/4 NPT female 16 mm deep (supply side). Print clearance 0.2 mm radial, 0.1 mm flank on every thread.
- Checks: valid single solid, bore open end to end, threads formed (fill 0.53-0.70), hex flat to female thread >= 4.3 mm,
  wall under the 1in NPT male root 1.9 mm. Fit check (mating male turned through 360 deg, fuzzy booleans): 3/4 NPT end
  min overlap 0.000 mm3; G3/4 parallel male (14 mm in, shoulder at the face) 0.000 mm3 on both parts; tapered R3/4 male
  at hand-tight 0.000 mm3 on both parts (cad_threaded/fm_fitcheck.py, two fuzzy estimates per 10-deg phase, 2026-11-30 12:21).
- Print with the 1in NPT male end down (adapter) / either end down (coupling), no supports.

## 3. NPT variants of the prototype Venturis (`*_NPT1`)

A, B, C, E, F and V1, for the pipe rig's McMaster-Carr 4880K464 1in NPT elbow.

- The straight 37 mm thread and 41 mm stop collar are replaced by a **1in NPT male thread, 15 mm long**
  (hand-tight engagement 10.2 mm + about 2 turns), with no collar. A 45 deg chamfer runs from the thread
  down to the body, so it prints thread-up without supports.
- **The bore changes only at the mouth.** A 1in NPT male's root at its small end is 29.2 mm, so the 31.2 mm
  mouth would cut through it. The bore is held at **26.0 mm** (the elbow bore is 26.4 mm) until the inlet
  cone narrows below that:
  - for the first 4.5 mm on A and E;
  - for the first 7.1 mm on B, C, F and V1.
- From there on everything is identical to the drafts in `../out_candidates`: cone, throat, port,
  diffuser, outlet nozzle, injector port and boss (same 1/4-28 thread, ferrule, nut and PTFE tube),
  label. NO OUTLET VANES (re-exported 2026-11-30 at the user's call: the vane test showed vanes hurt the nozzled
  outlet on both rigs; the CFD of these prints never had vanes). The vaned 11-28 files are archived in
  out_rig/with_vanes_2026-11-28/. Checks: rig_parts_report_novane_*.json (all pass, incl. the old vane zone).
- Minimum wall under the thread root is 1.58 mm, right at the tip, and it thickens quickly.
- Tapered NPT has no fixed stop. Wrap the thread in PTFE tape and tighten until the injector port points
  sideways, perpendicular to the elbow's bend plane, as in the CFD port-side results.
