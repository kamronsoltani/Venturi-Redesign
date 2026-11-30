# Test-rig parts (2026-11-28)

All parts are single solids (STEP + STL), checked after export: valid solid, water path open end to end,
threads fully formed, injector port open and clear of the fitting. Script: `../make_rig_parts.py`
(threads from `../rigthreads.py`). Previews: `preview_adapters.png`, `preview_venturis_6.png`. Checks: `rig_parts_report_*.json`.

## 1-2. Slim adapters (3/4in NPT female -> 1in male)

| File | Male end | Length | Hex | Bore |
|---|---|---|---|---|
| `Adapter_3-4NPT_F_to_1NPT_M` | 1in NPT (11.5 TPI, 60 deg, 1:16 taper) | 36.8 mm | 36 mm AF | 25.4 mm |
| `Adapter_3-4NPT_F_to_1BSPT_M` | 1in BSPT / ISO 7-1 R1 (11 TPI, 55 deg, 1:16 taper) | 36.3 mm | 36 mm AF | 25.4 mm |

- Female 3/4in NPT (14 TPI) 16 mm deep inside the hex; male thread below it; 45 deg chamfer under the hex.
- Print male end down (no supports). Thread clearance for printing: 0.2 mm radial, 0.1 mm flank.
- Minimum wall under the male thread root: 1.9 mm (NPT), 2.1 mm (BSPT); hex flat to female thread: 4.3 mm.
- "BST" = BSP taper (R1), confirmed.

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
