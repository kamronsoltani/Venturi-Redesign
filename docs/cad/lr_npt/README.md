# Long-radius elbows with a 1in NPT female port (2026-11-29)

One Venturi print per design now fits both rigs. The `*_NPT1` Venturis from `../out_rig` screw into the pipe
rig's McMaster 4880K464 1in NPT elbow and into these long-radius elbows. You no longer need a separate
straight-thread version for the handpump.

| File | Bend centreline radius | Spout axis to Venturi face |
|---|---|---|
| `TuriTap_LongRadius_reducer_1in_NPT_female_R57_0.75x` | 57 mm (0.75x) | 54 mm |
| `TuriTap_LongRadius_reducer_1in_NPT_female_R76_1x` | 76 mm (1x, as measured) | 72 mm |
| `TuriTap_LongRadius_reducer_1in_NPT_female_R114_1.5x` | 114 mm (1.5x) | 108 mm |
| `TuriTap_LongRadius_reducer_1in_NPT_female_R152_2x` | 152 mm (2x) | 144 mm |
| `assembly_LongRadius_1x_NPT_with_E_NPT1.step` | 1x elbow with Venturi E (NPT) screwed in to the stop | |

## Clock position

**The injector port ends on the LEFT** when you stand at the pump facing it. This is the same position as the
rev3 straight-thread elbow.

Tapered NPT normally has no fixed stop, so two features set the clock position:

1. **The female thread is matched to the Venturi's male thread.** It uses the same helix, moved into the elbow
   with the assembly transform. It is sized to fit at full depth, with 0.2 mm radial and 0.1 mm flank
   clearance for printing, so the Venturi turns freely all the way in instead of wedging part-way.
2. **There is a hard stop.** The Venturi's inlet face bottoms on a ledge at the old port-shoulder plane. This is
   the same Venturi face position as the press-fit, rev3 and CFD parts.

Check run on every part: with Venturi E at the stop, the Venturi and elbow do not overlap. Turned 180°, they
overlap by about 450 mm³. The thread phase, not luck, sets the clock.

**Use:** wrap the thread in PTFE tape and screw the Venturi in until it stops. The joint seals on the tape and
the face, not on the taper; the pressure here is only a few cm of water.

## What changed vs rev3 (water path)

- **Thread:** the female thread is now 1in NPT (11.5 TPI, 60 deg, 1:16 taper), 14 mm deep. The NPT1 male is
  15 mm long, so 1 mm of thread stays visible. The port face is at the same place as on rev3, and the boss is
  the same 47 mm.
- **Stop cone:** a 45-deg cone, 3.4 mm long, takes the bore from 31.16 mm down to 26.0 mm at the stop. 26.0 mm
  is the NPT1 Venturi's mouth, so the joint is flush. Upstream of the cone the bend and bore are unchanged.
- **Bend geometry:** the bend is the parametric fit of the measured elbow used in the CFD bend-radius study. Its
  bore is within 0.13 mm of the SolidWorks part. The port axis and stop plane are fixed; the inlet tube and
  coupler flange move with the radius.
- **Wall:** 4.05 mm downstream of the coupler flange, as rev3. The inlet tube and flange are as rev3.

CFD check of this joint (E and A on the 1x NPT elbow at 20/25/30/35 L/min) is queued after the pipe-rig NPT check.

Regenerate (WSL): `bash run_cad.sh make_lr_npt.py 076 057 114 152`. Checks: `lr_npt_report_*.json`.
