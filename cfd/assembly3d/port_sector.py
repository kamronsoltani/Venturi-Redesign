#!/usr/bin/env python3
"""port_sector.py (2026-11-28): robust port-side wall pressure.
post_asm.py's at_plus_z / at_plus_y / at_minus_y take the ONE wall face nearest the angle inside a 1.5 mm axial band; the
band holds 3-4 face rows whose pressure ripples +-3-5% row to row (snapping), so the single-face pick is noisy (audit
2026-11-28, E bend study). This adds area-weighted SECTOR averages (+-15 deg, same band) to results.json under
port_wall_p_kPa: side15 (+z, the port side), plus_y15, minus_y15 - existing keys are left untouched.
Usage: python3 port_sector.py <case dir> [...]   (reads postProcessing/walls/<latest>/wall_venturi.vtk)"""
import glob, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vtkio import read_vtk, face_geom, latest_dir  # noqa: E402
RHO, mm, HW = 997.0, 1e-3, 15.0
for case in sys.argv[1:]:
    rj = os.path.join(case, "results.json")
    try:
        info = json.load(open(os.path.join(case, "assembly_info.json"))); res = json.load(open(rj))
        fn = glob.glob(os.path.join(latest_dir(os.path.join(case, "postProcessing"), "walls"), "wall_venturi.vtk"))[0]
    except Exception as e:
        print("skip", case, e); continue
    pts, polys, cd, _ = read_vtk(fn); A, C = face_geom(pts, polys); area = np.linalg.norm(A, axis=1)
    zb = (info["venturi_inlet_x"] * mm - C[:, 0]) / mm
    band = np.abs(zb - (info["venturi_inlet_x"] - info["port_x"])) < 0.75
    th = np.degrees(np.arctan2(C[band, 2], C[band, 1])); p = cd["p"][band] * RHO / 1000; a = area[band]
    def sect(c):
        d = np.abs((th - c + 180) % 360 - 180); m = d <= HW
        return float((p[m] * a[m]).sum() / a[m].sum()), int(m.sum())
    s, n = sect(90.0); y0, _ = sect(0.0); y1, _ = sect(180.0)
    res["port_wall_p_kPa"].update(side15=s, plus_y15=y0, minus_y15=y1, side15_n_faces=n)
    json.dump(res, open(rj, "w"), indent=1)
    print(case, "side15 %.3f (single face %.3f, mean %.3f)" % (s, res["port_wall_p_kPa"]["at_plus_z"], res["port_wall_p_kPa"]["mean"]))
