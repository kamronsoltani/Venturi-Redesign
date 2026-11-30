"""Fit check of the flow-meter adapters: each mating male thread is placed at its engagement depth and turned through a full
revolution in 10-deg steps (a real thread finds its own phase when screwed in); the MIN overlap must be ~0 (print clearance).
Usage: python3 fm_fitcheck.py <part step> <female end: top|bottom> <male kind: G|R34|NPT34> <H>"""
import sys, json, math
import cadquery as cq
sys.argv, args = [sys.argv[0]], sys.argv[1:]
import make_flowmeter_adapters as fm
rt = fm.rt
part = cq.importers.importStep(args[0]).val(); end, kind, H = args[1], args[2], float(args[3])
if kind == "G":
    m = fm.g_male(14.0); m = m.translate(cq.Vector(0, 0, H - 14.0)) if end == "top" else m.rotate(cq.Vector(0, 0, 0), cq.Vector(1, 0, 0), 180).translate(cq.Vector(0, 0, 14.0))
else:
    nm = {"R34": "BSPT_3/4", "NPT34": "NPT_3/4"}[kind]
    m = fm.male_in_top(nm, H) if end == "top" else fm.male_in_bottom(nm)
res = []
for a in range(0, 360, 10):
    mm = m.rotate(cq.Vector(0, 0, 0), cq.Vector(0, 0, 1), a)
    c1 = rt.fz("common", mm, part).Volume(); c2 = mm.Volume() - rt.fz("cut", mm, part).Volume()   # two fuzzy estimates must agree
    ov = c1 if abs(c1 - c2) < 2.0 else max(c1, c2); res.append((round(ov, 2), a, round(c1, 2), round(c2, 2)))
best = min(res)
print(json.dumps(dict(part=args[0].split("/")[-1], end=end, male=kind, min_overlap_mm3=best[0], at_deg=best[1], common_vs_cut=best[2:], max_overlap_mm3=max(res)[0], n_disagree=sum(abs(r[2] - r[3]) >= 2.0 for r in res))), flush=True)
