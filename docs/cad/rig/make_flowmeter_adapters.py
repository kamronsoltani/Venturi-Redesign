"""Flow-meter adapters (user request 2026-11-30, high priority). The flow meter has 3/4in BSPT MALE threads on both ends.
1. Coupling   3/4in NPT FEMALE <-> 3/4in BSPT FEMALE  (supply: 3/4 NPT male -> this -> flow meter inlet)
2. Adapter    3/4in BSPT FEMALE -> 1in NPT MALE      (flow meter outlet -> this -> McMaster 4880K464 1in NPT elbow)
Same construction as the 11-28 rig adapters (make_rig_parts.py): 36 mm AF hex, 16 mm deep tapered female threads with print
clearance (0.2 mm radial, 0.1 mm flank), 45 deg countersinks, 30 deg corner chamfers, as short as the threads allow.
BSPT = ISO 7-1 taper (Rc female for an R male), spec BSPT_3/4 in rigthreads.py.
Checks: valid single solid, bore open end to end, thread present (female fill), wall hex flat -> female major, and a FIT CHECK:
the matching male thread at hand-tight depth in each female must not overlap the part.
Run: bash run_cad.sh make_flowmeter_adapters.py  -> out_rig/ (STEP + STL + flowmeter_adapters_report.json)"""
import os, sys, json, math
import numpy as np, cadquery as cq
sys.argv = [sys.argv[0]]
import make_rig_parts as mrp
rt = mrp.rt
O = mrp.OUTR; HEX = mrp.HEX_AF; L_FEM = 16.0; T60 = math.tan(math.radians(60))


# ---- parallel G3/4 (ISO 228) = Rp3/4 (ISO 7-1) basic profile: 14 TPI, 55 deg, major 26.441, h = 0.640327 P (user 11-30: the meter listings say
# "G3/4 male with sealing ring"; one says BSPT. A parallel female takes BOTH: a G male seals on its washer against the flat face, an R (taper)
# male into Rp is the standard ISO 7-1 pairing, sealed on the thread with tape.)
G34 = dict(P=25.4 / 14, d=26.441, alpha=27.5)
G34["h"] = 0.640327 * G34["P"]
G_DEPTH = 17.0


def _psweep(prof, P, z0, L, r):
    hx = cq.Wire.makeHelix(P, L, r, center=cq.Vector(0, 0, z0), dir=cq.Vector(0, 0, 1))
    pts = [(rr, z0 + dz) for rr, dz in prof]
    return cq.Workplane("XZ").polyline(pts).close().sweep(cq.Workplane(obj=hx), isFrenet=True).val()


def g_female_cutter(L=G_DEPTH, CR=0.20, CF=0.10, extra=1.0):
    """parallel female, face at z = L, deepest at z = 0. Flat face (seal on a washer), 0.5 mm x 45 deg edge chamfer."""
    P, h, ta = G34["P"], G34["h"], math.tan(math.radians(G34["alpha"]))
    rp = (G34["d"] - h) / 2; ext = 2 * P
    w = lambda dd: P / 2 - 2 * dd * ta + 2 * CF / math.cos(math.radians(G34["alpha"]))
    d_in, d_out = -h / 2 + CR - 0.05, h / 2 + CR
    prof = [(rp + d_in, -w(d_in) / 2), (rp + d_out, -w(d_out) / 2), (rp + d_out, w(d_out) / 2), (rp + d_in, w(d_in) / 2)]
    groove = _psweep(prof, P, -ext, L + 2 * ext, rp)
    r_min = rp - h / 2 + CR
    bore = cq.Solid.makeCylinder(r_min, L + extra, pnt=cq.Vector(0, 0, 0))
    keep = cq.Solid.makeCylinder(rp + h + 2, L, pnt=cq.Vector(0, 0, 0))
    ch = cq.Solid.makeCone(rp + h / 2 + CR, rp + h / 2 + CR + 0.5 + extra, 0.5 + extra, pnt=cq.Vector(0, 0, L - 0.5))
    g1 = groove.intersect(keep)
    cut = rt.robust_fuse(bore, g1, 0.6 * g1.Volume()); cut = rt.robust_fuse(cut, ch, 0.0)
    return cut, dict(name="G3/4 (Rp3/4) parallel", pitch=P, minor_face=2 * r_min, major_face=2 * (rp + h / 2 + CR), minor_bottom=2 * r_min, depth=L)


def g_male(L=14.0):
    """basic parallel G3/4 male, z 0 .. L (for the fit check)"""
    P, h, ta = G34["P"], G34["h"], math.tan(math.radians(G34["alpha"])); rp = (G34["d"] - h) / 2; ext = 2 * P
    w = lambda dd: P / 2 - 2 * dd * ta
    prof = [(rp - h / 2 - 0.05, -w(-h / 2 - 0.05) / 2), (rp + h / 2, -w(h / 2) / 2), (rp + h / 2, w(h / 2) / 2), (rp - h / 2 - 0.05, w(-h / 2 - 0.05) / 2)]
    tooth = _psweep(prof, P, -ext, L + 2 * ext, rp).intersect(cq.Solid.makeCylinder(rp + h + 1, L, pnt=cq.Vector(0, 0, 0)))
    core = cq.Solid.makeCylinder(rp - h / 2, L, pnt=cq.Vector(0, 0, 0))
    return rt.robust_fuse(core, tooth, 0.85 * tooth.Volume())


def hex_body(z0, z1):
    H = z1 - z0; Rc = HEX / 2 + 0.5
    b = cq.Workplane("XY").workplane(offset=z0).polygon(6, HEX / math.cos(math.radians(30))).extrude(H).val()
    top = cq.Solid.makeCone(Rc + H * T60, Rc, H, pnt=cq.Vector(0, 0, z0))       # 30 deg corner chamfer at the top
    bot = cq.Solid.makeCone(Rc, Rc + H * T60, H, pnt=cq.Vector(0, 0, z0))       # and at the bottom
    return b.intersect(top).intersect(bot)


def female_top(name, H):            # face at z = H, opening up
    if name == "G3/4":
        c, i = g_female_cutter(); return c.translate(cq.Vector(0, 0, H - G_DEPTH)), i
    c, i = rt.female_cutter(name, L_FEM); return c.translate(cq.Vector(0, 0, H - L_FEM)), i


def female_bottom(name):            # face at z = 0, opening down
    c, i = rt.female_cutter(name, L_FEM)
    return c.rotate(cq.Vector(0, 0, 0), cq.Vector(1, 0, 0), 180).translate(cq.Vector(0, 0, L_FEM)), i


def male_in_top(name, H):           # hand-tight: male gauge plane at the female face
    if name == "G3/4":                # parallel G male screwed in 14 mm (its shoulder / washer at the face)
        return g_male(14.0).translate(cq.Vector(0, 0, H - 14.0))
    m, _ = rt.male(name); return m.translate(cq.Vector(0, 0, H - rt.spec(name)["Lg"]))


def male_in_bottom(name):
    m, _ = rt.male(name); return m.rotate(cq.Vector(0, 0, 0), cq.Vector(1, 0, 0), 180).translate(cq.Vector(0, 0, rt.spec(name)["Lg"]))


def bore_open(part, H, r):
    return all(not part.isInside(cq.Vector(x, 0, z)) for z in np.linspace(0.3, H - 0.3, 80) for x in (0.0, 0.85 * r))


def coupling(fa_bottom, fb_top, label, web=2.0, bore_d=22.0):
    H = L_FEM + web + (G_DEPTH if fb_top == "G3/4" else L_FEM)
    body = hex_body(0, H)
    cb, ib = female_bottom(fa_bottom); ct, it = female_top(fb_top, H)
    web_bore = cq.Solid.makeCylinder(bore_d / 2, web + 1.0, pnt=cq.Vector(0, 0, L_FEM - 0.5))
    cut = rt.robust_fuse(rt.robust_fuse(cb, ct, 0.3 * ct.Volume()), web_bore, 0.0)
    part = rt.fz("cut", body, cut)
    info = dict(name=label, female_bottom=fa_bottom, female_top=fb_top, length_mm=round(H, 2), hex_af_mm=HEX, web_bore_mm=bore_d,
                female_depth_mm=L_FEM, **mrp.vol_ok(part),
                bottom_female_major_face_mm=round(ib["major_face"], 2), top_female_major_face_mm=round(it["major_face"], 2),
                wall_hex_flat_to_female_major_mm=round(HEX / 2 - max(ib["major_face"], it["major_face"]) / 2, 2))
    info["bore_open"] = bore_open(part, H, bore_d / 2)
    info["female_fill_bottom"] = mrp.thread_check(part, ib["minor_face"] / 2 + 0.25, ib["major_face"] / 2 - 0.1, 1.5, L_FEM - 2.0)
    LT = G_DEPTH if fb_top == "G3/4" else L_FEM
    info["female_fill_top"] = mrp.thread_check(part, it["minor_face"] / 2 + 0.25, it["major_face"] / 2 - 0.1, H - LT + 2.0, H - 1.5)
    info["fit_overlap_bottom_mm3"] = round(male_in_bottom(fa_bottom).intersect(part).Volume(), 3)
    info["fit_overlap_top_mm3"] = round(male_in_top(fb_top, H).intersect(part).Volume(), 3)
    if fb_top == "G3/4":
        mR, _ = rt.male("BSPT_3/4"); info["fit_overlap_R34_taper_male_mm3"] = round(mR.translate(cq.Vector(0, 0, H - 9.5)).intersect(part).Volume(), 3)
    return part, info


def adapter(male_name, female_name, label):
    """as make_rig_parts.adapter(), with the female thread as a parameter: male at the bottom (z 0..Lm), hex, female on top"""
    sm = rt.spec(male_name); Lm = sm["Lt"]
    m, mi = rt.male(male_name)
    r_root_l = mi["minor_small"] / 2 + Lm * rt.TAPER
    LF = G_DEPTH if female_name == "G3/4" else L_FEM
    z0 = Lm + 1.5; H = z0 + 2.0 + LF
    hexb = cq.Workplane("XY").workplane(offset=z0).polygon(6, HEX / math.cos(math.radians(30))).extrude(H - z0).val()
    under = cq.Solid.makeCone(r_root_l, r_root_l + (H - z0), H - z0, pnt=cq.Vector(0, 0, z0))
    top = cq.Solid.makeCone(HEX / 2 + 0.5 + (H - z0) * T60, HEX / 2 + 0.5, H - z0, pnt=cq.Vector(0, 0, z0))
    hexb = hexb.intersect(under).intersect(top)
    neck = cq.Solid.makeCylinder(r_root_l, z0 - Lm + 1.0, pnt=cq.Vector(0, 0, Lm - 0.5))
    body = rt.robust_fuse(hexb, neck, 0.05 * neck.Volume())
    body = rt.robust_fuse(body, m, 0.4 * m.Volume())
    fc, fi = female_top(female_name, H)
    rb = 25.4 / 2; rfb = fi["minor_bottom"] / 2
    if rfb < rb:                                   # bore narrows to the female's minor at its bottom
        bore = cq.Solid.makeCylinder(rb, H - LF + 0.01 - (rb - rfb) + 1.0, pnt=cq.Vector(0, 0, -1.0))
        trans = cq.Solid.makeCone(rb, rfb, rb - rfb, pnt=cq.Vector(0, 0, H - LF - (rb - rfb)))
        cutter = rt.robust_fuse(rt.robust_fuse(fc, bore, 0.3 * bore.Volume()), trans, 0.0)
    else:
        bore = cq.Solid.makeCylinder(rb, H - LF + 1.5, pnt=cq.Vector(0, 0, -1.0))
        cutter = rt.robust_fuse(fc, bore, 0.3 * bore.Volume())
    part = rt.fz("cut", body, cutter)
    info = dict(name=label, male=male_name, female=female_name, length_mm=round(H, 2), hex_af_mm=HEX, through_bore_mm=min(25.4, 2 * rfb),
                female_depth_mm=L_FEM, **mrp.vol_ok(part),
                male_major_small_mm=round(mi["major_small"], 2), male_minor_small_mm=round(mi["minor_small"], 2),
                wall_under_male_root_min_mm=round(min(mi["minor_small"] / 2 + z * rt.TAPER - rb for z in np.linspace(0, Lm, 20)), 2),
                female_major_face_mm=round(fi["major_face"], 2), female_minor_face_mm=round(fi["minor_face"], 2),
                wall_hex_flat_to_female_major_mm=round(HEX / 2 - fi["major_face"] / 2, 2))
    info["bore_open"] = bore_open(part, H, min(rb, rfb) - 0.3)
    info["male_thread_fill"] = mrp.thread_check(part, mi["minor_small"] / 2 + 0.25, mi["major_small"] / 2 - 0.1, 2.0, Lm - 2.0)
    info["female_fill"] = mrp.thread_check(part, fi["minor_face"] / 2 + 0.25, fi["major_face"] / 2 - 0.1, H - LF + 2.0, H - 1.5)
    if female_name == "G3/4":
        mR, _ = rt.male("BSPT_3/4"); info["fit_overlap_R34_taper_male_mm3"] = round(mR.translate(cq.Vector(0, 0, H - 9.5)).intersect(part).Volume(), 3)
    info["fit_overlap_female_mm3"] = round(male_in_top(female_name, H).intersect(part).Volume(), 3)
    return part, info


if __name__ == "__main__":
    rep = dict(date="2026-11-30", note="flow-meter adapters (3/4 BSPT male both ends on the meter)", parts=[])
    which = os.environ.get("ONLY", "coupling adapter").split()
    jobs = []
    if "coupling" in which: jobs.append(("Coupling_3-4NPT_F_to_G3-4_F", lambda: coupling("NPT_3/4", "G3/4", "Coupling_3-4NPT_F_to_G3-4_F")))
    if "adapter" in which: jobs.append(("Adapter_G3-4_F_to_1NPT_M", lambda: adapter("NPT_1", "G3/4", "Adapter_G3-4_F_to_1NPT_M")))
    for name, f in jobs:
        part, info = f()
        cq.exporters.export(cq.Workplane(obj=part), os.path.join(O, name + ".step"))
        cq.exporters.export(cq.Workplane(obj=part), os.path.join(O, name + ".stl"), tolerance=0.02, angularTolerance=0.1)
        print(json.dumps(info), flush=True); rep["parts"].append(info)
    json.dump(rep, open(os.path.join(O, "flowmeter_adapters_report_" + "_".join(which) + ".json"), "w"), indent=1)
    print("done", flush=True)
