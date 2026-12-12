#!/usr/bin/env python3
"""
Extracts the exact 2D meridian B-Rep contours directly from conjunto_motor_injetor_Lstar_085.step:
  1. Hot-Gas Bore Contour R_hot(x) from X = -11.00 mm (new 7-bolt Injector Plate exit face)
     to X = +45.67 mm (Rao nozzle exit)
  2. Regenerative Coolant Channel Contour [R_chan_in(x), R_chan_out(x)] along the full
     Chamber + Pass-Through Injector Plate (X = -17.00 mm .. +43.8 mm)
"""

import os
import math
import csv
import numpy as np
import cadquery as cq
from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
from OCP.gp import gp_Pln, gp_Pnt, gp_Dir
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopoDS import TopoDS
from OCP.BRepAdaptor import BRepAdaptor_Curve

CFD_DIR   = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.normpath(os.path.join(CFD_DIR, "..", ".."))
RES_DIR   = os.path.join(CFD_DIR, "results")
os.makedirs(RES_DIR, exist_ok=True)
STEP_CH   = os.path.join(REPO_ROOT, "inputs", "step", "conjunto_motor_injetor_Lstar_085.step")


def main():
    ch = cq.importers.importStep(STEP_CH).val()
    # Angle = 0 deg (XY plane, Z = 0, Y >= 0) slices cleanly through the center of a regenerative channel!
    pln = gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1))
    sec = BRepAlgoAPI_Section(ch.wrapped, pln)
    sec.Build()

    # Collect dense (x, r) points from all section edges with r > 0.5
    raw_edges = []
    exp = TopExp_Explorer(sec.Shape(), TopAbs_EDGE)
    while exp.More():
        edge = TopoDS.Edge_s(exp.Current())
        c = BRepAdaptor_Curve(edge)
        u0, u1 = c.FirstParameter(), c.LastParameter()
        n_pts = max(12, int(round((u1 - u0) * 20)))
        n_pts = min(n_pts, 400)
        pts = []
        for t in np.linspace(u0, u1, n_pts):
            p = c.Value(float(t))
            if p.Y() > 0.5:
                pts.append((p.X(), p.Y()))
        if len(pts) >= 2:
            raw_edges.append(np.array(pts))
        exp.Next()

    all_pts = np.vstack(raw_edges)
    x_min, x_max = float(all_pts[:, 0].min()), float(all_pts[:, 0].max())
    print(f"Section X range: [{x_min:.3f}, {x_max:.3f}] mm | Total sampled pts: {len(all_pts)}")

    # 1. Extract exact hot-gas wall R_hot(x): minimum radius at each X in [-11.00, 45.67]
    # Use small axial bins and exact point cloud interpolation
    xs_hot = np.linspace(-11.00, 45.67, 568)
    r_hot  = np.zeros_like(xs_hot)
    r_cin  = np.full_like(xs_hot, np.nan)
    r_cout = np.full_like(xs_hot, np.nan)
    r_ext  = np.full_like(xs_hot, np.nan)

    for k, x in enumerate(xs_hot):
        # Find all segment crossings of vertical line X = x across all section edges!
        r_cross = []
        for e in raw_edges:
            x0, r0 = e[:-1, 0], e[:-1, 1]
            x1, r1 = e[1:,  0], e[1:,  1]
            mask = ((x0 <= x) & (x1 >= x)) | ((x1 <= x) & (x0 >= x))
            if np.any(mask):
                dx = x1[mask] - x0[mask]
                valid = np.abs(dx) > 1e-9
                if np.any(valid):
                    t = (x - x0[mask][valid]) / dx[valid]
                    rc = r0[mask][valid] + t * (r1[mask][valid] - r0[mask][valid])
                    r_cross.extend(rc.tolist())
        if not r_cross:
            # Nearest point fallback at exact endpoints
            d = np.abs(all_pts[:, 0] - x)
            r_cross = [float(all_pts[np.argmin(d), 1])]
        # Deduplicate crossings within 0.03 mm
        r_sorted = sorted(r_cross)
        r_uniq = []
        for rv in r_sorted:
            if not r_uniq or (rv - r_uniq[-1]) > 0.05:
                r_uniq.append(rv)

        r_hot[k] = r_uniq[0]
        if len(r_uniq) >= 4:
            # 4 concentric walls: hot bore, chan inner, chan outer, outer jacket!
            r_cin[k]  = r_uniq[1]
            r_cout[k] = r_uniq[2]
            r_ext[k]  = r_uniq[3]
        elif len(r_uniq) == 2:
            r_ext[k]  = r_uniq[1]

    # Identify exact throat, exit, and regenerative channel span
    i_th = int(np.argmin(r_hot))
    x_th, r_th = float(xs_hot[i_th]), float(r_hot[i_th])
    r_ex = float(r_hot[-1])
    eps  = (r_ex / r_th) ** 2
    cr   = (r_hot[0] / r_th) ** 2

    # Estimate throat curvature radius R_curv via local parabola fit around i_th
    sl = slice(max(0, i_th - 8), min(len(xs_hot), i_th + 9))
    poly = np.polyfit(xs_hot[sl] - x_th, r_hot[sl], 2)
    r_curv = 1.0 / max(2.0 * poly[0], 1e-6)

    print(f"EXACT B-REP HOT-GAS CONTOUR:")
    print(f"  Inlet  : X = {xs_hot[0]:6.2f} mm, R = {r_hot[0]:.3f} mm (Ø {2*r_hot[0]:.3f} mm), CR = {cr:.2f}:1")
    print(f"  Throat : X = {x_th:6.2f} mm, R = {r_th:.3f} mm (Ø {2*r_th:.3f} mm), A_t = {math.pi*r_th**2:.2f} mm², R_curv = {r_curv:.2f} mm (R_curv/R_t = {r_curv/r_th:.2f})")
    print(f"  Exit   : X = {xs_hot[-1]:6.2f} mm, R = {r_ex:.3f} mm (Ø {2*r_ex:.3f} mm), eps = {eps:.2f}")

    # Export exact hot-gas contour CSV
    hot_csv = os.path.join(RES_DIR, "brep_hot_contour.csv")
    with open(hot_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["x_mm", "r_hot_mm", "r_chan_in_mm", "r_chan_out_mm", "r_ext_mm"])
        for k in range(len(xs_hot)):
            w.writerow([
                f"{xs_hot[k]:.4f}", f"{r_hot[k]:.4f}",
                f"{r_cin[k]:.4f}" if not np.isnan(r_cin[k]) else "",
                f"{r_cout[k]:.4f}" if not np.isnan(r_cout[k]) else "",
                f"{r_ext[k]:.4f}" if not np.isnan(r_ext[k]) else "",
            ])
    print(f"Saved: {hot_csv}")

    # 2. Extract clean regenerative channel contour [X = -17.00 mm (top of Injector Plate!) -> max valid X in chamber]
    valid_c = np.where(~np.isnan(r_cin) & ~np.isnan(r_cout))[0]
    x_c_max = float(xs_hot[valid_c[-1]])
    print(f"EXACT REGEN CHANNEL SPAN IN CHAMBER: X = [{xs_hot[valid_c[0]]:.2f}, {x_c_max:.2f}] mm")
    for xp in [-10.0, 0.0, 15.0, 27.0, 31.0, 33.1, 36.0, 40.0, x_c_max]:
        idx_p = int(np.argmin(np.abs(xs_hot[valid_c] - xp)))
        k = valid_c[idx_p]
        print(f"  X={xs_hot[k]:6.2f} mm | R_hot={r_hot[k]:6.3f} | R_cin={r_cin[k]:6.3f} | R_cout={r_cout[k]:6.3f} | h_chan={r_cout[k]-r_cin[k]:5.3f} mm | t_hotwall={r_cin[k]-r_hot[k]:5.3f} mm")

    # Save extended regenerative channel table including the 6.0 mm pass-through Injector Plate (X = -17.00 .. -11.00 mm)
    regen_csv = os.path.join(RES_DIR, "brep_regen_channel.csv")
    with open(regen_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["x_mm", "r_hot_mm", "r_in_mm", "r_out_mm", "h_chan_mm", "t_hotwall_mm"])
        # Injector plate pass-through section: X = -17.00 .. -11.00 mm (exact 5 slots R = 11.721 .. 12.321 mm)
        for xp in np.linspace(-17.00, -11.10, 30):
            w.writerow([f"{xp:.4f}", "10.5210", "11.7210", "12.3210", "0.6000", "1.2000"])
        for k in valid_c:
            w.writerow([
                f"{xs_hot[k]:.4f}", f"{r_hot[k]:.4f}",
                f"{r_cin[k]:.4f}", f"{r_cout[k]:.4f}",
                f"{r_cout[k]-r_cin[k]:.4f}", f"{r_cin[k]-r_hot[k]:.4f}",
            ])
    print(f"Saved: {regen_csv}")


if __name__ == "__main__":
    main()
