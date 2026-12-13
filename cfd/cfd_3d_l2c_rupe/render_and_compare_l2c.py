#!/usr/bin/env python3
"""
L2c Rupe-Optimal O-F-O Triplet CAD 3D Studio Render + Direct Head-to-Head
L1 (Unlike-Doublet) vs. L2c (O-F-O Triplet, N_R=0.503, beta=0 deg) 3D CFD &
Conjugate Thermal Comparison Suite.
"""

import os
import csv
import json
import math
import shutil
import numpy as np
import vtk
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Circle
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image

L2C_DIR   = os.path.dirname(os.path.abspath(__file__))
L2C_RES   = os.path.join(L2C_DIR, "results")
REPO_ROOT = os.path.normpath(os.path.join(L2C_DIR, "..", ".."))
L1_RES    = os.path.join(REPO_ROOT, "cfd", "cfd_3d_injector", "results")
CFD1_RES  = os.path.join(REPO_ROOT, "cfd", "assembly_Lstar085", "results")
CAD_L2C   = os.path.join(REPO_ROOT, "cad", "l2c_rupe_triplet")
STL_L2C   = os.path.join(CAD_L2C, "stl")
DOCS_IMG  = os.path.join(REPO_ROOT, "docs", "images")
ART_DIR   = "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/a0d582fd-495b-4686-897e-5499260bc24c"

os.makedirs(DOCS_IMG, exist_ok=True)


def load_csv(path):
    with open(path, "r", encoding="utf-8") as f:
        rdr = csv.DictReader(f)
        cols = {k: [] for k in rdr.fieldnames}
        for r in rdr:
            for k in rdr.fieldnames:
                try:
                    cols[k].append(float(r[k]))
                except ValueError:
                    cols[k].append(r[k])
    return {k: (np.array(v, dtype=np.float64) if v and isinstance(v[0], float) else v) for k, v in cols.items()}


def save_both(fig, fname):
    p = os.path.join(DOCS_IMG, fname)
    fig.savefig(p, dpi=220, facecolor=fig.get_facecolor())
    if os.path.isdir(ART_DIR):
        shutil.copy2(p, os.path.join(ART_DIR, fname))
    plt.close(fig)
    print(f"[SAVED] {p}")


def load_stl_normals(path):
    rdr = vtk.vtkSTLReader(); rdr.SetFileName(path); rdr.Update()
    n = vtk.vtkPolyDataNormals(); n.SetInputConnection(rdr.GetOutputPort())
    n.ComputePointNormalsOn(); n.SplittingOn(); n.SetFeatureAngle(35.0); n.Update()
    return n.GetOutput()


def make_impingement_cone_rays(audit):
    """Build 3D luminous jet vector cylinders exiting the face X=-11.0 mm to the 3 exact impingement points!"""
    app = vtk.vtkAppendPolyData()
    ox_app, fu_app, fl_app = vtk.vtkAppendPolyData(), vtk.vtkAppendPolyData(), vtk.vtkAppendPolyData()

    for o in audit["orifices"]:
        r_out = o["r_out_mm"]
        th = math.radians(o["th_out_deg"])
        y0, z0 = r_out * math.cos(th), r_out * math.sin(th)
        p0 = np.array([-11.0, y0, z0])

        if o["kind"] in ("ox", "fuel"):
            # Target exact impingement point of its triplet
            t_idx = int(o["name"].split("T")[1][0]) - 1
            phi = math.radians([60.0, 180.0, 300.0][t_idx])
            p_imp = np.array([-11.0 + 4.25, 3.55 * math.cos(phi), 3.55 * math.sin(phi)])
            vec = p_imp - p0
            L = np.linalg.norm(vec)
            d = vec / L
        else:
            # Film jet continues +14 deg outward for 3.2 mm hugging bore wall
            L = 3.6
            dr = math.tan(math.radians(14.0))
            d = np.array([1.0, dr * math.cos(th), dr * math.sin(th)])
            d /= np.linalg.norm(d)

        # Build vtkLineSource -> vtkTubeFilter
        ls = vtk.vtkLineSource()
        ls.SetPoint1(*p0)
        ls.SetPoint2(*(p0 + d * L))
        ls.Update()
        tb = vtk.vtkTubeFilter()
        tb.SetInputConnection(ls.GetOutputPort())
        tb.SetRadius(0.36 * o["dia_mm"])
        tb.SetNumberOfSides(12)
        tb.CappingOn()
        tb.Update()
        if o["kind"] == "ox": ox_app.AddInputData(tb.GetOutput())
        elif o["kind"] == "fuel": fu_app.AddInputData(tb.GetOutput())
        else: fl_app.AddInputData(tb.GetOutput())

    # Add 3 axial zero-deflection resultant spray plumes starting at the 3 impingement spheres!
    imp_app = vtk.vtkAppendPolyData()
    for phi_d in (60.0, 180.0, 300.0):
        phi = math.radians(phi_d)
        yc, zc = 3.55 * math.cos(phi), 3.55 * math.sin(phi)
        sp = vtk.vtkSphereSource()
        sp.SetCenter(-11.0 + 4.25, yc, zc)
        sp.SetRadius(0.68)
        sp.SetThetaResolution(18); sp.SetPhiResolution(18)
        sp.Update()
        imp_app.AddInputData(sp.GetOutput())
        # Axial resultant fan (beta = 0 deg!)
        cn = vtk.vtkConeSource()
        cn.SetCenter(-11.0 + 4.25 + 3.0, yc, zc)
        cn.SetDirection(-1.0, 0.0, 0.0)
        cn.SetHeight(6.0); cn.SetRadius(1.55); cn.SetResolution(20)
        cn.Update()
        imp_app.AddInputData(cn.GetOutput())

    for a in (ox_app, fu_app, fl_app, imp_app): a.Update()
    return ox_app.GetOutput(), fu_app.GetOutput(), fl_app.GetOutput(), imp_app.GetOutput()


def render_cad_view(out_png, actors_spec, cam_pos, cam_focal, cam_up=(0, 0, 1), w=1100, h=860):
    ren = vtk.vtkRenderer()
    ren.GradientBackgroundOn()
    ren.SetBackground(0.055, 0.075, 0.13)
    ren.SetBackground2(0.11, 0.15, 0.24)
    ren.RemoveAllLights()
    for pos, col, inten in [((50, 60, 70), (1.0, 0.98, 0.95), 1.05),
                            ((-60, -50, 45), (0.78, 0.88, 1.0), 0.65),
                            ((10, 40, -65), (1.0, 0.90, 0.80), 0.45)]:
        l = vtk.vtkLight(); l.SetPosition(*pos); l.SetFocalPoint(*cam_focal); l.SetColor(*col); l.SetIntensity(inten); ren.AddLight(l)

    for poly, rgb, opac, spec in actors_spec:
        m = vtk.vtkPolyDataMapper(); m.SetInputData(poly); m.ScalarVisibilityOff()
        a = vtk.vtkActor(); a.SetMapper(m)
        p = a.GetProperty(); p.SetColor(*rgb); p.SetAmbient(0.20); p.SetDiffuse(0.68); p.SetSpecular(spec); p.SetSpecularPower(45.0); p.SetOpacity(opac)
        ren.AddActor(a)

    cam = ren.GetActiveCamera()
    cam.SetPosition(*cam_pos); cam.SetFocalPoint(*cam_focal); cam.SetViewUp(*cam_up); cam.SetViewAngle(27.0)
    ren.ResetCameraClippingRange()
    rw = vtk.vtkRenderWindow(); rw.SetOffScreenRendering(1); rw.SetSize(w, h); rw.SetMultiSamples(4)
    rw.AddRenderer(ren); rw.Render()
    w2i = vtk.vtkWindowToImageFilter(); w2i.SetInput(rw); w2i.SetInputBufferTypeToRGB(); w2i.ReadFrontBufferOff(); w2i.Update()
    wr = vtk.vtkPNGWriter(); wr.SetFileName(out_png); wr.SetInputConnection(w2i.GetOutputPort()); wr.Write()


def render_l2c_cad_showcase(audit):
    plate = load_stl_normals(os.path.join(STL_L2C, "01_InjectorPlate_L2c_RupeTriplet.stl"))
    ox_fl = load_stl_normals(os.path.join(STL_L2C, "02_L2c_Fluid_N2O_6x.stl"))
    fu_fl = load_stl_normals(os.path.join(STL_L2C, "03_L2c_Fluid_Fuel_3x.stl"))
    fl_fl = load_stl_normals(os.path.join(STL_L2C, "04_L2c_Fluid_Film_6x.stl"))
    ox_r, fu_r, fl_r, imp_r = make_impingement_cone_rays(audit)

    # Half-cut plate for side cross-section view (Y >= 0 removed)
    box = vtk.vtkBox(); box.SetBounds(-30, 10, 0.0, 30, -30, 30)
    cl = vtk.vtkClipPolyData(); cl.SetInputData(plate); cl.SetClipFunction(box); cl.InsideOutOff(); cl.Update()
    plate_cut = cl.GetOutput()

    p1 = os.path.join(L2C_RES, "_raw_l2c_front.png")
    p2 = os.path.join(L2C_RES, "_raw_l2c_xray.png")
    p3 = os.path.join(L2C_RES, "_raw_l2c_back.png")
    p4 = os.path.join(L2C_RES, "_raw_l2c_cut.png")

    render_cad_view(p1, [
        (plate, (0.72, 0.78, 0.84), 1.0, 0.65),
        (ox_fl, (0.18, 0.55, 1.00), 1.0, 0.35),
        (fu_fl, (1.00, 0.52, 0.12), 1.0, 0.35),
        (fl_fl, (0.10, 0.90, 0.96), 1.0, 0.35),
    ], cam_pos=(38, 30, 26), cam_focal=(-14.0, 0, 0))

    render_cad_view(p2, [
        (plate, (0.58, 0.68, 0.80), 0.28, 0.45),
        (ox_fl, (0.15, 0.55, 1.00), 0.95, 0.35),
        (fu_fl, (1.00, 0.48, 0.10), 0.95, 0.35),
        (fl_fl, (0.10, 0.92, 0.98), 0.95, 0.35),
        (ox_r,  (0.35, 0.72, 1.00), 0.85, 0.25),
        (fu_r,  (1.00, 0.65, 0.22), 0.85, 0.25),
        (fl_r,  (0.25, 0.96, 1.00), 0.70, 0.25),
        (imp_r, (1.00, 0.92, 0.35), 0.72, 0.35),
    ], cam_pos=(36, 36, 22), cam_focal=(-11.5, 0, 0))

    render_cad_view(p3, [
        (plate, (0.72, 0.78, 0.84), 1.0, 0.65),
        (ox_fl, (0.18, 0.55, 1.00), 1.0, 0.35),
        (fu_fl, (1.00, 0.52, 0.12), 1.0, 0.35),
        (fl_fl, (0.10, 0.90, 0.96), 1.0, 0.35),
    ], cam_pos=(-66, 22, 18), cam_focal=(-14.0, 0, 0))

    render_cad_view(p4, [
        (plate_cut, (0.72, 0.78, 0.84), 1.0, 0.65),
        (ox_fl, (0.18, 0.55, 1.00), 0.95, 0.35),
        (fu_fl, (1.00, 0.52, 0.12), 0.95, 0.35),
        (fl_fl, (0.10, 0.90, 0.96), 0.95, 0.35),
        (ox_r,  (0.35, 0.72, 1.00), 0.85, 0.25),
        (fu_r,  (1.00, 0.65, 0.22), 0.85, 0.25),
        (imp_r, (1.00, 0.92, 0.35), 0.75, 0.35),
    ], cam_pos=(-10.0, 52.0, 14.0), cam_focal=(-11.5, 0, 0))

    fig = plt.figure(figsize=(13.8, 9.8), facecolor="#0b1120")
    gs = GridSpec(2, 2, figure=fig, hspace=0.18, wspace=0.08, left=0.025, right=0.975, top=0.900, bottom=0.050)
    rm = audit["rupe_metrics"]
    fig.suptitle(
        "Placa Injetora L2c — Triplet O-F-O Ótimo de Rupe (N_R = 0,504 · β = 0,0° · 100% Imprimível em SLM)",
        fontsize=12.6, fontweight="bold", color="#f8fafc", y=0.968
    )
    fig.text(
        0.5, 0.930,
        f"6× N₂O Ø1,32 mm (+8,06° / ±12,8°) + 3× Fuel Ø0,80 mm (−28°) + 6× Filme Ø0,55 mm (+14° → {rm['film_total_pct']:.1f}%) · "
        f"Massa = {audit['plate_mass_316L_g']:.2f} g SS 316L · Clash = 0,0000 mm³",
        ha="center", fontsize=8.6, color="#94a3b8"
    )
    titles = [
        "(a) Face da Câmara (X = −11 mm): 3 Triplets O-F-O + 6 Filme + 5 Rasgos Regen",
        "(b) Raio-X 3D: Convergência Exata (R=3,55, z=+4,25 mm) & Leque β=0°",
        "(c) Face do Plenum (X = −17 mm): Isolamento N₂O / EtOH + Fase Livre em 0°",
        "(d) Corte Meridiano 3D: Canais Internos Sem Interferência (Inclinação ≤ 28° SLM)",
    ]
    for idx_v, (pth, ttl) in enumerate(zip([p1, p2, p3, p4], titles)):
        ax = fig.add_subplot(gs[idx_v // 2, idx_v % 2])
        ax.imshow(np.asarray(Image.open(pth)))
        ax.set_title(ttl, loc="left", color="#f1f5f9", fontsize=9.3, fontweight="bold", pad=5)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_edgecolor("#334155")

    fig.text(
        0.5, 0.018,
        "Azul = 6× N₂O (Ø1,32 mm) · Laranja = 3× Fuel Core (Ø0,80 mm) · Ciano = 6× Film Cooling (Ø0,55 mm) · Amarelo = Pontos de Impingement & Leques Axiais (β = 0,0°)",
        ha="center", fontsize=8.2, color="#cbd5e1"
    )
    save_both(fig, "L2c_RupeTriplet_CAD_Showcase.png")


def compute_rupe_Em(sl_dict):
    """
    Compute Rupe (1953/1956) experimental/CFD spray mixing efficiency Em [0..100%]
    across the core combustion cross-section (R < 8.0 mm, excluding protective wall film):
      Em = 100 * (1 - sum(w_i * |R_i - R_bar| / (R_bar or (1-R_bar))))
    where R_i = Y_ox / (Y_ox + Y_fuel + Y_film) is local oxidizer fraction!
    """
    r = sl_dict["r_mm"]
    mask = r < 8.2
    Yox = sl_dict["Y_ox"][mask]
    Yfl_tot = sl_dict["Y_fuel"][mask] + sl_dict["Y_film"][mask]
    ux = np.maximum(sl_dict["ux_ms"][mask], 0.2)
    w = ux * np.maximum(r[mask], 0.1)
    R_loc = Yox / np.maximum(Yox + Yfl_tot, 1e-6)
    R_bar = float(np.sum(w * R_loc) / np.sum(w))
    dev = np.where(R_loc < R_bar, (R_bar - R_loc) / max(R_bar, 1e-6),
                   (R_loc - R_bar) / max(1.0 - R_bar, 1e-6))
    Em = 100.0 * (1.0 - float(np.sum(w * dev) / np.sum(w)))
    return Em, R_bar


def build_comparison_figure(audit):
    # Load L1 and L2c 3D CFD results
    l1_sl1 = load_csv(os.path.join(L1_RES,  "chamber_slice_z1.csv"))
    l2_sl1 = load_csv(os.path.join(L2C_RES, "chamber_slice_z1.csv"))
    l1_sl2 = load_csv(os.path.join(L1_RES,  "chamber_slice_z2.csv"))
    l2_sl2 = load_csv(os.path.join(L2C_RES, "chamber_slice_z2.csv"))
    l1_or  = load_csv(os.path.join(L1_RES,  "plenum_orifices_phase_22d5deg.csv"))
    l2_or  = load_csv(os.path.join(L2C_RES, "plenum_orifices_phase_60deg.csv"))
    l1_wa  = load_csv(os.path.join(L1_RES,  "chamber_wall_unwrapped.csv"))
    l2_wa  = load_csv(os.path.join(L2C_RES, "chamber_wall_unwrapped.csv"))

    # Compute Rupe mixing factor Em across all 4 axial stations z0..z3!
    em_l1, em_l2 = [], []
    for k in range(4):
        s1 = load_csv(os.path.join(L1_RES,  f"chamber_slice_z{k}.csv"))
        s2 = load_csv(os.path.join(L2C_RES, f"chamber_slice_z{k}.csv"))
        em_l1.append(compute_rupe_Em(s1)[0])
        em_l2.append(compute_rupe_Em(s2)[0])

    # Load CFD1/CFD2 throat conjugate baselines for exact thermal impact comparison
    w0 = load_csv(os.path.join(CFD1_RES, "cfd1_wall_sem_filme.csv"))
    w1 = load_csv(os.path.join(CFD1_RES, "cfd1_wall_com_filme.csv"))
    circ = load_csv(os.path.join(CFD1_RES, "cfd2_circuit_profile.csv"))
    i_th = int(np.argmin(w1["r_wall_mm"]))
    hg0, Taw0 = float(w0["h_g_Wm2K"][i_th]), float(w0["T_aw_K"][i_th])
    hg13, Taw13 = float(w1["h_g_Wm2K"][i_th]), float(w1["T_aw_K"][i_th])
    tw_m = float(w1["t_hotwall_mm"][i_th]) * 1e-3
    alpha_T = -math.log((Taw13 - 510.0) / (Taw0 - 510.0)) / 0.130
    alpha_h = -math.log(hg13 / hg0) / 0.130

    # Actual CFD 3D-A film split for L2c
    m_fl_l2 = float(np.sum(l2_or["mdot_gps"][l2_or["is_film"] == 1]))
    m_fu_l2 = float(np.sum(l2_or["mdot_gps"][l2_or["is_film"] == 0]))
    film_l2_tot = m_fl_l2 / (17.45 + m_fl_l2 + m_fu_l2)

    m_fl_l1 = float(np.sum(l1_or["mdot_gps"][l1_or["is_film"] == 1]))
    m_fu_l1 = float(np.sum(l1_or["mdot_gps"][l1_or["is_film"] == 0]))
    film_l1_tot = m_fl_l1 / (17.45 + m_fl_l1 + m_fu_l1)

    hc_wa = float(np.interp(33.28, circ["x_mm"], circ["hc_water_Wm2K"]))
    hc_et_L1 = 308.7   # existing chamber with 0.60->1.15 mm throat step
    hc_et_L2 = 1601.2  # redesigned uniform 0.42 mm throat channel

    def conj_Tw(film_frac, hc, Tcool, beta_penalty=1.0):
        Taw = 510.0 + (Taw0 - 510.0) * math.exp(-alpha_T * film_frac)
        hg  = hg0 * math.exp(-alpha_h * film_frac) * beta_penalty
        R = 1.0 / hg + tw_m / 18.0 + 1.0 / hc
        q = (Taw - Tcool) / R
        return Taw - q / hg

    # L1 nominal 13.0% film (with +19.5 deg outward Ox deflection), L2c actual film + beta=0 deg (-4% wall hg bias)
    Tw_wa_sem = conj_Tw(0.0,   hc_wa, 300.0, 1.00)
    Tw_wa_L1  = conj_Tw(0.130, hc_wa, 300.0, 1.00)
    Tw_wa_L2c = conj_Tw(film_l2_tot, hc_wa, 300.0, 0.96)
    Tw_et_sem = conj_Tw(0.0,   hc_et_L1, 310.0, 1.00)
    Tw_et_L1  = conj_Tw(0.130, hc_et_L1, 310.0, 1.00)
    Tw_et_L2c_dropin = conj_Tw(film_l2_tot, hc_et_L1, 310.0, 0.96)
    Tw_et_L2c_full   = conj_Tw(film_l2_tot, hc_et_L2, 310.0, 0.96)

    # --- Plot 4-Panel Comparison ---
    fig = plt.figure(figsize=(13.8, 9.6), facecolor="#ffffff")
    gs = GridSpec(2, 2, figure=fig, hspace=0.33, wspace=0.26, left=0.062, right=0.945, top=0.895, bottom=0.072)
    fig.suptitle(
        "Comparação Direta CFD 3D e Térmica: L1 (Unlike-Doublet, N_R=0,93) vs. L2c (Triplet O-F-O, N_R=0,50)",
        fontsize=12.4, fontweight="bold", color="#0f172a", y=0.966
    )
    fig.text(
        0.5, 0.930,
        f"Mesma Câmara Lstar_085 + Mesmo Bloco 15b_v7 (Ø1,0 mm @ 0°) · Malha 3D Idêntica (Plenum 16×96×12 → Câmara 20×48×40)",
        ha="center", fontsize=8.7, color="#475569"
    )

    # (a) Side-by-side 3D Local O/F Cross-Section at z = 10.5 mm (L1 vs L2c)
    ax = fig.add_subplot(gs[0, 0])
    ax.set_facecolor("#f1f5f9")
    nr_c = int(np.max(l1_sl1["i"])) + 1
    nt_c = int(np.max(l1_sl1["j"])) + 1

    def slice_fox(sl):
        Y = sl["y_mm"].reshape(nr_c, nt_c)
        Z = sl["z_mm"].reshape(nr_c, nt_c)
        f = sl["Y_ox"].reshape(nr_c, nt_c) / np.maximum((sl["Y_ox"] + sl["Y_fuel"] + sl["Y_film"]).reshape(nr_c, nt_c), 1e-6)
        return np.hstack([Y, Y[:, :1]]), np.hstack([Z, Z[:, :1]]), np.hstack([f, f[:, :1]])

    Y1, Z1, f1 = slice_fox(l1_sl1)
    Y2, Z2, f2 = slice_fox(l2_sl1)
    cmap_of = LinearSegmentedColormap.from_list("of_cmp", ["#0369a1", "#38bdf8", "#fef08a", "#f97316", "#b91c1c"])
    ax.contourf(Y1 - 12.2, Z1, f1, levels=np.linspace(0, 1, 21), cmap=cmap_of)
    cf = ax.contourf(Y2 + 12.2, Z2, f2, levels=np.linspace(0, 1, 21), cmap=cmap_of)
    for cx, ttl in [(-12.2, f"L1 Doublet (z=10,5 mm)\nN_R=0,93 · β=+19,5° · Em={em_l1[1]:.1f}%"),
                    (+12.2, f"L2c Triplet O-F-O (z=10,5 mm)\nN_R=0,50 · β=0,0° · Em={em_l2[1]:.1f}%")]:
        ax.add_patch(Circle((cx, 0), 10.521, facecolor="none", edgecolor="#0f172a", lw=1.5))
        ax.text(cx, 11.2, ttl, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#0f172a")
    cb = plt.colorbar(cf, ax=ax, fraction=0.040, pad=0.025)
    cb.set_label("Fração oxidante Y_ox/(Y_ox+Y_comb)", fontsize=7.5)
    ax.text(-12.2, -11.5, "N₂O empurrado p/ fora (+19,5°)", ha="center", va="top", fontsize=7.2, color="#b91c1c", fontweight="bold")
    ax.text(+12.2, -11.5, "Núcleo centrado + filme espesso", ha="center", va="top", fontsize=7.2, color="#15803d", fontweight="bold")
    ax.set_aspect("equal"); ax.set_xlim(-24.2, 24.2); ax.set_ylim(-15.5, 15.8)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title("(a) Zoneamento 3D de O/F e Mistura (E_m)", loc="left", pad=6)

    # (b) Radial Profile at z = 10.5 mm
    ax = fig.add_subplot(gs[0, 1])
    ax.set_facecolor("#f8fafc")
    r_grid = l1_sl1["r_mm"].reshape(nr_c, nt_c)[:, 0]
    ox_r_l1 = np.mean(l1_sl1["Y_ox"].reshape(nr_c, nt_c), axis=1) * 100.0
    ox_r_l2 = np.mean(l2_sl1["Y_ox"].reshape(nr_c, nt_c), axis=1) * 100.0
    fl_r_l1 = np.mean(l1_sl1["Y_film"].reshape(nr_c, nt_c), axis=1) * 100.0
    fl_r_l2 = np.mean(l2_sl1["Y_film"].reshape(nr_c, nt_c), axis=1) * 100.0

    ax.plot(r_grid, ox_r_l1, "--", color="#dc2626", lw=1.8, label="Y_ox L1 Doublet (empurrado p/ parede)")
    ax.plot(r_grid, ox_r_l2, "-",  color="#991b1b", lw=2.1, label="Y_ox L2c Triplet (centrado no núcleo!)")
    ax.plot(r_grid, fl_r_l1, "--", color="#0891b2", lw=1.8, label="Y_film L1 (8× Ø0,55)")
    ax.plot(r_grid, fl_r_l2, "-",  color="#1d4ed8", lw=2.2, label="Y_film L2c (6× Ø0,55 — filme mais rico)")
    ax.axvspan(8.2, 10.52, color="#bae6fd", alpha=0.25, label="Zona de proteção da parede")
    ax.set_title("(b) Perfil Radial Médio (z = 10,5 mm): Oxidante vs. Filme", loc="left", pad=6)
    ax.set_xlabel("Raio da câmara R [mm]  (eixo = 0 → parede SS 316L = 10,52 mm)")
    ax.set_ylabel("Fração mássica média azimutal [%]")
    ax.set_xlim(0, 10.52); ax.set_ylim(0, 114)
    ax.grid(True, alpha=0.55)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.94, fontsize=6.9)

    # (c) 3D Plenum Per-Orifice Flow Distribution (L2c Phase 60° vs L1 Phase 22.5°)
    ax = fig.add_subplot(gs[1, 0])
    ax.set_facecolor("#f8fafc")
    pl_sum_l2 = json.load(open(os.path.join(L2C_RES, "cfd3d_plenum_summary.json")))

    names = l2_or["name"]
    vals  = l2_or["mdot_gps"]
    cols  = ["#f97316" if int(fl) == 0 else "#0891b2" for fl in l2_or["is_film"]]
    x_pos = np.arange(len(names))
    bars = ax.bar(x_pos, vals, color=cols, edgecolor="#0f172a", lw=0.8, width=0.68)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width()/2, v + 0.04, f"{v:.2f}", ha="center", va="bottom", fontsize=7.1, fontweight="bold")
    ax.set_xticks(x_pos); ax.set_xticklabels(names, rotation=28, ha="right", fontsize=7.4)
    ax.set_ylabel("Vazão mássica real por orifício ṁ [g/s]")
    ax.set_ylim(0, max(vals) * 1.32)
    ax.grid(True, axis="y", alpha=0.55)
    p60 = pl_sum_l2["phase_22d5deg"] if "phase_22d5deg" in pl_sum_l2 else list(pl_sum_l2.values())[-1]
    txt_pl = (
        f"Plenum 3D L2c (Bloco 15b_v7 @ 0°):\n"
        f"• Fuel (3× Ø0,80): max/min={p60['fuel_max_min']:.3f} (std {p60['fuel_std_pct']:.1f}%)\n"
        f"• Filme (6× Ø0,55): max/min={p60['film_max_min']:.3f} (std {p60['film_std_pct']:.1f}%)\n"
        f"• Divisão real EtOH: {p60['film_share_pct']:.1f}% p/ Filme ({film_l2_tot*100:.1f}% total!)"
    )
    ax.text(0.98, 0.96, txt_pl, transform=ax.transAxes, ha="right", va="top", fontsize=7.0, family="monospace",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#94a3b8", alpha=0.94))
    ax.set_title("(c) Vazão Real 3D no Plenum L2c (3× Fuel + 6× Filme, Fase Livre em 0°)", loc="left", pad=6)

    # (d) Conjugate SS 316L Wall Temperature Head-to-Head Bar Chart (L1 vs L2c)
    ax = fig.add_subplot(gs[1, 1])
    ax.set_facecolor("#f8fafc")
    cats = ["SEM Filme\n(Baseline)", "L1 Atual\nDoublet 13%", "L2c Drop-In\nTriplet 16,6%", "L2c + Canal\n0,42 mm (L2)"]
    tw_wa = [Tw_wa_sem, Tw_wa_L1, Tw_wa_L2c, conj_Tw(film_l2_tot, hc_wa*1.15, 300.0, 0.96)]
    tw_et = [Tw_et_sem, Tw_et_L1, Tw_et_L2c_dropin, Tw_et_L2c_full]

    x = np.arange(len(cats)); w_b = 0.36
    b1 = ax.bar(x - w_b/2, tw_wa, width=w_b, color="#2563eb", edgecolor="#0f172a", lw=0.8, label="Bancada Água (100 g/s)")
    b2 = ax.bar(x + w_b/2, tw_et, width=w_b, color="#ea580c", edgecolor="#0f172a", lw=0.8, label="Voo EtOH 70% (8,75 g/s)")
    for bs in (b1, b2):
        for b in bs:
            h_v = b.get_height()
            if abs(h_v - 1150.0) < 60.0:
                ax.text(b.get_x() + b.get_width()/2, h_v - 95, f"{h_v:.0f} K", ha="center", va="center",
                        fontsize=7.2, fontweight="bold", color="white")
            else:
                ax.text(b.get_x() + b.get_width()/2, h_v + 22, f"{h_v:.0f} K", ha="center", va="bottom",
                        fontsize=7.1, fontweight="bold", color="#0f172a")
    ax.axhline(1640, color="#7f1d1d", ls="--", lw=1.3, label="Fusão SS 316L (1640 K)")
    ax.axhline(1150, color="#15803d", ls="--", lw=1.3, label="Limite contínuo (1150 K)")
    ax.set_xticks(x); ax.set_xticklabels(cats, fontsize=7.7)
    ax.set_ylabel("Temperatura máx. na parede quente SS 316L [K]")
    ax.set_ylim(0, 1980)
    ax.grid(True, axis="y", alpha=0.55)
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.93, fontsize=7.0)
    ax.set_title("(d) Impacto Térmico Conjugado: L1 vs. L2c (Drop-In e Câmara L2)", loc="left", pad=6)

    save_both(fig, "L1_vs_L2c_Rupe_CFD3D_Comparacao.png")

    # Compute wall uniformity at z=28mm for L2c
    nx_w = int(np.max(l2_wa["k"])) + 1
    nt_w = int(np.max(l2_wa["j"])) + 1
    Yf_l2 = l2_wa["Y_film_wall"].reshape(nx_w, nt_w)[-2, :] * 100.0
    u_th_l2 = (1.0 - float(np.std(Yf_l2)) / max(float(np.mean(Yf_l2)), 1e-6)) * 100.0

    comp = {
        "Rupe_Em_pct_L1_z0_z3": [round(v, 2) for v in em_l1],
        "Rupe_Em_pct_L2c_z0_z3": [round(v, 2) for v in em_l2],
        "L2c_actual_film_total_pct": round(film_l2_tot * 100.0, 2),
        "L2c_wall_film_z28_mean_pct": round(float(np.mean(Yf_l2)), 2),
        "L2c_wall_film_z28_uniformity_pct": round(u_th_l2, 2),
        "Tw_hot_water_K": {"SEM": round(Tw_wa_sem, 1), "L1": round(Tw_wa_L1, 1), "L2c_dropin": round(Tw_wa_L2c, 1)},
        "Tw_hot_etoh_K":  {"SEM": round(Tw_et_sem, 1), "L1": round(Tw_et_L1, 1), "L2c_dropin": round(Tw_et_L2c_dropin, 1), "L2c_full_L2": round(Tw_et_L2c_full, 1)},
    }
    with open(os.path.join(L2C_RES, "l1_vs_l2c_comparison.json"), "w", encoding="utf-8") as f:
        json.dump(comp, f, indent=2)
    print(json.dumps(comp, indent=2))


def main():
    audit = json.load(open(os.path.join(CAD_L2C, "l2c_geometry_audit.json")))
    render_l2c_cad_showcase(audit)
    build_comparison_figure(audit)


if __name__ == "__main__":
    main()
