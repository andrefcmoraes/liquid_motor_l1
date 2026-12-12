#!/usr/bin/env python3
"""
3D Fluid Simulation Post-Processing & Publication Visualizer for liquid_motor_l1:
  - Figure 1: 3D Annular Fuel+Film Plenum CFD (Phase 0° vs +22.5° jet impingement,
              stagnation floor pressure & per-orifice mass flow uniformity)
  - Figure 2: 3D 16-Jet Chamber Spray, 4× Unlike-Doublet Impingement, Meridian Slice,
              Axial Cross-Sections & 360° Unwrapped Wall Film Coverage Map
"""

import os
import csv
import json
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.gridspec import GridSpec

CFD3D_DIR = os.path.dirname(os.path.abspath(__file__))
RES_DIR   = os.path.join(CFD3D_DIR, "results")
REPO_ROOT = os.path.normpath(os.path.join(CFD3D_DIR, "..", ".."))
DOCS_IMG  = os.path.join(REPO_ROOT, "docs", "images")
ART_DIR   = "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/a0d582fd-495b-4686-897e-5499260bc24c"

os.makedirs(DOCS_IMG, exist_ok=True)
os.makedirs(ART_DIR, exist_ok=True)


def load_grid_2d(csv_path, key_i="i", key_j="j", cols=("y_mm", "z_mm", "vmag_ms")):
    rows = list(csv.DictReader(open(csv_path, "r", encoding="utf-8")))
    ni = max(int(r[key_i]) for r in rows) + 1
    nj = max(int(r[key_j]) for r in rows) + 1
    out = {c: np.zeros((ni, nj + 1), dtype=np.float64) for c in cols}
    for r in rows:
        i, j = int(r[key_i]), int(r[key_j])
        for c in cols:
            out[c][i, j] = float(r[c])
    # Wrap periodic theta seam j = nj -> j = 0 for seamless 360° contourf!
    for c in cols:
        out[c][:, nj] = out[c][:, 0]
    return out


def save_both(fig, fname):
    for p in (os.path.join(DOCS_IMG, fname), os.path.join(ART_DIR, fname)):
        fig.savefig(p, dpi=180)
        print("Saved:", p)


def plot_fig1_plenum():
    summ = json.load(open(os.path.join(RES_DIR, "cfd3d_plenum_summary.json")))
    m0   = load_grid_2d(os.path.join(RES_DIR, "plenum_midplane_phase_0deg.csv"),
                        cols=("y_mm", "z_mm", "ur_ms", "ut_ms", "vmag_ms", "dp_mbar", "th_deg"))
    m22  = load_grid_2d(os.path.join(RES_DIR, "plenum_midplane_phase_22d5deg.csv"),
                        cols=("y_mm", "z_mm", "ur_ms", "ut_ms", "vmag_ms", "dp_mbar", "th_deg"))
    fl22 = load_grid_2d(os.path.join(RES_DIR, "plenum_floor_phase_22d5deg.csv"),
                        cols=("y_mm", "z_mm", "dp_tot_mbar", "vmag_ms"))
    o0   = list(csv.DictReader(open(os.path.join(RES_DIR, "plenum_orifices_phase_0deg.csv"))))
    o22  = list(csv.DictReader(open(os.path.join(RES_DIR, "plenum_orifices_phase_22d5deg.csv"))))

    fig = plt.figure(figsize=(14.8, 9.6), dpi=180)
    fig.patch.set_facecolor("#f7f9fc")
    gs = GridSpec(2, 2, figure=fig, hspace=0.30, wspace=0.22)
    s0, s22 = summ["phase_0deg"], summ["phase_22d5deg"]

    fig.suptitle(
        "CFD 3D-A — Escoamento Viscoso 3D no Plenum Anular Fuel+Film (Entrada Assimétrica 1× Ø 1,0 mm @ 0°)",
        fontsize=13.2, fontweight="bold", color="#102438", y=0.978
    )
    fig.text(
        0.5, 0.946,
        f"Solver FVM 3D Cilíndrico C++ (16×96×12 = 18.432 células · Etanol 70% @ 8,75 g/s, V_jato ≈ 18,3 m/s) · "
        f"Comparação Direta: Fase 0° vs. Fase +22,5° (Girado)",
        ha="center", fontsize=8.9, color="#33485e"
    )

    def plot_annulus(ax, data, orifs, title, phase_lbl, vmax_v=None):
        ax.set_facecolor("#eef2f7")
        Y, Z, V = data["y_mm"], data["z_mm"], data["vmag_ms"]
        vmax = vmax_v if vmax_v else max(8.0, float(np.percentile(V, 98.5)))
        lv = np.linspace(0.0, vmax, 40)
        cf = ax.contourf(Y, Z, V, levels=lv, cmap="turbo", extend="max")
        # Convert cylindrical (ur, ut) -> Cartesian (vy, vz) for quiver vectors
        th = np.radians(data["th_deg"])
        vy = data["ur_ms"] * np.cos(th) - data["ut_ms"] * np.sin(th)
        vz = data["ur_ms"] * np.sin(th) + data["ut_ms"] * np.cos(th)
        si, sj = slice(2, -1, 4), slice(0, -1, 3)
        ax.quiver(Y[si, sj], Z[si, sj], vy[si, sj], vz[si, sj], color="white", alpha=0.80, scale=140, width=0.0028, headwidth=3.6, zorder=6)
        ax.add_patch(Circle((0, 0), 10.15, fill=False, ec="#102438", lw=1.6, zorder=8))
        ax.add_patch(Circle((0, 0), 4.60,  fc="#f7f9fc", ec="#102438", lw=1.6, zorder=8))
        # Mark 12 orifices on floor
        for o in orifs:
            r, a = float(o["r_mm"]), math.radians(float(o["th_deg"]))
            is_fl = int(o["is_film"]) == 1
            ax.add_patch(Circle((r*math.cos(a), r*math.sin(a)), 0.5*float(o["dia_mm"]),
                                fc="none", ec=("#ffffff" if is_fl else "#fde047"), lw=1.4, zorder=10))
        # Mark Block 15b_v7 Ø1.0 mm inlet jet @ (8.0, 0.0)
        ax.add_patch(Circle((8.0, 0.0), 0.55, fc="none", ec="#ef4444", lw=2.2, ls="--", zorder=12))
        ax.text(0.0, 0.0, phase_lbl, ha="center", va="center", fontsize=8.4, fontweight="bold", color="#102438", zorder=12)
        cb = fig.colorbar(cf, ax=ax, pad=0.02, aspect=18)
        cb.set_label("|V| [m/s]", fontsize=8.3)
        ax.set_xlim(-11.2, 11.2); ax.set_ylim(-11.2, 11.2); ax.set_aspect("equal")
        ax.set_xlabel("Y [mm]", fontsize=8.4); ax.set_ylabel("Z [mm]", fontsize=8.4)
        ax.set_title(title, fontsize=9.8, fontweight="bold", color="#102438")

    vmax_shared = max(float(np.percentile(m0["vmag_ms"], 98.5)), float(np.percentile(m22["vmag_ms"], 98.5)))
    plot_annulus(fig.add_subplot(gs[0, 0]), m0,  o0,
                 f"A. Fase 0° (Original) — Jato @ 0° bate em Fuel_1 & Film_1",
                 f"FASE 0°\nFuel máx/mín:\n{s0['fuel_max_min']:.2f}×\nFilm máx/mín:\n{s0['film_max_min']:.2f}×", vmax_shared)
    plot_annulus(fig.add_subplot(gs[0, 1]), m22, o22,
                 f"B. Fase +22,5° (Girado) — Jato bate no piso sólido e espalha 360°",
                 f"FASE +22,5°\nFuel máx/mín:\n{s22['fuel_max_min']:.2f}×\nFilm máx/mín:\n{s22['film_max_min']:.2f}×", vmax_shared)

    # Panel C: Total stagnation pressure on floor X = -14.5 mm (Phase +22.5°)
    ax_c = fig.add_subplot(gs[1, 0])
    ax_c.set_facecolor("#eef2f7")
    Y, Z, P = fl22["y_mm"], fl22["z_mm"], fl22["dp_tot_mbar"]
    lv_p = np.linspace(max(0.0, float(np.percentile(P, 2))), max(10.0, float(np.percentile(P, 99.5))), 40)
    cf_p = ax_c.contourf(Y, Z, P, levels=lv_p, cmap="inferno", extend="both")
    ax_c.add_patch(Circle((0, 0), 10.15, fill=False, ec="#102438", lw=1.6, zorder=8))
    ax_c.add_patch(Circle((0, 0), 4.60,  fc="#f7f9fc", ec="#102438", lw=1.6, zorder=8))
    for o in o22:
        r, a = float(o["r_mm"]), math.radians(float(o["th_deg"]))
        is_fl = int(o["is_film"]) == 1
        ax_c.add_patch(Circle((r*math.cos(a), r*math.sin(a)), 0.5*float(o["dia_mm"]),
                              fc="none", ec=("#67e8f9" if is_fl else "#86efac"), lw=1.5, zorder=10))
    ax_c.add_patch(Circle((8.0, 0.0), 0.55, fc="none", ec="white", lw=2.0, ls="--", zorder=12))
    ax_c.text(0.0, 0.0, f"Piso X = −14,5\n(Fase +22,5°)\nΔP_médio:\n{s22['dp_plenum_mbar']:.0f} mbar",
              ha="center", va="center", fontsize=8.0, fontweight="bold", color="#102438", zorder=12)
    cb_p = fig.colorbar(cf_p, ax=ax_c, pad=0.02, aspect=18)
    cb_p.set_label("ΔP Total Estagnação [mbar]", fontsize=8.3)
    ax_c.set_xlim(-11.2, 11.2); ax_c.set_ylim(-11.2, 11.2); ax_c.set_aspect("equal")
    ax_c.set_xlabel("Y [mm]", fontsize=8.4); ax_c.set_ylabel("Z [mm]", fontsize=8.4)
    ax_c.set_title("C. Pressão de Estagnação no Piso do Plenum (Fase +22,5° · Orifícios Fora do Pico!)",
                   fontsize=9.6, fontweight="bold", color="#102438")

    # Panel D: Per-orifice mass flow bar chart (Phase 0° vs Phase +22.5°)
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.set_facecolor("#ffffff")
    names = [o["name"].replace("Fuel_", "F").replace("Film_", "Fl") for o in o22]
    m_0  = [float(o["mdot_gps"]) for o in o0]
    m_22 = [float(o["mdot_gps"]) for o in o22]
    xp = np.arange(len(names))
    bw = 0.38
    ax_d.bar(xp - bw/2, m_0,  width=bw, color="#dc2626", alpha=0.85, edgecolor="#102438", lw=0.6,
             label=f"Fase 0° (Fuel σ={s0['fuel_std_pct']:.1f}% · Film σ={s0['film_std_pct']:.1f}%)")
    ax_d.bar(xp + bw/2, m_22, width=bw, color="#0d9488", alpha=0.92, edgecolor="#102438", lw=0.6,
             label=f"Fase +22,5° (Fuel σ={s22['fuel_std_pct']:.1f}% · Film σ={s22['film_std_pct']:.1f}%)")
    ax_d.axvline(3.5, color="#475569", lw=1.2, ls="--")
    ax_d.text(1.5, max(m_0)*1.10, "4× Orifícios Fuel (Ø 0,95)", ha="center", fontsize=8.0, fontweight="bold", color="#14532d")
    ax_d.text(7.5, max(m_0)*0.60, "8× Orifícios Film Cooling (Ø 0,55)", ha="center", fontsize=8.0, fontweight="bold", color="#0f766e")
    ax_d.set_xticks(xp); ax_d.set_xticklabels(names, fontsize=8.0)
    ax_d.set_ylim(0, max(m_0) * 1.24)
    ax_d.set_ylabel("Vazão Individual por Orifício ṁ_i [g/s]", fontsize=8.6)
    ax_d.set_xlabel("Orifícios do Injector Plate (F1–F4: Núcleo · Fl1–Fl8: Filme Periférico)", fontsize=8.4)
    ax_d.set_title("D. Distribuição Individual de Vazão nos 12 Orifícios (Prova 3D do Giro +22,5°)",
                   fontsize=9.6, fontweight="bold", color="#102438")
    ax_d.grid(True, axis="y", ls=":", alpha=0.45)
    ax_d.legend(loc="upper right", fontsize=7.8, framealpha=0.95)

    plt.subplots_adjust(left=0.055, right=0.97, top=0.90, bottom=0.07)
    save_both(fig, "cfd3d_fig1_plenum_distribuicao.png")
    plt.close(fig)


def plot_fig2_chamber():
    cs = json.load(open(os.path.join(RES_DIR, "cfd3d_chamber_summary.json")))
    slices = [load_grid_2d(os.path.join(RES_DIR, f"chamber_slice_z{s}.csv"),
                           cols=("y_mm", "z_mm", "vmag_ms", "Y_ox", "Y_fuel", "Y_film", "mix_idx"))
              for s in range(4)]

    # Load meridian slice (theta = 22.5° / 202.5°)
    mrows = list(csv.DictReader(open(os.path.join(RES_DIR, "chamber_meridian_22d5.csv"))))
    ni = max(int(r["i"]) for r in mrows) + 1
    nk = max(int(r["k"]) for r in mrows) + 1
    Xm = np.zeros((2*ni, nk)); Rm = np.zeros((2*ni, nk))
    Yfl_m = np.zeros((2*ni, nk)); Yox_m = np.zeros((2*ni, nk)); Vm = np.zeros((2*ni, nk))
    for r in mrows:
        side = int(r["side"]); i = int(r["i"]); k = int(r["k"])
        ii = (ni + i) if side == 1 else (ni - 1 - i)
        Xm[ii, k] = float(r["x_mm"]); Rm[ii, k] = float(r["r_mm"])
        Yfl_m[ii, k] = float(r["Y_film"]) * 100.0; Yox_m[ii, k] = float(r["Y_ox"]) * 100.0
        Vm[ii, k] = float(r["vmag_ms"])

    # Load unwrapped 360° × X wall film coverage map
    wrows = list(csv.DictReader(open(os.path.join(RES_DIR, "chamber_wall_unwrapped.csv"))))
    nkw = max(int(r["k"]) for r in wrows) + 1
    njw = max(int(r["j"]) for r in wrows) + 1
    Zdw = np.zeros((nkw, njw)); Thw = np.zeros((nkw, njw)); Yfw = np.zeros((nkw, njw))
    for r in wrows:
        k, j = int(r["k"]), int(r["j"])
        Zdw[k, j] = float(r["z_down_mm"]); Thw[k, j] = float(r["th_deg"]); Yfw[k, j] = float(r["Y_film_wall"]) * 100.0

    fig = plt.figure(figsize=(15.4, 9.8), dpi=180)
    fig.patch.set_facecolor("#f7f9fc")
    gs = GridSpec(2, 3, figure=fig, height_ratios=[1.08, 1.0], hspace=0.33, wspace=0.25)

    fig.suptitle(
        "CFD 3D-B — Impingimento 3D dos 16 Jatos (+22,5°), Mistura Núcleo & Coalescência 360° do Filme na Parede",
        fontsize=13.2, fontweight="bold", color="#102438", y=0.978
    )
    fig.text(
        0.5, 0.946,
        f"Solver FVM 3D Multi-Espécie C++ ({cs['cells']:,} células · Câmara Ø 21,04 mm, X = −11 a +18 mm) · "
        f"Acoplado às vazões individuais do CFD 3D-A · Uniformidade Filme 360° em z = +29 mm: {cs['wall_uniformity_exit_pct']:.1f}%",
        ha="center", fontsize=8.8, color="#33485e"
    )

    # Panel A (Top Left): True 3D Plume Visualization inside translucent chamber cylinder!
    ax3d = fig.add_subplot(gs[0, 0], projection="3d")
    ax3d.set_facecolor("#0f172a")
    # Draw wireframe chamber cylinder (X = -11..+18 mm, R = 10.52 mm)
    th_cyl = np.linspace(0, 2*np.pi, 48)
    for x_ring in (-11.0, 0.0, 18.0):
        ax3d.plot(np.full_like(th_cyl, x_ring), 10.52*np.cos(th_cyl), 10.52*np.sin(th_cyl), color="#64748b", lw=0.9, alpha=0.55)
    for ang in np.linspace(0, 2*np.pi, 8, endpoint=False):
        ax3d.plot([-11.0, 18.0], [10.52*np.cos(ang)]*2, [10.52*np.sin(ang)]*2, color="#475569", lw=0.6, alpha=0.35)

    # Plot 3D jet core trajectories & volumetric species scatter from the 4 axial slices!
    z_pos = [-9.5, -7.7, -2.0, 11.0]
    for s_idx, x_val in enumerate(z_pos):
        sl = slices[s_idx]
        Y, Z = sl["y_mm"][:, :-1].ravel(), sl["z_mm"][:, :-1].ravel()
        yox, yfu, yfl = sl["Y_ox"][:, :-1].ravel(), sl["Y_fuel"][:, :-1].ravel(), sl["Y_film"][:, :-1].ravel()
        # Film cooling cloud (cyan)
        m_fl = yfl > 0.30
        if np.any(m_fl):
            ax3d.scatter(np.full(np.sum(m_fl), x_val), Y[m_fl], Z[m_fl], c="#22d3ee", s=6 + 18*yfl[m_fl], alpha=0.55, edgecolors="none")
        # Core Fuel cloud (emerald)
        m_fu = yfu > 0.30
        if np.any(m_fu):
            ax3d.scatter(np.full(np.sum(m_fu), x_val), Y[m_fu], Z[m_fu], c="#4ade80", s=7 + 16*yfu[m_fu], alpha=0.60, edgecolors="none")
        # Core N2O cloud (royal blue)
        m_ox = yox > 0.72
        if np.any(m_ox):
            ax3d.scatter(np.full(np.sum(m_ox), x_val), Y[m_ox], Z[m_ox], c="#60a5fa", s=6 + 12*yox[m_ox], alpha=0.45, edgecolors="none")

    # Draw 16 geometric jet centerlines from injector face X = -11.0 mm to impingement/wall
    ph = math.radians(22.5)
    for k in range(4):
        a = ph + k * 0.5 * math.pi
        ax3d.plot([-11.0, -7.76], [3.01*math.cos(a), 4.33*math.cos(a)], [3.01*math.sin(a), 4.33*math.sin(a)], color="#3b82f6", lw=2.0)
        ax3d.plot([-11.0, -7.76], [5.64*math.cos(a), 4.33*math.cos(a)], [5.64*math.sin(a), 4.33*math.sin(a)], color="#22c55e", lw=2.0)
    for k in range(8):
        a = ph + k * 0.25 * math.pi
        ax3d.plot([-11.0, -8.20], [9.82*math.cos(a), 10.52*math.cos(a)], [9.82*math.sin(a), 10.52*math.sin(a)], color="#06b6d4", lw=1.6)

    ax3d.set_xlim(-12, 19); ax3d.set_ylim(-11.5, 11.5); ax3d.set_zlim(-11.5, 11.5)
    ax3d.set_box_aspect((1.35, 1.0, 1.0))
    ax3d.view_init(elev=20, azim=-52)
    ax3d.set_xlabel("X [mm]", color="white", fontsize=7.5, labelpad=1)
    ax3d.set_ylabel("Y [mm]", color="white", fontsize=7.5, labelpad=1)
    ax3d.set_zlabel("Z [mm]", color="white", fontsize=7.5, labelpad=1)
    ax3d.tick_params(colors="#cbd5e1", labelsize=6.5)
    ax3d.xaxis.pane.fill = False; ax3d.yaxis.pane.fill = False; ax3d.zaxis.pane.fill = False
    ax3d.set_title("A. Pluma 3D dos 16 Jatos (Azul=N₂O · Verde=Fuel · Ciano=Filme)", fontsize=9.2, fontweight="bold", color="#102438", pad=4)

    # Panel B (Top Middle): Meridian Slice at theta = 22.5° / 202.5°
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.set_facecolor("#eef2f7")
    lv_f = np.linspace(0.0, 100.0, 41)
    cf_m = ax_b.contourf(Xm, Rm, Yfl_m, levels=lv_f, cmap="YlGnBu", extend="both")
    ax_b.axhline(0, color="#334155", lw=0.7, ls="-.")
    ax_b.axvline(-11.0 + 3.24, color="#dc2626", lw=1.1, ls="--", alpha=0.85)
    ax_b.text(-11.0 + 3.6, 0.8, "Impingimento\nz = +3,24 mm", fontsize=7.5, fontweight="bold", color="#991b1b",
              bbox=dict(boxstyle="round,pad=0.18", fc="#fef2f2", ec="#dc2626", alpha=0.9))
    cb_m = fig.colorbar(cf_m, ax=ax_b, pad=0.02, aspect=16)
    cb_m.set_label("Fração Filme Y_film [%]", fontsize=8.0)
    ax_b.set_xlim(-11.0, 18.0); ax_b.set_ylim(-10.6, 10.6)
    ax_b.set_xlabel("Posição Axial X [mm] (−11 = Face Injetor)", fontsize=8.2)
    ax_b.set_ylabel("Raio r [mm] (Plano θ = 22,5°)", fontsize=8.2)
    ax_b.set_title("B. Corte Meridiano 3D (θ = 22,5°): Filme Aderido à Parede", fontsize=9.3, fontweight="bold", color="#102438")

    # Panel C (Top Right): 360° × X Unwrapped Wall Film Coverage Map!
    ax_c = fig.add_subplot(gs[0, 2])
    lv_w = np.linspace(0.0, 100.0, 41)
    cf_w = ax_c.contourf(Zdw, Thw, Yfw, levels=lv_w, cmap="YlGnBu", extend="both")
    ax_c.axvline(2.80, color="#ef4444", lw=1.1, ls="--")
    ax_c.text(3.3, 332, "8 jatos atingem\nparede (z=2,8 mm)", fontsize=7.2, fontweight="bold", color="#991b1b", va="top",
              bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#ef4444", alpha=0.88))
    ax_c.text(28.0, 18, f"z = 29 mm:\nMín = {cs['wall_film_exit_min_pct']:.1f}%\nMéd = {cs['wall_film_exit_mean_pct']:.1f}%\nMáx = {cs['wall_film_exit_max_pct']:.1f}%",
              ha="right", va="bottom", fontsize=7.4, fontweight="bold", color="#0f172a",
              bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="#0d9488", alpha=0.92))
    cb_w = fig.colorbar(cf_w, ax=ax_c, pad=0.02, aspect=16)
    cb_w.set_label("Y_film na Parede [%]", fontsize=8.0)
    ax_c.set_xlim(0.0, 29.0); ax_c.set_ylim(0.0, 360.0)
    ax_c.set_yticks([0, 90, 180, 270, 360])
    ax_c.set_xlabel("Distância da Face do Injetor z [mm]", fontsize=8.2)
    ax_c.set_ylabel("Ângulo Azimutal θ [°]", fontsize=8.2)
    ax_c.set_title("C. Mapa Planificado 360° da Parede (Coalescência dos 8 Jatos)", fontsize=9.3, fontweight="bold", color="#102438")

    # Bottom Row (Panels D, E, F): 3 Axial Cross-Section Slices Y×Z showing Mixing & 360° Film Ring!
    slice_cfgs = [
        (0, "D. Seção z = +1,5 mm (16 Jatos Discretos @ +22,5°)", "Y_film"),
        (1, "E. Seção z = +3,3 mm (4 Lobos Impingimento + 8 Filme)", "mix_idx"),
        (3, "F. Seção z = +22,0 mm (Anel Contínuo 360° de Filme)", "Y_film"),
    ]
    for col_i, (s_idx, ttl, field_k) in enumerate(slice_cfgs):
        ax = fig.add_subplot(gs[1, col_i])
        ax.set_facecolor("#eef2f7")
        sl = slices[s_idx]
        Y, Z = sl["y_mm"], sl["z_mm"]
        if field_k == "Y_film":
            val = sl["Y_film"] * 100.0
            cf = ax.contourf(Y, Z, val, levels=np.linspace(0, 100, 41), cmap="YlGnBu", extend="both")
            # Overlay Core Fuel contours so user sees the 4 fuel jets inside the film ring too!
            ax.contour(Y, Z, sl["Y_fuel"] * 100.0, levels=[30, 55], colors=["#16a34a"], linewidths=1.2)
            lbl_cb = "Y_film [%]"
        else:
            val = sl["mix_idx"] * 100.0
            cf = ax.contourf(Y, Z, val, levels=np.linspace(0, 100, 41), cmap="inferno", extend="both")
            ax.contour(Y, Z, sl["Y_film"] * 100.0, levels=[35, 60], colors=["#22d3ee"], linewidths=1.3)
            lbl_cb = "Índice Mistura Ox/Fuel [%]"
        ax.add_patch(Circle((0, 0), 10.521, fill=False, ec="#102438", lw=1.8, zorder=10))
        cb = fig.colorbar(cf, ax=ax, pad=0.02, aspect=16)
        cb.set_label(lbl_cb, fontsize=8.0)
        ax.set_xlim(-11.2, 11.2); ax.set_ylim(-11.2, 11.2); ax.set_aspect("equal")
        ax.set_xlabel("Y [mm]", fontsize=8.2); ax.set_ylabel("Z [mm]", fontsize=8.2)
        ax.set_title(ttl, fontsize=9.2, fontweight="bold", color="#102438")

    plt.subplots_adjust(left=0.045, right=0.975, top=0.90, bottom=0.065)
    save_both(fig, "cfd3d_fig2_camara_impingement_filme_3d.png")
    plt.close(fig)


def main():
    plot_fig1_plenum()
    plot_fig2_chamber()


if __name__ == "__main__":
    main()
