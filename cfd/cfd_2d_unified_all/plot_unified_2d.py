#!/usr/bin/env python3
"""
Post-Processing & Master 2D Multiphysics Visualization for liquid_motor_l1:
  - ALL CHANNELS (Full-length 2D regen channel X = +44.2 -> -17.0 mm + 3 injector rings)
  - 2D REACTIVE COMBUSTION (4-species N2O/EtOH70 + Eddy-Dissipation/Arrhenius Q_comb)
  - 2D FILM COOLING (protective wall boundary layer Y_film)
  - 2D CONJUGATE SOLID SS 316L WALL (radial + axial heat conduction)
  - 2D COUPLED SUPERSONIC EXHAUST PLUME (Mach diamonds + shear-layer afterburning)
"""

import os
import csv
import json
import math
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle, Polygon, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap, LogNorm

UNI_DIR   = os.path.dirname(os.path.abspath(__file__))
RES_DIR   = os.path.join(UNI_DIR, "results")
REPO_ROOT = os.path.normpath(os.path.join(UNI_DIR, "..", ".."))
CFD1_RES  = os.path.join(REPO_ROOT, "cfd", "assembly_Lstar085", "results")
DOCS_IMG  = os.path.join(REPO_ROOT, "docs", "images")
ART_DIR   = "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/a0d582fd-495b-4686-897e-5499260bc24c"

os.makedirs(DOCS_IMG, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.8,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.6,
    "xtick.labelsize": 7.9,
    "ytick.labelsize": 7.9,
    "legend.fontsize": 7.4,
})


def load_2d(path, fields):
    rows = list(csv.DictReader(open(path, "r", encoding="utf-8")))
    nx = max(int(r["i"]) for r in rows) + 1
    ny = max(int(r["j"]) for r in rows) + 1
    out = {k: np.zeros((nx, ny), dtype=np.float64) for k in fields}
    for r in rows:
        i, j = int(r["i"]), int(r["j"])
        for k in fields:
            out[k][i, j] = float(r[k])
    return out, nx, ny


def load_1d(path):
    with open(path, "r", encoding="utf-8") as f:
        rdr = csv.DictReader(f)
        out = {k: [] for k in rdr.fieldnames}
        for r in rdr:
            for k in rdr.fieldnames:
                s = (r[k] or "").strip()
                out[k].append(float(s) if s else np.nan)
    return {k: np.array(v, dtype=np.float64) for k, v in out.items()}


def save_fig(fig, name):
    p = os.path.join(DOCS_IMG, name)
    fig.savefig(p, dpi=220, facecolor=fig.get_facecolor())
    if os.path.isdir(ART_DIR):
        shutil.copy2(p, os.path.join(ART_DIR, name))
    plt.close(fig)
    print(f"[SAVED] {p}")


def draw_injector_and_block(ax, draw_bottom=True):
    """Draw exact Manifold Block 15b_v7 (X=-25..-17) & 7-Bolt Injector Plate (X=-17..-11) with all 3 channel rings."""
    # Manifold Block 15b_v7 metallic body
    ax.add_patch(Rectangle((-24.5, 4.6), 7.5, 11.4, facecolor="#334155", edgecolor="#94a3b8", lw=0.9, zorder=5))
    if draw_bottom:
        ax.add_patch(Rectangle((-24.5, -16.0), 7.5, 11.4, facecolor="#334155", edgecolor="#94a3b8", lw=0.9, zorder=5))
    # Central N2O feed + Ø1.0 mm restrictor
    ax.add_patch(Rectangle((-24.5, -2.4 if draw_bottom else 0.0), 4.5, 4.8 if draw_bottom else 2.4,
                           facecolor="#1d4ed8", edgecolor="#60a5fa", lw=0.8, alpha=0.85, zorder=6))
    ax.add_patch(Rectangle((-20.0, -0.5 if draw_bottom else 0.0), 3.0, 1.0 if draw_bottom else 0.5,
                           facecolor="#38bdf8", edgecolor="#e0f2fe", lw=0.8, zorder=7))
    # Asymmetric Ø1.0 mm Fuel orifice in Block 15b_v7 (top R=8 mm)
    ax.add_patch(Rectangle((-20.0, 7.5), 3.0, 1.0, facecolor="#facc15", edgecolor="#fef9c3", lw=0.8, zorder=7))

    # 7-Bolt Film-Cooling Injector Plate body (X = -17 .. -11 mm)
    ax.add_patch(Rectangle((-17.0, -16.0 if draw_bottom else 0.0), 6.0, 32.0 if draw_bottom else 16.0,
                           facecolor="#475569", edgecolor="#cbd5e1", lw=1.0, zorder=5))
    # Annular fuel plenum inside plate (X = -17..-14.3, R = 4.65..10.1 mm)
    ax.add_patch(Rectangle((-17.0, 4.65), 2.7, 5.45, facecolor="#f59e0b", edgecolor="#fef08a", lw=0.7, alpha=0.88, zorder=6))
    if draw_bottom:
        ax.add_patch(Rectangle((-17.0, -10.1), 2.7, 5.45, facecolor="#f59e0b", edgecolor="#fef08a", lw=0.7, alpha=0.88, zorder=6))

    # 3 inclined injector channel rings passing through plate (-14.3 -> -11.0 mm)
    signs = (+1, -1) if draw_bottom else (+1,)
    for s in signs:
        # N2O Ox (+22 deg outward -> R = 3.01 mm)
        ax.plot([-14.3, -11.0], [s*1.70, s*3.01], color="#38bdf8", lw=2.3, solid_capstyle="butt", zorder=8)
        # Core Fuel (-22 deg inward -> R = 5.64 mm)
        ax.plot([-14.3, -11.0], [s*6.95, s*5.64], color="#fb923c", lw=2.2, solid_capstyle="butt", zorder=8)
        # Film Cooling (+14 deg outward -> R = 9.82 mm)
        ax.plot([-14.3, -11.0], [s*9.00, s*9.82], color="#22d3ee", lw=1.8, solid_capstyle="butt", zorder=8)


def main():
    ch, _, _ = load_2d(os.path.join(RES_DIR, "unified_chamber_field.csv"),
                       ("x_mm", "r_mm", "M", "T_K", "p_bar", "u_ms", "v_ms", "Y_ox", "Y_fu", "Y_film", "Y_prod", "Q_GWm3"))
    pl, _, _ = load_2d(os.path.join(RES_DIR, "unified_plume_field.csv"),
                       ("x_mm", "r_mm", "M", "T_K", "p_bar", "Z_exh", "Y_film", "u_ms", "v_ms", "Q_ab_GWm3"))
    rw_2d, _, _ = load_2d(os.path.join(RES_DIR, "unified_regen_2d_water_100g.csv"),
                          ("x_mm", "r_mm", "u_ms", "T_cool_K", "Re", "hc_Wm2K", "dp_bar"))
    re_2d, _, _ = load_2d(os.path.join(RES_DIR, "unified_regen_2d_etoh_flight.csv"),
                          ("x_mm", "r_mm", "u_ms", "T_cool_K", "Re", "hc_Wm2K", "dp_bar"))
    ww_2d, _, _ = load_2d(os.path.join(RES_DIR, "unified_wall_2d_water_100g.csv"), ("x_mm", "r_mm", "T_solid_K"))
    we_2d, _, _ = load_2d(os.path.join(RES_DIR, "unified_wall_2d_etoh_flight.csv"), ("x_mm", "r_mm", "T_solid_K"))

    ax_wa = load_1d(os.path.join(RES_DIR, "unified_conjugate_axial_water_100g.csv"))
    ax_et = load_1d(os.path.join(RES_DIR, "unified_conjugate_axial_etoh_flight.csv"))
    hot_c = load_1d(os.path.join(CFD1_RES, "brep_hot_contour.csv"))
    reg_c = load_1d(os.path.join(CFD1_RES, "brep_regen_channel.csv"))
    summ  = json.load(open(os.path.join(RES_DIR, "unified_summary.json")))

    # =========================================================================
    # FIGURE 1: 4-PANORAMA UNIFIED 2D SYSTEM (ALL CHANNELS + COMBUSTION + FILM + PLUME)
    # =========================================================================
    fig = plt.figure(figsize=(14.8, 12.2), facecolor="#0b1120")
    gs = GridSpec(4, 1, figure=fig, height_ratios=[1.12, 1.08, 1.05, 1.15],
                  hspace=0.34, left=0.055, right=0.915, top=0.920, bottom=0.048)

    ch_s = summ["chamber_reactive"]
    pl_s = summ["plume_supersonic"]
    wa_s = summ["regen_water_100g"]
    et_s = summ["regen_etoh_flight"]

    fig.suptitle(
        "Simulação CFD 2D Multifísica Unificada — Todos os Canais, Combustão Reativa, Film Cooling e Pluma Supersônica",
        fontsize=12.8, fontweight="bold", color="#f8fafc", y=0.975
    )
    fig.text(
        0.5, 0.946,
        f"Pc = {ch_s['Pc_bar']:.2f} bar · F = {ch_s['thrust_N']:.1f} N · T_chama = {ch_s['T_flame_max_K']:.0f} K · Q_comb = {ch_s['Q_comb_kW']:.1f} kW · "
        f"Parede SS 316L: {wa_s['Tw_hot_max_K']:.0f} K (Água) / {et_s['Tw_hot_max_K']:.0f} K (EtOH) · {pl_s['n_diamonds']} Diamantes de Mach",
        ha="center", fontsize=8.6, color="#94a3b8"
    )

    # --- (a) MULTIDOMAIN GLOBAL TEMPERATURE (ALL CHANNELS + SS 316L WALL + COMBUSTION + PLUME) ---
    ax = fig.add_subplot(gs[0])
    ax.set_facecolor("#0f172a")
    T_lvls = np.linspace(300, 2650, 42)
    cfT = ax.contourf(ch["x_mm"],  ch["r_mm"], ch["T_K"], levels=T_lvls, cmap="inferno", extend="both", zorder=2)
    ax.contourf(ch["x_mm"], -ch["r_mm"], ch["T_K"], levels=T_lvls, cmap="inferno", extend="both", zorder=2)
    ax.contourf(pl["x_mm"],  pl["r_mm"], pl["T_K"], levels=T_lvls, cmap="inferno", extend="both", zorder=2)
    ax.contourf(pl["x_mm"], -pl["r_mm"], pl["T_K"], levels=T_lvls, cmap="inferno", extend="both", zorder=2)

    # 2D Solid SS 316L Wall + Full-Length 2D Coolant Channels (Top = Bench Water 100 g/s, Bottom = Flight EtOH 8.75 g/s!)
    ax.contourf(ww_2d["x_mm"],  ww_2d["r_mm"], ww_2d["T_solid_K"], levels=T_lvls, cmap="inferno", extend="both", zorder=4)
    ax.contourf(rw_2d["x_mm"],  rw_2d["r_mm"], rw_2d["T_cool_K"],  levels=T_lvls, cmap="inferno", extend="both", zorder=4)
    ax.contourf(we_2d["x_mm"], -we_2d["r_mm"], we_2d["T_solid_K"], levels=T_lvls, cmap="inferno", extend="both", zorder=4)
    ax.contourf(re_2d["x_mm"], -re_2d["r_mm"], re_2d["T_cool_K"],  levels=T_lvls, cmap="inferno", extend="both", zorder=4)

    draw_injector_and_block(ax, draw_bottom=True)
    # Re-draw pass-through regen channel overlay on top of injector plate (X = -17..-11 mm)
    mask_pl_r = rw_2d["x_mm"][:, 0] <= -10.8
    ax.contourf(rw_2d["x_mm"][mask_pl_r, :],  rw_2d["r_mm"][mask_pl_r, :], rw_2d["T_cool_K"][mask_pl_r, :], levels=T_lvls, cmap="inferno", extend="both", zorder=7)
    ax.contourf(re_2d["x_mm"][mask_pl_r, :], -re_2d["r_mm"][mask_pl_r, :], re_2d["T_cool_K"][mask_pl_r, :], levels=T_lvls, cmap="inferno", extend="both", zorder=7)

    # Crisp hardware contours
    ax.plot(hot_c["x_mm"],  hot_c["r_hot_mm"], color="#e2e8f0", lw=1.2, zorder=8)
    ax.plot(hot_c["x_mm"], -hot_c["r_hot_mm"], color="#e2e8f0", lw=1.2, zorder=8)
    ax.plot(reg_c["x_mm"],  reg_c["r_out_mm"], color="#94a3b8", lw=1.0, zorder=8)
    ax.plot(reg_c["x_mm"], -reg_c["r_out_mm"], color="#94a3b8", lw=1.0, zorder=8)
    ax.axhline(0, color="#94a3b8", ls="-.", lw=0.6, alpha=0.5, zorder=6)

    ax.text(-10.0,  15.6, f"SUPERIOR: Canal Água 100 g/s (Tw={wa_s['Tw_hot_max_K']:.0f} K, ΔTc=+{wa_s['dT_cool_K']:.1f} K)",
            fontsize=7.2, color="#38bdf8", fontweight="bold", va="center")
    ax.text(-10.0, -15.8, f"INFERIOR: Canal Voo EtOH 8,75 g/s (Tw={et_s['Tw_hot_max_K']:.0f} K, ΔTc=+{et_s['dT_cool_K']:.1f} K)",
            fontsize=7.2, color="#fb923c", fontweight="bold", va="center")
    ax.text(98.0,  15.2, "Pluma 1 atm: Choques Oblíquos & 4 Diamantes de Mach", fontsize=7.3, color="#fef08a", fontweight="bold", ha="center", va="center")

    cb1 = fig.colorbar(cfT, ax=ax, pad=0.012, fraction=0.018)
    cb1.set_label("T [K]", color="#e2e8f0", fontsize=8.0)
    cb1.ax.tick_params(colors="#cbd5e1", labelsize=7.2)
    ax.set_title("(a) Temperatura Global 2D Acoplada: Canais Regenerativos + Parede SS 316L + Combustão + Pluma", loc="left", color="#f1f5f9", pad=5)
    ax.set_ylabel("Raio R [mm]", color="#cbd5e1")
    ax.set_xlim(-25.0, 134.0); ax.set_ylim(-17.8, 17.8)
    ax.tick_params(colors="#cbd5e1")

    # --- (b) REACTIVE COMBUSTION HEAT RELEASE (TOP) + FILM COOLING & REACTANT SPECIES (BOTTOM) ---
    ax = fig.add_subplot(gs[1])
    ax.set_facecolor("#0f172a")
    # Top half: Volumetric Heat Release Q_comb [GW/m^3] (chamber + plume afterburning!)
    q_ch = np.clip(ch["Q_GWm3"], 0.0, 12.0)
    q_pl = np.clip(pl["Q_ab_GWm3"] * 12.0, 0.0, 12.0)  # scaled 12x visually to highlight shear-layer afterburning glow
    cmap_q = LinearSegmentedColormap.from_list("qflame", ["#0f172a", "#4c1d95", "#dc2626", "#f97316", "#fef08a"])
    cfQ = ax.contourf(ch["x_mm"], ch["r_mm"], q_ch, levels=np.linspace(0, 10.0, 28), cmap=cmap_q, extend="max", zorder=2)
    ax.contourf(pl["x_mm"], pl["r_mm"], q_pl, levels=np.linspace(0, 10.0, 28), cmap=cmap_q, extend="max", zorder=2)

    # Bottom half: Film Cooling Y_film (cyan-white) + Core Unburned Fuel Y_fu
    cmap_fl = LinearSegmentedColormap.from_list("film_sp", ["#0f172a", "#0c4a6e", "#0284c7", "#22d3ee", "#e0f2fe"])
    cfF = ax.contourf(ch["x_mm"], -ch["r_mm"], ch["Y_film"], levels=np.linspace(0, 1.0, 26), cmap=cmap_fl, zorder=2)
    ax.contourf(pl["x_mm"], -pl["r_mm"], pl["Y_film"], levels=np.linspace(0, 1.0, 26), cmap=cmap_fl, zorder=2)
    # Overlay unreacted N2O core jet contour near injector face (Y_ox = 0.5)
    ax.contour(ch["x_mm"], -ch["r_mm"], ch["Y_ox"], levels=[0.35, 0.65], colors=["#facc15"], linewidths=1.1, linestyles=["--"], zorder=5)

    draw_injector_and_block(ax, draw_bottom=True)
    ax.plot(hot_c["x_mm"],  hot_c["r_hot_mm"], color="#e2e8f0", lw=1.4, zorder=8)
    ax.plot(hot_c["x_mm"], -hot_c["r_hot_mm"], color="#e2e8f0", lw=1.4, zorder=8)
    ax.axhline(0, color="#94a3b8", ls="-.", lw=0.8, alpha=0.8, zorder=7)

    ax.text(-9.5,  14.8, "METADE SUPERIOR: Taxa de Combustão Q̇_comb [GW/m³] (Frente de Chama + Pós-Queima na Pluma)", fontsize=7.4, color="#fca5a5", fontweight="bold")
    ax.text(-9.5, -15.6, "METADE INFERIOR: Escudo de Film Cooling Y_film (ciano) + Jato N₂O não-reagido (tracejado amarelo)", fontsize=7.4, color="#38bdf8", fontweight="bold")

    cb2 = fig.colorbar(cfQ, ax=ax, pad=0.012, fraction=0.018)
    cb2.set_label("Q̇ [GW/m³]", color="#fca5a5", fontsize=7.8)
    cb2.ax.tick_params(colors="#cbd5e1", labelsize=7.2)
    ax.set_title("(b) Combustão Reativa (Frente de Chama + Pós-Queima) e Proteção de Parede por Film Cooling", loc="left", color="#f1f5f9", pad=5)
    ax.set_ylabel("Raio R [mm]", color="#cbd5e1")
    ax.set_xlim(-25.0, 134.0); ax.set_ylim(-17.8, 17.8)
    ax.tick_params(colors="#cbd5e1")

    # --- (c) MACH NUMBER + CONTINUOUS STREAMLINES (CHAMBER -> THROAT -> BELL -> MACH DIAMONDS) ---
    ax = fig.add_subplot(gs[2])
    ax.set_facecolor("#0f172a")
    M_lvls = np.linspace(0, 3.85, 34)
    cfM = ax.contourf(ch["x_mm"],  ch["r_mm"], ch["M"], levels=M_lvls, cmap="turbo", extend="max", zorder=2)
    ax.contourf(ch["x_mm"], -ch["r_mm"], ch["M"], levels=M_lvls, cmap="turbo", extend="max", zorder=2)
    ax.contourf(pl["x_mm"],  pl["r_mm"], pl["M"], levels=M_lvls, cmap="turbo", extend="max", zorder=2)
    ax.contourf(pl["x_mm"], -pl["r_mm"], pl["M"], levels=M_lvls, cmap="turbo", extend="max", zorder=2)

    # Sonic lines M = 1.0
    for sgn in (+1, -1):
        ax.contour(ch["x_mm"], sgn*ch["r_mm"], ch["M"], levels=[1.0], colors=["white"], linewidths=1.3, linestyles=["--"], zorder=6)
        ax.contour(pl["x_mm"], sgn*pl["r_mm"], pl["M"], levels=[1.0], colors=["white"], linewidths=1.0, linestyles=["--"], zorder=6)

    # Mark Mach shock diamonds
    for idx_d, (xd, pd_b) in enumerate(pl_s["diamonds"][:4]):
        ax.scatter([xd], [0.0], s=32, marker="D", color="#facc15", edgecolor="black", lw=0.7, zorder=9)
        ax.text(xd, 13.5 if idx_d % 2 == 0 else -14.2, f"D{idx_d+1} ({xd:.0f}mm, {pd_b:.1f}bar)",
                ha="center", va="center", fontsize=6.9, color="#fef08a", fontweight="bold")

    draw_injector_and_block(ax, draw_bottom=True)
    ax.plot(hot_c["x_mm"],  hot_c["r_hot_mm"], color="#e2e8f0", lw=1.4, zorder=8)
    ax.plot(hot_c["x_mm"], -hot_c["r_hot_mm"], color="#e2e8f0", lw=1.4, zorder=8)
    ax.axvline(33.28, color="#38bdf8", ls=":", lw=0.9, zorder=7)
    ax.axvline(45.67, color="#facc15", ls=":", lw=1.0, zorder=7)

    cb3 = fig.colorbar(cfM, ax=ax, pad=0.012, fraction=0.018)
    cb3.set_label("Mach [-]", color="#e2e8f0", fontsize=8.0)
    cb3.ax.tick_params(colors="#cbd5e1", labelsize=7.2)
    ax.set_title("(c) Campo Contínuo de Número de Mach: Subsônico → Linha Sônica M=1 → Bocal Rao → Trem de Choques", loc="left", color="#f1f5f9", pad=5)
    ax.set_ylabel("Raio R [mm]", color="#cbd5e1")
    ax.set_xlim(-25.0, 134.0); ax.set_ylim(-17.8, 17.8)
    ax.tick_params(colors="#cbd5e1")

    # --- (d) DETAILED 2D ZOOM OF ALL CHANNELS (X = -24 .. +45 mm, R = 0 .. 16 mm) ---
    ax = fig.add_subplot(gs[3])
    ax.set_facecolor("#0f172a")
    # Inside chamber head: show reaction/mixing temperature & velocity vectors
    ax.contourf(ch["x_mm"], ch["r_mm"], ch["T_K"], levels=T_lvls, cmap="inferno", extend="both", alpha=0.82, zorder=2)
    # 2D Solid SS 316L wall (grayscale metallic contour with temperature tint)
    ax.contourf(ww_2d["x_mm"], ww_2d["r_mm"], ww_2d["T_solid_K"], levels=np.linspace(300, 1200, 20), cmap="copper", extend="max", zorder=4)
    # 2D Full-Length Regenerative Channel Velocity Magnitude u_ms (Water 100 g/s)!
    cfV = ax.contourf(rw_2d["x_mm"], rw_2d["r_mm"], rw_2d["u_ms"], levels=np.linspace(0.2, 4.8, 28), cmap="viridis", extend="both", zorder=6)

    draw_injector_and_block(ax, draw_bottom=False)
    # Re-plot regen pass-through slot velocity on top of plate
    ax.contourf(rw_2d["x_mm"][mask_pl_r, :], rw_2d["r_mm"][mask_pl_r, :], rw_2d["u_ms"][mask_pl_r, :],
                levels=np.linspace(0.2, 4.8, 28), cmap="viridis", extend="both", zorder=8)

    # Chamber head velocity arrows showing impinging jets colliding + film jet hugging wall!
    sx, sr = 6, 4
    ax.quiver(ch["x_mm"][:65:sx, ::sr], ch["r_mm"][:65:sx, ::sr],
              ch["u_ms"][:65:sx, ::sr], ch["v_ms"][:65:sx, ::sr],
              color="white", alpha=0.72, scale=1400, width=0.0020, headwidth=3.5, zorder=7)

    # Clean channel callouts
    ax.plot(hot_c["x_mm"], hot_c["r_hot_mm"], color="#f8fafc", lw=1.5, zorder=9)
    ax.plot(reg_c["x_mm"], reg_c["r_in_mm"],  color="#e2e8f0", lw=1.0, zorder=9)
    ax.plot(reg_c["x_mm"], reg_c["r_out_mm"], color="#e2e8f0", lw=1.1, zorder=9)

    ax.annotate("Pass-Through 5×\nna Placa (−17→−11)", (-14.0, 12.6), xytext=(-22.5, 14.3),
                arrowprops=dict(arrowstyle="->", color="#38bdf8", lw=1.0), fontsize=7.0, color="#38bdf8", fontweight="bold")
    ax.annotate("Canais Injetor:\nN₂O +22° | Fuel −22° | Filme +14°", (-12.5, 6.0), xytext=(-7.5, 14.2),
                arrowprops=dict(arrowstyle="->", color="#facc15", lw=1.0), fontsize=7.0, color="#fef08a", fontweight="bold")
    ax.annotate("Impingement & Ignição\n(X = −10 a −2 mm)", (-5.5, 4.4), xytext=(2.5, 1.4),
                arrowprops=dict(arrowstyle="->", color="white", lw=1.0), fontsize=7.0, color="white", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="#0f172a", edgecolor="#94a3b8", alpha=0.88))
    ax.annotate("Degrau na Garganta\n(0,60→1,15 mm: queda v_cool)", (33.1, 4.6), xytext=(23.5, 13.8),
                arrowprops=dict(arrowstyle="->", color="#fb923c", lw=1.1), fontsize=7.0, color="#fb923c", fontweight="bold")
    ax.annotate("Entrada Contrafluxo\n(X = +44,2 mm)", (43.5, 9.8), xytext=(36.0, 14.2),
                arrowprops=dict(arrowstyle="->", color="#4ade80", lw=1.0), fontsize=7.0, color="#4ade80", fontweight="bold")

    cb4 = fig.colorbar(cfV, ax=ax, pad=0.012, fraction=0.018)
    cb4.set_label("v_regen [m/s]", color="#4ade80", fontsize=7.8)
    cb4.ax.tick_params(colors="#cbd5e1", labelsize=7.2)
    ax.set_title("(d) Zoom 2D em Todos os Canais: Regenerativo Completo (Contrafluxo) + Placa 7-Parafusos + Impingement", loc="left", color="#f1f5f9", pad=5)
    ax.set_xlabel("Posição axial X [mm]", color="#cbd5e1")
    ax.set_ylabel("Raio R [mm]", color="#cbd5e1")
    ax.set_xlim(-24.8, 46.5); ax.set_ylim(0.0, 16.5)
    ax.tick_params(colors="#cbd5e1")

    save_fig(fig, "cfd2d_unificado_fig1_sistema_completo.png")

    # =========================================================================
    # FIGURE 2: 4-PANEL QUANTITATIVE ENGINEERING DIAGNOSTICS
    # =========================================================================
    fig = plt.figure(figsize=(14.0, 9.6), facecolor="#ffffff")
    gs = GridSpec(2, 2, figure=fig, hspace=0.33, wspace=0.28, left=0.062, right=0.935, top=0.895, bottom=0.072)
    fig.suptitle(
        "Diagnóstico Quantitativo da Simulação 2D Unificada — Combustão, Conjugado 2D, Pluma e Hidráulica dos Canais",
        fontsize=12.4, fontweight="bold", color="#0f172a", y=0.966
    )
    fig.text(
        0.5, 0.930,
        f"N₂O / EtOH 70% + 13,7% Filme · Eficiência de Queima Core = {ch_s['burn_eff_pct']:.1f}% · "
        f"T_chama = {ch_s['T_flame_max_K']:.0f} K · Bancada Água vs. Voo EtOH 70% · Pluma 1 atm",
        ha="center", fontsize=8.7, color="#475569"
    )

    # (a) Axial Combustion Species & Temperature Evolution
    ax = fig.add_subplot(gs[0, 0])
    ax.set_facecolor("#f8fafc")
    x_ax = ch["x_mm"][:, 0]
    # Area-weighted average species across cross-section
    r_m = ch["r_mm"]
    w_r = np.maximum(r_m, 0.05)
    avg_ox = np.sum(ch["Y_ox"] * w_r, axis=1) / np.sum(w_r, axis=1) * 100.0
    avg_fu = np.sum(ch["Y_fu"] * w_r, axis=1) / np.sum(w_r, axis=1) * 100.0
    avg_pr = np.sum(ch["Y_prod"] * w_r, axis=1) / np.sum(w_r, axis=1) * 100.0
    wall_fl = ch["Y_film"][:, -1] * 100.0
    T_core = ch["T_K"][:, 3]

    l1 = ax.plot(x_ax, avg_ox, "--", color="#1d4ed8", lw=1.7, label="Y_ox médio (N₂O) [%]")
    l2 = ax.plot(x_ax, avg_fu, ":", color="#ea580c", lw=1.8, label="Y_fu médio (EtOH core) [%]")
    l3 = ax.plot(x_ax, avg_pr, "-", color="#15803d", lw=2.0, label="Y_prod (Produtos) [%]")
    l4 = ax.plot(x_ax, wall_fl, "-", color="#0891b2", lw=2.1, label="Y_film na parede [%]")

    ax2 = ax.twinx()
    l5 = ax2.plot(x_ax, T_core, "-", color="#dc2626", lw=2.0, label="T núcleo reativo [K]")
    ax2.set_ylabel("Temperatura do núcleo T [K]", color="#dc2626")
    ax2.tick_params(axis="y", colors="#dc2626")
    ax2.set_ylim(300, 2900)

    ax.axvline(33.28, color="#334155", ls=":", lw=1.0)
    ax.set_title("(a) Evolução Axial da Combustão, Espécies e Filme na Parede", loc="left", pad=6)
    ax.set_xlabel("Posição axial X [mm]")
    ax.set_ylabel("Fração mássica [%]")
    ax.set_xlim(-11.5, 46.0); ax.set_ylim(0, 105)
    ax.grid(True, alpha=0.5)
    lns = l1 + l2 + l3 + l4 + l5
    ax.legend(lns, [l.get_label() for l in lns], loc="center right", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.9)

    # (b) 2D Conjugate Solid SS 316L Wall + Coolant Heating (Bench Water vs Flight EtOH)
    ax = fig.add_subplot(gs[0, 1])
    ax.set_facecolor("#f8fafc")
    l1 = ax.plot(ax_et["x_mm"], ax_et["Tw_hot_K"], "-", color="#dc2626", lw=2.1, label=f"T_w,hot Voo EtOH (pico {et_s['Tw_hot_max_K']:.0f} K)")
    l2 = ax.plot(ax_wa["x_mm"], ax_wa["Tw_hot_K"], "-", color="#1d4ed8", lw=2.1, label=f"T_w,hot Bancada Água (pico {wa_s['Tw_hot_max_K']:.0f} K)")
    l3 = ax.plot(ax_wa["x_mm"], ax_wa["Tw_cold_K"], "--", color="#0891b2", lw=1.5, label="T_w,cold Bancada Água")
    ax.axhline(1150, color="#15803d", ls="--", lw=1.2, label="Limite contínuo SS 316L (1150 K)")
    ax.axhline(1640, color="#7f1d1d", ls=":", lw=1.2, label="Fusão SS 316L (1640 K)")

    ax2 = ax.twinx()
    l4 = ax2.plot(ax_et["x_mm"], ax_et["T_cool_bulk_K"], "-.", color="#ea580c", lw=1.8, label=f"T_cool EtOH (+{et_s['dT_cool_K']:.1f} K)")
    l5 = ax2.plot(ax_wa["x_mm"], ax_wa["T_cool_bulk_K"], ":", color="#2563eb", lw=1.7, label=f"T_cool Água (+{wa_s['dT_cool_K']:.1f} K)")
    ax2.set_ylabel("Temperatura bulk do refrigerante T_cool [K]", color="#ea580c")
    ax2.tick_params(axis="y", colors="#ea580c")
    ax2.set_ylim(290, max(et_s["Tc_out_K"] + 35, 420))

    ax.axvline(33.28, color="#334155", ls=":", lw=1.0)
    ax.set_title("(b) Conjugado 2D SS 316L e Aquecimento do Refrigerante (Contrafluxo)", loc="left", pad=6)
    ax.set_xlabel("Posição axial X [mm]  (refrigerante entra em +44,2 → sai em −17 mm)")
    ax.set_ylabel("Temperatura da parede SS 316L [K]")
    ax.set_xlim(-17.5, 45.0); ax.set_ylim(280, 1750)
    ax.grid(True, alpha=0.5)
    lns = l1 + l2 + l3 + l4 + l5
    ax.legend(lns, [l.get_label() for l in lns], loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=6.8)

    # (c) Supersonic Plume Axial Profile (Mach, Pressure & Temperature across Mach Diamonds)
    ax = fig.add_subplot(gs[1, 0])
    ax.set_facecolor("#f8fafc")
    xp = pl["x_mm"][:, 0]
    Mp = pl["M"][:, 0]
    pp = pl["p_bar"][:, 0]
    Tp = pl["T_K"][:, 0]

    l1 = ax.plot(xp, Mp, "-", color="#1d4ed8", lw=2.1, label="Mach no eixo M(x)")
    l2 = ax.plot(xp, pp, "--", color="#15803d", lw=1.9, label="Pressão estática p(x) [bar]")
    ax.axhline(1.013, color="#64748b", ls=":", lw=1.1, label="P_amb = 1,013 bar")

    ax2 = ax.twinx()
    l3 = ax2.plot(xp, Tp, "-", color="#dc2626", lw=1.8, alpha=0.9, label="Temperatura no eixo T(x) [K]")
    ax2.set_ylabel("Temperatura no eixo da pluma T [K]", color="#dc2626")
    ax2.tick_params(axis="y", colors="#dc2626")
    ax2.set_ylim(400, 2350)

    for idx_d, (xd, pd_b) in enumerate(pl_s["diamonds"][:4]):
        ax.axvline(xd, color="#ea580c", ls=":", lw=0.9, alpha=0.8)
        ax.text(xd, 6.25, f"D{idx_d+1}", ha="center", va="bottom", fontsize=7.3, color="#ea580c", fontweight="bold")

    ax.set_title("(c) Perfil Axial da Pluma Supersônica: Trem de 4 Diamantes de Mach", loc="left", pad=6)
    ax.set_xlabel("Posição axial X [mm]  (saída do bocal em X = 45,67 mm)")
    ax.set_ylabel("Número de Mach [-]  /  Pressão [bar]")
    ax.set_xlim(45.5, 134.5); ax.set_ylim(0, 6.9)
    ax.grid(True, alpha=0.5)
    lns = l1 + l2 + l3
    ax.legend(lns, [l.get_label() for l in lns], loc="upper right", bbox_to_anchor=(0.99, 0.87),
              frameon=True, facecolor="white", framealpha=0.93, fontsize=7.0)

    # (d) Full-Length Regen Channel Velocity, hc & Cumulative Pressure Drop
    ax = fig.add_subplot(gs[1, 1])
    ax.set_facecolor("#f8fafc")
    l1 = ax.plot(ax_wa["x_mm"], ax_wa["v_cool_ms"], "-", color="#1d4ed8", lw=2.0, label="v_cool Água 100 g/s [m/s]")
    l2 = ax.plot(ax_et["x_mm"], ax_et["v_cool_ms"] * 10.0, "--", color="#dc2626", lw=1.8, label="v_cool EtOH 8,75 g/s (×10) [m/s]")

    ax2 = ax.twinx()
    l3 = ax2.plot(ax_wa["x_mm"], ax_wa["hc_Wm2K"] * 1e-3, "-.", color="#0891b2", lw=1.8, label="h_c Água [kW/m²K]")
    l4 = ax2.plot(ax_et["x_mm"], ax_et["hc_Wm2K"] * 1e-3, ":", color="#7c3aed", lw=1.9, label="h_c EtOH [kW/m²K]")
    ax2.set_ylabel("Coef. convectivo h_c [kW/(m²·K)]", color="#0891b2")
    ax2.tick_params(axis="y", colors="#0891b2")
    ax2.set_ylim(0, max(np.max(ax_wa["hc_Wm2K"])*1e-3*1.25, 36))

    ax.axvline(33.28, color="#ea580c", ls=":", lw=1.2)
    ax.axvline(-11.0, color="#475569", ls="--", lw=1.0)
    ax.annotate("Degrau garganta\n0,60→1,15 mm", (33.28, 1.85), xytext=(15.5, 5.2),
                arrowprops=dict(arrowstyle="->", color="#ea580c", lw=1.0),
                ha="center", fontsize=7.2, color="#ea580c", fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#ea580c", alpha=0.9))
    ax.text(-14.0, 5.35, "Placa\n7-Bolt", ha="center", fontsize=7.1, color="#475569", fontweight="bold")

    ax.set_title("(d) Hidrodinâmica e Troca Térmica em Todos os Canais Regenerativos", loc="left", pad=6)
    ax.set_xlabel("Posição axial X [mm]  (placa −17..−11 mm | câmara −11..+44,2 mm)")
    ax.set_ylabel("Velocidade do refrigerante [m/s]")
    ax.set_xlim(-17.5, 45.0); ax.set_ylim(0, 6.2)
    ax.grid(True, alpha=0.5)
    lns = l1 + l2 + l3 + l4
    ax.legend(lns, [l.get_label() for l in lns], loc="lower left", frameon=True, facecolor="white", framealpha=0.93, fontsize=7.0)

    save_fig(fig, "cfd2d_unificado_fig2_perfis_combustao_canais_pluma.png")


if __name__ == "__main__":
    main()
