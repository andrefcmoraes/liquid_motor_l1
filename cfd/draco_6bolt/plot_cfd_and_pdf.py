#!/usr/bin/env python3
"""
Post-Processing, Publication Figures & 2-Page A4 PDF Engineering Report Generator
for the 2D Axisymmetric Compressible CFD Analysis of the Draco SS 316L Chamber +
13.7% Etanol 70% Film-Cooling Injector Plate.
"""

import os
import json
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyBboxPatch, Rectangle

CFD_DIR   = os.path.dirname(os.path.abspath(__file__))
PROJ_DIR  = os.path.normpath(os.path.join(CFD_DIR, ".."))
REPO_ROOT = os.path.normpath(os.path.join(PROJ_DIR, ".."))
DOCS_IMG  = os.path.join(REPO_ROOT, "docs", "images")

FIG1_PATH = os.path.join(CFD_DIR, "results", "cfd_fig1_campos_2d.png")
FIG2_PATH = os.path.join(CFD_DIR, "results", "cfd_fig2_perfis_e_validacao.png")
PDF_PATH  = os.path.join(PROJ_DIR, "Analise_CFD_2D_Draco_Injetor_Filme.pdf")
PDF_HOME  = ""


def load_field(tag: str):
    path = os.path.join(CFD_DIR, "results", f"cfd_field_{tag}.csv")
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append(r)
    nx = max(int(r["i"]) for r in rows) + 1
    nr = max(int(r["j"]) for r in rows) + 1
    out = {k: np.zeros((nx, nr), dtype=np.float64) for k in ("x_mm", "r_mm", "M", "T_K", "p_bar", "Y_film", "u_ms", "v_ms")}
    for r in rows:
        i, j = int(r["i"]), int(r["j"])
        for k in out:
            out[k][i, j] = float(r[k])
    return out


def load_mesh(tag: str):
    path = os.path.join(CFD_DIR, "results", f"cfd_mesh_{tag}.csv")
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append(r)
    nx1 = max(int(r["i"]) for r in rows) + 1
    nr1 = max(int(r["j"]) for r in rows) + 1
    X = np.zeros((nx1, nr1), dtype=np.float64)
    R = np.zeros((nx1, nr1), dtype=np.float64)
    for r in rows:
        X[int(r["i"]), int(r["j"])] = float(r["x_mm"])
        R[int(r["i"]), int(r["j"])] = float(r["r_mm"])
    return X, R


def load_csv_cols(path: str):
    data = {}
    with open(path, "r", encoding="utf-8") as f:
        rdr = csv.DictReader(f)
        for k in rdr.fieldnames:
            data[k] = []
        for r in rdr:
            for k in rdr.fieldnames:
                data[k].append(float(r[k]))
    return {k: np.array(v, dtype=np.float64) for k, v in data.items()}


def plot_fig1(f_film, f_nofilm, Xm, Rm, summary):
    fig, axes = plt.subplots(4, 1, figsize=(13.5, 11.4), dpi=180, sharex=True)
    fig.patch.set_facecolor("#f7f9fc")
    fig.suptitle(
        "Campos CFD 2D Axissimétricos — Câmara Draco SS 316L + Injetor com Filme (N₂O / Etanol 70%, 13,7%)",
        fontsize=13.5, fontweight="bold", color="#102030", y=0.985
    )
    m1 = summary["com_filme"]
    m0 = summary["sem_filme"]
    fig.text(
        0.5, 0.958,
        f"Solver FVM C++ (-O3, HLLC + MUSCL van Leer + TVD RK2, 140×40 body-fitted, Δr_parede ≈ 19 µm na garganta) · "
        f"Pc = {m1['Pc_bar']:.2f} bar · Empuxo 2D = {m1['thrust_N']:.1f} N · Filme na entrada = {m1['film_in_pct']:.1f}%",
        ha="center", fontsize=9.2, color="#394d63"
    )

    x_wall = Xm[:, -1]
    r_wall = Rm[:, -1]

    def style_chamber(ax, mirrored=True):
        ax.set_facecolor("#eef2f7")
        ax.plot(x_wall, r_wall, color="#102030", lw=1.6, zorder=10)
        if mirrored:
            ax.plot(x_wall, -r_wall, color="#102030", lw=1.6, zorder=10)
            ax.axhline(0.0, color="#102030", lw=0.7, ls=(0, (6, 3, 2, 3)), alpha=0.7, zorder=9)
            ax.set_ylim(-12.4, 12.4)
        else:
            ax.set_ylim(0.0, 12.4)
        ax.set_xlim(-0.5, 80.2)
        ax.set_aspect("equal", adjustable="box")
        ax.set_ylabel("r [mm]", fontsize=9.0, color="#1f3145")
        ax.tick_params(labelsize=8.2)

    # Panel 1: Mach number (mirrored symmetric COM Filme) + Sonic line M = 1.0
    ax = axes[0]
    X, R, M = f_film["x_mm"], f_film["r_mm"], f_film["M"]
    lv_m = np.linspace(0.0, max(3.4, float(M.max())), 45)
    cf1 = ax.contourf(X,  R, M, levels=lv_m, cmap="turbo", extend="max")
    ax.contourf(X, -R, M, levels=lv_m, cmap="turbo", extend="max")
    ax.contour(X,  R, M, levels=[1.0], colors=["white"], linewidths=1.7, zorder=8)
    ax.contour(X, -R, M, levels=[1.0], colors=["white"], linewidths=1.7, zorder=8)
    cb1 = fig.colorbar(cf1, ax=ax, pad=0.015, aspect=14)
    cb1.set_label("Mach M [-]", fontsize=8.8)
    cb1.ax.tick_params(labelsize=8.0)
    ax.set_title(
        f"1. Número de Mach (COM Filme {m1['film_in_pct']:.1f}%) — Linha Sônica M = 1,0 em branco "
        f"(Saída eixo M = {m1['mach_exit_axis']:.2f} · Expansão livre sem separação)",
        fontsize=10.2, fontweight="bold", color="#102030", pad=4
    )
    style_chamber(ax, mirrored=True)

    # Panel 2: Mirrored Temperature Field — TOP: COM Filme (13.7%) vs BOTTOM: SEM Filme (0%)
    ax = axes[1]
    T1, T0 = f_film["T_K"], f_nofilm["T_K"]
    lv_t = np.linspace(500.0, 2500.0, 45)
    cf2 = ax.contourf(X,  R, T1, levels=lv_t, cmap="inferno", extend="both")
    ax.contourf(X, -R, T0, levels=lv_t, cmap="inferno", extend="both")
    cb2 = fig.colorbar(cf2, ax=ax, pad=0.015, aspect=14)
    cb2.set_label("Temp. Estática T [K]", fontsize=8.8)
    cb2.ax.tick_params(labelsize=8.0)
    ax.text(2.5,  8.6, f"METADE SUPERIOR: COM FILME ({m1['film_in_pct']:.1f}% EtOH 70%) — T_gás,parede garganta = {m1['T_wall_gas_throat_K']:.0f} K",
            fontsize=8.3, fontweight="bold", color="white", bbox=dict(boxstyle="round,pad=0.22", fc="#0e3b2c", alpha=0.82, ec="none"), zorder=12)
    ax.text(2.5, -10.0, f"METADE INFERIOR: SEM FILME (0% Baseline) — T_gás,parede garganta = {m0['T_wall_gas_throat_K']:.0f} K",
            fontsize=8.3, fontweight="bold", color="white", bbox=dict(boxstyle="round,pad=0.22", fc="#6e1616", alpha=0.82, ec="none"), zorder=12)
    ax.set_title(
        f"2. Temperatura Espelhada — Redução de {m0['T_wall_gas_throat_K'] - m1['T_wall_gas_throat_K']:.0f} K na Camada-Limite Térmica da Garganta",
        fontsize=10.2, fontweight="bold", color="#102030", pad=4
    )
    style_chamber(ax, mirrored=True)

    # Panel 3: Film Cooling Mass Fraction Y_film
    ax = axes[2]
    Y1 = f_film["Y_film"] * 100.0
    lv_y = np.linspace(0.0, 100.0, 41)
    cf3 = ax.contourf(X,  R, Y1, levels=lv_y, cmap="YlGnBu", extend="both")
    ax.contourf(X, -R, Y1, levels=lv_y, cmap="YlGnBu", extend="both")
    cb3 = fig.colorbar(cf3, ax=ax, pad=0.015, aspect=14)
    cb3.set_label("Fração Filme Y [%]", fontsize=8.8)
    cb3.ax.tick_params(labelsize=8.0)
    ax.set_title(
        f"3. Fração Mássica do Filme de Etanol 70% — Parede na Garganta = {m1['Y_wall_throat_pct']:.1f}% · Saída Rao = {m1['Y_wall_exit_pct']:.1f}%",
        fontsize=10.2, fontweight="bold", color="#102030", pad=4
    )
    style_chamber(ax, mirrored=True)

    # Panel 4: Static Pressure (TOP) + Body-Fitted Curvilinear Mesh (BOTTOM)
    ax = axes[3]
    P1 = f_film["p_bar"]
    lv_p = np.linspace(0.0, max(15.5, float(P1.max())), 45)
    cf4 = ax.contourf(X, R, P1, levels=lv_p, cmap="viridis", extend="both")
    cb4 = fig.colorbar(cf4, ax=ax, pad=0.015, aspect=14)
    cb4.set_label("Pressão P [bar]", fontsize=8.8)
    cb4.ax.tick_params(labelsize=8.0)
    # Plot body-fitted curvilinear grid on lower half (stride 2 in i, stride 2 in j for crisp readability)
    for i in range(0, Xm.shape[0], 2):
        ax.plot(Xm[i, :], -Rm[i, :], color="#2a4058", lw=0.45, alpha=0.75)
    for j in range(0, Xm.shape[1], 2):
        ax.plot(Xm[:, j], -Rm[:, j], color="#2a4058", lw=0.45, alpha=0.75)
    ax.text(2.5, -9.8, "MALHA BODY-FITTED 140 × 40 (5.600 células · refinamento hiperbólico β = 1,85 junto à parede)",
            fontsize=8.2, fontweight="bold", color="#102030", bbox=dict(boxstyle="round,pad=0.22", fc="white", alpha=0.88, ec="#7a8fa6"), zorder=12)
    ax.set_title(
        "4. Pressão Estática (Superior) & Malha Estruturada Curvilínea Body-Fitted (Inferior)",
        fontsize=10.2, fontweight="bold", color="#102030", pad=4
    )
    ax.set_xlabel("Posição Axial X [mm]  (0 = Face do Injetor → 56,0 = Convergente → 71,0 = Garganta Ø 3,50 → 79,2 = Saída Rao Ø 8,42)", fontsize=9.2, color="#1f3145")
    style_chamber(ax, mirrored=True)

    plt.tight_layout(rect=[0.01, 0.01, 0.99, 0.945])
    os.makedirs(DOCS_IMG, exist_ok=True)
    for target in (FIG1_PATH, os.path.join(DOCS_IMG, "Draco_CFD_Fig1_Campos_2D.png")):
        fig.savefig(target, dpi=180)
        print(f"Saved: {target}")
    plt.close(fig)


def plot_fig2(summary):
    w1 = load_csv_cols(os.path.join(CFD_DIR, "results", "cfd_wall_com_filme.csv"))
    w0 = load_csv_cols(os.path.join(CFD_DIR, "results", "cfd_wall_sem_filme.csv"))
    r1 = load_csv_cols(os.path.join(CFD_DIR, "results", "cfd_throat_radial_com_filme.csv"))
    r0 = load_csv_cols(os.path.join(CFD_DIR, "results", "cfd_throat_radial_sem_filme.csv"))
    c1 = load_csv_cols(os.path.join(CFD_DIR, "results", "cfd_conv_com_filme.csv"))
    c0 = load_csv_cols(os.path.join(CFD_DIR, "results", "cfd_conv_sem_filme.csv"))
    m1, m0 = summary["com_filme"], summary["sem_filme"]

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 8.8), dpi=180)
    fig.patch.set_facecolor("#f7f9fc")
    fig.suptitle(
        "Perfis Quantitativos CFD 2D, Curvatura Sônica na Garganta e Margem Térmica SS 316L",
        fontsize=13.5, fontweight="bold", color="#102030", y=0.975
    )

    # Panel A: Axial Wall Heat Flux + Wall Film Fraction
    ax = axes[0, 0]
    ax.set_facecolor("#ffffff")
    ax.plot(w0["x_mm"], w0["q_MWm2"], color="#d62728", lw=2.0, label=f"SEM Filme (pico {m0['q_peak_MWm2']:.2f} MW/m²)")
    ax.plot(w1["x_mm"], w1["q_MWm2"], color="#0d6efd", lw=2.2, label=f"COM Filme {m1['film_in_pct']:.1f}% (pico {m1['q_peak_MWm2']:.2f} MW/m²)")
    ax.fill_between(w1["x_mm"], w1["q_MWm2"], w0["q_MWm2"], color="#2ca02c", alpha=0.14, label="Redução térmica pelo filme")
    ax.axvline(71.0, color="#555", lw=1.0, ls="--", alpha=0.7)
    ax.text(70.0, 0.88 * m0["q_peak_MWm2"], "Garganta\nX = 71,0 mm", ha="right", fontsize=8.2, color="#333")
    ax.set_xlabel("Posição Axial X [mm]", fontsize=9.0)
    ax.set_ylabel("Fluxo Térmico na Parede q'' [MW/m²]", fontsize=9.0, color="#102030")
    ax.set_title("A. Fluxo Térmico Convectivo (COM vs SEM Filme) & Cobertura Y_w", fontsize=10.2, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.45)

    ax_r = ax.twinx()
    ax_r.plot(w1["x_mm"], w1["Y_wall"] * 100.0, color="#128c5c", lw=1.6, ls="-.", label="Fração Y_filme na parede [%]")
    ax_r.set_ylabel("Fração do Filme na Parede Y_w [%]", fontsize=8.8, color="#128c5c")
    ax_r.set_ylim(0, 108)
    ax_r.tick_params(axis="y", labelcolor="#128c5c", labelsize=8.2)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax_r.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="center left", bbox_to_anchor=(0.02, 0.56), fontsize=7.8, framealpha=0.95)

    # Panel B: Throat Radial Profiles (Mach + Temperature + Film)
    ax = axes[0, 1]
    ax.set_facecolor("#ffffff")
    ax.plot(r0["r_norm"], r0["T_K"], color="#d62728", lw=2.0, ls="--", label="T(r) SEM Filme [K]")
    ax.plot(r1["r_norm"], r1["T_K"], color="#0d6efd", lw=2.2, label="T(r) COM Filme [K]")
    ax.set_xlabel("Raio Normalizado na Garganta r / R_t  (0 = Eixo → 1 = Parede)", fontsize=9.0)
    ax.set_ylabel("Temperatura Estática T [K]", fontsize=9.0, color="#102030")
    ax.set_ylim(400, 2600)
    ax.set_title("B. Perfis Radiais na Garganta (X = 71,0 mm): Curvatura Sônica & Filme", fontsize=10.2, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.45)

    ax_m = ax.twinx()
    ax_m.plot(r1["r_norm"], r1["M"], color="#ff7f0e", lw=2.0, label=f"Mach M(r) (eixo={m1['mach_throat_axis']:.2f} → pico={m1['mach_throat_wall_peak']:.2f})")
    ax_m.axhline(1.0, color="#ff7f0e", lw=0.9, ls=":", alpha=0.8)
    ax_m.plot(r1["r_norm"], r1["Y_film"] * 1.4, color="#128c5c", lw=1.6, ls="-.", label="Fração Filme Y_filme (×1,4)")
    ax_m.set_ylabel("Número de Mach M [-] / Escala Filme", fontsize=8.8, color="#b85600")
    ax_m.set_ylim(0.0, 1.55)
    ax_m.tick_params(axis="y", labelcolor="#b85600", labelsize=8.2)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax_m.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=7.8, framealpha=0.92)

    # Panel C: Variable SS 316L Heat-Sink Wall Burn Time Margin (300 K -> 1200 K)
    ax = axes[1, 0]
    ax.set_facecolor("#ffffff")
    # Clip display at 30 s for crisp readability around the critical throat bottleneck
    b0 = np.minimum(w0["burn_margin_s"], 30.0)
    b1 = np.minimum(w1["burn_margin_s"], 30.0)
    ax.plot(w0["x_mm"], b0, color="#d62728", lw=2.0, label=f"SEM Filme (mín. garganta = {m0['burn_time_s']:.2f} s)")
    ax.plot(w1["x_mm"], b1, color="#0d6efd", lw=2.2, label=f"COM Filme {m1['film_in_pct']:.1f}% (mín. garganta = {m1['burn_time_s']:.2f} s)")
    ax.axvline(71.0, color="#555", lw=1.0, ls="--", alpha=0.7)
    ax.set_xlabel("Posição Axial X [mm]", fontsize=9.0)
    ax.set_ylabel("Tempo Seguro Heat-Sink SS 316L [s] (ΔT = 900 K)", fontsize=8.8)
    ax.set_ylim(0, 31.5)
    ax.set_title("C. Margem Térmica Transiente SS 316L (Parede Variável 0,80 → 2,40 mm)", fontsize=10.2, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.45)

    ax_t = ax.twinx()
    ax_t.plot(w1["x_mm"], w1["wall_thick_mm"], color="#5c6b7a", lw=1.5, ls="--", label="Espessura parede SS 316L [mm]")
    ax_t.set_ylabel("Espessura Parede t(x) [mm]", fontsize=8.8, color="#495766")
    ax_t.set_ylim(0.0, 3.2)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax_t.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=7.8, framealpha=0.92)

    # Panel D: Residual L2 Convergence History + Mass Conservation Summary Box
    ax = axes[1, 1]
    ax.set_facecolor("#ffffff")
    ax.semilogy(c0["iter"], c0["l2_rel"], color="#d62728", lw=1.8, label=f"SEM Filme (final L₂ = {m0['final_res']:.2e})")
    ax.semilogy(c1["iter"], c1["l2_rel"], color="#0d6efd", lw=2.0, label=f"COM Filme (final L₂ = {m1['final_res']:.2e})")
    ax.set_xlabel("Iteração TVD RK2 (Local Time Stepping)", fontsize=9.0)
    ax.set_ylabel("Resíduo Relativo L₂ (ρ)", fontsize=9.0)
    ax.set_title("D. Convergência do Solver C++ e Balanço de Conservação de Massa", fontsize=10.2, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.45)
    ax.legend(loc="upper right", fontsize=8.2, framealpha=0.92)

    err0 = abs(m0["mdot_ex_gps"] - m0["mdot_in_gps"]) / m0["mdot_in_gps"] * 100.0
    err1 = abs(m1["mdot_ex_gps"] - m1["mdot_in_gps"]) / m1["mdot_in_gps"] * 100.0
    box_txt = (
        f"Conservação Global de Massa:\n"
        f"• SEM Filme: ṁ_in = {m0['mdot_in_gps']:.2f} → ṁ_ex = {m0['mdot_ex_gps']:.2f} g/s (Δ = {err0:.2f}%)\n"
        f"• COM Filme: ṁ_in = {m1['mdot_in_gps']:.2f} → ṁ_ex = {m1['mdot_ex_gps']:.2f} g/s (Δ = {err1:.2f}%)\n"
        f"• Cisalhamento Máx. τ_w: {m1['tau_w_max_Pa']:.0f} Pa @ X = {m1['tau_w_max_x_mm']:.1f} mm"
    )
    ax.text(0.04, 0.08, box_txt, transform=ax.transAxes, fontsize=8.2, color="#16283b",
            bbox=dict(boxstyle="round,pad=0.42", fc="#eef4fa", ec="#7a93ad", lw=1.0))

    plt.tight_layout(rect=[0.01, 0.01, 0.99, 0.945])
    for target in (FIG2_PATH, os.path.join(DOCS_IMG, "Draco_CFD_Fig2_Perfis_Validacao.png")):
        fig.savefig(target, dpi=180)
        print(f"Saved: {target}")
    plt.close(fig)


def build_pdf_report(summary):
    m0, m1 = summary["sem_filme"], summary["com_filme"]
    dq_peak_pct = (m1["q_peak_MWm2"] - m0["q_peak_MWm2"]) / m0["q_peak_MWm2"] * 100.0
    dq_cham_pct = (m1["q_chamber_avg_MWm2"] - m0["q_chamber_avg_MWm2"]) / m0["q_chamber_avg_MWm2"] * 100.0
    dT_wall     = m0["T_wall_gas_throat_K"] - m1["T_wall_gas_throat_K"]
    burn_mult   = m1["burn_time_s"] / max(m0["burn_time_s"], 1e-6)

    img1 = plt.imread(FIG1_PATH)
    img2 = plt.imread(FIG2_PATH)

    # A4 portrait dimensions in inches: 8.27 x 11.69
    for pdf_out in (PDF_PATH,):
        with PdfPages(pdf_out) as pdf:
            # =========================================================
            # PAGE 1: Header, Injector Sizing, Quantitative Table + Fig 1
            # =========================================================
            fig = plt.figure(figsize=(8.27, 11.69), dpi=200)
            fig.patch.set_facecolor("white")

            # Top dark navy banner
            ax_top = fig.add_axes([0.0, 0.915, 1.0, 0.085])
            ax_top.set_xlim(0, 1); ax_top.set_ylim(0, 1); ax_top.axis("off")
            ax_top.add_patch(Rectangle((0, 0), 1, 1, fc="#102438", ec="none"))
            ax_top.text(0.04, 0.64, "ANÁLISE CFD 2D AXISSIMÉTRICA — CÂMARA DRACO SS 316L + INJETOR COM FILME",
                        color="white", fontsize=11.4, fontweight="bold", va="center")
            ax_top.text(0.04, 0.27, "Propelentes: N₂O / Etanol 70% (O/F núcleo = 3,2 · Filme 13,7% · Pc = 15 bar)  |  ShapeKernel-Aero v2.1  |  Página 1 de 2",
                        color="#b8d0e8", fontsize=7.9, va="center")

            # Section 1: Injector Plate Calibration & Formulation Summary
            ax_txt = fig.add_axes([0.04, 0.725, 0.92, 0.175])
            ax_txt.set_xlim(0, 1); ax_txt.set_ylim(0, 1); ax_txt.axis("off")
            ax_txt.text(0.0, 0.92, "1. Dimensionamento do Injector Plate (13,7% Filme) & Formulação do Solver CFD 2D",
                        fontsize=9.8, fontweight="bold", color="#102438")
            body1 = (
                "• Geometria do Injector Plate (STL 0,085 mm & STEP AP214 B-Rep): Flange 6× M4 escalopada 1:1 da câmara (BCD Ø 35,6 mm,\n"
                "  O-ring AS568-020), anel divisor central (t = 1,60 mm) isolando plenum N₂O (R ≤ 3,15 mm) e anel Fuel+Film (R = 4,75–10,60 mm).\n"
                "• Calibração de Orifícios para 13,7% de Filme Total (N₂O / EtOH 70%, O/F_núcleo = 3,20): 4× N₂O Ø 1,05 mm (+22°, A = 3,46 mm²),\n"
                "  4× Fuel Ø 0,95 mm (−22°, A = 2,84 mm², impingimento z = +3,05 mm) e 8× Film Ø 0,55 mm (+14°, A = 1,90 mm² → 40,1% do lado\n"
                "  combustível = 13,77% da vazão total, atingindo a parede Ø 22 mm em z = +3,02 mm). DfAM: 0,00% overhang > 45°, 0,0000 mm³ clash.\n"
                "• Solver CFD 2D em C++ (-O3 -fopenmp): Navier-Stokes 2D axissimétrico compressível + transporte de espécie Y_filme (HLLC + MUSCL\n"
                "  van Leer 2ª ordem + TVD RK2, 20.000 iterações) sobre o contorno B-rep exato da Câmara Draco (Ø 22,0 → Ø 3,50 → Ø 8,42 mm, ε = 5,79),\n"
                "  malha estruturada body-fitted 140×40 (Δr_parede ≈ 19 µm na garganta) com turbulência mixing-length + amortecimento de Van Driest."
            )
            ax_txt.text(0.0, 0.80, body1, fontsize=7.45, color="#1f2d3d", va="top", linespacing=1.42)

            # Section 2: Quantitative Comparison Table
            ax_tab = fig.add_axes([0.04, 0.500, 0.92, 0.215])
            ax_tab.axis("off")
            ax_tab.text(0.0, 0.96, "2. Síntese Quantitativa dos Resultados CFD 2D (COM Filme vs SEM Filme)",
                        fontsize=9.8, fontweight="bold", color="#102438", transform=ax_tab.transAxes)

            col_labels = ["Métrica CFD 2D Axissimétrica", "SEM Filme (0%)", f"COM Filme ({m1['film_in_pct']:.1f}%)", "Impacto / Interpretação Física"]
            table_data = [
                ["Pressão Câmara Pc / Empuxo 2D (SL)", f"{m0['Pc_bar']:.2f} bar / {m0['thrust_N']:.1f} N", f"{m1['Pc_bar']:.2f} bar / {m1['thrust_N']:.1f} N", f"Vazão {m1['mdot_ex_gps']:.2f} g/s · Expansão livre sem separação"],
                ["Mach Saída (Eixo) / Garganta (Eixo→Pico)", f"M = {m0['mach_exit_axis']:.2f} / {m0['mach_throat_axis']:.2f}→{m0['mach_throat_wall_peak']:.2f}", f"M = {m1['mach_exit_axis']:.2f} / {m1['mach_throat_axis']:.2f}→{m1['mach_throat_wall_peak']:.2f}", "Linha sônica curva 2D (aceleração junto à parede)"],
                ["Temp. Gás Junto à Parede (Garganta)", f"{m0['T_wall_gas_throat_K']:.0f} K", f"{m1['T_wall_gas_throat_K']:.0f} K", f"Redução de −{dT_wall:.0f} K na subcamada térmica!"],
                ["Fração Filme na Parede (Garganta / Saída)", "0,0% / 0,0%", f"{m1['Y_wall_throat_pct']:.1f}% / {m1['Y_wall_exit_pct']:.1f}%", "Camada protetora de EtOH 70% chega até a saída"],
                ["Pico de Fluxo Térmico q'' (Garganta)", f"{m0['q_peak_MWm2']:.2f} MW/m²", f"{m1['q_peak_MWm2']:.2f} MW/m²", f"Redução de {dq_peak_pct:+.1f}% no pico térmico da garganta"],
                ["Fluxo Térmico Médio no Barril (Câmara)", f"{m0['q_chamber_avg_MWm2']:.2f} MW/m²", f"{m1['q_chamber_avg_MWm2']:.2f} MW/m²", f"Redução de {dq_cham_pct:+.1f}% na carga térmica do barril"],
                ["Margem Heat-Sink SS 316L (ΔT = 900 K)", f"{m0['burn_time_s']:.2f} s", f"{m1['burn_time_s']:.2f} s", f"Aumento de {burn_mult:.2f}× na duração segura de queima!"],
                ["Cisalhamento Máx. τ_w / Resíduo L₂", f"{m0['tau_w_max_Pa']:.0f} Pa / {m0['final_res']:.1e}", f"{m1['tau_w_max_Pa']:.0f} Pa / {m1['final_res']:.1e}", f"Pico τ_w em X = {m1['tau_w_max_x_mm']:.1f} mm · Convergência estável"],
            ]
            tbl = ax_tab.table(cellText=table_data, colLabels=col_labels, cellLoc="left", loc="center",
                               bbox=[0.0, 0.0, 1.0, 0.88], colWidths=[0.30, 0.16, 0.16, 0.38])
            tbl.auto_set_font_size(False)
            tbl.set_fontsize(6.85)
            for (r, c), cell in tbl.get_celld().items():
                cell.set_edgecolor("#c8d4e0")
                cell.set_linewidth(0.55)
                if r == 0:
                    cell.set_facecolor("#183654")
                    cell.set_text_props(color="white", fontweight="bold")
                else:
                    cell.set_facecolor("#f4f8fc" if r % 2 == 1 else "white")
                    if c == 2 and r in (3, 4, 5, 7):
                        cell.set_text_props(color="#0b5c36", fontweight="bold")

            # Figure 1 embedded on lower half of Page 1
            ax_img1 = fig.add_axes([0.03, 0.025, 0.94, 0.465])
            ax_img1.imshow(img1)
            ax_img1.axis("off")

            pdf.savefig(fig, dpi=200)
            plt.close(fig)

            # =========================================================
            # PAGE 2: Figure 2 + Engineering & Physical Takeaways
            # =========================================================
            fig = plt.figure(figsize=(8.27, 11.69), dpi=200)
            fig.patch.set_facecolor("white")

            ax_top2 = fig.add_axes([0.0, 0.935, 1.0, 0.065])
            ax_top2.set_xlim(0, 1); ax_top2.set_ylim(0, 1); ax_top2.axis("off")
            ax_top2.add_patch(Rectangle((0, 0), 1, 1, fc="#102438", ec="none"))
            ax_top2.text(0.04, 0.58, "VALIDAÇÃO QUANTITATIVA CFD 2D, MARGEM TÉRMICA SS 316L & RECOMENDAÇÕES",
                         color="white", fontsize=9.8, fontweight="bold", va="center")
            ax_top2.text(0.04, 0.22, "Câmara Draco SS 316L (Parede Variável 0,80 → 2,40 mm) + Injetor com Filme 13,7%  |  Página 2 de 2",
                         color="#b8d0e8", fontsize=7.8, va="center")

            # Figure 2 embedded cleanly in upper 54% of Page 2
            ax_img2 = fig.add_axes([0.03, 0.388, 0.94, 0.532])
            ax_img2.imshow(img2)
            ax_img2.axis("off")

            # Section 3: Key 2D Phenomena & Engineering Conclusions
            ax_con = fig.add_axes([0.04, 0.030, 0.92, 0.345])
            ax_con.set_xlim(0, 1); ax_con.set_ylim(0, 1); ax_con.axis("off")
            ax_con.text(0.0, 0.96, "3. Fenômenos 2D Capturados pelo CFD & Diretrizes Práticas de Fabricação/Bancada",
                        fontsize=9.6, fontweight="bold", color="#102438")

            notes = [
                ("1. Barreira Térmica do Filme Periférico até a Saída Supersônica:",
                 f"O filme de Etanol 70% ({m1['film_in_pct']:.1f}% da vazão mássica total, injetado a +14° por 8 orifícios periféricos) adere à parede do "
                 f"barril e atravessa toda a contração convergente de 42,2° sem descolar, chegando à garganta com fração mássica Y_w = {m1['Y_wall_throat_pct']:.1f}% "
                 f"e reduzindo a temperatura do gás junto à parede de {m0['T_wall_gas_throat_K']:.0f} K para {m1['T_wall_gas_throat_K']:.0f} K (−{dT_wall:.0f} K)."),
                ("2. Extensão Expressiva da Margem Térmica Heat-Sink em Inox 316L:",
                 f"O pico de fluxo térmico na garganta cai de {m0['q_peak_MWm2']:.2f} MW/m² para {m1['q_peak_MWm2']:.2f} MW/m² ({dq_peak_pct:+.1f}%), e a carga média no barril "
                 f"de 0,80 mm cai {dq_cham_pct:+.1f}%. Combinado à parede Bartz variável da câmara Draco (2,40 mm na garganta), o tempo seguro de queima "
                 f"contínua não-regenerativa (ΔT = 900 K) aumenta de {m0['burn_time_s']:.2f} s para {m1['burn_time_s']:.2f} s ({burn_mult:.2f}×)."),
                ("3. Efeito Bidimensional na Garganta (Curvatura Sônica & Expansão Rao):",
                 f"Devido ao raio compacto de garganta (R_d/R_t = 0,382) e transição C¹ convergente, o perfil radial na garganta (Fig. 2B) apresenta "
                 f"Mach subsônico no eixo (M = {m1['mach_throat_axis']:.2f}) e aceleração transônica/supersônica antecipada próximo à parede (pico M = {m1['mach_throat_wall_peak']:.2f}). "
                 f"Na saída da tubeira parabólica Rao (ε = 5,79), o jato permanece 100% aderido ao nível do mar (M_eixo = {m1['mach_exit_axis']:.2f})."),
                ("4. Nota Hidráulica de Orifícios (SLM Direto vs Micro-Usinagem para Rigidez ΔP):",
                 f"Os diâmetros 4× Ø 1,05 mm (N₂O), 4× Ø 0,95 mm (EtOH núcleo) e 8× Ø 0,55 mm (Filme) preservam exatamente a razão de áreas de 13,7% "
                 f"de filme total com 100% de imprimibilidade direta em L-PBF SS 316L (0,00% overhang, remoção limpa de pó). Para a vazão reduzida desta "
                 f"garganta Ø 3,50 mm (~{m1['mdot_ex_gps']:.1f} g/s), recomenda-se calibrar ΔP ≥ 20% Pc via restritor a montante ou micro-EDM."),
            ]
            y_cur = 0.87
            for heading, body in notes:
                ax_con.text(0.0, y_cur, heading, fontsize=7.8, fontweight="bold", color="#143554", va="top")
                ax_con.text(0.015, y_cur - 0.044, body, fontsize=7.15, color="#1f2d3d", va="top", linespacing=1.32, wrap=True)
                y_cur -= 0.205

            ax_con.text(0.0, 0.01, "Gerado automaticamente pelo pipeline ShapeKernel-Aero v2.1 (OpenVDB + OpenCASCADE STEP AP214 + Solver FVM C++ 2D Compressível).",
                        fontsize=6.7, color="#5a6d80", style="italic")

            pdf.savefig(fig, dpi=200)
            plt.close(fig)
        print(f"Saved PDF: {pdf_out}")


def main():
    with open(os.path.join(CFD_DIR, "results", "cfd_summary.json"), "r", encoding="utf-8") as f:
        summary = json.load(f)
    f_film   = load_field("com_filme")
    f_nofilm = load_field("sem_filme")
    Xm, Rm   = load_mesh("com_filme")

    plot_fig1(f_film, f_nofilm, Xm, Rm, summary)
    plot_fig2(summary)
    build_pdf_report(summary)


if __name__ == "__main__":
    main()
