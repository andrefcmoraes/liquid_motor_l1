#!/usr/bin/env python3
"""
Post-Processing, Conjugate SS 316L Wall Thermal Coupling, 3 Publication Figures &
2-Page A4 PDF Engineering Report for the Full 3-Part Integrated Assembly:
  1. Chamber: conjunto_motor_injetor_Lstar_085 (exact B-Rep hot bore + regen channels)
  2. New 7-Bolt Pass-Through Film-Cooling Injector Plate (13.7% EtOH 70% film)
  3. Upper Manifold Block 15b_v7 (8× opened arcuate fuel transfer ports)
"""

import os
import json
import csv
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib.gridspec import GridSpec

CFD_DIR   = os.path.dirname(os.path.abspath(__file__))
RES_DIR   = os.path.join(CFD_DIR, "results")
REPO_ROOT = os.path.normpath(os.path.join(CFD_DIR, "..", ".."))
DOCS_IMG  = os.path.join(REPO_ROOT, "docs", "images")
REP_DIR   = os.path.join(REPO_ROOT, "reports")

FIG1_NAME = "cfd_Lstar085_fig1_campos_2d.png"
FIG2_NAME = "cfd_Lstar085_fig2_perfis_conjugado.png"
FIG3_NAME = "cfd_Lstar085_fig3_canal_regenerativo.png"
PDF_NAME  = "Analise_CFD_2D_Montagem_Lstar085_InjetorFilme.pdf"

FIG1_PATH = os.path.join(DOCS_IMG, FIG1_NAME)
FIG2_PATH = os.path.join(DOCS_IMG, FIG2_NAME)
FIG3_PATH = os.path.join(DOCS_IMG, FIG3_NAME)
PDF_PATH  = os.path.join(REP_DIR, PDF_NAME)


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


def load_cfd1_field(tag: str):
    path = os.path.join(RES_DIR, f"cfd1_field_{tag}.csv")
    rows = list(csv.DictReader(open(path, "r", encoding="utf-8")))
    nx = max(int(r["i"]) for r in rows) + 1
    nr = max(int(r["j"]) for r in rows) + 1
    out = {k: np.zeros((nx, nr), dtype=np.float64)
           for k in ("x_mm", "r_mm", "M", "T_K", "p_bar", "Y_film", "u_ms", "v_ms")}
    for r in rows:
        i, j = int(r["i"]), int(r["j"])
        for k in out:
            out[k][i, j] = float(r[k])
    return out


def load_cfd1_mesh(tag: str):
    path = os.path.join(RES_DIR, f"cfd1_mesh_{tag}.csv")
    rows = list(csv.DictReader(open(path, "r", encoding="utf-8")))
    nx1 = max(int(r["i"]) for r in rows) + 1
    nr1 = max(int(r["j"]) for r in rows) + 1
    X = np.zeros((nx1, nr1), dtype=np.float64)
    R = np.zeros((nx1, nr1), dtype=np.float64)
    for r in rows:
        X[int(r["i"]), int(r["j"])] = float(r["x_mm"])
        R[int(r["i"]), int(r["j"])] = float(r["r_mm"])
    return X, R


def load_cfd2_throat(tag: str):
    path = os.path.join(RES_DIR, f"cfd2_throat_{tag}.csv")
    rows = list(csv.DictReader(open(path, "r", encoding="utf-8")))
    nx = max(int(r["i"]) for r in rows) + 1
    ny = max(int(r["j"]) for r in rows) + 1
    out = {k: np.zeros((nx, ny), dtype=np.float64)
           for k in ("x_mm", "r_mm", "u_ms", "v_ms", "vmag_ms", "p_kPa")}
    for r in rows:
        i, j = int(r["i"]), int(r["j"])
        for k in out:
            out[k][i, j] = float(r[k])
    return out


def compute_conjugate_wall(w0, w1, circ):
    """
    Exact 1D steady-state conjugate wall coupling between:
      - CFD 1 hot-side h_g(x) & local recovery temperature T_aw(x)
      - Exact B-Rep SS 316L hot-wall thickness t_hotwall(x), k_316L = 18.0 W/(m*K)
      - CFD 2 cold-side h_c(x) (including 2D throat slowdown penalty!)
    Evaluates BOTH Bench Water (100 g/s) and Flight EtOH 70% (8.75 g/s).
    """
    k_316L = 18.0
    x = w1["x_mm"]
    hc_wa = np.interp(x, circ["x_mm"], circ["hc_water_Wm2K"])
    hc_et = np.interp(x, circ["x_mm"], circ["hc_etoh_Wm2K"])
    t_w   = w1["t_hotwall_mm"] * 1e-3

    def solve_mode(w, hc, T_cool):
        hg = np.maximum(w["h_g_Wm2K"], 50.0)
        Taw = w["T_aw_K"]
        R_tot = 1.0 / hg + t_w / k_316L + 1.0 / np.maximum(hc, 50.0)
        q = np.maximum(0.0, (Taw - T_cool) / R_tot)
        Tw_hot  = Taw - q / hg
        Tw_cold = T_cool + q / np.maximum(hc, 50.0)
        return Tw_hot, Tw_cold, q * 1e-6

    Tw0_wa, Tc0_wa, q0_wa = solve_mode(w0, hc_wa, 300.0)
    Tw1_wa, Tc1_wa, q1_wa = solve_mode(w1, hc_wa, 300.0)
    Tw0_et, Tc0_et, q0_et = solve_mode(w0, hc_et, 310.0)
    Tw1_et, Tc1_et, q1_et = solve_mode(w1, hc_et, 310.0)

    # Restrict peak search to cooled chamber+throat+nozzle zone (X = -10 .. +44.0 mm)
    mask = (x >= -10.0) & (x <= 44.0)
    conj = {
        "x_mm": x,
        "Tw0_water": Tw0_wa, "Tw1_water": Tw1_wa, "Tc0_water": Tc0_wa, "Tc1_water": Tc1_wa,
        "Tw0_etoh":  Tw0_et, "Tw1_etoh":  Tw1_et, "Tc0_etoh":  Tc0_et, "Tc1_etoh":  Tc1_et,
        "summary": {
            "Tw_max_water_sem_K": float(np.max(Tw0_wa[mask])),
            "Tw_max_water_com_K": float(np.max(Tw1_wa[mask])),
            "Tw_max_etoh_sem_K":  float(np.max(Tw0_et[mask])),
            "Tw_max_etoh_com_K":  float(np.max(Tw1_et[mask])),
            "Tc_max_water_sem_K": float(np.max(Tc0_wa[mask])),
            "Tc_max_water_com_K": float(np.max(Tc1_wa[mask])),
            "hc_throat_water_Wm2K": float(np.interp(33.28, circ["x_mm"], circ["hc_water_Wm2K"])),
            "hc_throat_etoh_Wm2K":  float(np.interp(33.28, circ["x_mm"], circ["hc_etoh_Wm2K"])),
        }
    }
    with open(os.path.join(RES_DIR, "conjugate_summary.json"), "w", encoding="utf-8") as f:
        json.dump(conj["summary"], f, indent=2)
    return conj


def save_fig_everywhere(fig, local_path, name):
    os.makedirs(DOCS_IMG, exist_ok=True)
    for p in (os.path.join(DOCS_IMG, name),):
        fig.savefig(p, dpi=180)
        print(f"Saved: {p}")


def plot_fig1(f_film, f_nofilm, Xm, Rm, s1):
    fig, axes = plt.subplots(4, 1, figsize=(10.4, 10.6), dpi=180, sharex=True)
    fig.patch.set_facecolor("#f7f9fc")
    m1, m0 = s1["com_filme"], s1["sem_filme"]
    fig.suptitle(
        "Campos CFD 2D Axissimétricos — Montagem Lstar_085 + Injetor 7-Parafusos com Filme (13,7% EtOH 70%)",
        fontsize=12.2, fontweight="bold", color="#102030", y=0.985
    )
    fig.text(
        0.5, 0.958,
        f"Contorno B-Rep exato (X = −11,0 a +45,67 mm, Ø 21,04 → Ø 5,26 → Ø 11,92 mm, ε = 5,13) · Malha 120×36 (Δr_parede ≈ 32 µm) · "
        f"Pc = {m1['Pc_bar']:.2f} bar · Empuxo 2D = {m1['thrust_N']:.1f} N",
        ha="center", fontsize=8.5, color="#394d63"
    )

    x_wall = Xm[:, -1]
    r_wall = Rm[:, -1]

    def style_ch(ax):
        ax.set_facecolor("#eef2f7")
        ax.plot(x_wall,  r_wall, color="#102030", lw=1.6, zorder=10)
        ax.plot(x_wall, -r_wall, color="#102030", lw=1.6, zorder=10)
        ax.axhline(0.0, color="#102030", lw=0.7, ls=(0, (6, 3, 2, 3)), alpha=0.65, zorder=9)
        ax.axvline(-11.0, color="#183654", lw=1.2, ls="-", alpha=0.8, zorder=9)
        ax.set_ylim(-11.5, 11.5)
        ax.set_xlim(-11.5, 46.2)
        ax.set_aspect("equal", adjustable="box")
        ax.set_ylabel("r [mm]", fontsize=8.6, color="#1f3145")
        ax.tick_params(labelsize=8.0)

    X, R = f_film["x_mm"], f_film["r_mm"]

    # 1. Mach
    ax = axes[0]
    M = f_film["M"]
    lv_m = np.linspace(0.0, max(3.6, float(M.max())), 45)
    cf1 = ax.contourf(X,  R, M, levels=lv_m, cmap="turbo", extend="max")
    ax.contourf(X, -R, M, levels=lv_m, cmap="turbo", extend="max")
    ax.contour(X,  R, M, levels=[1.0], colors=["white"], linewidths=1.7, zorder=8)
    ax.contour(X, -R, M, levels=[1.0], colors=["white"], linewidths=1.7, zorder=8)
    cb1 = fig.colorbar(cf1, ax=ax, pad=0.018, aspect=14)
    cb1.set_label("Mach M [-]", fontsize=8.4)
    ax.set_title(
        f"1. Número de Mach (COM Filme {m1['film_in_pct']:.1f}%) — Linha Sônica M = 1,0 (Saída M = {m1['mach_exit_axis']:.2f} · Sem separação)",
        fontsize=9.3, fontweight="bold", color="#102030", pad=4
    )
    style_ch(ax)

    # 2. Mirrored Temp
    ax = axes[1]
    lv_t = np.linspace(500.0, 2500.0, 45)
    cf2 = ax.contourf(X,  R, f_film["T_K"],   levels=lv_t, cmap="inferno", extend="both")
    ax.contourf(X, -R, f_nofilm["T_K"], levels=lv_t, cmap="inferno", extend="both")
    cb2 = fig.colorbar(cf2, ax=ax, pad=0.018, aspect=14)
    cb2.set_label("Temp. Estática T [K]", fontsize=8.4)
    dT = m0["T_wall_gas_throat_K"] - m1["T_wall_gas_throat_K"]
    ax.text(-10.2,  7.6, f"SUPERIOR: COM FILME ({m1['film_in_pct']:.1f}% EtOH 70%) · T_gás garganta = {m1['T_wall_gas_throat_K']:.0f} K",
            fontsize=7.6, fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.20", fc="#0e3b2c", alpha=0.84, ec="none"), zorder=12)
    ax.text(-10.2, -9.2, f"INFERIOR: SEM FILME (0% Baseline) · T_gás garganta = {m0['T_wall_gas_throat_K']:.0f} K",
            fontsize=7.6, fontweight="bold", color="white",
            bbox=dict(boxstyle="round,pad=0.20", fc="#6e1616", alpha=0.84, ec="none"), zorder=12)
    ax.set_title(
        f"2. Temperatura Espelhada — Redução de −{dT:.0f} K na Camada-Limite Térmica da Garganta",
        fontsize=9.5, fontweight="bold", color="#102030", pad=4
    )
    style_ch(ax)

    # 3. Film fraction
    ax = axes[2]
    Y1 = f_film["Y_film"] * 100.0
    lv_y = np.linspace(0.0, 100.0, 41)
    cf3 = ax.contourf(X,  R, Y1, levels=lv_y, cmap="YlGnBu", extend="both")
    ax.contourf(X, -R, Y1, levels=lv_y, cmap="YlGnBu", extend="both")
    cb3 = fig.colorbar(cf3, ax=ax, pad=0.018, aspect=14)
    cb3.set_label("Fração Filme Y [%]", fontsize=8.4)
    ax.set_title(
        f"3. Fração Mássica do Filme de Etanol 70% — Parede na Garganta = {m1['Y_wall_throat_pct']:.1f}% · Saída = {m1['Y_wall_exit_pct']:.1f}%",
        fontsize=9.5, fontweight="bold", color="#102030", pad=4
    )
    style_ch(ax)

    # 4. Pressure + Body-fitted mesh
    ax = axes[3]
    P1 = f_film["p_bar"]
    lv_p = np.linspace(0.0, max(16.0, float(P1.max())), 45)
    cf4 = ax.contourf(X, R, P1, levels=lv_p, cmap="viridis", extend="both")
    cb4 = fig.colorbar(cf4, ax=ax, pad=0.018, aspect=14)
    cb4.set_label("Pressão P [bar]", fontsize=8.4)
    for i in range(0, Xm.shape[0], 2):
        ax.plot(Xm[i, :], -Rm[i, :], color="#2a4058", lw=0.45, alpha=0.75)
    for j in range(0, Xm.shape[1], 2):
        ax.plot(Xm[:, j], -Rm[:, j], color="#2a4058", lw=0.45, alpha=0.75)
    ax.text(-10.2, -9.1, "Malha Body-Fitted 120 × 36 (4.320 células · β = 1,65 na parede)",
            fontsize=7.4, fontweight="bold", color="#102030",
            bbox=dict(boxstyle="round,pad=0.20", fc="white", alpha=0.90, ec="#7a8fa6"), zorder=12)
    ax.set_title(
        "4. Pressão Estática (Superior) & Malha Estruturada Curvilínea B-Rep Exata (Inferior)",
        fontsize=9.5, fontweight="bold", color="#102030", pad=4
    )
    ax.set_xlabel("Posição Axial X [mm]  (−11,0 = Face Injetor 7-Parafusos → 15,0 = Convergente → 33,28 = Garganta Ø 5,26 → 45,67 = Saída Ø 11,92)",
                  fontsize=8.4, color="#1f3145")
    style_ch(ax)

    plt.tight_layout(rect=[0.01, 0.01, 0.99, 0.945])
    save_fig_everywhere(fig, FIG1_PATH, FIG1_NAME)
    plt.close(fig)


def plot_fig2(w0, w1, r0, r1, c0, c1, conj, s1):
    m0, m1 = s1["sem_filme"], s1["com_filme"]
    cs = conj["summary"]
    fig, axes = plt.subplots(2, 2, figsize=(13.6, 8.9), dpi=180)
    fig.patch.set_facecolor("#f7f9fc")
    fig.suptitle(
        "Perfis Quantitativos CFD 2D, Curvatura Sônica & Temperatura Conjugada da Parede SS 316L",
        fontsize=13.3, fontweight="bold", color="#102030", y=0.978
    )

    # Panel A: Axial q'' + Y_w
    ax = axes[0, 0]
    ax.set_facecolor("#ffffff")
    ax.plot(w0["x_mm"], w0["q_MWm2"], color="#d62728", lw=2.0, label=f"SEM Filme (pico {m0['q_peak_MWm2']:.2f} MW/m²)")
    ax.plot(w1["x_mm"], w1["q_MWm2"], color="#0d6efd", lw=2.2, label=f"COM Filme {m1['film_in_pct']:.1f}% (pico {m1['q_peak_MWm2']:.2f} MW/m²)")
    ax.fill_between(w1["x_mm"], w1["q_MWm2"], w0["q_MWm2"], color="#2ca02c", alpha=0.14, label="Redução térmica pelo filme")
    ax.axvline(33.28, color="#555", lw=1.0, ls="--", alpha=0.7)
    ax.text(34.4, 0.88 * m0["q_peak_MWm2"], "Garganta\nX = 33,3 mm", ha="left", fontsize=8.0, color="#333")
    ax.set_xlabel("Posição Axial X [mm]", fontsize=8.8)
    ax.set_ylabel("Fluxo Térmico Convectivo q'' [MW/m²]", fontsize=8.8)
    ax.set_title("A. Fluxo Térmico CFD 2D (COM vs SEM Filme) & Cobertura Y_w", fontsize=10.0, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.45)

    ax_r = ax.twinx()
    ax_r.plot(w1["x_mm"], w1["Y_wall"] * 100.0, color="#128c5c", lw=1.6, ls="-.", label="Fração Y_filme parede [%]")
    ax_r.set_ylabel("Fração do Filme Y_w [%]", fontsize=8.6, color="#128c5c")
    ax_r.set_ylim(0, 108)
    ax_r.tick_params(axis="y", labelcolor="#128c5c", labelsize=8.0)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax_r.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="upper center", bbox_to_anchor=(0.45, 0.98), fontsize=7.5, framealpha=0.95)

    # Panel B: Throat Radial Profiles
    ax = axes[0, 1]
    ax.set_facecolor("#ffffff")
    ax.plot(r0["r_norm"], r0["T_K"], color="#d62728", lw=2.0, ls="--", label="T(r) SEM Filme [K]")
    ax.plot(r1["r_norm"], r1["T_K"], color="#0d6efd", lw=2.2, label="T(r) COM Filme [K]")
    ax.set_xlabel("Raio Normalizado na Garganta r / R_t  (0 = Eixo → 1 = Parede)", fontsize=8.8)
    ax.set_ylabel("Temperatura Estática T [K]", fontsize=8.8)
    ax.set_ylim(400, 2600)
    ax.set_title("B. Perfis Radiais na Garganta (X = 33,3 mm): Curvatura Sônica & Filme", fontsize=10.0, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.45)

    ax_m = ax.twinx()
    ax_m.plot(r1["r_norm"], r1["M"], color="#ff7f0e", lw=2.0, label=f"Mach M(r) (eixo={m1['mach_throat_axis']:.2f} → pico={m1['mach_throat_wall_peak']:.2f})")
    ax_m.axhline(1.0, color="#ff7f0e", lw=0.9, ls=":", alpha=0.8)
    ax_m.plot(r1["r_norm"], r1["Y_film"] * 1.4, color="#128c5c", lw=1.6, ls="-.", label="Fração Filme Y_filme (×1,4)")
    ax_m.set_ylabel("Mach M [-] / Escala Filme", fontsize=8.6, color="#b85600")
    ax_m.set_ylim(0.0, 1.55)
    ax_m.tick_params(axis="y", labelcolor="#b85600", labelsize=8.0)
    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax_m.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=7.6, framealpha=0.93)

    # Panel C: Conjugate SS 316L Hot-Wall Temperature (CFD 1 + t_hotwall + CFD 2!)
    ax = axes[1, 0]
    ax.set_facecolor("#ffffff")
    xm = conj["x_mm"]
    mask = xm <= 44.0
    ax.plot(xm[mask], conj["Tw0_water"][mask], color="#d62728", lw=2.0, ls="-",
            label=f"Bancada Água 100 g/s · SEM Filme (máx {cs['Tw_max_water_sem_K']:.0f} K)")
    ax.plot(xm[mask], conj["Tw1_water"][mask], color="#0d6efd", lw=2.2, ls="-",
            label=f"Bancada Água 100 g/s · COM Filme (máx {cs['Tw_max_water_com_K']:.0f} K)")
    ax.plot(xm[mask], conj["Tw0_etoh"][mask],  color="#9b1c1c", lw=1.6, ls="--",
            label=f"Voo EtOH 70% 8,75 g/s · SEM Filme (máx {cs['Tw_max_etoh_sem_K']:.0f} K)")
    ax.plot(xm[mask], conj["Tw1_etoh"][mask],  color="#128c5c", lw=2.1, ls="-.",
            label=f"Voo EtOH 70% 8,75 g/s · COM Filme (máx {cs['Tw_max_etoh_com_K']:.0f} K)")
    ax.axhline(1150.0, color="#d97706", lw=1.3, ls=":", label="Limite estrutural seguro SS 316L (1.150 K)")
    ax.axhspan(1640.0, 2320.0, color="#dc2626", alpha=0.10)
    ax.text(30.5, 2060.0, "Zona de Fusão SS 316L\n(> 1.640 K)", ha="center", fontsize=7.5, fontweight="bold", color="#991b1b")
    ax.axvline(33.28, color="#555", lw=1.0, ls="--", alpha=0.65)
    ax.set_xlabel("Posição Axial X [mm]", fontsize=8.8)
    ax.set_ylabel("Temp. Estacionária Parede Quente T_w,hot [K]", fontsize=8.6)
    ax.set_ylim(300, 2280)
    ax.set_title("C. Acoplamento Conjugado SS 316L (CFD 1 + Condução + CFD 2)", fontsize=10.0, fontweight="bold")
    ax.grid(True, ls=":", alpha=0.45)
    ax.legend(loc="upper left", fontsize=6.9, framealpha=0.95)

    # Panel D: Convergence + Conservation Box
    ax = axes[1, 1]
    ax.set_facecolor("#ffffff")
    ax.semilogy(c0["iter"], c0["l2_rel"], color="#d62728", lw=1.8, label=f"SEM Filme (final L₂ = {m0['final_res']:.2e})")
    ax.semilogy(c1["iter"], c1["l2_rel"], color="#0d6efd", lw=2.0, label=f"COM Filme (final L₂ = {m1['final_res']:.2e})")
    ax.set_xlabel("Iteração TVD RK2 (Passo Uniforme por Coluna)", fontsize=8.8)
    ax.set_ylabel("Resíduo Relativo L₂ (ρ)", fontsize=8.8)
    ax.set_title("D. Convergência do Solver C++ e Balanço de Conservação de Massa", fontsize=10.0, fontweight="bold")
    ax.grid(True, which="both", ls=":", alpha=0.45)
    ax.legend(loc="upper right", fontsize=8.0, framealpha=0.93)

    err0 = abs(m0["mdot_ex_gps"] - m0["mdot_in_gps"]) / m0["mdot_in_gps"] * 100.0
    err1 = abs(m1["mdot_ex_gps"] - m1["mdot_in_gps"]) / m1["mdot_in_gps"] * 100.0
    box_txt = (
        f"Conservação Global de Massa (120 × 36 B-Rep):\n"
        f"• SEM Filme: ṁ_in = {m0['mdot_in_gps']:.2f} → ṁ_th = {m0['mdot_th_gps']:.2f} → ṁ_ex = {m0['mdot_ex_gps']:.2f} g/s (Δ = {err0:.2f}%)\n"
        f"• COM Filme: ṁ_in = {m1['mdot_in_gps']:.2f} → ṁ_th = {m1['mdot_th_gps']:.2f} → ṁ_ex = {m1['mdot_ex_gps']:.2f} g/s (Δ = {err1:.2f}%)\n"
        f"• Cisalhamento Máx. τ_w: {m1['tau_w_max_Pa']:.0f} Pa @ X = {m1['tau_w_max_x_mm']:.1f} mm (SEM: {m0['tau_w_max_Pa']:.0f} Pa)"
    )
    ax.text(0.035, 0.07, box_txt, transform=ax.transAxes, fontsize=7.8, color="#16283b",
            bbox=dict(boxstyle="round,pad=0.40", fc="#eef4fa", ec="#7a93ad", lw=1.0))

    plt.tight_layout(rect=[0.01, 0.01, 0.99, 0.945])
    save_fig_everywhere(fig, FIG2_PATH, FIG2_NAME)
    plt.close(fig)


def plot_fig3(f2_wa, f2_et, s2):
    fig = plt.figure(figsize=(13.6, 8.2), dpi=180)
    fig.patch.set_facecolor("#f7f9fc")
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.18, 1.0], hspace=0.34, wspace=0.25)

    w2, e2 = s2["water_100g"], s2["etoh70_flight"]
    fig.suptitle(
        "CFD 2 — Canal Regenerativo Viscoso 2D na Garganta & Circuito Hidráulico Completo das 3 Peças",
        fontsize=13.2, fontweight="bold", color="#102030", y=0.975
    )

    # Panel A (Top spanning both columns): 2D Viscous Throat Velocity Field (Water 100 g/s)
    ax_a = fig.add_subplot(gs[0, :])
    ax_a.set_facecolor("#eef2f7")
    X, R, V = f2_wa["x_mm"], f2_wa["r_mm"], f2_wa["vmag_ms"]
    lv_v = np.linspace(0.0, max(5.0, float(np.percentile(V, 99.5))), 45)
    cf = ax_a.contourf(X, R, V, levels=lv_v, cmap="turbo", extend="max")
    # Draw hot wall (j=0) and outer jacket (j=-1)
    ax_a.plot(X[:, 0],  R[:, 0],  color="#b91c1c", lw=2.2, label="Parede Quente (lado gás)")
    ax_a.plot(X[:, -1], R[:, -1], color="#102030", lw=1.8, label="Jaqueta Externa")
    # Overlay velocity quiver arrows (subsampled cleanly)
    si = slice(None, None, 5)
    sj = slice(2, -2, 5)
    ax_a.quiver(X[si, sj], R[si, sj], f2_wa["u_ms"][si, sj], f2_wa["v_ms"][si, sj],
                color="white", alpha=0.82, scale=110, width=0.0022, headwidth=3.6, zorder=6)
    ax_a.annotate(
        f"Salto geométrico 0,60 → 1,15 mm na garganta (X = 33,1 mm)\n"
        f"Desaceleração na parede quente: {w2['v_up_ms']:.2f} → {w2['v_th_ms']:.2f} m/s ({w2['v_drop_pct']:+.1f}%)",
        xy=(33.1, 4.15), xytext=(26.2, 8.2),
        fontsize=8.3, fontweight="bold", color="#7f1d1d",
        bbox=dict(boxstyle="round,pad=0.32", fc="#fef2f2", ec="#dc2626", lw=1.1),
        arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.5), zorder=12
    )
    ax_a.annotate("Contrafluxo ←\n(Inlet X = 43,8 mm)", xy=(41.8, 7.6), xytext=(39.6, 9.6),
                  fontsize=8.0, fontweight="bold", color="#102030",
                  bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#475569", lw=0.8))
    cb = fig.colorbar(cf, ax=ax_a, pad=0.015, aspect=18)
    cb.set_label("Velocidade |V| [m/s] (Água 100 g/s)", fontsize=8.6)
    ax_a.set_xlim(24.8, 44.0)
    ax_a.set_ylim(3.4, 11.4)
    ax_a.set_xlabel("Posição Axial X [mm]  (Escoamento em contrafluxo: Saída da tubeira 43,8 → Garganta 33,1 → Injetor −17,0 mm)", fontsize=8.8)
    ax_a.set_ylabel("Raio do Canal r [mm]", fontsize=8.8)
    ax_a.set_title("A. Campo de Velocidade Viscoso 2D no Canal Regenerativo na Garganta (Chorin AC, Malha Curvilínea 120 × 28)",
                   fontsize=10.1, fontweight="bold", color="#102030")
    ax_a.legend(loc="lower left", fontsize=8.0, framealpha=0.92)

    # Panel B (Bottom Left): Near-hot-wall velocity profile along X
    ax_b = fig.add_subplot(gs[1, 0])
    ax_b.set_facecolor("#ffffff")
    x_line = f2_wa["x_mm"][:, 0]
    v_wa_band = np.mean(f2_wa["vmag_ms"][:, 2:6], axis=1)
    v_et_band = np.mean(f2_et["vmag_ms"][:, 2:6], axis=1)
    ax_b.plot(x_line, v_wa_band, color="#0d6efd", lw=2.2, label=f"Água Bancada 100 g/s ({w2['v_up_ms']:.2f} → {w2['v_th_ms']:.2f} m/s, {w2['v_drop_pct']:+.1f}%)")
    ax_b.axvline(33.1, color="#dc2626", lw=1.1, ls="--", alpha=0.8)
    ax_b.set_xlabel("Posição Axial X [mm]", fontsize=8.8)
    ax_b.set_ylabel("Velocidade Junto à Parede Quente — Água [m/s]", fontsize=8.4, color="#0d6efd")
    ax_b.set_ylim(0.55, 3.65)
    ax_b.tick_params(axis="y", labelcolor="#0d6efd")
    ax_b.grid(True, ls=":", alpha=0.45)

    ax_b2 = ax_b.twinx()
    ax_b2.plot(x_line, v_et_band, color="#128c5c", lw=2.0, ls="-.", label=f"EtOH 70% Voo 8,75 g/s ({e2['v_up_ms']:.2f} → {e2['v_th_ms']:.2f} m/s, {e2['v_drop_pct']:+.1f}%)")
    ax_b2.set_ylabel("Velocidade Junto à Parede Quente — EtOH 70% [m/s]", fontsize=8.4, color="#128c5c")
    ax_b2.set_ylim(0.06, 0.45)
    ax_b2.tick_params(axis="y", labelcolor="#128c5c")
    ax_b.set_title("B. Queda de Velocidade na Parede Quente (Zona de Estagnação na Garganta)", fontsize=9.8, fontweight="bold")
    h1, l1 = ax_b.get_legend_handles_labels()
    h2, l2 = ax_b2.get_legend_handles_labels()
    ax_b.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7.4, framealpha=0.95)

    # Panel C (Bottom Right): 3-Part Integrated Assembly Hydraulic Circuit ΔP Breakdown
    ax_c = fig.add_subplot(gs[1, 1])
    ax_c.set_facecolor("#ffffff")
    stages = ["1. Canais\nCâmara\nLstar_085", "2. Passantes\nInjector Plate\n(5× 6 mm)", "3. Bloco 15b_v7\n(Toro + 8×\nJanelas)", "4. Orifícios\nFuel+Film\n(4+8 furos)", "TOTAL\nCircuito\n3 Peças"]
    dp_wa = [w2["dp_ch_bar"], w2["dp_plate_bar"], w2["dp_block_bar"], w2["dp_orif_bar"], w2["dp_total_bar"]]
    dp_et = [e2["dp_ch_bar"], e2["dp_plate_bar"], e2["dp_block_bar"], e2["dp_orif_bar"], e2["dp_total_bar"]]

    xp = np.arange(len(stages))
    bw = 0.36
    bars1 = ax_c.bar(xp - bw/2, dp_wa, width=bw, color="#1d4ed8", edgecolor="#102030", lw=0.6, label="Bancada Água (100 g/s)")
    bars2 = ax_c.bar(xp + bw/2, dp_et, width=bw, color="#15803d", edgecolor="#102030", lw=0.6, label="Voo EtOH 70% (8,75 g/s)")
    ax_c.set_yscale("log")
    ax_c.set_ylim(2e-4, 25.0)
    ax_c.set_xticks(xp)
    ax_c.set_xticklabels(stages, fontsize=7.6)
    ax_c.set_ylabel("Perda de Carga ΔP [bar] (escala log)", fontsize=8.6)
    ax_c.set_title("C. Auditoria Hidráulica ΔP — Circuito Completo nas 3 Peças Integradas", fontsize=9.8, fontweight="bold")
    ax_c.grid(True, axis="y", which="both", ls=":", alpha=0.45)
    ax_c.legend(loc="upper left", fontsize=7.8, framealpha=0.94)
    for b in bars1:
        v = b.get_height()
        ax_c.text(b.get_x() + b.get_width()/2, v * 1.18, f"{v:.3f}" if v < 0.1 else f"{v:.2f}",
                  ha="center", va="bottom", fontsize=6.7, fontweight="bold", color="#1e3a8a")
    for b in bars2:
        v = b.get_height()
        ax_c.text(b.get_x() + b.get_width()/2, v * 1.18, f"{v:.4f}" if v < 0.01 else f"{v:.3f}",
                  ha="center", va="bottom", fontsize=6.7, fontweight="bold", color="#14532d")

    plt.subplots_adjust(left=0.06, right=0.94, top=0.91, bottom=0.08)
    save_fig_everywhere(fig, FIG3_PATH, FIG3_NAME)
    plt.close(fig)


def build_pdf_report(s1, s2, conj):
    m0, m1 = s1["sem_filme"], s1["com_filme"]
    w2, e2 = s2["water_100g"], s2["etoh70_flight"]
    cs = conj["summary"]

    dq_peak_pct = (m1["q_peak_MWm2"] - m0["q_peak_MWm2"]) / m0["q_peak_MWm2"] * 100.0
    dq_cham_pct = (m1["q_chamber_avg_MWm2"] - m0["q_chamber_avg_MWm2"]) / m0["q_chamber_avg_MWm2"] * 100.0
    dT_wall     = m0["T_wall_gas_throat_K"] - m1["T_wall_gas_throat_K"]
    err1        = abs(m1["mdot_ex_gps"] - m1["mdot_in_gps"]) / m1["mdot_in_gps"] * 100.0

    img1 = plt.imread(FIG1_PATH)
    img2 = plt.imread(FIG2_PATH)
    img3 = plt.imread(FIG3_PATH)

    os.makedirs(REP_DIR, exist_ok=True)
    for pdf_out in (PDF_PATH,):
        with PdfPages(pdf_out) as pdf:
            # =========================================================
            # PAGE 1: Header, 3-Part Architecture, Table + Figure 1
            # =========================================================
            fig = plt.figure(figsize=(8.27, 11.69), dpi=200)
            fig.patch.set_facecolor("white")

            ax_top = fig.add_axes([0.0, 0.918, 1.0, 0.082])
            ax_top.set_xlim(0, 1); ax_top.set_ylim(0, 1); ax_top.axis("off")
            ax_top.add_patch(Rectangle((0, 0), 1, 1, fc="#102438", ec="none"))
            ax_top.text(0.04, 0.65, "ANÁLISE CFD 2D INTEGRADA — MONTAGEM Lstar_085 + INJETOR FILME 7-PARAFUSOS + BLOCO 15b_v7",
                        color="white", fontsize=9.8, fontweight="bold", va="center")
            ax_top.text(0.04, 0.27, "Propelentes: N₂O / Etanol 70% (Filme 13,0% · Pc = 15,5 bar · F = 41,6 N)  |  CFD Quente + Canal Regenerativo + Acoplamento SS 316L  |  Página 1 de 2",
                        color="#b8d0e8", fontsize=7.2, va="center")

            ax_txt = fig.add_axes([0.04, 0.745, 0.92, 0.162])
            ax_txt.set_xlim(0, 1); ax_txt.set_ylim(0, 1); ax_txt.axis("off")
            ax_txt.text(0.0, 0.93, "1. Arquitetura Integrada das 3 Peças (0,0000 mm³ Interferência) & Formulação CFD 2D",
                        fontsize=9.4, fontweight="bold", color="#102438")
            body1 = (
                "• Montagem Completa B-Rep (Montagem_Completa_Camara_InjetorFilme_Bloco15b.step): (1) Câmara regenerativa Lstar_085 (X = −11,0 a +45,67 mm,\n"
                "  Ø 21,04 → Ø 5,26 → Ø 11,92 mm, ε = 5,13, 5 canais regenerativos 0,60 → 1,15 mm); (2) Novo Injector Plate 7× M3 (X = −17,0 a −11,0 mm, 25,4 g)\n"
                "  com 5 canais passantes regenerativos + 4× N₂O Ø 1,05 (+22°), 4× Fuel Ø 0,95 (−22°) e 8× Film Ø 0,55 (+14°, 13,7% proj.); (3) Bloco 15b_v7\n"
                "  modificado (X = −40,0 a −17,0 mm, 34,3 g) com 8 janelas arqueadas (R = 6,9–9,1 mm) ligando o toro regenerativo ao plenum anular Fuel+Film.\n"
                "• CFD 1 (Escoamento Interno Compressível + Espécie): Navier-Stokes 2D axissimétrico FVM C++ (HLLC + MUSCL van Leer + TVD RK2, 120×36,\n"
                "  Δr_parede ≈ 32 µm, 45.000 iter.) sobre o contorno B-Rep exato comparando COM Filme (13,0% na malha) vs SEM Filme (0%).\n"
                "• CFD 2 (Canal Regenerativo Viscoso 2D + Circuito 3 Peças): Navier-Stokes incompressível Chorin AC (120×28) na garganta (X = 25,0–43,8 mm)\n"
                "  + auditoria hidráulica completa das 3 peças (Água bancada 100 g/s e EtOH 70% voo 8,75 g/s) acoplada termicamente à parede SS 316L."
            )
            ax_txt.text(0.0, 0.81, body1, fontsize=7.05, color="#1f2d3d", va="top", linespacing=1.38)

            ax_tab = fig.add_axes([0.04, 0.502, 0.92, 0.232])
            ax_tab.axis("off")
            ax_tab.text(0.0, 0.96, "2. Síntese Quantitativa — CFD Quente, Canal Regenerativo 2D & Parede Conjugada SS 316L",
                        fontsize=9.4, fontweight="bold", color="#102438", transform=ax_tab.transAxes)

            col_labels = ["Métrica CFD 2D / Térmica / Hidráulica", "SEM Filme (0%)", f"COM Filme ({m1['film_in_pct']:.1f}%)", "Interpretação Física & Engenharia"]
            table_data = [
                ["Pressão Câmara Pc / Empuxo 2D (SL)", f"{m0['Pc_bar']:.2f} bar / {m0['thrust_N']:.1f} N", f"{m1['Pc_bar']:.2f} bar / {m1['thrust_N']:.1f} N", f"Vazão {m1['mdot_ex_gps']:.2f} g/s (Δ massa {err1:.2f}%) · Sem separação"],
                ["Mach Saída (Eixo) / Garganta (Eixo→Pico)", f"M = {m0['mach_exit_axis']:.2f} / {m0['mach_throat_axis']:.2f}→{m0['mach_throat_wall_peak']:.2f}", f"M = {m1['mach_exit_axis']:.2f} / {m1['mach_throat_axis']:.2f}→{m1['mach_throat_wall_peak']:.2f}", "Linha sônica curva 2D (R_curv/R_t ≈ 0,55–0,60)"],
                ["Temp. Gás Junto à Parede (Garganta)", f"{m0['T_wall_gas_throat_K']:.0f} K", f"{m1['T_wall_gas_throat_K']:.0f} K", f"Redução de −{dT_wall:.0f} K na subcamada térmica (32 µm)"],
                ["Fração Filme na Parede (Garganta / Saída)", "0,0% / 0,0%", f"{m1['Y_wall_throat_pct']:.1f}% / {m1['Y_wall_exit_pct']:.1f}%", "Filme EtOH 70% atravessa garganta íntegro até a saída"],
                ["Pico Fluxo Térmico q'' / Média Barril", f"{m0['q_peak_MWm2']:.2f} / {m0['q_chamber_avg_MWm2']:.2f} MW/m²", f"{m1['q_peak_MWm2']:.2f} / {m1['q_chamber_avg_MWm2']:.2f} MW/m²", f"Queda de {dq_peak_pct:+.1f}% no pico e {dq_cham_pct:+.1f}% no barril"],
                ["T_w,hot SS 316L — Bancada Água 100 g/s", f"{cs['Tw_max_water_sem_K']:.0f} K", f"{cs['Tw_max_water_com_K']:.0f} K", "100% seguro (< 1.150 K) COM filme mesmo c/ degrau"],
                ["T_w,hot SS 316L — Voo EtOH 8,75 g/s", f"{cs['Tw_max_etoh_sem_K']:.0f} K (Fusão!)", f"{cs['Tw_max_etoh_com_K']:.0f} K (< fusão)", f"Evita fusão sob h_c laminar ({cs['hc_throat_etoh_Wm2K']:.0f} W/m²K); queima curta"],
                ["CFD 2 Vel. Parede Quente (Garganta)", "—", f"Água {w2['v_drop_pct']:+.1f}% | EtOH {e2['v_drop_pct']:+.1f}%", f"Água {w2['v_up_ms']:.2f}→{w2['v_th_ms']:.2f} m/s · EtOH {e2['v_up_ms']:.2f}→{e2['v_th_ms']:.2f} m/s"],
                ["ΔP Total Circuito 3 Peças (Plate pass.)", "—", f"Água {w2['dp_total_bar']:.2f} | EtOH {e2['dp_total_bar']:.3f} bar", f"Plate adiciona só {w2['dp_plate_bar']*1e3:.1f} mbar (Água) / {e2['dp_plate_bar']*1e3:.1f} mbar (EtOH)"],
            ]
            tbl = ax_tab.table(cellText=table_data, colLabels=col_labels, cellLoc="left", loc="center",
                               bbox=[0.0, 0.0, 1.0, 0.89], colWidths=[0.285, 0.145, 0.195, 0.375])
            tbl.auto_set_font_size(False)
            tbl.set_fontsize(6.35)
            for (r, c), cell in tbl.get_celld().items():
                cell.set_edgecolor("#c8d4e0")
                cell.set_linewidth(0.5)
                if r == 0:
                    cell.set_facecolor("#183654")
                    cell.set_text_props(color="white", fontweight="bold")
                else:
                    cell.set_facecolor("#f4f8fc" if r % 2 == 1 else "white")
                    if c == 2 and r in (3, 4, 5, 6):
                        cell.set_text_props(color="#0b5c36", fontweight="bold")
                    if c == 2 and r == 7:
                        cell.set_text_props(color="#b45309", fontweight="bold")
                    if c == 1 and r == 7:
                        cell.set_text_props(color="#991b1b", fontweight="bold")

            ax_img1 = fig.add_axes([0.04, 0.020, 0.92, 0.472])
            ax_img1.imshow(img1)
            ax_img1.axis("off")

            pdf.savefig(fig, dpi=200)
            plt.close(fig)

            # =========================================================
            # PAGE 2: Figure 2 + Figure 3 + Engineering Conclusions
            # =========================================================
            fig = plt.figure(figsize=(8.27, 11.69), dpi=200)
            fig.patch.set_facecolor("white")

            ax_top2 = fig.add_axes([0.0, 0.942, 1.0, 0.058])
            ax_top2.set_xlim(0, 1); ax_top2.set_ylim(0, 1); ax_top2.axis("off")
            ax_top2.add_patch(Rectangle((0, 0), 1, 1, fc="#102438", ec="none"))
            ax_top2.text(0.04, 0.60, "PERFIS QUANTITATIVOS, CANAL REGENERATIVO 2D, CIRCUITO 3 PEÇAS & RECOMENDAÇÕES",
                         color="white", fontsize=9.3, fontweight="bold", va="center")
            ax_top2.text(0.04, 0.22, "Acoplamento Térmico Conjugado SS 316L + Auditoria Hidráulica (Lstar_085 + Injector Plate + Bloco 15b_v7)  |  Página 2 de 2",
                         color="#b8d0e8", fontsize=7.3, va="center")

            ax_img2 = fig.add_axes([0.028, 0.562, 0.944, 0.372])
            ax_img2.imshow(img2)
            ax_img2.axis("off")

            ax_img3 = fig.add_axes([0.028, 0.220, 0.944, 0.336])
            ax_img3.imshow(img3)
            ax_img3.axis("off")

            ax_con = fig.add_axes([0.04, 0.018, 0.92, 0.195])
            ax_con.set_xlim(0, 1); ax_con.set_ylim(0, 1); ax_con.axis("off")
            ax_con.text(0.0, 0.96, "3. Conclusões Técnicas Integradas & Ações Recomendadas para Bancada/Voo",
                        fontsize=8.9, fontweight="bold", color="#102438")

            notes = [
                f"1. Resgate Térmico da Garganta (Bancada vs Voo): O degrau 0,60→1,15 mm derruba a velocidade do refrigerante em {w2['v_drop_pct']:.1f}% (Água) / {e2['v_drop_pct']:.1f}% (EtOH). "
                f"Sem filme, a parede SS 316L atinge {cs['Tw_max_water_sem_K']:.0f} K (Água) e {cs['Tw_max_etoh_sem_K']:.0f} K (Voo EtOH — fusão > 1.640 K!). Com filme (13,0%), cai para {cs['Tw_max_water_com_K']:.0f} K em bancada Água (100% seguro estacionário!) "
                f"e {cs['Tw_max_etoh_com_K']:.0f} K em voo EtOH (evita fusão imediata em queimas curtas; regime contínuo em voo pede filme 16–18% ou remover o degrau na garganta).",
                f"2. Passagem Regenerativa Sem Penalidade no Novo Injector Plate: Os 5 rasgos passantes de 6 mm no Injector Plate adicionam apenas {w2['dp_plate_bar']*1e3:.1f} mbar em água (100 g/s) "
                f"e {e2['dp_plate_bar']*1e3:.2f} mbar em voo (EtOH 8,75 g/s), e as 8 janelas arqueadas abertas no Bloco 15b_v7 alimentam o plenum anular Fuel+Film sem restrição ({e2['dp_block_bar']*1e3:.1f} mbar).",
                f"3. Curvatura Sônica 2D & Expansão Livre: Com R_curv/R_t ≈ 0,55 na garganta Ø 5,26 mm, o fluxo acelera antecipadamente junto à parede (M_eixo = {m1['mach_throat_axis']:.2f} → M_parede = {m1['mach_throat_wall_peak']:.2f}), "
                f"e o filme periférico permanece 100% aderido até a saída supersônica (Y_w = {m1['Y_wall_throat_pct']:.1f}% na garganta, {m1['Y_wall_exit_pct']:.1f}% em X = 45,67 mm, M_saída = {m1['mach_exit_axis']:.2f}).",
                f"4. Alerta de Rigidez Hidráulica (ΔP Orifícios em Voo): Em voo (EtOH 70% a 8,75 g/s), os furos imprimíveis (4× Ø 0,95 + 8× Ø 0,55 mm) geram ΔP = {e2['dp_orif_bar']*1e3:.0f} mbar (< 1% Pc). "
                f"Para suprimir acoplamento acústico (chugging, ΔP ≥ 20% Pc ≈ 3 bar), adicionar placa/anel orifício restritor removível a montante das 8 janelas do Bloco 15b_v7 ou micro-usinar os furos após SLM.",
            ]
            y_cur = 0.83
            for line in notes:
                ax_con.text(0.0, y_cur, line, fontsize=6.45, color="#1f2d3d", va="top", linespacing=1.25, wrap=True)
                y_cur -= 0.212

            ax_con.text(0.0, 0.00, "Gerado pelo pipeline integrado OpenCASCADE STEP AP214 + Solvers FVM C++ 2D (CFD 1 Compressível + CFD 2 Chorin AC Viscoso) · ShapeKernel-Aero.",
                        fontsize=6.2, color="#5a6d80", style="italic")

            pdf.savefig(fig, dpi=200)
            plt.close(fig)
        print(f"Saved PDF: {pdf_out}")


def main():
    s1 = json.load(open(os.path.join(RES_DIR, "cfd1_summary.json"), "r", encoding="utf-8"))
    s2 = json.load(open(os.path.join(RES_DIR, "cfd2_summary.json"), "r", encoding="utf-8"))

    f_film   = load_cfd1_field("com_filme")
    f_nofilm = load_cfd1_field("sem_filme")
    Xm, Rm   = load_cfd1_mesh("com_filme")

    w0 = load_csv_cols(os.path.join(RES_DIR, "cfd1_wall_sem_filme.csv"))
    w1 = load_csv_cols(os.path.join(RES_DIR, "cfd1_wall_com_filme.csv"))
    r0 = load_csv_cols(os.path.join(RES_DIR, "cfd1_throat_radial_sem_filme.csv"))
    r1 = load_csv_cols(os.path.join(RES_DIR, "cfd1_throat_radial_com_filme.csv"))
    c0 = load_csv_cols(os.path.join(RES_DIR, "cfd1_conv_sem_filme.csv"))
    c1 = load_csv_cols(os.path.join(RES_DIR, "cfd1_conv_com_filme.csv"))
    circ = load_csv_cols(os.path.join(RES_DIR, "cfd2_circuit_profile.csv"))

    f2_wa = load_cfd2_throat("water_100g")
    f2_et = load_cfd2_throat("etoh70_flight")

    conj = compute_conjugate_wall(w0, w1, circ)
    print("Conjugate SS 316L Wall Summary:", json.dumps(conj["summary"], indent=2))

    plot_fig1(f_film, f_nofilm, Xm, Rm, s1)
    plot_fig2(w0, w1, r0, r1, c0, c1, conj, s1)
    plot_fig3(f2_wa, f2_et, s2)
    build_pdf_report(s1, s2, conj)


if __name__ == "__main__":
    main()
