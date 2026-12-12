#!/usr/bin/env python3
"""
Exact Parametric 2D Engineering Blueprint (Top View "Sup" + Meridian Section View)
for the Film-Cooling Injector Plate (matching D1_1.jpg & D1_2.jpg 1:1 with exact dimensions,
impingement trajectories, film-cooling wall reach, and chamber flange / O-ring interface).
"""

import os
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon, Rectangle

BASE_DIR  = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.normpath(os.path.join(BASE_DIR, ".."))

SAVE_DOCS  = os.path.join(REPO_ROOT, "docs", "images", "FilmCoolingInjector_Blueprint_2D.png")
SAVE_LOCAL = os.path.join(BASE_DIR, "FilmCoolingInjector_Blueprint_2D.png")

# Exact parameters synced 1:1 with FilmCoolingInjectorSpec & HybridChamberSpec
BOLT_COUNT     = 6
BCD_R          = 17.80
BOLT_HOLE_R    = 2.20
EAR_R          = 3.80
RIM_BASE_R     = 16.75
EAR_BLEND_R    = max(1.85, 0.74 * EAR_R)
BOLT_PHASE     = -0.5 * math.pi

R_CHAMBER      = 11.00
R_ORING        = 13.50
ORING_HW       = 1.14
R_PLENUM_OUT   = 10.60
R_DIV_IN       = 3.15
R_DIV_OUT      = 4.75

FLOOR_T        = 4.00
WALL_H         = 3.00
TOTAL_H        = FLOOR_T + WALL_H

OX_N,   OX_D,   OX_R_IN,   OX_ANG   = 4, 1.05, 1.65, +22.0
FUEL_N, FUEL_D, FUEL_R_IN, FUEL_ANG = 4, 0.95, 7.35, -22.0
FILM_N, FILM_D, FILM_R_IN, FILM_ANG = 8, 0.55, 9.25, +14.0

OX_R_OUT   = OX_R_IN   + FLOOR_T * math.tan(math.radians(OX_ANG))
FUEL_R_OUT = FUEL_R_IN + FLOOR_T * math.tan(math.radians(FUEL_ANG))
FILM_R_OUT = FILM_R_IN + FLOOR_T * math.tan(math.radians(FILM_ANG))


def round_union(d1, d2, r_fil):
    u = np.maximum(r_fil - d1, 0.0)
    v = np.maximum(r_fil - d2, 0.0)
    return np.maximum(r_fil, np.minimum(d1, d2)) - np.sqrt(u * u + v * v)


def flange_sdf_2d(Y, Z):
    r = np.sqrt(Y * Y + Z * Z)
    th = np.arctan2(Z, Y)
    dth = 2.0 * math.pi / BOLT_COUNT
    rel = ((th - BOLT_PHASE) % dth + dth) % dth
    rel = np.where(rel > 0.5 * dth, dth - rel, rel)
    d_bolt = np.sqrt(np.maximum(0.0, r * r + BCD_R * BCD_R - 2.0 * r * BCD_R * np.cos(rel)))
    return round_union(r - RIM_BASE_R, d_bolt - EAR_R, EAR_BLEND_R)


def draw_top_view(ax):
    ax.set_aspect("equal")
    ax.set_facecolor("#f7f9fc")

    # 1. Exact scalloped 6-bolt outer flange contour via SDF zero-contour
    g = np.linspace(-23.5, 23.5, 420)
    Z, Y = np.meshgrid(g, g)
    D = flange_sdf_2d(Y, Z)
    ax.contourf(Z, Y, D, levels=[-1e3, 0.0], colors=["#dce4ee"], zorder=1)
    ax.contour(Z, Y, D, levels=[0.0], colors=["#162436"], linewidths=1.8, zorder=5)

    # 2. Recessed outer Fuel + Film plenum annulus
    ax.add_patch(Circle((0, 0), R_PLENUM_OUT, facecolor="#edf3fa", edgecolor="#2b425c", lw=1.4, zorder=2))
    # Chamber bore reference (dashed) & O-ring mean circle (dash-dot)
    ax.add_patch(Circle((0, 0), R_CHAMBER, facecolor="none", edgecolor="#60758c", lw=0.9, ls="--", zorder=3))
    ax.add_patch(Circle((0, 0), R_ORING,   facecolor="none", edgecolor="#b05c20", lw=1.0, ls="-.", zorder=3))

    # 3. Raised Central Dividing Ring Wall (hatched red/steel matching D1_1.jpg!)
    ax.add_patch(Circle((0, 0), R_DIV_OUT, facecolor="#d6dde8", edgecolor="#c62828", lw=1.8, hatch="////", zorder=4))
    ax.add_patch(Circle((0, 0), R_DIV_IN,  facecolor="#eef4fc", edgecolor="#c62828", lw=1.8, zorder=5))

    # 4. 6× M4 bolt holes + BCD reference circle
    ax.add_patch(Circle((0, 0), BCD_R, facecolor="none", edgecolor="#5a7088", lw=0.8, ls=":", zorder=3))
    for k in range(BOLT_COUNT):
        ang = BOLT_PHASE + k * (2.0 * math.pi / BOLT_COUNT)
        by, bz = BCD_R * math.cos(ang), BCD_R * math.sin(ang)
        ax.add_patch(Circle((bz, by), BOLT_HOLE_R, facecolor="#ffffff", edgecolor="#162436", lw=1.4, zorder=6))

    # 5. Orifices (Upstream inlets solid + downstream outlet ghost rings to show inclination!)
    for k in range(OX_N):
        ang = k * (2.0 * math.pi / OX_N)
        ax.add_patch(Circle((OX_R_IN * math.sin(ang), OX_R_IN * math.cos(ang)), 0.5 * OX_D,
                            facecolor="#1565f5", edgecolor="#0a2d75", lw=1.1, zorder=8))
    for k in range(FUEL_N):
        ang = k * (2.0 * math.pi / FUEL_N)
        ax.add_patch(Circle((FUEL_R_IN * math.sin(ang), FUEL_R_IN * math.cos(ang)), 0.5 * FUEL_D,
                            facecolor="#1bb84a", edgecolor="#0b5c23", lw=1.1, zorder=8))
    for k in range(FILM_N):
        ang = k * (2.0 * math.pi / FILM_N)
        ax.add_patch(Circle((FILM_R_IN * math.sin(ang), FILM_R_IN * math.cos(ang)), 0.5 * FILM_D,
                            facecolor="#e52d27", edgecolor="#7f1111", lw=1.0, zorder=8))

    # Section cut line A-A (Y = 0 -> horizontal across Z!)
    ax.axhline(0.0, color="#162436", lw=0.9, ls=(0, (8, 4, 2, 4)), zorder=7)
    ax.text(-22.8, 0.9, "A", fontsize=10, fontweight="bold", color="#162436")
    ax.text(+21.8, 0.9, "A", fontsize=10, fontweight="bold", color="#162436")

    # Callouts
    ax.annotate("4× N₂O (Ox)\nØ 1,05 mm · +22°", xy=(0.0, OX_R_IN), xytext=(11.5, 19.5),
                fontsize=8.8, fontweight="bold", color="#0e45b0",
                arrowprops=dict(arrowstyle="->", color="#0e45b0", lw=1.2))
    ax.annotate("4× EtOH 70%\nØ 0,95 mm · −22°", xy=(FUEL_R_IN, 0.0), xytext=(14.5, 8.5),
                fontsize=8.8, fontweight="bold", color="#117a32",
                arrowprops=dict(arrowstyle="->", color="#117a32", lw=1.2))
    ax.annotate("8× Film (13,7%)\nØ 0,55 mm · +14°", xy=(FILM_R_IN * math.sin(math.pi/4), -FILM_R_IN * math.cos(math.pi/4)),
                xytext=(13.0, -17.0), fontsize=8.8, fontweight="bold", color="#b71c1c",
                arrowprops=dict(arrowstyle="->", color="#b71c1c", lw=1.2))
    ax.annotate("Flange 6× M4\nBCD Ø 35,6 mm\n(1:1 Câmara)", xy=(-BCD_R, 0.0), xytext=(-23.5, -21.0),
                fontsize=8.6, fontweight="bold", color="#162436",
                arrowprops=dict(arrowstyle="->", color="#162436", lw=1.2))
    ax.annotate("Anel Divisor\n(t = 1,60 mm)", xy=(-R_DIV_OUT * 0.71, R_DIV_OUT * 0.71), xytext=(-23.5, 16.5),
                fontsize=8.6, fontweight="bold", color="#b71c1c",
                arrowprops=dict(arrowstyle="->", color="#b71c1c", lw=1.2))

    ax.set_xlim(-24.5, 25.5)
    ax.set_ylim(-24.0, 24.0)
    ax.set_xlabel("Z [mm]", fontsize=9.5, color="#26384d")
    ax.set_ylabel("Y [mm]", fontsize=9.5, color="#26384d")
    ax.set_title("VISTA SUPERIOR (SUP) — PLENUMS & FLANGE 6× M4", fontsize=11.5, fontweight="bold", color="#102030", pad=10)
    ax.grid(True, linestyle=":", alpha=0.35)


def draw_section_view(ax):
    ax.set_aspect("equal")
    ax.set_facecolor("#f7f9fc")

    # Coordinate convention matching D1_2.jpg:
    #   Horizontal = Z (radius), Vertical = y_plot where y_plot = 0 is Chamber Face (XMate),
    #   y_plot = +FLOOR_T is Plenum Floor, y_plot = +TOTAL_H is Upstream Top Rim!
    #   y_plot < 0 is inside the Combustion Chamber!
    r_outer_sec = BCD_R + EAR_R  # At A-A (Y=0), section passes right through two M4 bolt ears!

    # Solid cross-section polygon (left + right symmetric)
    for sgn in (-1.0, +1.0):
        # Outer flange block (from R_PLENUM_OUT to r_outer_sec, full height 0..TOTAL_H)
        ax.add_patch(Rectangle((min(sgn * R_PLENUM_OUT, sgn * r_outer_sec), 0.0),
                               r_outer_sec - R_PLENUM_OUT, TOTAL_H,
                               facecolor="#cdd8e6", edgecolor="#162436", lw=1.5, zorder=2))
        # M4 bolt clearance hole cut through flange ear
        ax.add_patch(Rectangle((sgn * BCD_R - BOLT_HOLE_R, -0.05),
                               2.0 * BOLT_HOLE_R, TOTAL_H + 0.10,
                               facecolor="#f7f9fc", edgecolor="#162436", lw=1.2, ls="--", zorder=3))
        # Central dividing ring wall (R_DIV_IN..R_DIV_OUT, height FLOOR_T..TOTAL_H)
        ax.add_patch(Rectangle((min(sgn * R_DIV_IN, sgn * R_DIV_OUT), FLOOR_T),
                               R_DIV_OUT - R_DIV_IN, WALL_H,
                               facecolor="#cdd8e6", edgecolor="#162436", lw=1.5, zorder=3))

    # Continuous metering plate floor (from -R_PLENUM_OUT to +R_PLENUM_OUT, height 0..FLOOR_T)
    ax.add_patch(Rectangle((-R_PLENUM_OUT, 0.0), 2.0 * R_PLENUM_OUT, FLOOR_T,
                           facecolor="#cdd8e6", edgecolor="#162436", lw=1.5, zorder=2))

    # Helper to draw an inclined channel polygon + downstream jet trajectory line
    def draw_channel(r_in, r_out, dia, ang_deg, color, edge):
        half_w = 0.5 * dia / math.cos(math.radians(ang_deg))
        for sgn in (-1.0, +1.0):
            poly = [
                (sgn * (r_in  - half_w), FLOOR_T),
                (sgn * (r_in  + half_w), FLOOR_T),
                (sgn * (r_out + half_w), 0.0),
                (sgn * (r_out - half_w), 0.0),
            ]
            ax.add_patch(Polygon(poly, closed=True, facecolor=color, edgecolor=edge, lw=1.1, zorder=5))

    draw_channel(OX_R_IN,   OX_R_OUT,   OX_D,   OX_ANG,   "#1565f5", "#092a6e")
    draw_channel(FUEL_R_IN, FUEL_R_OUT, FUEL_D, FUEL_ANG, "#1bb84a", "#0b5c23")
    draw_channel(FILM_R_IN, FILM_R_OUT, FILM_D, FILM_ANG, "#e52d27", "#7f1111")

    # Downstream Combustion Chamber Bore Walls & O-Ring Seal Reference (y_plot < 0)
    for sgn in (-1.0, +1.0):
        ax.plot([sgn * R_CHAMBER, sgn * R_CHAMBER], [0.0, -11.5], color="#0e6e4f", lw=2.2, ls="-", zorder=4)
        # Chamber O-ring gland location on mating chamber face
        ax.add_patch(Rectangle((sgn * R_ORING - ORING_HW, -1.35), 2.0 * ORING_HW, 1.35,
                               facecolor="#f5b041", edgecolor="#9c5a00", lw=1.0, alpha=0.75, zorder=4))

    # Jet trajectories & exact impingement / wall-film reach markers!
    z_imp = (FUEL_R_OUT - OX_R_OUT) / (math.tan(math.radians(OX_ANG)) - math.tan(math.radians(FUEL_ANG)))
    r_imp = OX_R_OUT + z_imp * math.tan(math.radians(OX_ANG))
    z_film = (R_CHAMBER - FILM_R_OUT) / math.tan(math.radians(FILM_ANG))

    for sgn in (-1.0, +1.0):
        ax.plot([sgn * OX_R_OUT,   sgn * r_imp],     [0.0, -z_imp],  color="#1565f5", lw=1.4, ls="--", zorder=6)
        ax.plot([sgn * FUEL_R_OUT, sgn * r_imp],     [0.0, -z_imp],  color="#1bb84a", lw=1.4, ls="--", zorder=6)
        ax.plot([sgn * FILM_R_OUT, sgn * R_CHAMBER], [0.0, -z_film], color="#e52d27", lw=1.4, ls="--", zorder=6)
        ax.plot([sgn * R_CHAMBER,  sgn * R_CHAMBER], [-z_film, -11.0], color="#e52d27", lw=2.5, alpha=0.65, zorder=6)
        ax.scatter([sgn * r_imp], [-z_imp], s=42, color="#ff8f00", edgecolor="#5c2d00", zorder=7)

    # Centerline
    ax.axvline(0.0, color="#162436", lw=1.0, ls=(0, (8, 4, 2, 4)), zorder=6)

    # Labels matching D1_2.jpg
    ax.annotate("N₂O Channels\n(4× Ø 1,05 · +22°)", xy=(OX_R_IN, FLOOR_T), xytext=(2.8, 10.2),
                fontsize=8.8, fontweight="bold", color="#0e45b0",
                arrowprops=dict(arrowstyle="->", color="#0e45b0", lw=1.2))
    ax.annotate("EtOH 70% Core\n(4× Ø 0,95 · −22°)", xy=(-FUEL_R_OUT, 0.0), xytext=(-10.0, -7.8),
                fontsize=8.8, fontweight="bold", color="#117a32",
                arrowprops=dict(arrowstyle="->", color="#117a32", lw=1.2))
    ax.annotate("Film Cooling (13,7%)\n(8× Ø 0,55 · +14°)", xy=(-FILM_R_OUT, 0.0), xytext=(-22.8, -5.8),
                fontsize=8.8, fontweight="bold", color="#b71c1c",
                arrowprops=dict(arrowstyle="->", color="#b71c1c", lw=1.2))
    ax.annotate("Flange 6× M4\n(H = 7,0 mm)", xy=(BCD_R, TOTAL_H), xytext=(14.0, 10.2),
                fontsize=8.8, fontweight="bold", color="#162436",
                arrowprops=dict(arrowstyle="->", color="#162436", lw=1.2))
    ax.annotate(f"Impingimento\nz = +{z_imp:.2f} mm\nR = {r_imp:.2f} mm", xy=(r_imp, -z_imp), xytext=(12.2, -9.2),
                fontsize=8.4, fontweight="bold", color="#9c4a00",
                arrowprops=dict(arrowstyle="->", color="#9c4a00", lw=1.2))
    ax.annotate("O-Ring AS568-020\n(Câmara Ø 27,0)", xy=(R_ORING, -0.7), xytext=(14.5, -3.5),
                fontsize=8.0, color="#8a4b00",
                arrowprops=dict(arrowstyle="->", color="#8a4b00", lw=1.0))
    ax.text(-11.4, -9.2, "Parede Câmara\nØ 22 mm", fontsize=8.0, color="#0e6e4f", ha="right", fontweight="bold")
    ax.text(0.0, -11.0, "Câmara de Combustão (+X)", fontsize=8.6, color="#3a4d62", ha="center", style="italic")

    ax.set_xlim(-24.0, 24.5)
    ax.set_ylim(-12.2, 13.0)
    ax.set_xlabel("Raio Meridiano Z [mm]", fontsize=9.5, color="#26384d")
    ax.set_ylabel("Cota Axial (−X para cima) [mm]", fontsize=9.5, color="#26384d")
    ax.set_title("CORTE MERIDIANO A–A (SECTION VIEW) — TRAJETÓRIAS & FILM COOLING", fontsize=11.5, fontweight="bold", color="#102030", pad=10)
    ax.grid(True, linestyle=":", alpha=0.35)


def main():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.4, 7.6), dpi=160)
    fig.patch.set_facecolor("#eef2f7")
    fig.suptitle(
        "Desenho Técnico Paramétrico — Injector Plate Bipropelente com Film Cooling (SS 316L SLM)",
        fontsize=14.2, fontweight="bold", color="#102030", y=0.97
    )

    draw_top_view(ax1)
    draw_section_view(ax2)

    plt.tight_layout(rect=[0.01, 0.02, 0.99, 0.93])
    os.makedirs(os.path.dirname(SAVE_DOCS), exist_ok=True)
    for target in (SAVE_DOCS, SAVE_LOCAL):
        fig.savefig(target, dpi=160)
        print(f"Saved: {target}")
    plt.close(fig)


if __name__ == "__main__":
    main()
