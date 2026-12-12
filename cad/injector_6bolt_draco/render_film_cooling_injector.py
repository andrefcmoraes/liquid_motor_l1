#!/usr/bin/env python3
"""
LEAP 71 Translucent + Frosted Studio Showcase for ShapeKernel.FilmCoolingInjector:
Bipropellant Impinging + Film-Cooling Injector Plate Mated 1:1 to Draco SS 316L Combustion Chamber
  - Panel 1: Top / Upstream View ("Sup") showing 6-bolt scalloped flange, central dividing ring,
             4× N2O (Blue), 4× Fuel (Green), and 8× Film-Cooling (Red) orifices
  - Panel 2: Exact Meridian Cutaway (Y = 0, "Section View") matching reference sketch orientation
             with frosted SS 316L plate + color-coded Blue N2O / Green Fuel / Red Film channels
  - Panel 3: 3/4 Isometric Hero View of Standalone Injector Plate (upstream plenum side)
  - Panel 4: 1:1 Mated Assembly Cutaway with Draco SS 316L Combustion Chamber (0.0000 mm³ DFA clash)
"""

import os
import sys
import struct
import tempfile
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR  = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.normpath(os.path.join(BASE_DIR, ".."))
sys.path.insert(0, os.path.join(REPO_ROOT, "docs"))

from studio_render import (
    add_leap71_studio_gradient,
    make_part,
    render_glass_panel,
    stl_stats,
)

OUT_DIR  = os.path.join(BASE_DIR, "bin", "Release", "net9.0", "Output_STL")
STL_INJ  = os.path.join(OUT_DIR, "FilmCoolingInjector_01_Plate_SS316L.stl")
STL_CH   = os.path.join(OUT_DIR, "FilmCoolingInjector_02_CombustionChamber_SS316L.stl")
STL_OX   = os.path.join(OUT_DIR, "FilmCoolingInjector_03_N2OChannels_Fluid.stl")
STL_FUEL = os.path.join(OUT_DIR, "FilmCoolingInjector_04_FuelChannels_Fluid.stl")
STL_FILM = os.path.join(OUT_DIR, "FilmCoolingInjector_05_FilmCooling_Fluid.stl")
STL_GAS  = os.path.join(OUT_DIR, "FilmCoolingInjector_07_ChamberHotGasCore.stl")

SAVE_DOCS  = os.path.join(REPO_ROOT, "docs", "images", "FilmCoolingInjector_Plate_Showcase.png")
SAVE_LOCAL = os.path.join(BASE_DIR, "FilmCoolingInjector_Plate_Showcase.png")


def flip_x_stl(src_path: str, dst_path: str):
    """
    Mirrors X -> -X (and flips triangle winding to preserve outward normals) so the upstream
    plenum side (-X in chamber assembly coords) faces UP (+Z_screen with swap_xz=True),
    matching the exact orientation of the reference Section View sketch!
    """
    with open(src_path, "rb") as f:
        header = f.read(80)
        n_tris = struct.unpack("<I", f.read(4))[0]
        raw = f.read(n_tris * 50)

    out = bytearray(84 + n_tris * 50)
    out[0:80] = header
    struct.pack_into("<I", out, 80, n_tris)

    off = 0
    out_off = 84
    for _ in range(n_tris):
        nx, ny, nz, ax, ay, az, bx, by, bz, cx, cy, cz, attr = struct.unpack_from("<12fH", raw, off)
        # Negate X and swap B <-> C to maintain CCW outward normal
        struct.pack_into(
            "<12fH", out, out_off,
            -nx, ny, nz,
            -ax, ay, az,
            -cx, cy, cz,
            -bx, by, bz,
            attr,
        )
        off += 50
        out_off += 50

    with open(dst_path, "wb") as f:
        f.write(out)


def main():
    n_inj, mb_inj = stl_stats(STL_INJ)
    n_ch,  mb_ch  = stl_stats(STL_CH)

    # Color palette synced directly to reference sketch (Blue N2O, Green Fuel, Red Film Cooling)
    col_steel   = (0.28, 0.42, 0.56)  # Sleek Aerospace SS 316L Frosted Glass
    col_chamber = (0.16, 0.76, 0.56)  # Light Ecuadorian Emerald Frosted Glass (Draco Chamber)
    col_inj_asm = (0.86, 0.48, 0.22)  # Translucent Copper-Amber Injector in Assembly View
    col_n2o     = (0.08, 0.42, 0.96)  # Vivid Blue — N2O Channels (4× +22° outward)
    col_fuel    = (0.12, 0.74, 0.30)  # Vivid Green — Fuel Channels (4× -22° inward, impinging)
    col_film    = (0.92, 0.18, 0.16)  # Vivid Red — Film Cooling Channels (8× +14° outward)
    col_gas     = (0.16, 0.86, 0.74)  # Subtle Aqua Chamber Bore Tint

    fig = plt.figure(figsize=(16.8, 13.6), dpi=155)
    add_leap71_studio_gradient(fig)

    fig.suptitle(
        "Injector Plate Bipropelente com Film Cooling — Flange 6× M4 1:1 da Câmara de Combustão (SS 316L)",
        color="#0f202c", fontsize=14.6, fontweight="bold", y=0.968
    )
    fig.text(
        0.5, 0.938,
        f"N₂O / Etanol 70% · 4× N₂O (+22°, Ø 1,05 mm) + 4× Fuel (−22°, Ø 0,95 mm) + "
        f"8× Film (+14°, Ø 0,55 mm · 13,7% total) · Plate {mb_inj:.2f} MB ({n_inj:,} tris) · DfAM & DFA PASS",
        ha="center", color="#3a4d62", fontsize=9.8
    )

    ax1 = fig.add_axes([0.025, 0.495, 0.465, 0.395])
    ax2 = fig.add_axes([0.510, 0.495, 0.465, 0.395])
    ax3 = fig.add_axes([0.025, 0.040, 0.465, 0.395])
    ax4 = fig.add_axes([0.510, 0.040, 0.465, 0.395])

    with tempfile.TemporaryDirectory() as tmp:
        inj_up  = os.path.join(tmp, "inj_up.stl")
        ox_up   = os.path.join(tmp, "ox_up.stl")
        fuel_up = os.path.join(tmp, "fuel_up.stl")
        film_up = os.path.join(tmp, "film_up.stl")

        flip_x_stl(STL_INJ,  inj_up)
        flip_x_stl(STL_OX,   ox_up)
        flip_x_stl(STL_FUEL, fuel_up)
        flip_x_stl(STL_FILM, film_up)

        # Panel 1: Top / Upstream View ("Sup" — looking straight into the N2O & Fuel/Film plenums!)
        render_glass_panel(
            ax1,
            parts=[
                make_part(inj_up,  col_steel, alpha_core=0.34, alpha_rim=0.88, tint_strength=0.92, specular_k=0.52, frost_strength=0.68),
                make_part(ox_up,   col_n2o,   alpha_core=0.92, alpha_rim=1.00, tint_strength=0.20, specular_k=0.45, is_opaque=True),
                make_part(fuel_up, col_fuel,  alpha_core=0.92, alpha_rim=1.00, tint_strength=0.20, specular_k=0.45, is_opaque=True),
                make_part(film_up, col_film,  alpha_core=0.92, alpha_rim=1.00, tint_strength=0.20, specular_k=0.45, is_opaque=True),
            ],
            width=920, azim_deg=0.0, elev_deg=89.5, swap_xz=True, padding_scale=1.12,
            title="1. VISTA SUPERIOR — PLENUMS & FLANGE 6× M4 (1:1 CÂMARA)",
            subtitle="Anel divisor central · Azul = N₂O · Verde = Fuel · Vermelho = Film",
        )

        # Panel 2: Exact Meridian Section View (Y >= 0, upstream plenums facing UP, matching D1_2.jpg!)
        render_glass_panel(
            ax2,
            parts=[
                make_part(inj_up,  col_steel, alpha_core=0.28, alpha_rim=0.86, tint_strength=0.95, specular_k=0.48, frost_strength=0.76,
                          clip_axis=1, clip_val=0.0, clip_keep_greater=True),
                make_part(ox_up,   col_n2o,   alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                          clip_axis=1, clip_val=0.0, clip_keep_greater=True),
                make_part(fuel_up, col_fuel,  alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                          clip_axis=1, clip_val=0.0, clip_keep_greater=True),
                make_part(film_up, col_film,  alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                          clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            ],
            width=920, azim_deg=-90.0, elev_deg=6.0, swap_xz=True, padding_scale=1.18,
            title="2. CORTE MERIDIANO (SECTION VIEW — Y = 0)",
            subtitle="N₂O (+22°) × Fuel (−22°, impingimento) + Film Cooling (+14°)",
        )

        # Panel 3: 3/4 Isometric View of Standalone Injector Plate (Upstream Plenum Side UP)
        render_glass_panel(
            ax3,
            parts=[
                make_part(inj_up,  col_steel, alpha_core=0.24, alpha_rim=0.86, tint_strength=0.98, specular_k=0.58, frost_strength=0.58),
                make_part(ox_up,   col_n2o,   alpha_core=0.88, alpha_rim=0.98, tint_strength=0.35, specular_k=0.52, is_opaque=True),
                make_part(fuel_up, col_fuel,  alpha_core=0.88, alpha_rim=0.98, tint_strength=0.35, specular_k=0.52, is_opaque=True),
                make_part(film_up, col_film,  alpha_core=0.88, alpha_rim=0.98, tint_strength=0.35, specular_k=0.52, is_opaque=True),
            ],
            width=920, azim_deg=-35.0, elev_deg=32.0, swap_xz=True, padding_scale=1.12,
            title="3. VISTA ISOMÉTRICA 3/4 — INJECTOR PLATE L-PBF",
            subtitle="BCD Ø 35,6 mm · Parede divisória 1,60 mm · 0,00% overhang",
        )

    # Panel 4: Mated 1:1 Assembly Cutaway (Draco SS 316L Combustion Chamber + Film-Cooling Injector Plate!)
    render_glass_panel(
        ax4,
        parts=[
            make_part(STL_CH,   col_chamber, alpha_core=0.22, alpha_rim=0.82, tint_strength=0.94, specular_k=0.44, frost_strength=0.76,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            make_part(STL_INJ,  col_inj_asm, alpha_core=0.26, alpha_rim=0.86, tint_strength=1.08, specular_k=0.58, frost_strength=0.55,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            make_part(STL_OX,   col_n2o,     alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            make_part(STL_FUEL, col_fuel,    alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            make_part(STL_FILM, col_film,    alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            make_part(STL_GAS,  col_gas,     alpha_core=0.04, alpha_rim=0.20, tint_strength=0.45, specular_k=0.20,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
        ],
        width=920, azim_deg=-80.0, elev_deg=11.0, swap_xz=True, padding_scale=1.08,
        title="4. ACOPLAMENTO 1:1 NA CÂMARA (CORTE MERIDIANO)",
        subtitle="6× M4 & O-ring AS568-020 · Film na parede Ø 22 mm · 0,0000 mm³ Clash",
    )

    os.makedirs(os.path.dirname(SAVE_DOCS), exist_ok=True)
    for target in (SAVE_DOCS, SAVE_LOCAL):
        fig.savefig(target, dpi=155)
        print(f"Saved: {target}")
    plt.close(fig)


if __name__ == "__main__":
    main()
