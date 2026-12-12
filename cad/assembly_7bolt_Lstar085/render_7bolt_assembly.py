#!/usr/bin/env python3
"""
4-Panel LEAP 71 Translucent Studio Showcase for the 3-Part Integrated 7-Bolt Assembly:
  01. Combustion Chamber:   conjunto_motor_injetor_Lstar_085 (7× M3, 5× regen slots, Ø 21.04 mm)
  02. Film-Cooling Plate:   InjectorPlate_7Bolt_Regen_FilmCooling (5× pass-through slots, 4× N2O, 4× Fuel, 8× Film 13.7%)
  03. Upper Manifold Block: ManifoldBlock_15b_v7_OpenedFuelFeed (8× opened torus fuel-transfer ports)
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
ASM_DIR   = os.path.join(BASE_DIR, "Assembly_7Bolt_Lstar085")
sys.path.insert(0, os.path.join(REPO_ROOT, "docs"))

from studio_render import add_leap71_studio_gradient, make_part, render_glass_panel

STL_CH   = os.path.join(ASM_DIR, "01_Camara_Lstar085.stl")
STL_PL   = os.path.join(ASM_DIR, "02_InjectorPlate_7Bolt.stl")
STL_BLK  = os.path.join(ASM_DIR, "03_Bloco_Manifold_15b_v7.stl")
STL_OX   = os.path.join(ASM_DIR, "04_Fluid_N2O.stl")
STL_FUEL = os.path.join(ASM_DIR, "05_Fluid_Fuel.stl")
STL_FILM = os.path.join(ASM_DIR, "06_Fluid_FilmCooling.stl")

SAVE_DOCS  = os.path.join(REPO_ROOT, "docs", "images", "Montagem_7Bolt_Lstar085_InjetorFilme.png")
SAVE_LOCAL = os.path.join(BASE_DIR, "Montagem_7Bolt_Lstar085_InjetorFilme.png")


def flip_x_stl(src_path: str, dst_path: str):
    with open(src_path, "rb") as f:
        header = f.read(80)
        n_tris = struct.unpack("<I", f.read(4))[0]
        raw = f.read(n_tris * 50)
    out = bytearray(84 + n_tris * 50)
    out[0:80] = header
    struct.pack_into("<I", out, 80, n_tris)
    off = 0; out_off = 84
    for _ in range(n_tris):
        nx, ny, nz, ax, ay, az, bx, by, bz, cx, cy, cz, attr = struct.unpack_from("<12fH", raw, off)
        struct.pack_into("<12fH", out, out_off, -nx, ny, nz, -ax, ay, az, -cx, cy, cz, -bx, by, bz, attr)
        off += 50; out_off += 50
    with open(dst_path, "wb") as f:
        f.write(out)


def main():
    col_ch    = (0.16, 0.72, 0.54)  # Emerald Frosted Glass — Chamber Lstar_085
    col_plate = (0.28, 0.42, 0.56)  # Aerospace SS 316L — 7-Bolt Film-Cooling Injector Plate
    col_blk   = (0.86, 0.46, 0.20)  # Copper-Amber — Manifold Block 15b_v7 (Opened Fuel Ports)
    col_n2o   = (0.08, 0.42, 0.96)  # Vivid Blue — 4× N2O (+22°)
    col_fuel  = (0.12, 0.74, 0.30)  # Vivid Green — 4× Fuel (-22°)
    col_film  = (0.92, 0.18, 0.16)  # Vivid Red — 8× Film Cooling (+14°, 13.7%)

    fig = plt.figure(figsize=(16.8, 13.6), dpi=155)
    add_leap71_studio_gradient(fig)

    fig.suptitle(
        "Montagem Integrada 3 Peças — Câmara L* 0,85 + Injector Plate 7× M3 Regenerativo (Filme 13,7%) + Bloco 15b_v7",
        color="#0f202c", fontsize=13.8, fontweight="bold", y=0.968
    )
    fig.text(
        0.5, 0.938,
        "Flange Heptagonal 7× M3 (BCD Ø 30,0 mm) & 5 Rasgos Regenerativos Passantes (R = 11,72–12,32 mm) extraídos 1:1 do STEP · "
        "4× N₂O Ø 1,05 + 4× Fuel Ø 0,95 + 8× Film Ø 0,55 · 0,0000 mm³ Interferência",
        ha="center", color="#3a4d62", fontsize=9.6
    )

    ax1 = fig.add_axes([0.025, 0.495, 0.465, 0.395])
    ax2 = fig.add_axes([0.510, 0.495, 0.465, 0.395])
    ax3 = fig.add_axes([0.025, 0.040, 0.465, 0.395])
    ax4 = fig.add_axes([0.510, 0.040, 0.465, 0.395])

    with tempfile.TemporaryDirectory() as tmp:
        pl_up   = os.path.join(tmp, "pl_up.stl")
        ox_up   = os.path.join(tmp, "ox_up.stl")
        fuel_up = os.path.join(tmp, "fuel_up.stl")
        film_up = os.path.join(tmp, "film_up.stl")
        flip_x_stl(STL_PL,   pl_up)
        flip_x_stl(STL_OX,   ox_up)
        flip_x_stl(STL_FUEL, fuel_up)
        flip_x_stl(STL_FILM, film_up)

        # Panel 1: Top View ("Sup") of 7-Bolt Regenerative Film-Cooling Injector Plate
        render_glass_panel(
            ax1,
            parts=[
                make_part(pl_up,   col_plate, alpha_core=0.36, alpha_rim=0.88, tint_strength=0.92, specular_k=0.52, frost_strength=0.68),
                make_part(ox_up,   col_n2o,   alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True),
                make_part(fuel_up, col_fuel,  alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True),
                make_part(film_up, col_film,  alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True),
            ],
            width=920, azim_deg=0.0, elev_deg=89.5, swap_xz=True, padding_scale=1.12,
            title="1. INJECTOR PLATE 7× M3 — VISTA SUPERIOR (PLENUMS + 5 RASGOS REGEN.)",
            subtitle="5 passagens regenerativas (R=11,72–12,32) · Azul=N₂O · Verde=Fuel · Vermelho=Film",
        )

        # Panel 2: Section View (Y=0) of Injector Plate alone + 8-port Block 15b_v7 interface
        render_glass_panel(
            ax2,
            parts=[
                make_part(STL_PL,   col_plate, alpha_core=0.28, alpha_rim=0.88, tint_strength=0.96, specular_k=0.52, frost_strength=0.68,
                          clip_axis=1, clip_val=0.0, clip_keep_greater=True),
                make_part(STL_BLK,  col_blk,   alpha_core=0.22, alpha_rim=0.84, tint_strength=1.05, specular_k=0.58, frost_strength=0.52,
                          clip_axis=1, clip_val=0.0, clip_keep_greater=True),
                make_part(STL_OX,   col_n2o,   alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                          clip_axis=1, clip_val=0.0, clip_keep_greater=True),
                make_part(STL_FUEL, col_fuel,  alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                          clip_axis=1, clip_val=0.0, clip_keep_greater=True),
                make_part(STL_FILM, col_film,  alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                          clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            ],
            width=920, azim_deg=-86.0, elev_deg=10.0, swap_xz=True, padding_scale=1.14,
            title="2. CORTE MERIDIANO — BLOCO 15b_v7 + INJECTOR PLATE (Y = 0)",
            subtitle="Fluxo regenerativo → toro 15b_v7 → 8 janelas → plenum anular → Fuel & Film",
        )

    # Panel 3: Full 3-Part Integrated Assembly Cutaway (Chamber + Injector Plate + Manifold Block)
    render_glass_panel(
        ax3,
        parts=[
            make_part(STL_CH,   col_ch,    alpha_core=0.20, alpha_rim=0.82, tint_strength=0.92, specular_k=0.46, frost_strength=0.68,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            make_part(STL_PL,   col_plate, alpha_core=0.32, alpha_rim=0.90, tint_strength=1.00, specular_k=0.56, frost_strength=0.62,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            make_part(STL_BLK,  col_blk,   alpha_core=0.22, alpha_rim=0.84, tint_strength=1.08, specular_k=0.58, frost_strength=0.50,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            make_part(STL_OX,   col_n2o,   alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            make_part(STL_FUEL, col_fuel,  alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
            make_part(STL_FILM, col_film,  alpha_core=0.95, alpha_rim=1.00, tint_strength=0.15, specular_k=0.45, is_opaque=True,
                      clip_axis=1, clip_val=0.0, clip_keep_greater=True),
        ],
        width=920, azim_deg=-84.0, elev_deg=9.0, swap_xz=True, padding_scale=1.08,
        title="3. MONTAGEM INTEGRADA COMPLETA — CORTE MERIDIANO (Y = 0)",
        subtitle="Câmara L* 0,85 + Injector Plate (X = −17..−11) + Bloco 15b_v7 (0,0000 mm³ Clash)",
    )

    # Panel 4: Exploded 3-Part Isometric Assembly
    render_glass_panel(
        ax4,
        parts=[
            make_part(STL_CH,   col_ch,    alpha_core=0.20, alpha_rim=0.82, tint_strength=0.94, frost_strength=0.62, translate=(+12.0, 0.0, 0.0)),
            make_part(STL_PL,   col_plate, alpha_core=0.30, alpha_rim=0.88, tint_strength=0.98, frost_strength=0.58, translate=(0.0,   0.0, 0.0)),
            make_part(STL_OX,   col_n2o,   alpha_core=0.92, alpha_rim=1.00, tint_strength=0.18, is_opaque=True,      translate=(0.0,   0.0, 0.0)),
            make_part(STL_FUEL, col_fuel,  alpha_core=0.92, alpha_rim=1.00, tint_strength=0.18, is_opaque=True,      translate=(0.0,   0.0, 0.0)),
            make_part(STL_FILM, col_film,  alpha_core=0.92, alpha_rim=1.00, tint_strength=0.18, is_opaque=True,      translate=(0.0,   0.0, 0.0)),
            make_part(STL_BLK,  col_blk,   alpha_core=0.22, alpha_rim=0.84, tint_strength=1.08, frost_strength=0.48, translate=(-14.0, 0.0, 0.0)),
        ],
        width=920, azim_deg=-35.0, elev_deg=20.0, swap_xz=True, padding_scale=1.08,
        title="4. VISTA EXPLODIDA 3/4 — ALINHAMENTO 7× M3 & 5 CANAIS REGEN.",
        subtitle="Montagem STEP AP214 pronta para SolidWorks, Fusion 360, FreeCAD e CFD",
    )

    os.makedirs(os.path.dirname(SAVE_DOCS), exist_ok=True)
    for target in (SAVE_DOCS, SAVE_LOCAL):
        fig.savefig(target, dpi=155)
        print(f"Saved: {target}")
    plt.close(fig)


if __name__ == "__main__":
    main()
