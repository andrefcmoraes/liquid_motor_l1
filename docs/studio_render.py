#!/usr/bin/env python3
"""
ShapeKernel-Aero Studio Compositor — Invokes native C# AeroGlassRenderer (2x2 SSAA, Phong Smooth
Normals with 42° Crease Split, 14-Layer Per-Pixel K-Buffer Optical Glass, ZERO STL Mesh Lines!)
on the signature LEAP 71 bright silver-pearl architectural studio gradient!
"""

import os
import json
import struct
import tempfile
import subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

REPO_ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
_RENDER_DIR = os.path.join(REPO_ROOT, "StlQemOptimizer", "bin", "Release", "net9.0")
RENDER_EXE = (
    os.path.join(_RENDER_DIR, "StlQemOptimizer.exe")
    if os.path.exists(os.path.join(_RENDER_DIR, "StlQemOptimizer.exe"))
    else os.path.join(_RENDER_DIR, "StlQemOptimizer")
)

# Exact signature LEAP 71 clean light architectural pearl-to-silver studio cyclorama gradient!
LEAP71_BG_TOP = (0.968, 0.974, 0.984)
LEAP71_BG_BOT = (0.835, 0.862, 0.896)


def stl_stats(path: str):
    with open(path, "rb") as f:
        f.seek(80)
        n = struct.unpack("<I", f.read(4))[0]
    return n, os.path.getsize(path) / 1048576.0


def add_leap71_studio_gradient(fig, top_rgb=LEAP71_BG_TOP, bot_rgb=LEAP71_BG_BOT):
    """Full-figure clean LEAP 71 light studio cyclorama gradient."""
    ax_bg = fig.add_axes([0.0, 0.0, 1.0, 1.0], zorder=-100)
    H, W = 256, 256
    y = np.linspace(0.0, 1.0, H, dtype=np.float32)[:, None]
    x = np.linspace(-1.0, 1.0, W, dtype=np.float32)[None, :]
    r2 = np.clip(0.30 * x * x + 0.82 * ((y - 0.16) ** 2), 0.0, 1.0)
    t = np.clip(0.62 * y + 0.38 * r2, 0.0, 1.0)[..., None]
    c0 = np.array(top_rgb, dtype=np.float32)[None, None, :]
    c1 = np.array(bot_rgb, dtype=np.float32)[None, None, :]
    grad = np.clip(c0 * (1.0 - t) + c1 * t, 0.0, 1.0)
    ax_bg.imshow(grad, extent=[0, 1, 0, 1], aspect="auto", interpolation="bicubic")
    ax_bg.axis("off")


def make_part(
    stl_path: str,
    color_rgb,
    alpha_core: float = 0.13,
    alpha_rim: float = 0.74,
    tint_strength: float = 1.10,
    specular_k: float = 0.58,
    shininess: float = 76.0,
    frost_strength: float = 0.0,
    is_opaque: bool = False,
    keep_back: bool = True,
    translate=(0.0, 0.0, 0.0),
    clip_axis: int = -1,
    clip_val: float = 0.0,
    clip_keep_greater: bool = True,
    clip_z_min: float = -1e9,
    clip_z_max: float = 1e9,
    crease_deg: float = 42.0,
):
    return {
        "StlPath": os.path.abspath(stl_path),
        "ColorRgb": [float(color_rgb[0]), float(color_rgb[1]), float(color_rgb[2])],
        "AlphaCore": float(alpha_core),
        "AlphaRim": float(alpha_rim),
        "TintStrength": float(tint_strength),
        "SpecularK": float(specular_k),
        "Shininess": float(shininess),
        "FrostStrength": float(frost_strength),
        "IsOpaque": bool(is_opaque),
        "KeepBackFaces": bool(keep_back),
        "Translate": [float(translate[0]), float(translate[1]), float(translate[2])],
        "ClipAxis": int(clip_axis),
        "ClipVal": float(clip_val),
        "ClipKeepGreater": bool(clip_keep_greater),
        "ClipZMin": float(clip_z_min),
        "ClipZMax": float(clip_z_max),
        "CreaseAngleDeg": float(crease_deg),
    }


def render_glass_panel(
    ax,
    parts: list,
    width: int = 920,
    height: int = 720,
    azim_deg: float = -36.0,
    elev_deg: float = 22.0,
    horizontal_z: bool = False,
    swap_xz: bool = False,
    padding_scale: float = 1.14,
    title: str = "",
    subtitle: str = "",
    ssaa: int = 2,
    bg_top_rgb=LEAP71_BG_TOP,
    bg_bot_rgb=LEAP71_BG_BOT,
):
    """Renders a zero-mesh-line Phong-smooth K-buffer glass panel synced pixel-for-pixel to the global page gradient."""
    pos = ax.get_position()
    fig_w, fig_h = ax.get_figure().get_size_inches()
    box_aspect = (pos.height * fig_h) / max(pos.width * fig_w, 1e-6)
    exact_h = max(64, int(round(width * box_aspect)))
    scene = {
        "Width": width,
        "Height": exact_h,
        "Ssaa": ssaa,
        "AzimDeg": float(azim_deg),
        "ElevDeg": float(elev_deg),
        "HorizontalZ": bool(horizontal_z),
        "SwapXZ": bool(swap_xz),
        "PaddingScale": float(padding_scale),
        "BgTopRgb": list(bg_top_rgb),
        "BgBotRgb": list(bg_bot_rgb),
        "BgX0": float(2.0 * pos.x0 - 1.0),
        "BgX1": float(2.0 * pos.x1 - 1.0),
        "BgY0": float(1.0 - pos.y1),
        "BgY1": float(1.0 - pos.y0),
        "Parts": parts,
    }

    with tempfile.TemporaryDirectory() as tmp:
        jpath = os.path.join(tmp, "scene.json")
        ppath = os.path.join(tmp, "panel.png")
        with open(jpath, "w", encoding="utf-8") as f:
            json.dump(scene, f)
        res = subprocess.run([RENDER_EXE, "--render", jpath, ppath], capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"AeroGlassRenderer failed: {res.stderr or res.stdout}")
        img = np.asarray(Image.open(ppath))

    ax.imshow(img, interpolation="lanczos")
    ax.axis("off")
    if title:
        ax.set_title(
            f"{title}\n{subtitle}" if subtitle else title,
            color="#152232",
            fontsize=10.5,
            fontweight="bold",
            pad=7,
            linespacing=1.32,
        )
