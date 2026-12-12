#!/usr/bin/env python3
"""
Builds the Removable Upstream Restrictor Plate (Placa Restritora, t = 1.50 mm SS 316L)
sandwiched at X = -18.50 .. -17.00 mm between the 7-Bolt Film-Cooling Injector Plate
and the shifted Manifold Block 15b_v7, plus exports:
  - Placa_Restritora_7Bolt_15bar.step (+ stl/07_Placa_Restritora_7Bolt.stl)
  - Montagem_4Pecas_Com_Placa_Restritora.step (4-part color-coded STEP AP214, 0.0000 mm³ clash)
  - Placa_Restritora_7Bolt_Visualizacao.png (Exact B-Rep 2D Blueprint + 4-Part Cutaway + 3D Iso)
"""

import os
import math
import numpy as np
import cadquery as cq
from OCP.BRepAlgoAPI import BRepAlgoAPI_Section
from OCP.gp import gp_Pln, gp_Pnt, gp_Dir
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopoDS import TopoDS
from OCP.BRepAdaptor import BRepAdaptor_Curve

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Wedge, FancyArrowPatch, Rectangle
from matplotlib.gridspec import GridSpec
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

BASE_DIR  = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.normpath(os.path.join(BASE_DIR, "..", ".."))
STL_DIR   = os.path.join(BASE_DIR, "stl")
DOCS_IMG  = os.path.join(REPO_ROOT, "docs", "images")
ART_DIR   = "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/a0d582fd-495b-4686-897e-5499260bc24c"

os.makedirs(STL_DIR, exist_ok=True)
os.makedirs(DOCS_IMG, exist_ok=True)

STEP_CHAMBER = os.path.join(REPO_ROOT, "inputs", "step", "conjunto_motor_injetor_Lstar_085.step")
STEP_PLATE   = os.path.join(BASE_DIR, "InjectorPlate_7Bolt_Regen_FilmCooling.step")
STEP_BLOCK_0 = os.path.join(BASE_DIR, "ManifoldBlock_15b_v7_OpenedFuelFeed.step")

# Exact stacking coordinates [mm]
X_CH_FACE       = -11.000
X_PLATE_BACK    = -17.000
RESTR_THICK     = 1.500     # SS 316L laser-cut / micro-drilled shim thickness [mm]
X_RESTR_FRONT   = X_PLATE_BACK                  # -17.000 mm (flush against Injector Plate)
X_RESTR_BACK    = X_PLATE_BACK - RESTR_THICK    # -18.500 mm (flush against shifted Block 15b_v7)

# 7× M3 flange bolts (1:1 match)
BOLT_COUNT      = 7
BCD_R           = 15.000
BOLT_HOLE_DIA   = 3.100
BOLT_PHASE_RAD  = -0.5 * math.pi

# Calibrated anti-chugging restrictor orifices for Pc = 15.5 bar (ΔP ≈ 19–20% Pc ≈ 3.0 bar, Cd = 0.70)
OX_RESTR_DIA    = 1.200     # 1× center hole @ R = 0.00 mm (A = 1.131 mm² -> ΔP = 3.10 bar @ 17.45 g/s N2O)
FUEL_RESTR_CNT  = 4
FUEL_RESTR_DIA  = 0.420     # 4× holes @ R = 8.00 mm (0°, 90°, 180°, 270°) (A = 0.554 mm² -> ΔP = 2.94 bar @ 8.75 g/s EtOH 70%)
FUEL_RESTR_R    = 8.000     # Dead-center under Block 15b_v7 opened torus windows (R = 6.90..9.10 mm)!

SS316L_DENSITY  = 7.99      # g/cm³


def make_yz_plane(x_coord: float) -> cq.Plane:
    return cq.Plane(origin=(x_coord, 0.0, 0.0), xDir=(0.0, 1.0, 0.0), normal=(1.0, 0.0, 0.0))


def extract_mating_face_wires(step_path: str, x_face: float):
    shp = cq.importers.importStep(step_path)
    target_face = None
    for f in shp.faces().vals():
        bb = f.BoundingBox()
        if abs(bb.xmin - x_face) < 0.05 and abs(bb.xmax - x_face) < 0.05 and f.Area() > 200.0:
            target_face = f
            break
    outer_wire, slot_wires = None, []
    for w in target_face.Wires():
        wlen = w.Length()
        r_verts = [math.hypot(v.Y, v.Z) for v in w.Vertices()]
        rmin, rmax = min(r_verts), max(r_verts)
        if wlen > 90.0:
            outer_wire = w
        elif 20.0 < wlen < 40.0 and 11.5 < rmin < 11.9 and 12.1 < rmax < 12.5:
            slot_wires.append(w)
    return outer_wire, slot_wires


def sample_wire_yz(wire: cq.Wire, pts_per_mm: float = 3.5):
    pts = []
    for edge in wire.Edges():
        c = BRepAdaptor_Curve(edge.wrapped)
        u0, u1 = c.FirstParameter(), c.LastParameter()
        n = max(6, min(160, int(math.ceil(edge.Length() * pts_per_mm))))
        for t in np.linspace(u0, u1, n, endpoint=False):
            p = c.Value(float(t))
            pts.append((p.Y(), p.Z()))
    if pts:
        pts.append(pts[0])
    return np.array(pts)


def slice_shape_xy(shape_cq: cq.Shape, x_min: float, x_max: float):
    """Exact OpenCASCADE meridian section Z = 0 returning list of (x, y) edge polylines."""
    pln = gp_Pln(gp_Pnt(0.0, 0.0, 0.0), gp_Dir(0.0, 0.0, 1.0))
    sec = BRepAlgoAPI_Section(shape_cq.wrapped, pln)
    sec.Build()
    polylines = []
    exp = TopExp_Explorer(sec.Shape(), TopAbs_EDGE)
    while exp.More():
        edge = TopoDS.Edge_s(exp.Current())
        c = BRepAdaptor_Curve(edge)
        u0, u1 = c.FirstParameter(), c.LastParameter()
        n = max(4, min(80, int(round(abs(u1 - u0) * 12)) + 4))
        xs, ys = [], []
        for t in np.linspace(u0, u1, n):
            p = c.Value(float(t))
            xs.append(p.X()); ys.append(p.Y())
        if max(xs) >= x_min and min(xs) <= x_max:
            polylines.append((np.array(xs), np.array(ys)))
        exp.Next()
    return polylines


def build_restrictor_plate(outer_wire: cq.Wire, slot_wires: list) -> cq.Solid:
    dx = X_RESTR_BACK - X_CH_FACE
    outer_at_back = outer_wire.translate(cq.Vector(dx, 0.0, 0.0))
    plate = cq.Workplane(obj=cq.Solid.extrudeLinear(cq.Face.makeFromWires(outer_at_back), cq.Vector(RESTR_THICK, 0.0, 0.0)))

    # 1. Cut 5× exact B-Rep pass-through regenerative slots
    slot_cutters = []
    for sw in slot_wires:
        sf = cq.Face.makeFromWires(sw.translate(cq.Vector(dx - 0.8, 0.0, 0.0)))
        slot_cutters.append(cq.Solid.extrudeLinear(sf, cq.Vector(RESTR_THICK + 1.6, 0.0, 0.0)))
    plate = plate.cut(cq.Compound.makeCompound(slot_cutters))

    # 2. Cut 7× M3 clearance bolt holes (Ø 3.10 mm @ BCD R = 15.0 mm)
    bolt_pts = [
        (BCD_R * math.cos(BOLT_PHASE_RAD + k * 2.0 * math.pi / BOLT_COUNT),
         BCD_R * math.sin(BOLT_PHASE_RAD + k * 2.0 * math.pi / BOLT_COUNT))
        for k in range(BOLT_COUNT)
    ]
    bolts = cq.Workplane(make_yz_plane(X_RESTR_BACK - 0.8)).pushPoints(bolt_pts).circle(0.5 * BOLT_HOLE_DIA).extrude(RESTR_THICK + 1.6)
    plate = plate.cut(bolts)

    # 3. Cut 1× Central N2O Restrictor Orifice (Ø 1.20 mm @ R = 0)
    ox_hole = cq.Workplane(make_yz_plane(X_RESTR_BACK - 0.8)).circle(0.5 * OX_RESTR_DIA).extrude(RESTR_THICK + 1.6)
    plate = plate.cut(ox_hole)

    # 4. Cut 4× Fuel+Film Restrictor Orifices (Ø 0.42 mm @ R = 8.00 mm, 0°, 90°, 180°, 270°)
    fuel_pts = [
        (FUEL_RESTR_R * math.cos(k * 0.5 * math.pi), FUEL_RESTR_R * math.sin(k * 0.5 * math.pi))
        for k in range(FUEL_RESTR_CNT)
    ]
    fuel_holes = cq.Workplane(make_yz_plane(X_RESTR_BACK - 0.8)).pushPoints(fuel_pts).circle(0.5 * FUEL_RESTR_DIA).extrude(RESTR_THICK + 1.6)
    plate = plate.cut(fuel_holes)

    return plate.val()


def read_stl_triangles(path: str):
    """Fast binary/ASCII STL reader returning (N, 3, 3) float32 triangles."""
    with open(path, "rb") as f:
        header = f.read(80)
        n_tri = int.from_bytes(f.read(4), "little")
        expected = 84 + n_tri * 50
        f.seek(0, os.SEEK_END)
        if f.tell() == expected:
            f.seek(84)
            dt = np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("attr", "<u2")])
            arr = np.fromfile(f, dtype=dt, count=n_tri)
            return arr["v"]
    # ASCII fallback
    verts = []
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.lstrip().startswith("vertex"):
                p = line.split()
                verts.append([float(p[1]), float(p[2]), float(p[3])])
    return np.array(verts, dtype=np.float32).reshape(-1, 3, 3)


def render_visualization(outer_wire, slot_wires, ch_solid, pl_solid, rs_solid, bk_solid, stl_restr_path, mass_g):
    fig = plt.figure(figsize=(15.6, 9.4), dpi=180)
    fig.patch.set_facecolor("#f7f9fc")
    gs = GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.15], height_ratios=[1.05, 1.0], wspace=0.18, hspace=0.30)

    fig.suptitle(
        "PLACA RESTRITORA REMOVÍVEL (ORIFICE SHIM SS 316L, t = 1,50 mm) — PROJETO 2D, CORTE 4 PEÇAS & VISTA 3D",
        fontsize=12.8, fontweight="bold", color="#102438", y=0.978
    )
    fig.text(
        0.5, 0.938,
        f"Rigidez Hidráulica Anti-Chugging (Pc = 15,5 bar · Voo N₂O 17,45 g/s + EtOH 70% 8,75 g/s) · "
        f"1× Ø 1,20 mm N₂O (ΔP = 3,10 bar = 20,0% Pc) + 4× Ø 0,42 mm EtOH 70% (ΔP = 2,94 bar = 19,0% Pc) · Massa = {mass_g:.1f} g",
        ha="center", fontsize=8.6, color="#33485e"
    )

    # =========================================================================
    # PANEL A (Left, full height): Exact 1:1 2D Dimensioned Front Blueprint
    # =========================================================================
    ax_a = fig.add_subplot(gs[:, 0])
    ax_a.set_facecolor("#ffffff")

    outer_pts = sample_wire_yz(outer_wire, pts_per_mm=4.0)
    ax_a.fill(outer_pts[:, 0], outer_pts[:, 1], color="#e8eef5", edgecolor="#102438", lw=2.0, zorder=2)

    # Dashed reference zones from mating faces (Block 15b_v7 windows + Injector Plate plenums)
    for k in range(8):
        ang = k * 45.0
        w = Wedge((0, 0), 9.10, ang - 15.0, ang + 15.0, width=2.20,
                  facecolor="#dcfce7", edgecolor="#86efac", lw=0.8, ls="--", alpha=0.55, zorder=3)
        ax_a.add_patch(w)
    ax_a.add_patch(Circle((0, 0), 10.15, fill=False, ec="#64748b", lw=0.9, ls=":", zorder=4))
    ax_a.add_patch(Circle((0, 0), 4.60,  fill=False, ec="#b45309", lw=1.1, ls="--", zorder=4))
    ax_a.add_patch(Circle((0, 0), 3.10,  fill=False, ec="#b45309", lw=1.1, ls="--", zorder=4))
    ax_a.add_patch(Circle((0, 0), BCD_R, fill=False, ec="#475569", lw=0.8, ls=(0, (6, 3, 1.5, 3)), zorder=4))

    # 5× exact B-Rep pass-through regenerative slots
    for sw in slot_wires:
        spts = sample_wire_yz(sw, pts_per_mm=4.0)
        ax_a.fill(spts[:, 0], spts[:, 1], color="#fef08a", edgecolor="#a16207", lw=1.4, zorder=5)

    # 7× M3 bolt holes
    for k in range(BOLT_COUNT):
        ang = BOLT_PHASE_RAD + k * 2.0 * math.pi / BOLT_COUNT
        bx, by = BCD_R * math.cos(ang), BCD_R * math.sin(ang)
        ax_a.add_patch(Circle((bx, by), 0.5 * BOLT_HOLE_DIA, facecolor="white", edgecolor="#102438", lw=1.4, zorder=6))

    # 1× Central N2O restrictor orifice (Ø 1.20 mm)
    ax_a.add_patch(Circle((0, 0), 0.5 * OX_RESTR_DIA, facecolor="#1d4ed8", edgecolor="#1e3a8a", lw=1.6, zorder=8))

    # 4× Fuel+Film restrictor orifices (Ø 0.42 mm @ R = 8.00 mm) + highlight ring
    for k in range(FUEL_RESTR_CNT):
        ang = k * 0.5 * math.pi
        fx, fy = FUEL_RESTR_R * math.cos(ang), FUEL_RESTR_R * math.sin(ang)
        ax_a.add_patch(Circle((fx, fy), 0.5 * FUEL_RESTR_DIA, facecolor="#15803d", edgecolor="#052e16", lw=1.4, zorder=9))
        ax_a.add_patch(Circle((fx, fy), 1.15, fill=False, edgecolor="#15803d", lw=0.9, ls=":", zorder=8))

    ax_a.axhline(0, color="#94a3b8", lw=0.6, ls="-.", zorder=1)
    ax_a.axvline(0, color="#94a3b8", lw=0.6, ls="-.", zorder=1)

    ax_a.annotate("1× Furo Central N₂O\nØ 1,20 mm (ou Ø 1,35 bifásico)\nΔP = 3,10 bar (20,0% Pc)",
                  xy=(0.55, 0.25), xytext=(5.5, 19.2),
                  fontsize=8.1, fontweight="bold", color="#1e3a8a",
                  bbox=dict(boxstyle="round,pad=0.30", fc="#eff6ff", ec="#1d4ed8", lw=1.1),
                  arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=1.4))

    ax_a.annotate("4× Furos EtOH 70% (R = 8,00 mm)\nØ 0,42 mm (0°, 90°, 180°, 270°)\nCentrados nas janelas do Bloco 15b_v7\nΔP = 2,94 bar (19,0% Pc)",
                  xy=(8.0, 0.35), xytext=(6.2, -23.3),
                  fontsize=7.9, fontweight="bold", color="#14532d",
                  bbox=dict(boxstyle="round,pad=0.30", fc="#f0fdf4", ec="#15803d", lw=1.1),
                  arrowprops=dict(arrowstyle="->", color="#15803d", lw=1.4))

    ax_a.annotate("5× Rasgos Passantes Regenerativos\n(1:1 câmara Lstar_085 · R = 11,72–12,32)\nEtOH sobe livre até o Bloco 15b_v7",
                  xy=(-11.6, 3.2), xytext=(-24.6, 18.0),
                  fontsize=7.8, fontweight="bold", color="#854d0e",
                  bbox=dict(boxstyle="round,pad=0.30", fc="#fefce8", ec="#ca8a04", lw=1.1),
                  arrowprops=dict(arrowstyle="->", color="#ca8a04", lw=1.4))

    ax_a.annotate("7× Furos M3 (Ø 3,10 mm)\nBCD Ø 30,0 mm\nFlange heptagonal 1:1",
                  xy=(-11.7, -9.4), xytext=(-24.6, -22.2),
                  fontsize=7.8, fontweight="bold", color="#1e293b",
                  bbox=dict(boxstyle="round,pad=0.28", fc="#f8fafc", ec="#475569", lw=1.0),
                  arrowprops=dict(arrowstyle="->", color="#475569", lw=1.3))

    ax_a.annotate("Vedação divisória\nR = 3,10–4,60 mm",
                  xy=(-3.85, -0.4), xytext=(-24.8, -5.2),
                  fontsize=7.4, fontweight="bold", color="#92400e",
                  bbox=dict(boxstyle="round,pad=0.22", fc="#fffbeb", ec="#d97706", lw=0.9),
                  arrowprops=dict(arrowstyle="->", color="#d97706", lw=1.2))

    ax_a.set_xlim(-25.8, 25.8)
    ax_a.set_ylim(-25.8, 25.8)
    ax_a.set_aspect("equal", adjustable="box")
    ax_a.set_xlabel("Y [mm]  (Espessura t = 1,50 mm · Chapa SS 316L corte a laser / microbroca / EDM)", fontsize=8.6)
    ax_a.set_ylabel("Z [mm]", fontsize=8.6)
    ax_a.set_title("A. Desenho Técnico 2D — Vista Frontal da Placa Restritora (X = −18,50 a −17,00 mm)",
                   fontsize=10.0, fontweight="bold", color="#102438", pad=6)
    ax_a.grid(True, ls=":", alpha=0.4)

    # =========================================================================
    # PANEL B (Top Right): Wide Zoomed B-Rep Meridian Half-Section (Y = -4..17 mm)
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.set_facecolor("#ffffff")

    x_lo, x_hi = -31.5, -2.5
    parts_sec = [
        (ch_solid, "#64748b", 1.6, "1. Câmara Lstar_085"),
        (pl_solid, "#1d4ed8", 1.8, "2. Injector Plate (6,0 mm)"),
        (rs_solid, "#d97706", 2.5, "3. Placa Restritora (1,5 mm)"),
        (bk_solid, "#334155", 1.6, "4. Bloco 15b_v7 (recuado 1,5 mm)"),
    ]
    ax_b.axvspan(X_RESTR_BACK, X_RESTR_FRONT, color="#fef3c7", alpha=0.65, zorder=0)

    for shp, col, lw, lbl in parts_sec:
        segs = slice_shape_xy(shp, x_lo, x_hi)
        first = True
        for xs, ys in segs:
            ax_b.plot(xs, ys, color=col, lw=lw, label=(lbl if first else None), zorder=4)
            first = False

    ax_b.axhline(0, color="#64748b", lw=0.8, ls="-.", zorder=2)

    def arrow(p0, p1, col, rad=0.0):
        ax_b.add_patch(FancyArrowPatch(p0, p1, connectionstyle=f"arc3,rad={rad}",
                                       arrowstyle="-|>,head_length=5.5,head_width=3.4",
                                       color=col, lw=1.9, zorder=10))

    # EtOH 70% path: regen slot -> Block 15b_v7 torus -> through Ø0.42 restrictor -> annular plenum -> Fuel & Film
    arrow((-5.5, 12.02), (-21.0, 12.02), "#15803d")
    arrow((-21.6, 11.4), (-21.6, 8.2), "#15803d", rad=0.25)
    arrow((-20.8, 8.0),  (-15.5, 8.0), "#15803d")
    arrow((-14.6, 7.1),  (-9.6, 5.4), "#15803d")
    arrow((-14.6, 8.95), (-9.6, 10.1), "#0d9488")

    # N2O path: center feed -> through Ø1.20 restrictor -> central plenum -> 4× N2O jets
    arrow((-28.5, 0.0),  (-15.2, 0.0), "#2563eb")
    arrow((-14.6, 1.6),  (-9.6, 3.4), "#2563eb")

    ax_b.annotate("Placa Restritora (1,5 mm)\nX = −18,5 a −17,0 mm",
                  xy=(-17.75, 14.5), xytext=(-26.5, 15.0),
                  fontsize=7.6, fontweight="bold", color="#92400e",
                  bbox=dict(boxstyle="round,pad=0.24", fc="#fffbeb", ec="#d97706", lw=1.0),
                  arrowprops=dict(arrowstyle="->", color="#d97706", lw=1.3))
    ax_b.text(-9.2, 14.3, "EtOH 70% sobe livre\npelos 5 rasgos (R = 12 mm)", fontsize=7.5, fontweight="bold", color="#15803d", ha="center",
              bbox=dict(boxstyle="round,pad=0.20", fc="#f0fdf4", ec="#86efac", lw=0.8))
    ax_b.text(-26.2, 1.3, "N₂O central\n1× Ø 1,20 mm\n(ΔP 3,10 bar)", fontsize=7.3, fontweight="bold", color="#1d4ed8", ha="center",
              bbox=dict(boxstyle="round,pad=0.18", fc="#eff6ff", ec="#93c5fd", lw=0.8))
    ax_b.text(-8.0, 7.3, "Fuel (−22°)\n+ Filme (+14°)", fontsize=7.2, fontweight="bold", color="#0f766e", ha="center")
    ax_b.text(-16.5, 5.3, "4× Ø 0,42\n(ΔP 2,94 bar)", fontsize=7.1, fontweight="bold", color="#15803d", ha="left")

    ax_b.set_xlim(x_lo, x_hi)
    ax_b.set_ylim(-4.2, 17.6)
    ax_b.set_aspect("equal", adjustable="box")
    ax_b.set_xlabel("Posição Axial X [mm]  (Bloco 15b_v7 → Placa Restritora → Injector Plate → Câmara)", fontsize=8.4)
    ax_b.set_ylabel("Raio Y [mm]", fontsize=8.4)
    ax_b.set_title("B. Corte Real B-Rep A–A (Z = 0) — Sanduíche na Montagem de 4 Peças & Fluxo dos Propelentes",
                   fontsize=9.6, fontweight="bold", color="#102438", pad=5)
    ax_b.legend(loc="lower left", fontsize=7.2, framealpha=0.95, ncol=2)
    ax_b.grid(True, ls=":", alpha=0.4)

    # =========================================================================
    # PANEL C (Bottom Right): 3D Isometric Render of the Real Restrictor STL
    # =========================================================================
    ax_c = fig.add_subplot(gs[1, 1], projection="3d")
    ax_c.set_facecolor("#eef2f7")

    tris = read_stl_triangles(stl_restr_path)
    t_vis = tris.copy()
    t_vis[:, :, 0] -= 0.5 * (X_RESTR_BACK + X_RESTR_FRONT)
    v0, v1, v2 = t_vis[:, 0, :], t_vis[:, 1, :], t_vis[:, 2, :]
    nrm = np.cross(v1 - v0, v2 - v0)
    nlen = np.linalg.norm(nrm, axis=1, keepdims=True)
    nrm = nrm / np.maximum(nlen, 1e-9)
    light = np.array([0.55, 0.45, 0.70]); light /= np.linalg.norm(light)
    diff = np.clip(np.abs(nrm @ light), 0.28, 1.0)
    base_rgb = np.array([0.84, 0.65, 0.26])
    face_cols = np.clip(diff[:, None] * base_rgb[None, :] + 0.14, 0.0, 1.0)

    poly = Poly3DCollection(t_vis, facecolors=face_cols, edgecolor="none", linewidths=0.0)
    ax_c.add_collection3d(poly)
    ax_c.set_xlim(-9, 9)
    ax_c.set_ylim(-17.5, 17.5)
    ax_c.set_zlim(-17.5, 17.5)
    ax_c.set_box_aspect((0.55, 1.0, 1.0))
    ax_c.view_init(elev=22, azim=-36)
    ax_c.set_xlabel("X [mm]", fontsize=7.3, labelpad=1)
    ax_c.set_ylabel("Y [mm]", fontsize=7.3, labelpad=1)
    ax_c.set_zlabel("Z [mm]", fontsize=7.3, labelpad=1)
    ax_c.tick_params(labelsize=6.6)
    ax_c.set_title("C. Vista Isométrica 3D (Sólido B-Rep Real · SS 316L t = 1,50 mm · 7,8 g)",
                   fontsize=9.6, fontweight="bold", color="#102438", pad=2)

    ax_c.text2D(0.02, 0.96,
                "Bancada Água (100 g/s): REMOVER placa (ΔP = 5,06 bar)\n"
                "Voo EtOH+N₂O (26,2 g/s): INSTALAR placa (ΔP ≈ 3,0 bar = 19–20% Pc)",
                transform=ax_c.transAxes, va="top", fontsize=7.3, fontweight="bold", color="#102438",
                bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#64748b", alpha=0.94))

    plt.subplots_adjust(left=0.045, right=0.975, top=0.892, bottom=0.060)
    for out_p in (
        os.path.join(DOCS_IMG, "Placa_Restritora_7Bolt_Visualizacao.png"),
        os.path.join(ART_DIR,  "Placa_Restritora_7Bolt_Visualizacao.png"),
    ):
        os.makedirs(os.path.dirname(out_p), exist_ok=True)
        fig.savefig(out_p, dpi=180)
        print(f"Saved visual: {out_p}")
    plt.close(fig)


def main():
    print("[Restrictor] Extracting exact 7-bolt flange & 5 regen slot wires from Lstar_085...")
    outer_wire, slot_wires = extract_mating_face_wires(STEP_CHAMBER, X_CH_FACE)

    print("[Restrictor] Building analytical B-Rep Restrictor Plate (t = 1.50 mm SS 316L)...")
    rs_solid = build_restrictor_plate(outer_wire, slot_wires)

    ch_solid = cq.importers.importStep(STEP_CHAMBER).val()
    pl_solid = cq.importers.importStep(STEP_PLATE).val()
    bk_solid = cq.importers.importStep(STEP_BLOCK_0).val().translate(cq.Vector(-RESTR_THICK, 0.0, 0.0))

    # 6-pair Boolean interference audit across ALL 4 parts!
    def clash(a, b):
        inter = a.intersect(b)
        return sum(s.Volume() for s in inter.Solids()) if inter.Solids() else 0.0

    pairs = [
        ("Chamber x Plate",     clash(ch_solid, pl_solid)),
        ("Plate x Restrictor",  clash(pl_solid, rs_solid)),
        ("Restrictor x Block",  clash(rs_solid, bk_solid)),
        ("Chamber x Restrictor",clash(ch_solid, rs_solid)),
        ("Chamber x Block",     clash(ch_solid, bk_solid)),
        ("Plate x Block",       clash(pl_solid, bk_solid)),
    ]
    for name, vol in pairs:
        print(f"  [CLASH] {name:<22}: {vol:.4f} mm³")

    vol_cm3 = rs_solid.Volume() * 1e-3
    mass_g  = vol_cm3 * SS316L_DENSITY
    print(f"[Restrictor] Valid={rs_solid.isValid()} | Faces={len(rs_solid.Faces())} | Vol={vol_cm3:.3f} cm³ | Mass(316L)={mass_g:.2f} g")

    step_restr = os.path.join(BASE_DIR, "Placa_Restritora_7Bolt_15bar.step")
    stl_restr  = os.path.join(STL_DIR,  "07_Placa_Restritora_7Bolt.stl")
    cq.exporters.export(rs_solid, step_restr, exportType="STEP")
    cq.exporters.export(rs_solid, stl_restr,  exportType="STL", tolerance=0.012, angularTolerance=0.08)

    # Export color-coded 4-part STEP assembly!
    assy = cq.Assembly(name="Montagem_4Pecas_Com_Placa_Restritora")
    assy.add(ch_solid, name="01_Camara_Lstar085",         color=cq.Color(0.72, 0.75, 0.79, 1.0))
    assy.add(pl_solid, name="02_InjectorPlate_7Bolt",     color=cq.Color(0.20, 0.48, 0.80, 1.0))
    assy.add(rs_solid, name="03_Placa_Restritora_1_5mm",  color=cq.Color(0.88, 0.65, 0.18, 1.0))
    assy.add(bk_solid, name="04_Bloco_Manifold_15b_v7",   color=cq.Color(0.35, 0.39, 0.44, 1.0))
    step_assy4 = os.path.join(BASE_DIR, "Montagem_4Pecas_Com_Placa_Restritora.step")
    assy.save(step_assy4)
    print(f"[Assembly 4-Part] Exported: {step_assy4}")

    render_visualization(outer_wire, slot_wires, ch_solid, pl_solid, rs_solid, bk_solid, stl_restr, mass_g)


if __name__ == "__main__":
    main()
