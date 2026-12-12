#!/usr/bin/env python3
"""
No-ParaView 3D Deliverables Generator for liquid_motor_l1:
  1. Single-file self-contained 3D glTF / GLB binary model with full colors
     (opens natively in Windows 3D Viewer, PowerPoint, macOS QuickLook, Blender, FreeCAD)
  2. Smooth 36-frame 360-degree OpenGL VTK Turntable Animation (.gif)
     showing the real 270-deg cutaway STL hardware + glowing 4 Mach shock diamonds
"""

import os
import sys
import json
import math
import base64
import struct
import shutil
import numpy as np
import vtk
from PIL import Image

PLUME_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, PLUME_DIR)
import render_3d_full_motor_plume as r3d

RES_DIR  = os.path.join(PLUME_DIR, "results")
REPO_ROOT = os.path.normpath(os.path.join(PLUME_DIR, "..", ".."))
CFD1_RES = os.path.join(REPO_ROOT, "cfd", "assembly_Lstar085", "results")
STL_DIR  = os.path.join(REPO_ROOT, "cad", "assembly_7bolt_Lstar085", "stl")
DOCS_IMG = os.path.join(REPO_ROOT, "docs", "images")
ART_DIR  = "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/a0d582fd-495b-4686-897e-5499260bc24c"


def decimate_poly(poly, reduction=0.78):
    """Lightweight mesh decimation for smooth real-time GLB loading in Windows 3D Viewer."""
    tri = vtk.vtkTriangleFilter()
    tri.SetInputData(poly)
    tri.Update()
    dec = vtk.vtkDecimatePro()
    dec.SetInputConnection(tri.GetOutputPort())
    dec.SetTargetReduction(reduction)
    dec.PreserveTopologyOn()
    dec.Update()
    norm = vtk.vtkPolyDataNormals()
    norm.SetInputConnection(dec.GetOutputPort())
    norm.ComputePointNormalsOn()
    norm.Update()
    return norm.GetOutput()


def gltf_embedded_to_glb(gltf_path, glb_path):
    """Convert an inline-data .gltf (with data: URI buffer) into a single binary .glb."""
    with open(gltf_path, "r", encoding="utf-8") as f:
        gl = json.load(f)

    # Concatenate any data: URI buffers into one binary chunk
    bin_chunks = bytearray()
    for buf in gl.get("buffers", []):
        uri = buf.get("uri", "")
        if uri.startswith("data:"):
            b64 = uri.split(",", 1)[1]
            raw = base64.b64decode(b64)
        else:
            raw = open(os.path.join(os.path.dirname(gltf_path), uri), "rb").read()
        # Pad each buffer to 4-byte boundary
        pad = (4 - (len(raw) % 4)) % 4
        raw_padded = raw + b"\x00" * pad
        bin_chunks.extend(raw_padded)
        del buf["uri"]
        buf["byteLength"] = len(raw)

    # Only valid if 1 buffer (VTK InlineDataOn writes 1 single buffer!)
    json_bytes = json.dumps(gl, separators=(",", ":")).encode("utf-8")
    jpad = (4 - (len(json_bytes) % 4)) % 4
    json_bytes += b" " * jpad

    bpad = (4 - (len(bin_chunks) % 4)) % 4
    bin_chunks.extend(b"\x00" * bpad)

    total_len = 12 + 8 + len(json_bytes) + 8 + len(bin_chunks)
    with open(glb_path, "wb") as out:
        out.write(struct.pack("<III", 0x46546C67, 2, total_len))  # 'glTF', version 2
        out.write(struct.pack("<II", len(json_bytes), 0x4E4F534A))  # 'JSON'
        out.write(json_bytes)
        out.write(struct.pack("<II", len(bin_chunks), 0x004E4942))  # 'BIN\0'
        out.write(bin_chunks)
    print(f"[GLB SAVED] {glb_path} ({os.path.getsize(glb_path)/(1024*1024):.2f} MB)")


def build_scene_renderer(c1, pl, hot_x, hot_r, decimate_cad=False):
    import csv
    actors_cad = [
        (r3d.clip_stl_quarter_cutaway(os.path.join(STL_DIR, "01_Camara_Lstar085.stl")),       (0.68, 0.74, 0.80), 0.60, 1.00),
        (r3d.clip_stl_quarter_cutaway(os.path.join(STL_DIR, "02_InjectorPlate_7Bolt.stl")),   (0.45, 0.66, 0.88), 0.55, 1.00),
        (r3d.clip_stl_quarter_cutaway(os.path.join(STL_DIR, "03_Bloco_Manifold_15b_v7.stl")), (0.48, 0.52, 0.58), 0.45, 0.92),
    ]
    if decimate_cad:
        actors_cad = [(decimate_poly(p, 0.82), rgb, sp, op) for p, rgb, sp, op in actors_cad]

    for stl_name, rgb in [("04_Fluid_N2O.stl", (0.20, 0.60, 1.00)),
                          ("05_Fluid_Fuel.stl", (1.00, 0.55, 0.15)),
                          ("06_Fluid_FilmCooling.stl", (0.10, 0.92, 0.98))]:
        rdr = vtk.vtkSTLReader(); rdr.SetFileName(os.path.join(STL_DIR, stl_name)); rdr.Update()
        poly = decimate_poly(rdr.GetOutput(), 0.5) if decimate_cad else rdr.GetOutput()
        actors_cad.append((poly, rgb, 0.35, 0.95))

    step = 2 if decimate_cad else 1
    sg_ch = r3d.build_revolved_structured_grid(
        c1["x_mm"][::step, ::step], c1["r_mm"][::step, ::step],
        {k: c1[k][::step, ::step] for k in ("M", "T_K", "p_bar", "Y_film")},
        nt=32 if decimate_cad else 48, mod_3d_func=r3d.apply_3d_injector_modulation
    )
    sg_plume = r3d.build_revolved_structured_grid(
        pl["x_mm"][::step, ::step], pl["r_mm"][::step, ::step],
        {k: pl[k][::step, ::step] for k in ("M", "T_K", "p_bar", "Z_exh", "Y_film")},
        nt=32 if decimate_cad else 48, mod_3d_func=None
    )
    cut_ch = r3d.build_meridian_cutaway_polydata(
        c1["x_mm"][::step, ::step], c1["r_mm"][::step, ::step],
        {k: c1[k][::step, ::step] for k in ("M", "T_K", "p_bar", "Y_film")},
        mod_3d_func=r3d.apply_3d_injector_modulation, z_exh_min=None
    )
    cut_pl = r3d.build_meridian_cutaway_polydata(
        pl["x_mm"][::step, ::step], pl["r_mm"][::step, ::step],
        {k: pl[k][::step, ::step] for k in ("M", "T_K", "p_bar", "Z_exh", "Y_film")},
        mod_3d_func=None, z_exh_min=0.08
    )
    streamlines = r3d.build_3d_streamlines_polydata(c1, pl, hot_x, hot_r)

    ren = vtk.vtkRenderer()
    ren.GradientBackgroundOn()
    ren.SetBackground(0.045, 0.065, 0.115)
    ren.SetBackground2(0.095, 0.135, 0.215)

    ren.RemoveAllLights()
    l1 = vtk.vtkLight(); l1.SetPosition(80, 120, 140); l1.SetFocalPoint(45, 0, 0); l1.SetIntensity(1.05); l1.SetColor(1.0, 0.98, 0.95); ren.AddLight(l1)
    l2 = vtk.vtkLight(); l2.SetPosition(-60, -100, 70); l2.SetFocalPoint(20, 0, 0); l2.SetIntensity(0.55); l2.SetColor(0.75, 0.88, 1.0); ren.AddLight(l2)
    l3 = vtk.vtkLight(); l3.SetPosition(140, 40, -90); l3.SetFocalPoint(45, 0, 0); l3.SetIntensity(0.45); l3.SetColor(1.0, 0.85, 0.72); ren.AddLight(l3)

    for poly, rgb, spec, opac in actors_cad:
        m = vtk.vtkPolyDataMapper(); m.SetInputData(poly); m.ScalarVisibilityOff()
        a = vtk.vtkActor(); a.SetMapper(m)
        p = a.GetProperty(); p.SetColor(*rgb); p.SetAmbient(0.18); p.SetDiffuse(0.68); p.SetSpecular(spec); p.SetSpecularPower(42.0); p.SetOpacity(opac)
        ren.AddActor(a)

    lut = r3d.make_vtk_lut("inferno", 350.0, 2450.0)
    for cut_pd, opac_cut in [(cut_ch, 0.96), (cut_pl, 0.88)]:
        m = vtk.vtkPolyDataMapper()
        m.SetInputData(cut_pd)
        m.SetScalarModeToUsePointFieldData()
        m.SelectColorArray("T_K")
        m.SetLookupTable(lut)
        m.SetScalarRange(350.0, 2450.0)
        a = vtk.vtkActor(); a.SetMapper(m)
        a.GetProperty().SetAmbient(0.55); a.GetProperty().SetDiffuse(0.50); a.GetProperty().SetOpacity(opac_cut)
        ren.AddActor(a)

    def add_iso(grid, field_name, iso_val, color_rgb, opacity, ambient=0.80):
        grid.GetPointData().SetActiveScalars(field_name)
        cf = vtk.vtkContourFilter(); cf.SetInputData(grid); cf.SetValue(0, iso_val); cf.Update()
        if cf.GetOutput().GetNumberOfCells() == 0: return
        m = vtk.vtkPolyDataMapper(); m.SetInputConnection(cf.GetOutputPort()); m.ScalarVisibilityOff()
        a = vtk.vtkActor(); a.SetMapper(m)
        p = a.GetProperty(); p.SetColor(*color_rgb); p.SetAmbient(ambient); p.SetDiffuse(0.35); p.SetOpacity(opacity)
        ren.AddActor(a)

    add_iso(sg_plume, "Z_exh", 0.22, (1.00, 0.42, 0.12), 0.18, 0.85)
    add_iso(sg_plume, "T_K", 1150.0, (1.00, 0.72, 0.18), 0.28, 0.90)
    add_iso(sg_plume, "T_K", 1520.0, (1.00, 0.96, 0.78), 0.65, 0.98)
    add_iso(sg_ch, "Y_film", 0.45, (0.20, 0.82, 1.00), 0.24, 0.68)

    m_st = vtk.vtkPolyDataMapper()
    m_st.SetInputData(streamlines)
    m_st.SetScalarModeToUsePointFieldData()
    m_st.SelectColorArray("T_K")
    m_st.SetLookupTable(lut)
    m_st.SetScalarRange(350.0, 2450.0)
    a_st = vtk.vtkActor(); a_st.SetMapper(m_st)
    a_st.GetProperty().SetAmbient(0.55); a_st.GetProperty().SetDiffuse(0.55); a_st.GetProperty().SetOpacity(0.92)
    ren.AddActor(a_st)
    return ren


def main():
    import csv
    c1, _, _ = r3d.load_2d_grid(os.path.join(CFD1_RES, "cfd1_field_com_filme.csv"),
                                ("x_mm", "r_mm", "M", "T_K", "p_bar", "Y_film", "u_ms", "v_ms"))
    pl, _, _ = r3d.load_2d_grid(os.path.join(RES_DIR, "cfd_plume_field.csv"),
                                ("x_mm", "r_mm", "M", "T_K", "p_bar", "Z_exh", "Y_film", "u_ms", "v_ms"))
    hot_rows = list(csv.DictReader(open(os.path.join(CFD1_RES, "brep_hot_contour.csv"))))
    hot_x = np.array([float(r["x_mm"]) for r in hot_rows])
    hot_r = np.array([float(r["r_hot_mm"]) for r in hot_rows])

    # 1. Export single-file binary .GLB (opens natively in Windows 3D Viewer, PowerPoint, Blender!)
    ren_glb = build_scene_renderer(c1, pl, hot_x, hot_r, decimate_cad=True)
    rw_glb = vtk.vtkRenderWindow(); rw_glb.SetOffScreenRendering(1); rw_glb.SetSize(640, 480)
    rw_glb.AddRenderer(ren_glb)
    rw_glb.Render()

    tmp_gltf = os.path.join(RES_DIR, "_tmp_motor_pluma.gltf")
    glb_out  = os.path.join(RES_DIR, "cfd3d_motor_pluma_colorido.glb")
    exp = vtk.vtkGLTFExporter()
    exp.SetRenderWindow(rw_glb)
    exp.SetFileName(tmp_gltf)
    exp.InlineDataOn()
    exp.SaveNormalOn()
    exp.Write()
    gltf_embedded_to_glb(tmp_gltf, glb_out)
    os.remove(tmp_gltf)

    # 2. Render smooth 36-frame 360-degree OpenGL Turntable GIF!
    ren_gif = build_scene_renderer(c1, pl, hot_x, hot_r, decimate_cad=False)
    rw_gif = vtk.vtkRenderWindow(); rw_gif.SetOffScreenRendering(1); rw_gif.SetSize(840, 440); rw_gif.SetMultiSamples(4)
    rw_gif.AddRenderer(ren_gif)

    cam = ren_gif.GetActiveCamera()
    cam.SetViewAngle(25.0)
    focal = (48.0, 0.0, 0.0)
    radius = 225.0
    frames = []
    n_frames = 36
    w2i = vtk.vtkWindowToImageFilter()
    w2i.SetInput(rw_gif)
    w2i.SetInputBufferTypeToRGB()
    w2i.ReadFrontBufferOff()

    for k in range(n_frames):
        ang = math.radians(35.0 + k * (360.0 / n_frames))
        elev = math.radians(24.0 + 8.0 * math.sin(2.0 * math.pi * k / n_frames))
        cx = focal[0] + radius * math.cos(elev) * math.sin(ang) * 0.55
        cy = radius * math.cos(elev) * math.cos(ang)
        cz = radius * math.sin(elev)
        cam.SetPosition(cx, cy, cz)
        cam.SetFocalPoint(*focal)
        cam.SetViewUp(0.0, 0.0, 1.0)
        ren_gif.ResetCameraClippingRange()
        rw_gif.Render()
        w2i.Modified()
        w2i.Update()

        vtk_img = w2i.GetOutput()
        w, h, _ = vtk_img.GetDimensions()
        arr = vtk.util.numpy_support.vtk_to_numpy(vtk_img.GetPointData().GetScalars()).reshape(h, w, 3)
        arr = np.flipud(arr)
        frames.append(Image.fromarray(arr).quantize(colors=192, method=Image.Quantize.MEDIANCUT))

    gif_repo = os.path.join(DOCS_IMG, "cfd3d_turntable_360_motor_pluma.gif")
    frames[0].save(gif_repo, save_all=True, append_images=frames[1:], duration=95, loop=0, optimize=True)
    if os.path.isdir(ART_DIR):
        shutil.copy2(gif_repo, os.path.join(ART_DIR, "cfd3d_turntable_360_motor_pluma.gif"))
    print(f"[GIF SAVED] {gif_repo} ({os.path.getsize(gif_repo)/(1024*1024):.2f} MB)")


if __name__ == "__main__":
    main()
