#!/usr/bin/env python3
"""
Exact Analytical B-Rep CAD (.STEP / ISO 10303-21 AP214) Exporter for
ShapeKernel.FilmCoolingInjector — Bipropellant Impinging + Film-Cooling Injector Plate.

Synthesizes true analytical OpenCASCADE NURBS/B-Rep solids (exact cylinders, planes,
tangent circular-arc scalloped flange fillets, and inclined metering orifices — ZERO STL
faceting!) synced 1:1 with FilmCoolingInjectorSpec & HybridChamberSpec.
"""

import os
import math
import cadquery as cq

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR  = os.path.join(BASE_DIR, "bin", "Release", "net9.0", "Output_STL")

# =============================================================================
# EXACT PARAMETERS SYNCED 1:1 WITH FilmCoolingInjectorSpec & HybridChamberSpec
# Coordinate system: X = thrust axis (+X into combustion chamber, -X upstream)
# =============================================================================
X_MATE          = -0.20   # Flat chamber mating face (0.20 mm assembly clearance to X = 0)
PLATE_FLOOR_T   = 4.00    # Orifice metering plate thickness [mm]
PLENUM_WALL_H   = 3.00    # Raised flange & dividing ring height [mm]
X_FLOOR         = X_MATE - PLATE_FLOOR_T         # -4.20 mm
X_BACK          = X_FLOOR - PLENUM_WALL_H        # -7.20 mm
TOTAL_H         = PLATE_FLOOR_T + PLENUM_WALL_H  # 7.00 mm

PLENUM_FILLET_R = 0.35    # Concave root fillet at plenum floor-wall junctions [mm]
INLET_FILLET_R  = 0.14    # Subtle hydraulic entry fillet on upstream orifice rims [mm]

# 6-Bolt Scalloped Flange matching HybridHeatSinkChamber (SuperDracoFractalFlange)
BOLT_COUNT      = 6
BCD_R           = 17.80   # Ø 35.6 mm BCD
BOLT_HOLE_DIA   = 4.40    # M4 clearance
EAR_R           = 3.80
RIM_BASE_R      = 16.75
EAR_BLEND_R     = max(1.85, 0.74 * EAR_R)        # 2.812 mm exact tangent fillet
BOLT_PHASE_RAD  = -0.5 * math.pi                 # Bolts at -90°, -30°, +30°, +90°, +150°, -150°

# Concentric Plenum Radii
R_DIV_IN        = 3.15    # Inner N2O plenum radius
R_DIV_OUT       = 4.75    # Central dividing ring outer radius (wall = 1.60 mm)
R_PLENUM_OUT    = 10.60   # Outer annular Fuel + Film plenum radius

# Inclined Channel Arrays (phase = 0 rad -> 0°, 90°, 180°, 270°)
# Calibrated for N2O / Etanol 70% @ O/F_core = 3.20 -> 40.14% fuel-side = 13.77% total film cooling!
OX_COUNT,   OX_DIA,   OX_R_IN,   OX_ANG_DEG   = 4, 1.05, 1.65, +22.0
FUEL_COUNT, FUEL_DIA, FUEL_R_IN, FUEL_ANG_DEG = 4, 0.95, 7.35, -22.0
FILM_COUNT, FILM_DIA, FILM_R_IN, FILM_ANG_DEG = 8, 0.55, 9.25, +14.0

SS316L_DENSITY_G_CM3 = 7.99


def make_yz_plane(x_coord: float) -> cq.Plane:
    """Returns a CadQuery Plane on X = x_coord with local (u, v) = (Y, Z) and normal +X."""
    return cq.Plane(origin=(x_coord, 0.0, 0.0), xDir=(0.0, 1.0, 0.0), normal=(1.0, 0.0, 0.0))


def build_exact_scalloped_flange_solid() -> cq.Solid:
    """
    Constructs the exact 24-arc G1-tangent scalloped 6-bolt flange extrusion along X in [X_BACK..X_MATE],
    mathematically identical to SdfOps.RoundUnion(r - RIM_BASE_R, dBolt - EAR_R, EAR_BLEND_R).
    """
    pl = make_yz_plane(X_BACK)

    # Start with base circular rim cylinder along +X
    body = cq.Workplane(pl).circle(RIM_BASE_R).extrude(TOTAL_H)

    # Union the 6 circular bolt ears
    for k in range(BOLT_COUNT):
        th = BOLT_PHASE_RAD + k * (2.0 * math.pi / BOLT_COUNT)
        cy = BCD_R * math.cos(th)
        cz = BCD_R * math.sin(th)
        ear = cq.Workplane(pl).center(cy, cz).circle(EAR_R).extrude(TOTAL_H)
        body = body.union(ear)

    # Apply exact rolling-ball concave tangent fillet (R = EAR_BLEND_R = 2.812 mm) to all 12 X-parallel seam edges!
    body = body.edges("|X").fillet(EAR_BLEND_R)
    return body.val()


def make_inclined_cylinder(
    r_in: float,
    angle_deg: float,
    dia_mm: float,
    phi_rad: float,
    overshoot_up: float = 1.20,
    overshoot_dn: float = 1.20,
) -> cq.Solid:
    """Builds an exact analytical inclined cylinder along the orifice axis."""
    r_out = r_in + PLATE_FLOOR_T * math.tan(math.radians(angle_deg))
    c, s = math.cos(phi_rad), math.sin(phi_rad)
    p0 = cq.Vector(X_FLOOR, r_in * c, r_in * s)
    p1 = cq.Vector(X_MATE,  r_out * c, r_out * s)
    axis = (p1 - p0).normalized()
    length = (p1 - p0).Length + overshoot_up + overshoot_dn
    p_start = p0 - axis * overshoot_up
    return cq.Solid.makeCylinder(0.5 * dia_mm, length, p_start, axis)


def build_channel_array_compound(count: int, dia_mm: float, r_in: float, angle_deg: float, phase_rad: float = 0.0) -> cq.Compound:
    solids = []
    for k in range(count):
        phi = phase_rad + k * (2.0 * math.pi / count)
        solids.append(make_inclined_cylinder(r_in, angle_deg, dia_mm, phi))
    return cq.Compound.makeCompound(solids)


def build_injector_brep():
    """Synthesizes both the exact B-Rep Solid Injector Plate and the 2-circuit CFD Fluid Core."""
    # 1. Exact Scalloped 6-Bolt Flange Solid (before holes & plenums)
    flange_blank = build_exact_scalloped_flange_solid()
    plate = cq.Workplane(obj=flange_blank)

    # 2. Subtract 6× M4 Clearance Through-Bolt Holes
    pl_back = make_yz_plane(X_BACK - 1.0)
    bolt_pts = [
        (
            BCD_R * math.cos(BOLT_PHASE_RAD + k * (2.0 * math.pi / BOLT_COUNT)),
            BCD_R * math.sin(BOLT_PHASE_RAD + k * (2.0 * math.pi / BOLT_COUNT)),
        )
        for k in range(BOLT_COUNT)
    ]
    bolts = cq.Workplane(pl_back).pushPoints(bolt_pts).circle(0.5 * BOLT_HOLE_DIA).extrude(TOTAL_H + 2.0)
    plate = plate.cut(bolts)

    # 3. Subtract Recessed Upstream Plenums (Inner Circular N2O + Outer Annular Fuel/Film)
    pl_plenum = make_yz_plane(X_BACK - 1.0)
    ox_plenum_cutter = cq.Workplane(pl_plenum).circle(R_DIV_IN).extrude(PLENUM_WALL_H + 1.0)
    fuel_plenum_cutter = (
        cq.Workplane(pl_plenum)
        .circle(R_PLENUM_OUT)
        .circle(R_DIV_OUT)
        .extrude(PLENUM_WALL_H + 1.0)
    )
    plate = plate.cut(ox_plenum_cutter).cut(fuel_plenum_cutter)

    # Apply exact 0.35 mm concave root fillets along the 3 circular plenum floor edges at X = X_FLOOR!
    floor_wall_edges = (
        plate.edges(cq.selectors.BoxSelector(
            (X_FLOOR - 0.05, -R_PLENUM_OUT - 0.5, -R_PLENUM_OUT - 0.5),
            (X_FLOOR + 0.05, +R_PLENUM_OUT + 0.5, +R_PLENUM_OUT + 0.5),
        ))
    )
    plate = floor_wall_edges.fillet(PLENUM_FILLET_R)

    # 4. Subtract 16 Inclined Metering Orifices (4× N2O, 4× Fuel, 8× Film Cooling)
    ox_chans   = build_channel_array_compound(OX_COUNT,   OX_DIA,   OX_R_IN,   OX_ANG_DEG)
    fuel_chans = build_channel_array_compound(FUEL_COUNT, FUEL_DIA, FUEL_R_IN, FUEL_ANG_DEG)
    film_chans = build_channel_array_compound(FILM_COUNT, FILM_DIA, FILM_R_IN, FILM_ANG_DEG)

    plate = plate.cut(ox_chans).cut(fuel_chans).cut(film_chans)

    # Apply subtle 0.18 mm hydraulic inlet fillet on the 16 elliptical channel entry edges at X = X_FLOOR
    try:
        inlet_edges = plate.edges(cq.selectors.BoxSelector(
            (X_FLOOR - 0.05, -R_PLENUM_OUT + 0.35, -R_PLENUM_OUT + 0.35),
            (X_FLOOR + 0.05, +R_PLENUM_OUT - 0.35, +R_PLENUM_OUT - 0.35),
        ))
        # Keep only the 16 orifice ellipse edges (exclude the 3 already-filleted plenum wall rings)
        orifice_edges = [
            e for e in inlet_edges.vals()
            if e.Length() < 10.0  # Elliptical orifice perimeter is 2.2..4.4 mm; plenum rings are >= 19.8 mm
        ]
        if len(orifice_edges) == (OX_COUNT + FUEL_COUNT + FILM_COUNT):
            plate = plate.newObject(orifice_edges).fillet(INLET_FILLET_R)
            print(f"[STEP] Applied exact {INLET_FILLET_R:.2f} mm hydraulic entry fillets to all {len(orifice_edges)} orifice inlets.")
    except Exception as ex:
        print(f"[STEP] Note: skipped inlet micro-fillet ({ex}); crisp machined orifice edges preserved.")

    plate_solid = plate.val()

    # 5. Synthesize exact 2-circuit CFD Fluid Core B-Rep (Circuit 1 = N2O, Circuit 2 = Fuel + Film)
    pl_clip = make_yz_plane(X_BACK)
    clip_slab = cq.Workplane(pl_clip).circle(R_PLENUM_OUT + 1.0).extrude(TOTAL_H).val()

    ox_plenum_exact   = cq.Workplane(pl_clip).circle(R_DIV_IN).extrude(PLENUM_WALL_H).val()
    fuel_plenum_exact = cq.Workplane(pl_clip).circle(R_PLENUM_OUT).circle(R_DIV_OUT).extrude(PLENUM_WALL_H).val()

    ox_fluid = cq.Workplane(obj=ox_plenum_exact).union(ox_chans).intersect(clip_slab).val()
    fuel_fluid = (
        cq.Workplane(obj=fuel_plenum_exact)
        .union(fuel_chans)
        .union(film_chans)
        .intersect(clip_slab)
        .val()
    )
    fluid_compound = cq.Compound.makeCompound([ox_fluid, fuel_fluid])

    return plate_solid, fluid_compound


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    print("[STEP] Synthesizing exact analytical OpenCASCADE B-Rep solids for FilmCoolingInjectorPlate...")
    plate_solid, fluid_compound = build_injector_brep()

    # Geometry & B-Rep validation audit
    vol_mm3 = plate_solid.Volume()
    mass_g  = (vol_mm3 * 1e-3) * SS316L_DENSITY_G_CM3
    bb      = plate_solid.BoundingBox()
    n_solids = len(plate_solid.Solids())
    n_shells = len(plate_solid.Shells())
    n_faces  = len(plate_solid.Faces())
    valid    = plate_solid.isValid()

    fluid_vol_mm3  = fluid_compound.Volume()
    fluid_n_solids = len(fluid_compound.Solids())
    fluid_valid    = fluid_compound.isValid()

    step_plate_out   = os.path.join(OUT_DIR, "FilmCoolingInjector_01_Plate_SS316L.step")
    step_plate_local = os.path.join(BASE_DIR, "FilmCoolingInjector_Plate_SS316L.step")
    step_fluid_out   = os.path.join(OUT_DIR, "FilmCoolingInjector_06_CompleteFluid_CFD.step")

    for path in (step_plate_out, step_plate_local):
        cq.exporters.export(plate_solid, path, exportType="STEP")
    cq.exporters.export(fluid_compound, step_fluid_out, exportType="STEP")

    kb_plate = os.path.getsize(step_plate_out) / 1024.0
    kb_fluid = os.path.getsize(step_fluid_out) / 1024.0

    print("======================================================================================================")
    print(" ANALYTICAL B-REP STEP EXPORT (ISO 10303-21 AP214) — FILM-COOLING INJECTOR PLATE")
    print("======================================================================================================")
    print(f" [SOLID PLATE] Valid={valid} | Solids={n_solids} | Shells={n_shells} | Analytical Faces={n_faces}")
    print(f"               Volume = {vol_mm3:.2f} mm³ | Mass (SS 316L) = {mass_g:.2f} g (VDB ref = 48.0 g)")
    print(f"               BBox X = [{bb.xmin:.3f}, {bb.xmax:.3f}] mm | Y = [{bb.ymin:.3f}, {bb.ymax:.3f}] | Z = [{bb.zmin:.3f}, {bb.zmax:.3f}]")
    print(f"               STEP   = {step_plate_out} ({kb_plate:.1f} KB)")
    print(f"               Copy   = {step_plate_local} ({kb_plate:.1f} KB)")
    print(f" [FLUID CORE]  Valid={fluid_valid} | Isolated Circuits (Solids)={fluid_n_solids} (1=N2O, 2=Fuel+Film)")
    print(f"               Volume = {fluid_vol_mm3:.2f} mm³ | STEP = {step_fluid_out} ({kb_fluid:.1f} KB)")
    print("======================================================================================================")

    if not valid or n_solids != 1 or n_shells != 1:
        raise RuntimeError("B-Rep validation failed on solid injector plate!")
    if not fluid_valid or fluid_n_solids != 2:
        raise RuntimeError("B-Rep validation failed on 2-circuit CFD fluid core!")


if __name__ == "__main__":
    main()
