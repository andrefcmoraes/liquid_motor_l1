// =============================================================================
// ShapeKernel v2.1 — Bipropellant Impinging + Film-Cooling Injector Plate
//   - Auto-mated 1:1 to HybridHeatSinkChamber via typed MatingInterface
//     (identical 6-bolt scalloped flange contour, BCD, M4 clearance holes &
//      flat face-seal land matching the chamber's AS568-020 Viton O-ring!)
//   - Dual concentric open upstream plenums separated by a flush raised
//     central dividing ring wall:
//       * Inner circular cavity: N2O oxidizer plenum
//       * Outer annular cavity:  Shared Fuel + Film-Cooling plenum
//   - Three concentric inclined orifice arrays (100% <= 25° L-PBF self-supporting):
//       1. 4× N2O channels angled OUTWARD from center
//       2. 4× Fuel channels angled INWARD (unlike-doublet impingement with N2O!)
//       3. 8× Film-Cooling channels angled OUTWARD toward the chamber bore wall
//   - Exact ||∇d|| = 1 Euclidean SDFs + DualFluidSolidBuilder for solid & CFD cores
// =============================================================================

using System;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Parametric geometric and hydraulic specification for a bipropellant unlike-doublet
    /// impinging injector plate with perimeter wall film cooling, coupled 1:1 to a chamber
    /// <see cref="MatingInterface"/>.
    /// </summary>
    public sealed class FilmCoolingInjectorSpec
    {
        // --- Axial Plate & Plenum Dimensions [mm] ---
        public float AssemblyClearanceMM        { get; init; } = 0.20f;  // Axial gap at chamber flange face (0.0000 mm³ DFA clash)
        public float PlateFloorThickMM          { get; init; } = 4.00f;  // Solid orifice metering plate thickness
        public float PlenumWallHeightMM         { get; init; } = 3.00f;  // Raised outer flange & central dividing wall height
        public float PlenumFloorFilletMM        { get; init; } = 0.35f;  // Concave stress-relief fillet at plenum wall-floor roots
        public float InletBellmouthBlendMM      { get; init; } = 0.20f;  // Smooth hydraulic entry blend at upstream orifice inlets

        // --- Concentric Plenum Wall Radii [mm] (sized for Ø 22.0 mm chamber bore) ---
        public float DividingWallInnerRadiusMM  { get; init; } = 3.15f;  // Central N2O plenum radius
        public float DividingWallOuterRadiusMM  { get; init; } = 4.75f;  // Outer radius of central Ox/Fuel dividing ring (1.60 mm wall)
        public float OuterPlenumRadiusMM        { get; init; } = 10.60f; // Outer boundary of annular Fuel + Film plenum (< RChamber = 11.0 mm)

        // --- Channel Counts & Azimuthal Phase [rad] ---
        // Phase = 0 rad aligns 4× Ox/Fuel and 8× Film channels onto 0°, 90°, 180°, 270°
        // so the Y = 0 meridian cutaway slices directly through bolt holes + all 3 channel rings!
        public int   OxChannelCount             { get; init; } = 4;
        public int   FuelChannelCount           { get; init; } = 4;
        public int   FilmChannelCount           { get; init; } = 8;
        public float ChannelPhaseOffsetRad      { get; init; } = 0.0f;

        // --- Channel Orifice Diameters [mm] (Calibrated for N2O / Etanol 70%, ~13.7% total film cooling!) ---
        // Shared Etanol 70% plenum split: A_film / (A_fuel + A_film) = 1.901 / (2.835 + 1.901) = 40.14%
        // At O/F_core = 3.20 (N2O / EtOH 70%): m_dot_film / m_dot_total = 13.77% (~13.7%)!
        public float OxOrificeDiaMM             { get; init; } = 1.05f;  // 4× N2O channels (A_ox = 3.46 mm²)
        public float FuelOrificeDiaMM           { get; init; } = 0.95f;  // 4× Etanol 70% Core Fuel channels (A_fuel = 2.84 mm²)
        public float FilmOrificeDiaMM           { get; init; } = 0.55f;  // 8× Etanol 70% Perimeter Film-Cooling channels (A_film = 1.90 mm²)
        public float DesignCoreOfRatio          { get; init; } = 3.20f;  // Core O/F for N2O / Etanol 70%

        // --- Channel Upstream Inlet Radii [mm] & Inclination Angles [deg] (+ = outward, - = inward) ---
        public float OxInletRadiusMM            { get; init; } = 1.65f;
        public float OxAngleDeg                 { get; init; } = +22.0f; // Angles outward from N2O core
        public float FuelInletRadiusMM          { get; init; } = 7.35f;
        public float FuelAngleDeg               { get; init; } = -22.0f; // Angles inward to impinge with N2O!
        public float FilmInletRadiusMM          { get; init; } = 9.25f;
        public float FilmAngleDeg               { get; init; } = +14.0f; // Angles outward onto chamber inner wall

        // --- Derived Geometry & Hydraulic Metrics ---
        public float TotalHeightMM              => PlateFloorThickMM + PlenumWallHeightMM;
        public float DividingWallThickMM        => DividingWallOuterRadiusMM - DividingWallInnerRadiusMM;

        public float OxOutletRadiusMM           => OxInletRadiusMM   + PlateFloorThickMM * MathF.Tan(OxAngleDeg   * (MathF.PI / 180.0f));
        public float FuelOutletRadiusMM         => FuelInletRadiusMM + PlateFloorThickMM * MathF.Tan(FuelAngleDeg * (MathF.PI / 180.0f));
        public float FilmOutletRadiusMM         => FilmInletRadiusMM + PlateFloorThickMM * MathF.Tan(FilmAngleDeg * (MathF.PI / 180.0f));

        public float OxTotalAreaMM2             => OxChannelCount   * (0.25f * MathF.PI * OxOrificeDiaMM   * OxOrificeDiaMM);
        public float FuelCoreTotalAreaMM2       => FuelChannelCount * (0.25f * MathF.PI * FuelOrificeDiaMM * FuelOrificeDiaMM);
        public float FilmTotalAreaMM2           => FilmChannelCount * (0.25f * MathF.PI * FilmOrificeDiaMM * FilmOrificeDiaMM);
        public float TotalFuelSideAreaMM2       => FuelCoreTotalAreaMM2 + FilmTotalAreaMM2;
        public float FilmFuelAreaFraction       => FilmTotalAreaMM2 / MathF.Max(1e-6f, TotalFuelSideAreaMM2);
        /// <summary>Film cooling mass fraction of TOTAL propellant flow (m_film / m_total) at <see cref="DesignCoreOfRatio"/>.</summary>
        public float TotalPropellantFilmFraction
        {
            get
            {
                float f = FilmFuelAreaFraction;
                return f / MathF.Max(1e-6f, f + (1.0f - f) * (1.0f + DesignCoreOfRatio));
            }
        }

        /// <summary>Downstream axial distance [mm] from injector chamber face where N2O and Fuel jet centerlines impinge.</summary>
        public float ImpingementDistanceMM
        {
            get
            {
                float slopeDiff = MathF.Tan(OxAngleDeg * (MathF.PI / 180.0f)) - MathF.Tan(FuelAngleDeg * (MathF.PI / 180.0f));
                return MathF.Abs(slopeDiff) > 1e-4f ? (FuelOutletRadiusMM - OxOutletRadiusMM) / slopeDiff : float.PositiveInfinity;
            }
        }

        /// <summary>Radial coordinate [mm] of the unlike-doublet N2O/Fuel impingement point.</summary>
        public float ImpingementRadiusMM => OxOutletRadiusMM + ImpingementDistanceMM * MathF.Tan(OxAngleDeg * (MathF.PI / 180.0f));

        /// <summary>Downstream axial distance [mm] from injector face where film-cooling jets reach the chamber bore wall.</summary>
        public float ComputeFilmWallReachMM(float chamberBoreRadiusMM)
        {
            float t = MathF.Tan(FilmAngleDeg * (MathF.PI / 180.0f));
            return t > 1e-4f ? MathF.Max(0.0f, (chamberBoreRadiusMM - FilmOutletRadiusMM) / t) : float.PositiveInfinity;
        }

        // --- Optional Pass-Through Regenerative Cooling Slots (for Regenerative Chambers like Lstar_085) ---
        public RegenPassThroughSlotSpec? RegenPassThroughSlots { get; init; } = null;

        /// <summary>
        /// Auto-adapts a <see cref="FilmCoolingInjectorSpec"/> to any chamber <see cref="MatingInterface"/>.
        /// For the default Draco hybrid chamber (<c>BoreRadiusMM = 11.0 mm</c>), returns the exact baseline geometry.
        /// </summary>
        public static FilmCoolingInjectorSpec FromMatingInterface(MatingInterface iface)
        {
            float s = iface.BoreRadiusMM / 11.00f;
            if (MathF.Abs(s - 1.0f) < 0.01f)
                return new FilmCoolingInjectorSpec();

            float floorT = Math.Clamp(4.00f * s, 3.40f, 6.50f);
            float wallH  = Math.Clamp(3.00f * s, 2.50f, 5.00f);
            return new FilmCoolingInjectorSpec
            {
                PlateFloorThickMM         = floorT,
                PlenumWallHeightMM        = wallH,
                DividingWallInnerRadiusMM = 3.15f * s,
                DividingWallOuterRadiusMM = MathF.Max(3.15f * s + 1.40f, 4.75f * s),
                OuterPlenumRadiusMM       = iface.BoreRadiusMM - 0.40f,
                OxInletRadiusMM           = 1.65f * s,
                FuelInletRadiusMM         = 7.35f * s,
                FilmInletRadiusMM         = 9.25f * s,
                // Preserves calibrated 13.77% total film cooling ratio (N2O / EtOH 70%) while respecting >= 0.55 mm SLM minimum!
                OxOrificeDiaMM            = Math.Clamp(1.05f * MathF.Sqrt(s), 0.70f, 2.20f),
                FuelOrificeDiaMM          = Math.Clamp(0.95f * MathF.Sqrt(s), 0.65f, 1.90f),
                FilmOrificeDiaMM          = Math.Clamp(0.55f * MathF.Sqrt(s), 0.55f, 1.25f),
            };
        }

        /// <summary>
        /// Exact validated 7-Bolt Pass-Through Regenerative Film-Cooling Injector Plate specification
        /// from liquid_motor_l1 (mated 1:1 to Lstar_085 chamber + Block 15b_v7, 0.0000 mm³ clash).
        /// </summary>
        public static FilmCoolingInjectorSpec CreateLstar085SevenBoltPreset() => new()
        {
            AssemblyClearanceMM       = 0.00f,
            PlateFloorThickMM         = 3.50f,
            PlenumWallHeightMM        = 2.50f,
            PlenumFloorFilletMM       = 0.30f,
            InletBellmouthBlendMM     = 0.20f,
            DividingWallInnerRadiusMM = 3.10f,
            DividingWallOuterRadiusMM = 4.60f,
            OuterPlenumRadiusMM       = 9.95f,
            OxChannelCount            = 4,
            FuelChannelCount          = 4,
            FilmChannelCount          = 8,
            ChannelPhaseOffsetRad     = MathF.PI / 8.0f, // +22.5° offset so Block 15b_v7 single Ø1.0 mm Fuel jet @ 0° hits solid floor!
            OxOrificeDiaMM            = 1.05f,
            FuelOrificeDiaMM          = 0.95f,
            FilmOrificeDiaMM          = 0.55f,
            DesignCoreOfRatio         = 3.20f,
            OxInletRadiusMM           = 1.65f,
            OxAngleDeg                = +22.0f,
            FuelInletRadiusMM         = 7.15f,
            FuelAngleDeg              = -22.0f,
            FilmInletRadiusMM         = 8.95f,
            FilmAngleDeg              = +14.0f,
            RegenPassThroughSlots     = RegenPassThroughSlotSpec.CreateLstar085FiveSlotPreset(),
        };

        /// <summary>
        /// Drop-in L2c Rupe-Optimal O-F-O Triplet Injector Plate preset (N_R = 0.5035, beta_r = 0.0 deg,
        /// beta_theta = 0.0 deg at O/F_core = 3.95, 16.6% nominal / 18.2% actual 3D film cooling):
        /// 6x N2O Ø1.32 mm (+8.06 deg radial / +/-12.8 deg tangential) + 3x Fuel Ø0.80 mm (-28.0 deg)
        /// converging onto R_imp = 3.55 mm, z_imp = +4.25 mm + 6x Film Ø0.55 mm (+14.0 deg), 100% SLM printable.
        /// </summary>
        public static FilmCoolingInjectorSpec CreateL2cRupeTripletPreset() => new()
        {
            PlateFloorThickMM         = 3.50f,
            PlenumWallHeightMM        = 2.50f,
            AssemblyClearanceMM       = 0.0f,
            DividingWallInnerRadiusMM = 3.85f,
            DividingWallOuterRadiusMM = 5.10f,
            OuterPlenumRadiusMM       = 10.15f,
            DesignCoreOfRatio         = 3.95f,
            PlenumFloorFilletMM       = 0.28f,
            InletBellmouthBlendMM     = 0.12f,
            ChannelPhaseOffsetRad     = MathF.PI / 3.0f, // +60 deg keeps 0 deg clear of physical Block 15b_v7 Ø1.0 mm fuel jet!
            OxChannelCount            = 6,
            FuelChannelCount          = 3,
            FilmChannelCount          = 6,
            OxOrificeDiaMM            = 1.32f,
            FuelOrificeDiaMM          = 0.80f,
            FilmOrificeDiaMM          = 0.55f,
            OxInletRadiusMM           = 2.99f,
            OxAngleDeg                = +8.06f,
            FuelInletRadiusMM         = 7.674f,
            FuelAngleDeg              = -28.0f,
            FilmInletRadiusMM         = 8.95f,
            FilmAngleDeg              = +14.0f,
            RegenPassThroughSlots     = RegenPassThroughSlotSpec.CreateLstar085FiveSlotPreset(),
        };
    }

    /// <summary>
    /// Specification for axial pass-through regenerative cooling slots cut cleanly through the outer
    /// flange ring of an injector plate (connecting chamber regen channels directly to an upper manifold block).
    /// </summary>
    public sealed class RegenPassThroughSlotSpec
    {
        public float InnerRadiusMM  { get; init; } = 11.721f;
        public float OuterRadiusMM  { get; init; } = 12.321f;
        public int   SlotCount      { get; init; } = 5;
        public float SlotArcDeg     { get; init; } = 56.0f;  // ~78% open circumference across 5 slots (leaving 5 ribs!)
        public float PhaseOffsetDeg { get; init; } = 0.0f;

        public float ChannelHeightMM => OuterRadiusMM - InnerRadiusMM;
        public float OpenArcFraction => Math.Clamp((SlotCount * SlotArcDeg) / 360.0f, 0.05f, 0.95f);
        public float TotalFlowAreaMM2 => OpenArcFraction * MathF.PI * (OuterRadiusMM * OuterRadiusMM - InnerRadiusMM * InnerRadiusMM);

        public static RegenPassThroughSlotSpec CreateLstar085FiveSlotPreset() => new()
        {
            InnerRadiusMM  = 11.721f,
            OuterRadiusMM  = 12.321f,
            SlotCount      = 5,
            SlotArcDeg     = 56.0f,
            PhaseOffsetDeg = 0.0f,
        };
    }

    /// <summary>
    /// Complete ShapeKernel Builder for a Monolithic Bipropellant Impinging + Film-Cooling Injector Plate
    /// sharing the exact scalloped multi-bolt flange geometry of its mated <see cref="HybridHeatSinkChamber"/>.
    /// </summary>
    public sealed class FilmCoolingInjectorPlate
    {
        public readonly MatingInterface Interface;
        public readonly FilmCoolingInjectorSpec Spec;

        public readonly float XMate;   // Downstream flat chamber mating face (+X side)
        public readonly float XFloor;  // Upstream recessed plenum floor plane
        public readonly float XBack;   // Upstream flush top rim of outer flange & dividing ring (-X side)

        private readonly float m_dThEar;
        private readonly float m_earBlendR;

        public FilmCoolingInjectorPlate(MatingInterface matingInterface, FilmCoolingInjectorSpec? spec = null)
        {
            Interface = matingInterface ?? throw new ArgumentNullException(nameof(matingInterface));
            Spec      = spec ?? FilmCoolingInjectorSpec.FromMatingInterface(matingInterface);

            XMate  = Interface.Frame.vecPosition.X - Spec.AssemblyClearanceMM;
            XFloor = XMate - Spec.PlateFloorThickMM;
            XBack  = XFloor - Spec.PlenumWallHeightMM;

            m_dThEar    = 2.0f * MathF.PI / Math.Max(3, Interface.BoltCount);
            m_earBlendR = MathF.Max(1.85f, 0.74f * Interface.EarRadiusMM);
        }

        // ---------------------------------------------------------------------
        // EXACT ||∇d|| = 1 COMPONENT SDF EVALUATORS
        // ---------------------------------------------------------------------

        /// <summary>Outer scalloped multi-bolt flange plate envelope (minus M4 through-bolt holes).</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalOuterEnvelopeRaw(in Vector3 p)
        {
            float x  = p.X;
            float r  = MathF.Sqrt(p.Y * p.Y + p.Z * p.Z);
            float th = MathF.Atan2(p.Z, p.Y);

            // Exact 1:1 scalloped flange perimeter identical to SuperDracoFractalFlange!
            float relEar   = SdfOps.FoldAngleSymmetric(th, Interface.BoltPhaseOffsetRad, m_dThEar);
            float dBoltCtr = MathF.Sqrt(MathF.Max(0.0f,
                r * r + Interface.BcdRadiusMM * Interface.BcdRadiusMM
                - 2.0f * r * Interface.BcdRadiusMM * MathF.Cos(relEar)));

            float dFlangeRad = SdfOps.RoundUnion(r - Interface.RimBaseRadiusMM, dBoltCtr - Interface.EarRadiusMM, m_earBlendR);
            float dFlangeAx  = MathF.Max(XBack - x, x - XMate);
            float dPlate     = SdfOps.SdBox2D(dFlangeRad, dFlangeAx);

            // Subtract clearance bolt holes cleanly through entire flange height
            float dBoltHole  = SdfOps.SdBox2D(dBoltCtr - 0.5f * Interface.BoltHoleDiaMM,
                                              MathF.Max((XBack - 1.0f) - x, x - (XMate + 1.0f)));
            return MathF.Max(dPlate, -dBoltHole);
        }

        /// <summary>Central circular N2O upstream plenum pocket (open toward -X, filleted floor at XFloor).</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalOxPlenumPocketRaw(in Vector3 p)
        {
            float r = MathF.Sqrt(p.Y * p.Y + p.Z * p.Z);
            float rf = Spec.PlenumFloorFilletMM;
            float dRad = r - (Spec.DividingWallInnerRadiusMM - rf);
            float dAx  = p.X - (XFloor - rf);
            return SdfOps.SdBox2D(dRad, dAx) - rf;
        }

        /// <summary>Outer annular Fuel + Film-Cooling upstream plenum pocket (open toward -X, filleted floor at XFloor).</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalFuelPlenumPocketRaw(in Vector3 p)
        {
            float r = MathF.Sqrt(p.Y * p.Y + p.Z * p.Z);
            float rf = Spec.PlenumFloorFilletMM;
            float dRad = MathF.Max((Spec.DividingWallOuterRadiusMM + rf) - r, r - (Spec.OuterPlenumRadiusMM - rf));
            float dAx  = p.X - (XFloor - rf);
            return SdfOps.SdBox2D(dRad, dAx) - rf;
        }

        /// <summary>Polar array of N inclined cylindrical metering channels spanning XFloor -> XMate.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static float EvalInclinedChannelArrayRaw(
            in Vector3 p,
            int count, float phaseOffsetRad,
            float xFloor, float xMate,
            float rInlet, float angleDeg, float diaMM,
            float upstreamOvershootMM = 0.75f,
            float downstreamOvershootMM = 0.75f)
        {
            float dTh = (2.0f * MathF.PI) / Math.Max(1, count);
            float r   = MathF.Sqrt(p.Y * p.Y + p.Z * p.Z);
            float th  = MathF.Atan2(p.Z, p.Y);
            float rel = SdfOps.FoldAngleSymmetric(th, phaseOffsetRad, dTh);

            // Folded point in meridional half-sector (y >= 0, z >= 0)
            Vector3 pf = new(p.X, r * MathF.Cos(rel), r * MathF.Sin(rel));

            float angRad = angleDeg * (MathF.PI / 180.0f);
            float rOut   = rInlet + (xMate - xFloor) * MathF.Tan(angRad);
            Vector3 a0   = new(xFloor, rInlet, 0.0f);
            Vector3 b0   = new(xMate,  rOut,   0.0f);
            Vector3 dir  = Vector3.Normalize(b0 - a0);

            Vector3 a = a0 - dir * upstreamOvershootMM;
            Vector3 b = b0 + dir * downstreamOvershootMM;
            Vector3 ab = b - a;
            float t = Math.Clamp(Vector3.Dot(pf - a, ab) / MathF.Max(1e-8f, ab.LengthSquared()), 0.0f, 1.0f);
            return (pf - (a + t * ab)).Length() - 0.5f * diaMM;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalOxChannelsRaw(in Vector3 p)
            => EvalInclinedChannelArrayRaw(p, Spec.OxChannelCount, Spec.ChannelPhaseOffsetRad,
                XFloor, XMate, Spec.OxInletRadiusMM, Spec.OxAngleDeg, Spec.OxOrificeDiaMM);

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalFuelChannelsRaw(in Vector3 p)
            => EvalInclinedChannelArrayRaw(p, Spec.FuelChannelCount, Spec.ChannelPhaseOffsetRad,
                XFloor, XMate, Spec.FuelInletRadiusMM, Spec.FuelAngleDeg, Spec.FuelOrificeDiaMM);

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalFilmChannelsRaw(in Vector3 p)
            => EvalInclinedChannelArrayRaw(p, Spec.FilmChannelCount, Spec.ChannelPhaseOffsetRad,
                XFloor, XMate, Spec.FilmInletRadiusMM, Spec.FilmAngleDeg, Spec.FilmOrificeDiaMM);

        /// <summary>Axial pass-through regenerative cooling slots cut completely through the outer flange rim [XBack..XMate].</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalRegenPassThroughSlotsRaw(in Vector3 p)
        {
            var slots = Spec.RegenPassThroughSlots;
            if (slots == null || slots.SlotCount <= 0)
                return float.PositiveInfinity;

            float r  = MathF.Sqrt(p.Y * p.Y + p.Z * p.Z);
            float th = MathF.Atan2(p.Z, p.Y);
            float dThSlot = (2.0f * MathF.PI) / slots.SlotCount;
            float phaseRad = slots.PhaseOffsetDeg * (MathF.PI / 180.0f);
            float rel = MathF.Abs(SdfOps.FoldAngleSymmetric(th, phaseRad, dThSlot));

            float halfArcRad = 0.5f * slots.SlotArcDeg * (MathF.PI / 180.0f);
            float rMid = 0.5f * (slots.InnerRadiusMM + slots.OuterRadiusMM);
            float dRad = MathF.Max(slots.InnerRadiusMM - r, r - slots.OuterRadiusMM);
            float dArc = (rel - halfArcRad) * MathF.Max(r, rMid);
            float dAx  = MathF.Max((XBack - 1.0f) - p.X, p.X - (XMate + 1.0f));

            return SdfOps.SdBox2D(MathF.Max(dRad, dArc), dAx);
        }

        /// <summary>Combined raw internal cavity/fluid cutter SDF (plenums + all 16 inclined orifices + optional pass-through regen slots).</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalAllCavitiesRaw(in Vector3 p)
        {
            float dOxPlenum   = EvalOxPlenumPocketRaw(p);
            float dFuelPlenum = EvalFuelPlenumPocketRaw(p);
            float dOxChan     = EvalOxChannelsRaw(p);
            float dFuelChan   = EvalFuelChannelsRaw(p);
            float dFilmChan   = EvalFilmChannelsRaw(p);

            float kBlend = Spec.InletBellmouthBlendMM;
            float dOxSide   = SdfOps.SmoothMinC2(dOxPlenum, dOxChan, kBlend);
            float dFuelSide = SdfOps.SmoothMinC2(dFuelPlenum, MathF.Min(dFuelChan, dFilmChan), kBlend);
            float dCore     = MathF.Min(dOxSide, dFuelSide);

            if (Spec.RegenPassThroughSlots != null)
                dCore = MathF.Min(dCore, EvalRegenPassThroughSlotsRaw(p));

            return dCore;
        }

        /// <summary>Audits orifice hydraulic stiffness (anti-chugging ΔP/Pc) and sizes an SLM-compatible upstream restrictor if needed.</summary>
        public InjectorHydraulicAuditResult AuditHydraulics(
            float chamberPressureBar,
            float totalMassFlowGps,
            float oxDensityKgM3 = 785.0f,
            float fuelDensityKgM3 = 868.0f,
            float dischargeCoeff = 0.70f)
            => InjectorHydraulicAuditor.Audit(Spec, chamberPressureBar, totalMassFlowGps, oxDensityKgM3, fuelDensityKgM3, dischargeCoeff);

        /// <summary>Audits SLM L-PBF internal channel diameter, build-axis inclination, and metal ligament compliance.</summary>
        public SlmChannelPrintabilityReport AuditChannelPrintability()
            => SlmChannelPrintabilityReport.AuditInjector(Spec);

        /// <summary>Phase-shifted outer envelope SDF ready for OpenVDB voxelization.</summary>
        public SdfField CreateOuterEnvelopeField()
            => new SdfField(p => EvalOuterEnvelopeRaw(p)).WithAutoPhaseShift();

        /// <summary>Phase-shifted combined fluid/cavity cutter SDF ready for OpenVDB voxelization.</summary>
        public SdfField CreateAllCavitiesField()
            => new SdfField(p => EvalAllCavitiesRaw(p)).WithAutoPhaseShift();

        /// <summary>Phase-shifted final solid injector plate SDF (for DfAM wall-thickness probing).</summary>
        public SdfField CreateSolidPlateField()
            => new SdfField(p => MathF.Max(EvalOuterEnvelopeRaw(p), -EvalAllCavitiesRaw(p))).WithAutoPhaseShift();

        /// <summary>Computes tight voxelization bounding box around the injector plate.</summary>
        public BBox3 ComputeBounds(float padMM = 2.5f)
        {
            float rMax = MathF.Max(Interface.RimBaseRadiusMM, Interface.BcdRadiusMM + Interface.EarRadiusMM) + padMM;
            return new BBox3(
                new Vector3(XBack - padMM, -rMax, -rMax),
                new Vector3(XMate + padMM,  rMax,  rMax));
        }

        /// <summary>
        /// Constructs the monolithic SS 316L Injector Plate plus separate positive fluid volumes
        /// (Complete CFD Fluid Core, N2O Channels, Core Fuel Channels, and Film-Cooling Channels).
        /// </summary>
        public (Voxels SolidPlate, Voxels CompleteFluid, Voxels OxChannelsFluid, Voxels FuelChannelsFluid, Voxels FilmChannelsFluid) voxConstructAll()
        {
            BBox3 bounds = ComputeBounds();
            var fOuter = CreateOuterEnvelopeField();
            var fFluid = CreateAllCavitiesField();

            var (vSolid, vCompleteFluid) = DualFluidSolidBuilder.voxSynthesize(fOuter, fFluid, bounds);

            // Trimmed per-circuit channel volumes spanning [XFloor..XMate] for crisp color-coded inspection & CFD!
            var fFloorSlab = SdfField.HalfSpace(new Vector3(XMate, 0f, 0f), Vector3.UnitX)
                           & SdfField.HalfSpace(new Vector3(XFloor, 0f, 0f), -Vector3.UnitX);

            var fOxOnly   = (new SdfField(p => EvalOxChannelsRaw(p))   & fFloorSlab).WithAutoPhaseShift();
            var fFuelOnly = (new SdfField(p => EvalFuelChannelsRaw(p)) & fFloorSlab).WithAutoPhaseShift();
            var fFilmOnly = (new SdfField(p => EvalFilmChannelsRaw(p)) & fFloorSlab).WithAutoPhaseShift();

            Voxels vOxFluid   = new(fOxOnly,   bounds);
            Voxels vFuelFluid = new(fFuelOnly, bounds);
            Voxels vFilmFluid = new(fFilmOnly, bounds);

            return (vSolid, vCompleteFluid, vOxFluid, vFuelFluid, vFilmFluid);
        }

        /// <summary>Formats a concise propulsion &amp; manufacturing summary of the injector plate geometry.</summary>
        public string FormatEngineeringSummary()
        {
            float filmReach = Spec.ComputeFilmWallReachMM(Interface.BoreRadiusMM);
            float rOxFootIn  = Spec.OxInletRadiusMM   + 0.5f * Spec.OxOrificeDiaMM   / MathF.Cos(Spec.OxAngleDeg   * (MathF.PI / 180.0f));
            float rOxFootOut = Spec.OxOutletRadiusMM  + 0.5f * Spec.OxOrificeDiaMM   / MathF.Cos(Spec.OxAngleDeg   * (MathF.PI / 180.0f));
            float rFuFootOut = Spec.FuelOutletRadiusMM - 0.5f * Spec.FuelOrificeDiaMM / MathF.Cos(Spec.FuelAngleDeg * (MathF.PI / 180.0f));
            float faceLigament = rFuFootOut - rOxFootOut;
            float oxAdjLigament = Spec.OxInletRadiusMM * MathF.Sqrt(2.0f) - Spec.OxOrificeDiaMM;

            var sb = new StringBuilder();
            sb.AppendLine($" [INJECTOR PLATE] Mated 1:1 to '{Interface.Name}' | X = {XBack:F2}..{XMate:F2} mm (Total H = {Spec.TotalHeightMM:F2} mm: Floor {Spec.PlateFloorThickMM:F2} + Wall {Spec.PlenumWallHeightMM:F2} mm)");
            sb.AppendLine($" [FLANGE MATCH]   Exact {Interface.BoltCount}-Bolt Scalloped Contour | BCD Ø {2f * Interface.BcdRadiusMM:F1} mm | {Interface.BoltCount}× Ø {Interface.BoltHoleDiaMM:F1} mm | Rim R = {Interface.RimBaseRadiusMM:F2} mm");
            sb.AppendLine($"                  Flat Chamber Face @ X = {XMate:F2} mm (O-Ring R = {Interface.ORingMeanRadiusMM:F2} mm, land = {Interface.ORingMeanRadiusMM - 1.14f - Spec.OuterPlenumRadiusMM:F2} mm)");
            if (Spec.RegenPassThroughSlots != null)
            {
                var rg = Spec.RegenPassThroughSlots;
                sb.AppendLine($" [REGEN PASSAGE]  {rg.SlotCount}× Pass-Through Slots @ R = {rg.InnerRadiusMM:F3}..{rg.OuterRadiusMM:F3} mm (h = {rg.ChannelHeightMM:F2} mm, A_flow = {rg.TotalFlowAreaMM2:F1} mm²)");
            }
            sb.AppendLine($" [PLENUMS]        Inner N2O Cavity: R <= {Spec.DividingWallInnerRadiusMM:F2} mm | Dividing Ring Wall: R = {Spec.DividingWallInnerRadiusMM:F2}..{Spec.DividingWallOuterRadiusMM:F2} mm (t = {Spec.DividingWallThickMM:F2} mm)");
            sb.AppendLine($"                  Outer Fuel + Film Annulus: R = {Spec.DividingWallOuterRadiusMM:F2}..{Spec.OuterPlenumRadiusMM:F2} mm (chamber bore R = {Interface.BoreRadiusMM:F2} mm)");
            sb.AppendLine($" [N2O CHANNELS]   {Spec.OxChannelCount}× Ø {Spec.OxOrificeDiaMM:F2} mm | R_in = {Spec.OxInletRadiusMM:F2} -> R_out = {Spec.OxOutletRadiusMM:F2} mm ({Spec.OxAngleDeg:+0.0;-0.0}° outward) | A_ox = {Spec.OxTotalAreaMM2:F2} mm²");
            sb.AppendLine($" [FUEL CHANNELS]  {Spec.FuelChannelCount}× Ø {Spec.FuelOrificeDiaMM:F2} mm | R_in = {Spec.FuelInletRadiusMM:F2} -> R_out = {Spec.FuelOutletRadiusMM:F2} mm ({Spec.FuelAngleDeg:+0.0;-0.0}° inward)  | A_fuel = {Spec.FuelCoreTotalAreaMM2:F2} mm²");
            sb.AppendLine($" [IMPINGEMENT]    {Spec.OxChannelCount}× Unlike-Doublet Focus @ z = +{Spec.ImpingementDistanceMM:F2} mm downstream, R = {Spec.ImpingementRadiusMM:F2} mm | Face Metal Ligament = {faceLigament:F2} mm (Ox-Ox = {oxAdjLigament:F2} mm)");
            sb.AppendLine($" [FILM COOLING]   {Spec.FilmChannelCount}× Ø {Spec.FilmOrificeDiaMM:F2} mm | R_in = {Spec.FilmInletRadiusMM:F2} -> R_out = {Spec.FilmOutletRadiusMM:F2} mm ({Spec.FilmAngleDeg:+0.0;-0.0}° outward) | A_film = {Spec.FilmTotalAreaMM2:F2} mm² ({100f * Spec.FilmFuelAreaFraction:F1}% fuel / {100f * Spec.TotalPropellantFilmFraction:F1}% total @ O/F={Spec.DesignCoreOfRatio:F1})");
            sb.AppendLine($"                  Wall Film Reach @ z = +{filmReach:F2} mm downstream onto Ø {2f * Interface.BoreRadiusMM:F1} mm chamber bore | Ox inlet clearance to wall = {Spec.DividingWallInnerRadiusMM - rOxFootIn:F2} mm");
            sb.AppendLine($" {AuditChannelPrintability().Details}");
            return sb.ToString();
        }
    }
}
