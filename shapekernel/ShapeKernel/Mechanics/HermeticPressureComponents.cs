// =============================================================================
// ShapeKernel v2.0 — Hermetic Pressure Vessel Sealing, ISO Metric Threads,
// Symmetric Tapered 60° Isogrid & 8g N2O Cartridge Opener Assembly Builder!
// =============================================================================

using System;
using System.Numerics;
using System.Runtime.CompilerServices;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Reusable ISO 3601 / AS568 O-Ring Gland &amp; Viton Torus CAD SDF primitives
    /// engineered for 100% support-free L-PBF metal printing (+Z build direction).
    /// </summary>
    public static class HermeticORingGland
    {
        /// <summary>Face-seal counterbore void (e.g. AS568-010 compressed squarely against a cartridge tip).</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float EvalFaceCounterboreVoid(in Vector3 p, float zFloorMM, float zTopMM, float seatDiameterMM)
            => AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, zFloorMM, zTopMM, 0.5f * seatDiameterMM);

        /// <summary>
        /// Internal bore radial O-ring groove void (e.g. AS568-011) with automatic 45° self-supporting
        /// conical upper roof transition back to <paramref name="guideBoreDiaMM"/> for support-free L-PBF!
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float EvalInternalRadialGrooveVoid(
            in Vector3 p,
            float zCenterMM,
            float grooveWidthMM,
            float grooveOuterDiaMM,
            float guideBoreDiaMM)
        {
            float rXY = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float halfW = 0.5f * grooveWidthMM;
            float rGroove = 0.5f * grooveOuterDiaMM;
            float rGuide = 0.5f * guideBoreDiaMM;

            float dGroove = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, zCenterMM - halfW, zCenterMM + halfW, rGroove);

            // 45° self-supporting conical upper roof transitioning rGroove -> rGuide
            float roofH = MathF.Max(rGroove - rGuide, 0.25f);
            float zRoof0 = zCenterMM + halfW;
            float uRoof = Math.Clamp((p.Z - zRoof0) / roofH, 0.0f, 1.0f);
            float rRoof = rGroove + (rGuide - rGroove) * uRoof;
            float dRoof = MathF.Max(rXY - rRoof, MathF.Max((zRoof0 - 0.10f) - p.Z, p.Z - (zRoof0 + roofH + 0.10f)));
            return MathF.Min(dGroove, dRoof);
        }

        /// <summary>
        /// External piston/cap radial O-ring groove cutter (subtract via <c>MathF.Max(dSolid, -dCut)</c>).
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float EvalExternalRadialGrooveCut(in Vector3 p, float zCenterMM, float grooveWidthMM, float grooveRootRadiusMM)
        {
            float rXY = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            return MathF.Max(grooveRootRadiusMM - rXY, MathF.Abs(p.Z - zCenterMM) - 0.5f * grooveWidthMM);
        }

        /// <summary>Explicit installed 3D Viton/PTFE O-ring torus CAD SDF.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float EvalInstalledTorus(in Vector3 p, float zCenterMM, float majorRadiusMM, float crossSectionRadiusMM)
            => AeroSdf.SdTorusZ(p, zCenterMM, majorRadiusMM, crossSectionRadiusMM);
    }

    /// <summary>
    /// Continuous Lipschitz-safe Helical ISO Metric Thread SDF operators for L-PBF caps &amp; pressure fittings.
    /// </summary>
    public static class HelicalThreadOps
    {
        /// <summary>
        /// Evaluates a continuous external helical ISO metric thread cylinder along +Z with smooth entry/exit fade.
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float EvalExternalThreadCylinderZ(
            in Vector3 p,
            float zStartMM,
            float zEndMM,
            float outerRadiusMM,
            float pitchMM = 1.50f,
            float threadDepthMM = 0.34f)
        {
            float rXY = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float theta = MathF.Atan2(p.Y, p.X);
            float dCyl = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, zStartMM, zEndMM + 0.40f, outerRadiusMM);

            float zFadeStart = zStartMM + 0.40f;
            float zFadeEnd = zEndMM - 0.30f;
            if (p.Z > zFadeStart && p.Z < zFadeEnd && rXY > outerRadiusMM - 1.20f)
            {
                float phase = (p.Z + (theta / (2.0f * MathF.PI)) * pitchMM) / pitchMM;
                float tri = MathF.Abs((phase - MathF.Floor(phase)) * 2.0f - 1.0f);
                float zFade = Math.Clamp(MathF.Min(p.Z - zFadeStart, zFadeEnd - p.Z) / 0.40f, 0.0f, 1.0f);
                dCyl += threadDepthMM * tri * zFade;
            }
            return dCyl;
        }
    }

    /// <summary>
    /// Reusable Symmetric Tapered 60° Equilateral Triangular Cylindrical Isogrid Evaluator:
    ///   - Continuous solid pressure-tight hermetic inner skin
    ///   - Identical symmetric draft taper across all 3 rib families (+60°, -60°, 0° hoop)
    ///   - Automatic alignment to an exact integer number of equilateral triangle rows!
    /// </summary>
    public readonly struct SymmetricTaperedCylindricalIsogrid
    {
        public readonly float SkinOuterRadiusMM, RibOuterRadiusMM, RibHalfWidthMM;
        public readonly float StartZMM, AlignedEndZMM, RefRadiusMM, PitchMM, RowHeightMM;
        public readonly int CircumferentialBays, IntegerRows;

        public SymmetricTaperedCylindricalIsogrid(
            float skinOuterRadiusMM,
            float ribOuterRadiusMM,
            float ribHalfWidthMM,
            int circumferentialBays,
            float startZMM,
            float nominalEndZMM)
        {
            SkinOuterRadiusMM = skinOuterRadiusMM;
            RibOuterRadiusMM = ribOuterRadiusMM;
            RibHalfWidthMM = ribHalfWidthMM;
            CircumferentialBays = Math.Max(4, circumferentialBays);
            StartZMM = startZMM;

            RefRadiusMM = 0.5f * (skinOuterRadiusMM + ribOuterRadiusMM);
            PitchMM = (2.0f * MathF.PI * RefRadiusMM) / CircumferentialBays;
            RowHeightMM = PitchMM * 0.8660254f; // Exact 60° equilateral height
            IntegerRows = Math.Max(1, (int)MathF.Round((nominalEndZMM - startZMM) / RowHeightMM));
            AlignedEndZMM = startZMM + IntegerRows * RowHeightMM;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalSignedDistance(in Vector3 p, float skinZMinMM, float skinZMaxMM, float nodeFilletMM = 0.22f, float rootFilletMM = 0.28f)
        {
            float rXY = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float theta = MathF.Atan2(p.Y, p.X);

            float dSkin = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, skinZMinMM, skinZMaxMM, SkinOuterRadiusMM);

            float sArc = RefRadiusMM * theta;
            float zRel = p.Z - StartZMM;
            float hAboveSkin = Math.Clamp(rXY - SkinOuterRadiusMM, 0.0f, RibOuterRadiusMM - SkinOuterRadiusMM);
            float halfW = RibHalfWidthMM + 0.06f - 0.09f * hAboveSkin;

            float uPlus = sArc * 0.8660254f - zRel * 0.5f;
            float uMinus = sArc * 0.8660254f + zRel * 0.5f;
            float dRibPlus = MathF.Abs(AeroSdf.WrapSym(uPlus, RowHeightMM)) - halfW;
            float dRibMinus = MathF.Abs(AeroSdf.WrapSym(uMinus, RowHeightMM)) - halfW;
            float dRibRing = MathF.Abs(AeroSdf.WrapSym(zRel, RowHeightMM)) - halfW;

            float dLattice2D = AeroSdf.SmoothMin(dRibPlus, dRibMinus, nodeFilletMM);
            dLattice2D = AeroSdf.SmoothMin(dLattice2D, dRibRing, nodeFilletMM);

            float dRibOuterR = rXY - RibOuterRadiusMM;
            float dRibBandZ = MathF.Max((StartZMM - 0.45f) - p.Z, p.Z - (AlignedEndZMM + 0.45f));
            float dIsogridRibs = MathF.Max(MathF.Max(dLattice2D, dRibOuterR), dRibBandZ);

            return AeroSdf.SmoothMin(dSkin, dIsogridRibs, rootFilletMM);
        }
    }

    // =========================================================================
    // PARAMETRIC HERMETIC 8g N2O CARTRIDGE OPENER (1:1 LEAP 71 ISOGRID EDITION)
    // =========================================================================

    /// <summary>
    /// Full parametric engineering specification for the Hermetic 8g N2O Cartridge Opener:
    ///   - 1/4" (6.35 mm OD) twin-ferrule compression stub (-Z)
    ///   - Conformal helical-fluted pressure manifold + integral hollow beveled piercing lance
    ///   - Continuous 1.10 mm hermetic pressure liner + 9-bay symmetric 60° equilateral Isogrid
    ///   - Triple-redundant zero-leak O-Ring sealing (AS568-010 face + AS568-011 radial neck + AS568-017 cap below M22 threads)
    ///   - Sculpted 3-lobed ergonomic M22x1.5 drive cap with 8 mm Allen hex &amp; dome cradle cup
    /// </summary>
    public sealed class N2OOpenerSpec
    {
        // --- 1/4" Twin-Ferrule Compression Stub (-Z) ---
        public float StubOuterDiaMM              { get; set; } =  6.350f;
        public float StubBoreDiaMM               { get; set; } =  3.200f;
        public float StubGripLengthMM            { get; set; } = 13.000f;

        // --- Standard 8g Unthreaded N2O Cartridge (Ø 18.0 x 65.0 mm, Ø 8.7 mm neck) ---
        public float CartridgeBodyDiaMM          { get; set; } = 18.000f;
        public float CartridgeNeckDiaMM          { get; set; } =  8.700f;
        public float CartridgeLengthMM           { get; set; } = 65.000f;
        public float CartridgePiercedTipZMM      { get; set; } = 21.050f;
        public float CartridgePiercedTailZMM     => CartridgePiercedTipZMM + CartridgeLengthMM;

        // --- Piercer Pressure Head + Dual Neck Seals (#1 Face + #2 Radial) + Hollow Lance ---
        public float ORing1SeatFloorZMM          { get; set; } = 19.500f;
        public float ORing1SeatDiaMM             { get; set; } =  9.650f;
        public float NeckGuideBoreDiaMM          { get; set; } =  9.150f;
        public float ORing2GrooveCenterZMM       { get; set; } = 23.850f;
        public float ORing2GrooveWidthMM         { get; set; } =  2.150f;
        public float ORing2GrooveOuterDiaMM      { get; set; } = 11.450f;
        public float LanceOuterDiaMM             { get; set; } =  2.800f;
        public float LanceInnerDiaMM             { get; set; } =  1.400f;
        public float LanceTipZMM                 { get; set; } = 24.950f;

        // --- Hermetic Thin-Wall Pressure Vessel + Symmetric 60° Aerospace Isogrid ---
        public float VesselInnerRadiusMM         { get; set; } =  9.450f;
        public float VesselSkinOuterRadiusMM     { get; set; } = 10.550f;
        public float IsogridRibOuterRadiusMM     { get; set; } = 11.850f;
        public float IsogridRibHalfWidthMM       { get; set; } =  0.420f;
        public int   IsogridCircumBays           { get; set; } =  9;
        public float IsogridStartZMM             { get; set; } = 26.200f;
        public float IsogridEndZMM               { get; set; } = 79.400f;

        // --- Hermetic Cap Seal Bore (#3 Radial O-Ring) + ISO M22x1.5 Threaded Collar ---
        public float CapSealBoreStartZMM         { get; set; } = 79.500f;
        public float CapSealBoreEndZMM           { get; set; } = 85.200f;
        public float CapSealBoreRadiusMM         { get; set; } =  9.900f;
        public float CollarThreadStartZMM        { get; set; } = 85.200f;
        public float CollarTopZMM                { get; set; } = 95.500f;
        public float CollarTapDrillRadiusMM      { get; set; } = 10.250f;
        public float CollarOuterRadiusMM         { get; set; } = 12.750f;

        // --- Sealed M22x1.5 3-Lobed Ergonomic Piercing Drive Cap ---
        public float CapSealPilotBotZMM          { get; set; } = 80.600f;
        public float CapSealPilotRadiusMM        { get; set; } =  9.720f;
        public float ORing3GrooveCenterZMM       { get; set; } = 82.700f;
        public float ORing3GrooveWidthMM         { get; set; } =  2.150f;
        public float ORing3GrooveRootRadiusMM    { get; set; } =  8.450f;
        public float CapShoulderZMM              { get; set; } = 95.800f;
        public float CapTopZMM                   { get; set; } = 102.200f;
        public float CapThreadOuterRadiusMM      { get; set; } = 10.050f;
        public float CapThreadPitchMM            { get; set; } =  1.500f;
        public float AllenHexAcrossFlatsMM       { get; set; } =  8.000f;
    }

    /// <summary>Structured Design-For-Assembly (DFA) and Hermetic Piercing audit metrics.</summary>
    public readonly struct N2OOpenerDfaReport
    {
        public readonly float DropInBlockVolMM3;
        public readonly float SleeveClashVolMM3;
        public readonly float PositiveLancePierceVolMM3;
        public readonly float CapBodyClashVolMM3;
        public readonly float CapCartridgeClashVolMM3;

        public bool AllChecksPassed =>
            DropInBlockVolMM3 <= 0.001f &&
            SleeveClashVolMM3 <= 0.001f &&
            PositiveLancePierceVolMM3 >= 10.0f &&
            CapBodyClashVolMM3 <= 0.001f &&
            CapCartridgeClashVolMM3 <= 0.001f;

        public N2OOpenerDfaReport(float dropIn, float sleeve, float lancePierce, float capBody, float capCart)
        {
            DropInBlockVolMM3 = dropIn;
            SleeveClashVolMM3 = sleeve;
            PositiveLancePierceVolMM3 = lancePierce;
            CapBodyClashVolMM3 = capBody;
            CapCartridgeClashVolMM3 = capCart;
        }
    }

    /// <summary>Complete synthesized voxel assembly of the Hermetic 8g N2O Opener.</summary>
    public sealed class N2OOpenerAssembly : IDisposable
    {
        public Voxels BodyMetal       { get; }
        public Voxels DriveCap        { get; }
        public Voxels TripleSealsCad  { get; }
        public Voxels Cartridge8gRef  { get; }
        public Voxels GasFluidCore    { get; }
        public N2OOpenerDfaReport DfaAudit { get; }

        internal N2OOpenerAssembly(
            Voxels body, Voxels cap, Voxels seals, Voxels cart, Voxels fluid, N2OOpenerDfaReport dfa)
        {
            BodyMetal = body;
            DriveCap = cap;
            TripleSealsCad = seals;
            Cartridge8gRef = cart;
            GasFluidCore = fluid;
            DfaAudit = dfa;
        }

        public void Dispose()
        {
            BodyMetal.Dispose();
            DriveCap.Dispose();
            TripleSealsCad.Dispose();
            Cartridge8gRef.Dispose();
            GasFluidCore.Dispose();
        }
    }

    /// <summary>
    /// High-level ShapeKernel builder for the Hermetic Isogrid 60° Triple-Seal 8g N2O Cartridge Opener.
    /// Composes all components purely from <see cref="SdfOps"/>, <see cref="AeroSdf"/>,
    /// <see cref="SymmetricTaperedCylindricalIsogrid"/>, <see cref="HermeticORingGland"/>, and <see cref="HelicalThreadOps"/>.
    /// </summary>
    public sealed class HermeticN2OOpener
    {
        public N2OOpenerSpec Spec { get; }
        public SymmetricTaperedCylindricalIsogrid Isogrid { get; }

        public HermeticN2OOpener(N2OOpenerSpec? spec = null)
        {
            Spec = spec ?? new N2OOpenerSpec();
            Isogrid = new SymmetricTaperedCylindricalIsogrid(
                Spec.VesselSkinOuterRadiusMM,
                Spec.IsogridRibOuterRadiusMM,
                Spec.IsogridRibHalfWidthMM,
                Spec.IsogridCircumBays,
                Spec.IsogridStartZMM,
                Spec.IsogridEndZMM);
        }

        // --- 1. Outer Hermetic Pressure Body Envelope ---
        public float EvalOuterEnvelopeSdf(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            var s = Spec;
            float rXY = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float theta = MathF.Atan2(p.Y, p.X);

            // 1/4" (6.35 mm OD) pure cylindrical compression stub
            float rStubOd = 0.5f * s.StubOuterDiaMM;
            float dStub = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, 0.0f, s.StubGripLengthMM + 2.5f, rStubOd);
            float dStubTipCh = ((0.40f - p.Z) + (rXY - rStubOd)) * 0.70710678f;
            dStub = MathF.Max(dStub, dStubTipCh);

            // Conformal helical-fluted piercer pressure manifold flare (>= 48° self-supporting)
            float uFlare = AeroSdf.QuinticStep((p.Z - 12.8f) / 11.2f);
            float rManifold = rStubOd + (s.IsogridRibOuterRadiusMM - rStubOd) * uFlare;
            float fluteMask = MathF.Sin(MathF.PI * Math.Clamp((p.Z - 13.5f) / 12.0f, 0.0f, 1.0f));
            rManifold += 0.42f * (0.5f + 0.5f * MathF.Cos(8.0f * (theta + 0.12f * p.Z))) * fluteMask;
            float dHead = SdfOps.SdBox2D(rXY - rManifold, MathF.Max(12.8f - p.Z, p.Z - 26.8f));

            // Hermetic 1.10 mm solid liner + 100% symmetric 60° equilateral Isogrid
            float dVessel = Isogrid.EvalSignedDistance(p, 24.5f, 81.5f, nodeFilletMM: 0.22f, rootFilletMM: 0.28f);

            // Upper hermetic seal collar & 6-lobed ergonomic wrench grip (Z = 78.8..95.5 mm)
            float uColFlare = AeroSdf.QuinticStep((p.Z - 78.8f) / 3.2f);
            float rColOuter = s.IsogridRibOuterRadiusMM + (s.CollarOuterRadiusMM - s.IsogridRibOuterRadiusMM) * uColFlare;
            float gripMask = AeroSdf.QuinticStep((p.Z - 83.5f) / 2.5f);
            rColOuter += 0.50f * MathF.Cos(6.0f * theta) * gripMask;
            float dCollar = SdfOps.SdBox2D(rXY - rColOuter, MathF.Max(78.8f - p.Z, p.Z - s.CollarTopZMM));
            float dTopCh = ((p.Z - (s.CollarTopZMM - 0.50f)) + (rXY - (s.CollarOuterRadiusMM + 0.30f))) * 0.70710678f;
            dCollar = MathF.Max(dCollar, dTopCh);

            // Smooth continuous assembly preserving exact pure cylindrical 1/4" compression grip
            float dOuter = AeroSdf.SmoothMin(dStub, dHead, 1.75f);
            float dPureStub = MathF.Max(AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, 0.0f, 12.6f, rStubOd), dStubTipCh);
            dOuter = MathF.Min(dOuter, dPureStub);
            dOuter = AeroSdf.SmoothMin(dOuter, dVessel, 0.85f);
            dOuter = AeroSdf.SmoothMin(dOuter, dCollar, 0.85f);
            return MathF.Max(dOuter, MathF.Max(-p.Z, p.Z - s.CollarTopZMM));
        }

        // --- 2. Internal Cartridge Chamber & Dual-Neck + Cap-Seal Cavity Void ---
        public float EvalCavityVoidSdf(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            var s = Spec;
            float rXY = MathF.Sqrt(p.X * p.X + p.Y * p.Y);

            // Seal #1 face counterbore + concentric neck guide + Seal #2 radial groove w/ 45° DfAM roof
            float dSeat1 = HermeticORingGland.EvalFaceCounterboreVoid(p, s.ORing1SeatFloorZMM, 21.30f, s.ORing1SeatDiaMM);
            float dNeck = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, s.ORing1SeatFloorZMM, 27.00f, 0.5f * s.NeckGuideBoreDiaMM);
            float dGroove2 = HermeticORingGland.EvalInternalRadialGrooveVoid(
                p, s.ORing2GrooveCenterZMM, s.ORing2GrooveWidthMM, s.ORing2GrooveOuterDiaMM, s.NeckGuideBoreDiaMM);

            // 45° self-centering conical funnel -> Ø 18.90 mm cartridge chamber
            float uFun = Math.Clamp((p.Z - 26.2f) / 5.0f, 0.0f, 1.0f);
            float rFun = 0.5f * s.NeckGuideBoreDiaMM + (s.VesselInnerRadiusMM - 0.5f * s.NeckGuideBoreDiaMM) * uFun;
            float dFunnel = SdfOps.SdBox2D(rXY - rFun, MathF.Max(26.2f - p.Z, p.Z - 31.8f));
            float dChamber = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, 30.8f, 80.2f, s.VesselInnerRadiusMM);

            // Smooth Ø 19.80 mm Seal #3 hermetic cylinder (below M22 threads) + 45° lead-in + M22x1.5 tap-drill
            float dSeal3Bore = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, s.CapSealBoreStartZMM, s.CapSealBoreEndZMM + 0.5f, s.CapSealBoreRadiusMM);
            float dStepCone = MathF.Max(
                (((s.CapSealBoreEndZMM - 0.45f) - p.Z) + (rXY - (s.CollarTapDrillRadiusMM + 0.10f))) * 0.70710678f,
                MathF.Max(84.4f - p.Z, p.Z - 85.8f));

            float dM22Bore = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, s.CollarThreadStartZMM, s.CollarTopZMM + 3.0f, s.CollarTapDrillRadiusMM);
            float dTopLead = MathF.Max(
                (((s.CollarTopZMM - 0.70f) - p.Z) + (rXY - (s.CollarTapDrillRadiusMM + 0.70f))) * 0.70710678f,
                (s.CollarTopZMM - 1.40f) - p.Z);
            dM22Bore = MathF.Min(dM22Bore, dTopLead);

            float dLower = MathF.Min(MathF.Min(dSeat1, dNeck), dGroove2);
            float dMid = MathF.Min(dFunnel, dChamber);
            float dUpper = MathF.Min(MathF.Min(dSeal3Bore, dM22Bore), dStepCone);
            return MathF.Min(dLower, MathF.Min(dMid, dUpper));
        }

        // --- 3. Integral Hollow Beveled Piercing Lance Solid ---
        public float EvalPiercingLanceSdf(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            var s = Spec;
            float rLanceOd = 0.5f * s.LanceOuterDiaMM;
            float uRoot = AeroSdf.QuinticStep((p.Z - s.ORing1SeatFloorZMM) / 1.8f);
            float rAtZ = 1.85f + (rLanceOd - 1.85f) * uRoot;
            float dCyl = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, s.ORing1SeatFloorZMM - 2.0f, s.LanceTipZMM, rAtZ);
            float dBevelCut = (p.Z - (s.LanceTipZMM - 1.05f)) * 0.6428f - p.X * 0.7660f;
            return MathF.Max(dCyl, dBevelCut);
        }

        // --- 4. Internal Gas Bore Void (Hollow Lance + Transverse Cross-Port -> 1/4" Stub) ---
        public float EvalGasBoreVoidSdf(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            var s = Spec;
            float rFlow = 0.5f * s.StubBoreDiaMM + (0.5f * s.LanceInnerDiaMM - 0.5f * s.StubBoreDiaMM) * AeroSdf.QuinticStep((p.Z - 16.5f) / 3.0f);
            float dGasBore = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, -2.0f, s.LanceTipZMM + 2.0f, rFlow);
            float dCrossPort = AeroSdf.SdCylinderX(p, 0.0f, 22.35f, -2.5f, 2.5f, 0.58f);
            return MathF.Min(dGasBore, dCrossPort);
        }

        // --- 5. Positive N2O Fluid Core (for visual clearance inspection & CFD) ---
        public float EvalFluidCoreSdf(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            var s = Spec;
            float rFlow = 0.5f * s.StubBoreDiaMM + (0.5f * s.LanceInnerDiaMM - 0.5f * s.StubBoreDiaMM) * AeroSdf.QuinticStep((p.Z - 16.5f) / 3.0f);
            float dFlow = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, 0.0f, s.LanceTipZMM - 0.5f, rFlow);
            float dPlume = (p - new Vector3(0.0f, 0.0f, s.LanceTipZMM - 0.4f)).Length() - 1.75f;
            float dCross = AeroSdf.SdCylinderX(p, 0.0f, 22.35f, -1.6f, 1.6f, 0.58f);
            return AeroSdf.SmoothMin(MathF.Min(dFlow, dCross), dPlume, 0.35f);
        }

        // --- 6. Hermetic M22x1.5 3-Lobed Ergonomic Piercing Drive Cap ---
        public float EvalDriveCapSdf(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            var s = Spec;
            float rXY = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float theta = MathF.Atan2(p.Y, p.X);

            // Lower seal pilot (Z = 80.6..85.5 mm) + external Seal #3 O-ring groove
            float dPilot = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, s.CapSealPilotBotZMM, s.CollarThreadStartZMM + 0.5f, s.CapSealPilotRadiusMM);
            float dPilotCh = (((s.CapSealPilotBotZMM + 0.45f) - p.Z) + (rXY - s.CapSealPilotRadiusMM)) * 0.70710678f;
            dPilot = MathF.Max(dPilot, dPilotCh);
            float dGroove3 = HermeticORingGland.EvalExternalRadialGrooveCut(p, s.ORing3GrooveCenterZMM, s.ORing3GrooveWidthMM, s.ORing3GrooveRootRadiusMM);
            dPilot = MathF.Max(dPilot, -dGroove3);

            // Helical M22x1.5 external threads above Seal #3
            float dThreads = HelicalThreadOps.EvalExternalThreadCylinderZ(
                p, s.CollarThreadStartZMM, s.CapShoulderZMM, s.CapThreadOuterRadiusMM, s.CapThreadPitchMM, 0.34f);

            // Sculpted 3-lobed ergonomic thumb/wrench head
            float rHead = 13.70f + 2.65f * MathF.Cos(3.0f * theta);
            float dHeadR = rXY - rHead;
            float dHead = SdfOps.SdBox2D(dHeadR, MathF.Max(s.CapShoulderZMM - p.Z, p.Z - s.CapTopZMM));
            float dTopCh = ((p.Z - (s.CapTopZMM - 0.85f)) + (dHeadR + 0.85f)) * 0.70710678f;
            dHead = MathF.Max(MathF.Max(dHead, dTopCh), s.CapShoulderZMM - p.Z);

            float dCap = MathF.Min(MathF.Min(dPilot, dThreads), dHead);

            // Subtract concave hemispherical cradle cup matching cartridge tail dome
            float zTailSphereCenter = s.CartridgePiercedTailZMM - 0.5f * s.CartridgeBodyDiaMM;
            float dCradle = (p - new Vector3(0.0f, 0.0f, zTailSphereCenter)).Length() - (0.5f * s.CartridgeBodyDiaMM + 0.28f);
            dCap = MathF.Max(dCap, -dCradle);

            // Subtract 8.0 mm internal Allen hex socket
            float dAllen = AeroSdf.SdHexPrismZ(p, 0.0f, 0.0f, 0.5f * s.AllenHexAcrossFlatsMM, s.CapTopZMM - 4.50f, s.CapTopZMM + 2.0f);
            return MathF.Max(dCap, -dAllen);
        }

        // --- 7. Triple-Redundant Viton/PTFE O-Ring Seal Kit CAD ---
        public float EvalTripleSealsSdf(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            float d1 = HermeticORingGland.EvalInstalledTorus(p, 20.32f, 3.88f, 0.76f);                    // AS568-010 face
            float d2 = HermeticORingGland.EvalInstalledTorus(p, Spec.ORing2GrooveCenterZMM, 4.98f, 0.78f); // AS568-011 neck radial
            float d3 = HermeticORingGland.EvalInstalledTorus(p, Spec.ORing3GrooveCenterZMM, 9.18f, 0.80f); // AS568-017 cap hermetic
            return MathF.Min(d1, MathF.Min(d2, d3));
        }

        // --- 8. Standard 8g Unthreaded N2O Cartridge CAD Reference ---
        public float EvalCartridge8gSdf(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            var s = Spec;
            float zTip = s.CartridgePiercedTipZMM;
            float rBody = 0.5f * s.CartridgeBodyDiaMM;
            float rNeck = 0.5f * s.CartridgeNeckDiaMM;
            float rXY = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float zDomeCenter = s.CartridgePiercedTailZMM - rBody;

            float dDome = (p - new Vector3(0.0f, 0.0f, zDomeCenter)).Length() - rBody;
            float rProfile = rNeck + (rBody - rNeck) * AeroSdf.QuinticStep((p.Z - (zTip + 7.0f)) / 12.0f);
            float dBottle = SdfOps.SdBox2D(rXY - rProfile, MathF.Max(zTip - p.Z, p.Z - zDomeCenter));
            float dTipBevel = (((zTip + 0.55f) - p.Z) + (rXY - rNeck)) * 0.70710678f;
            return MathF.Min(MathF.Max(dBottle, dTipBevel), dDome);
        }

        /// <summary>
        /// Synthesizes all 5 voxel bodies via Native OpenVDB Booleans and executes the full automated DFA &amp; piercing audit!
        /// </summary>
        public N2OOpenerAssembly voxConstructAssembly()
        {
            BBox3 bBody  = new(new Vector3(-16.0f, -16.0f, -1.0f), new Vector3(16.0f, 16.0f,  97.0f));
            BBox3 bLance = new(new Vector3( -3.0f,  -3.0f, 17.0f), new Vector3( 3.0f,  3.0f,  26.5f));
            BBox3 bBore  = new(new Vector3( -3.5f,  -3.5f, -2.5f), new Vector3( 3.5f,  3.5f,  27.5f));
            BBox3 bCap   = new(new Vector3(-18.0f, -18.0f, 79.5f), new Vector3(18.0f, 18.0f, 103.5f));
            BBox3 bCart  = new(new Vector3(-10.5f, -10.5f, 20.0f), new Vector3(10.5f, 10.5f,  87.5f));
            BBox3 bSeals = new(new Vector3(-11.0f, -11.0f, 19.0f), new Vector3(11.0f, 11.0f,  85.0f));
            BBox3 bFluid = new(new Vector3( -3.5f,  -3.5f, -0.5f), new Vector3( 3.5f,  3.5f,  27.5f));

            using var vOuter   = new Voxels(new LambdaField(p => EvalOuterEnvelopeSdf(p)), bBody);
            using var vCavity  = new Voxels(new LambdaField(p => EvalCavityVoidSdf(p)),    bBody);
            using var vLance   = new Voxels(new LambdaField(p => EvalPiercingLanceSdf(p)), bLance);
            using var vGasBore = new Voxels(new LambdaField(p => EvalGasBoreVoidSdf(p)),   bBore);
            Voxels vBody = ((vOuter - vCavity) + vLance) - vGasBore;

            Voxels vCap   = new Voxels(new LambdaField(p => EvalDriveCapSdf(p)),    bCap);
            Voxels vSeals = new Voxels(new LambdaField(p => EvalTripleSealsSdf(p)), bSeals);
            Voxels vCart  = new Voxels(new LambdaField(p => EvalCartridge8gSdf(p)), bCart);
            Voxels vFluid = new Voxels(new LambdaField(p => EvalFluidCoreSdf(p)),   bFluid);

            // Automated DFA Loading, Hermetic Clearance & Positive Foil-Breach Audits via PicoGK.Aero!
            using var vDropInSweep = new Voxels(
                new LambdaField(p => AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, 31.8f, 106.0f, 0.5f * Spec.CartridgeBodyDiaMM + 0.25f)),
                new BBox3(new Vector3(-10.5f, -10.5f, 31.0f), new Vector3(10.5f, 10.5f, 107.0f)));
            using var vCartUpper = new Voxels(
                new LambdaField(p => EvalCartridge8gSdf(p)),
                new BBox3(new Vector3(-10.5f, -10.5f, 25.5f), new Vector3(10.5f, 10.5f, 87.5f)));
            using var vCartTip = new Voxels(
                new LambdaField(p => EvalCartridge8gSdf(p)),
                new BBox3(new Vector3(-5.0f, -5.0f, 20.0f), new Vector3(5.0f, 5.0f, 25.5f)));

            var dfa = new N2OOpenerDfaReport(
                dropIn:      vDropInSweep.fClashVolumeMM3(vBody),
                sleeve:      vCartUpper.fClashVolumeMM3(vBody),
                lancePierce: vCartTip.fClashVolumeMM3(vBody),
                capBody:     vCap.fClashVolumeMM3(vBody),
                capCart:     vCap.fClashVolumeMM3(vCart));

            return new N2OOpenerAssembly(vBody, vCap, vSeals, vCart, vFluid, dfa);
        }
    }
}
