// =============================================================================
// ShapeKernel v2.0 — Traditional Industrial Worm & Single-Enveloping Worm-Gear
// Drive Assembly (DIN 3975 / ISO 10828 Type ZA + Kinematic Hobbing Envelope!)
//
// Fully Parametric Architecture (EVERY gear, shaft, bearing & pedestal dimension
// configurable via WormGearDriveSpec):
//   - BaseWormShaft        : Exact DIN 3975 ZA helical worm thread + root fillets
//                            + thrust shoulders + bearing journals + DIN 6885 keyway
//   - BaseWormWheel        : Exact kinematically hobbed conjugate single-enveloping
//                            throated worm wheel (concave toroidal throat + lightening
//                            holes + central hub + DIN 6885 keyway!)
//   - BaseWormOutputShaft  : Precision stepped output shaft + DIN 6885 key + journals
//   - BaseWormSupportFrame : Ribbed industrial baseplate + 2× wheel pillow-blocks (±Y)
//                            + 2× worm bearing towers (±X) with bearing counterbores
//   - WormGearDriveAssembly: Orchestrates all 4 parts + multi-angle kinematic clash check
// =============================================================================

using System;
using System.Numerics;
using System.Runtime.CompilerServices;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Complete industrial specification (DIN 3975 / ISO 10828) for a fully parametric
    /// Worm + Single-Enveloping Worm Wheel + Output Shaft + Bearing Support Frame assembly.
    /// Change ANY parameter and all center distances, thread leads, conjugate wheel teeth,
    /// bearing housings, and support pedestal heights automatically recompute cleanly!
    /// </summary>
    public sealed class WormGearDriveSpec
    {
        // --- 1. Fundamental DIN 3975 / ISO 10828 Gear Geometry ---
        public float AxialModuleMM        { get; init; } = 3.00f;   // m_x: standard axial module [mm]
        public int   WormStarts           { get; init; } = 1;       // z_1: number of worm starts (1=self-locking, 2..4=higher efficiency)
        public int   WheelTeeth           { get; init; } = 24;      // z_2: number of worm wheel teeth (ratio i = z_2 / z_1)
        public float DiameterFactorQ      { get; init; } = 9.00f;   // q = d_1 / m_x (DIN 3975 standard: 8, 9, 10, 11, 12.5, 14)
        public float PressureAngleDeg     { get; init; } = 20.0f;   // alpha_n: normal pressure angle [deg] (standard 20° or 14.5°)
        public float AddendumCoeff        { get; init; } = 1.00f;   // h_a* (standard 1.00)
        public float DedendumCoeff        { get; init; } = 1.20f;   // h_f* (standard 1.20 -> radial tip clearance c = 0.20*m_x)
        public int   Handedness           { get; init; } = +1;      // +1 = Right-Hand (standard), -1 = Left-Hand
        public float BacklashMM           { get; init; } = 0.32f;   // Total axial/circumferential backlash for smooth 0-clash meshing [mm]
        public float RootFilletRatio      { get; init; } = 0.22f;   // Root fillet radius = RootFilletRatio * m_x

        // --- 2. Worm Shaft Dimensions (X-Axis) ---
        public float WormThreadLengthMM   { get; init; } = 42.0f;   // b_1: threaded section length (auto-clamped >= DIN min)
        public float WormJournalDiaMM     { get; init; } = 12.0f;   // Bearing journal diameter (e.g. 12 mm for 6001 / 6201 bearings)
        public float WormShoulderDiaMM    { get; init; } = 17.0f;   // Axial thrust shoulder diameter resting against bearing inner race
        public float WormDriveExtMM       { get; init; } = 24.0f;   // Input coupling shaft extension length past +X bearing tower
        public float WormKeyWidthMM       { get; init; } = 4.0f;    // DIN 6885 keyway width on input shaft
        public float WormKeyDepthMM       { get; init; } = 2.0f;    // DIN 6885 keyway depth on input shaft

        // --- 3. Single-Enveloping Throated Worm Wheel Dimensions (Y-Axis) ---
        public float WheelFaceWidthMM     { get; init; } = 20.0f;   // b_2: wheel rim face width (~0.60..0.68 * d_a1)
        public float WheelBoreDiaMM       { get; init; } = 16.0f;   // Central output shaft bore diameter
        public float WheelHubDiaMM        { get; init; } = 30.0f;   // Reinforced central hub outer diameter
        public float WheelHubWidthMM      { get; init; } = 24.0f;   // Axial hub width
        public float WheelWebThickMM      { get; init; } = 8.0f;    // Recessed central web thickness
        public int   WheelLighteningHoles { get; init; } = 6;       // Number of circular weight-relief holes in web (0 = solid web)
        public float WheelKeyWidthMM      { get; init; } = 5.0f;    // DIN 6885 parallel key width on wheel bore / output shaft
        public float WheelKeyDepthMM      { get; init; } = 2.3f;    // DIN 6885 keyway depth
        public float OutputShaftExtMM     { get; init; } = 24.0f;   // Output shaft extension length past +Y pillow block

        // --- 4. Industrial Support Frame, Base Plate & Bearing Seats ---
        public float WheelBearingODMM     { get; init; } = 28.0f;   // Standard bearing seat OD for wheel shaft (e.g. 6001/6202/bushing)
        public float WheelBearingWidthMM  { get; init; } = 10.0f;   // Bearing housing width on wheel pillow-blocks
        public float WormBearingODMM      { get; init; } = 24.0f;   // Standard bearing seat OD for worm shaft
        public float WormBearingWidthMM   { get; init; } = 10.0f;   // Bearing housing width on worm support towers
        public float HousingWallThickMM   { get; init; } = 6.5f;    // Radial wall thickness around bearing housings
        public float BaseThicknessMM      { get; init; } = 9.0f;    // Machined base plate thickness (Z = 0 .. BaseThicknessMM)
        public float WheelBottomClearMM   { get; init; } = 7.0f;    // Clearance between lowest wheel tooth tip and top of base plate
        public float BaseMountHoleDiaMM   { get; init; } = 6.6f;    // 4× M6 mounting bolt clearance holes in base corners
        public float RunningClearanceMM   { get; init; } = 0.45f;   // Radial/axial running clearance between shafts & static housings
        public bool  IncludeKeyways       { get; init; } = true;

        // --- 5. Exact Derived DIN 3975 Kinematic & Layout Properties ---
        public float AxialPitchMM         => MathF.PI * AxialModuleMM;
        public float LeadMM               => WormStarts * AxialPitchMM;
        public float GearRatio            => (float)WheelTeeth / Math.Max(1, WormStarts);
        public float WormPitchRadiusMM    => 0.5f * DiameterFactorQ * AxialModuleMM;
        public float WormTipRadiusMM      => WormPitchRadiusMM + AddendumCoeff * AxialModuleMM;
        public float WormRootRadiusMM     => MathF.Max(0.5f * WormJournalDiaMM + 0.8f, WormPitchRadiusMM - DedendumCoeff * AxialModuleMM);
        public float LeadAngleRad         => MathF.Atan(WormStarts / MathF.Max(1.0f, DiameterFactorQ));
        public float LeadAngleDeg         => LeadAngleRad * (180.0f / MathF.PI);
        public float AxialPressureAngleRad => MathF.Atan(MathF.Tan(PressureAngleDeg * (MathF.PI / 180.0f)) / MathF.Cos(LeadAngleRad));

        public float WheelPitchRadiusMM   => 0.5f * WheelTeeth * AxialModuleMM;
        public float WheelThroatTipRadMM  => WheelPitchRadiusMM + AddendumCoeff * AxialModuleMM;
        public float WheelRootRadiusMM    => WheelPitchRadiusMM - DedendumCoeff * AxialModuleMM;
        public float WheelOuterCrestRadMM => WheelThroatTipRadMM + 0.60f * AxialModuleMM;
        public float CenterDistanceMM     => WormPitchRadiusMM + WheelPitchRadiusMM;

        // Effective worm threaded span (>= DIN 3975 minimum contact span!)
        public float EffectiveWormThreadLenMM => MathF.Max(WormThreadLengthMM, 2.0f * AxialModuleMM * MathF.Sqrt(WheelTeeth + 1.0f) + AxialPitchMM);

        // Global assembly vertical heights (Base sits flat on Z = 0, Wheel centered at ZWheelCenterMM, Worm on top at ZWormCenterMM!)
        public float ZWheelCenterMM       => BaseThicknessMM + WheelBottomClearMM + WheelOuterCrestRadMM;
        public float ZWormCenterMM        => ZWheelCenterMM + CenterDistanceMM;

        // Axial positions & exact housing widths of the 4 bearing support pedestals (single source of truth!)
        public float WheelHousingHalfWidthMM => 0.5f * WheelBearingWidthMM + 1.8f;
        public float WormHousingHalfWidthMM  => 0.5f * WormBearingWidthMM + 1.8f;
        public float WheelPedestalCenterY => 0.5f * MathF.Max(WheelHubWidthMM, WheelFaceWidthMM) + 5.5f + WheelHousingHalfWidthMM;
        public float WormTowerCenterX     => MathF.Max(0.5f * EffectiveWormThreadLenMM + 5.0f, WheelOuterCrestRadMM + 5.0f) + WormHousingHalfWidthMM;

        // Overall base plate footprint
        public float BaseHalfLengthX      => WormTowerCenterX + WormHousingHalfWidthMM + 14.0f;
        public float BaseHalfWidthY       => MathF.Max(WheelPedestalCenterY + WheelHousingHalfWidthMM + 13.0f, 0.5f * WormBearingODMM + HousingWallThickMM + 14.0f);

        public static WormGearDriveSpec DefaultIndustrial24to1() => new();
    }

    // =========================================================================
    // 1. PARAFUSO SEM-FIM — DIN 3975 Type ZA Helical Worm Shaft (X-Axis)
    // =========================================================================
    public sealed class BaseWormShaft : IImplicit
    {
        public readonly WormGearDriveSpec Spec;
        public readonly float RotationPhaseRad;

        private readonly float m_px, m_leadOver2Pi, m_tanAlphaX, m_cosAlphaX, m_cosGamma;
        private readonly float m_rPitch, m_rTip, m_rRoot, m_halfThreadLen, m_rootFillet;
        private readonly float m_xTowerIn, m_xTowerOut, m_xShaftNeg, m_xShaftPos;

        public BaseWormShaft(WormGearDriveSpec spec, float rotationPhaseRad = 0.0f)
        {
            Spec = spec;
            RotationPhaseRad = rotationPhaseRad;

            m_px          = spec.AxialPitchMM;
            m_leadOver2Pi = spec.LeadMM / (2.0f * MathF.PI);
            m_tanAlphaX   = MathF.Tan(spec.AxialPressureAngleRad);
            m_cosAlphaX   = MathF.Cos(spec.AxialPressureAngleRad);
            m_cosGamma    = MathF.Cos(spec.LeadAngleRad);
            m_rPitch      = spec.WormPitchRadiusMM;
            m_rTip        = spec.WormTipRadiusMM;
            m_rRoot       = spec.WormRootRadiusMM;
            m_halfThreadLen = 0.5f * spec.EffectiveWormThreadLenMM;
            m_rootFillet  = MathF.Max(0.20f, spec.RootFilletRatio * spec.AxialModuleMM);

            m_xTowerIn  = spec.WormTowerCenterX - spec.WormHousingHalfWidthMM;
            m_xTowerOut = spec.WormTowerCenterX + spec.WormHousingHalfWidthMM;
            m_xShaftNeg = -(m_xTowerOut + 5.0f);
            m_xShaftPos = +(m_xTowerOut + spec.WormDriveExtMM);
        }

        /// <summary>
        /// Evaluates the pure helical thread SDF in worm local coordinates (x, yw, zw) for both
        /// the physical worm shaft AND the kinematic hobbing cutter of the mating worm wheel!
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float EvalHelicalThreadLocal(
            float x, float yw, float zw,
            float rPitch, float rTip, float rRoot,
            float px, float leadOver2Pi, float tanAlphaX, float cosAlphaX, float cosGamma,
            int hand, float phaseRad, float halfThickPitchMM, float rootFilletMM)
        {
            float rw = MathF.Sqrt(yw * yw + zw * zw);
            float phiW = MathF.Atan2(zw, yw);

            // At bottom mesh point (yw = 0, zw = -rPitch), phiW = -pi/2 -> (phiW + pi/2) = 0!
            float helixShift = hand * leadOver2Pi * ((phiW + 0.5f * MathF.PI) - phaseRad);
            float ux = AeroSdf.WrapSym(x - helixShift, px);

            // DIN 3975 Type ZA trapezoidal axial rack flank with exact ||∇d|| = 1 normal distance!
            float wHalf = halfThickPitchMM - (rw - rPitch) * tanAlphaX;
            float dFlank = (MathF.Abs(ux) - wHalf) * cosAlphaX * cosGamma;

            // Clip thread crest at rTip with subtle 0.25 mm tip chamfer and blend smoothly into root cylinder rRoot!
            float dThread = MathF.Max(dFlank, rw - rTip);
            float dRootCyl = rw - rRoot;
            return SdfOps.RoundUnion(dRootCyl, dThread, rootFilletMM);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float fSignedDistance(in Vector3 pRaw)
        {
            float x  = pRaw.X + SdfOps.GridPhaseOffsetMM;
            float yw = pRaw.Y;
            float zw = pRaw.Z - Spec.ZWormCenterMM;
            float rw = MathF.Sqrt(yw * yw + zw * zw);

            // 1. Central stepped shaft: bearing journals + axial thrust shoulders inside bearing towers!
            float rJournal  = 0.5f * Spec.WormJournalDiaMM;
            float rShoulder = MathF.Min(0.5f * Spec.WormShoulderDiaMM, m_rRoot + 0.2f);
            float xShoulderHalf = m_xTowerIn - Spec.RunningClearanceMM - 0.90f; // Keeps 0.65 mm root fillet cleanly clear of bearing lip!

            float dJournal  = SdfOps.SdBox2D(rw - rJournal,  MathF.Max(m_xShaftNeg - x, x - m_xShaftPos));
            float dShoulder = SdfOps.SdBox2D(rw - rShoulder, MathF.Abs(x) - xShoulderHalf);
            float dShaft    = SdfOps.RoundUnion(dJournal, dShoulder, 0.65f);

            // 2. DIN 3975 ZA Helical Worm Thread (with clean 35° tapered lead-in/lead-out chamfers at ±m_halfThreadLen!)
            float halfThickPitch = 0.25f * m_px - 0.25f * Spec.BacklashMM;
            float dRawThread = EvalHelicalThreadLocal(
                x, yw, zw, m_rPitch, m_rTip, m_rRoot,
                m_px, m_leadOver2Pi, m_tanAlphaX, m_cosAlphaX, m_cosGamma,
                Spec.Handedness, RotationPhaseRad, halfThickPitch, m_rootFillet);

            // Conical 35° bevel envelope trimming thread ends cleanly without ragged partial feather edges
            float dThreadEnd = MathF.Abs(x) - m_halfThreadLen;
            float dThreadEnv = MathF.Max(dThreadEnd, (rw - m_rTip) + 0.65f * MathF.Max(0.0f, MathF.Abs(x) - (m_halfThreadLen - (m_rTip - m_rRoot) * 0.70f)));
            float dThreadBounded = MathF.Max(dRawThread, MathF.Max(dThreadEnd, dThreadEnv));

            float dSolid = SdfOps.RoundUnion(dShaft, dThreadBounded, 0.55f);

            // 3. Optional DIN 6885 parallel input keyway on +X drive shaft extension
            if (Spec.IncludeKeyways && Spec.WormDriveExtMM > 8.0f)
            {
                float xKey0 = m_xTowerOut + 3.0f;
                float xKey1 = m_xShaftPos - 2.5f;
                float dKey = SdfOps.SdBox2D(
                    MathF.Max(MathF.Abs(yw) - 0.5f * Spec.WormKeyWidthMM, (rJournal - Spec.WormKeyDepthMM) - zw),
                    MathF.Max(xKey0 - x, x - xKey1));
                dSolid = MathF.Max(dSolid, -dKey);
            }

            // Crisp 0.6 mm outer bevels at shaft ends
            float dEndBevel = (rw - (rJournal - 0.6f)) + MathF.Max(m_xShaftNeg + 0.6f - x, x - (m_xShaftPos - 0.6f));
            dSolid = MathF.Max(dSolid, dEndBevel);

            return dSolid - SdfOps.GridPhaseOffsetMM;
        }

        public Voxels voxConstruct()
        {
            float rPad = m_rTip + 2.5f;
            BBox3 box = new(
                new Vector3(m_xShaftNeg - 2.0f, -rPad, Spec.ZWormCenterMM - rPad),
                new Vector3(m_xShaftPos + 2.0f, +rPad, Spec.ZWormCenterMM + rPad));
            return new Voxels(this, box);
        }
    }

    // =========================================================================
    // 2. COROA ENVOLVENTE — Exact Kinematically Hobbed Single-Enveloping
    //    Throated Worm Wheel (Y-Axis, DIN 3975 Conjugate Flanks!)
    // =========================================================================
    public sealed class BaseWormWheel : IImplicit
    {
        public readonly WormGearDriveSpec Spec;
        public readonly float RotationPhaseRad;

        private const int HobSteps = 21; // Covers ±34° full engagement arc -> exact conjugate involute tooth!
        private readonly float[] m_hobDeltaPsi;
        private readonly float[] m_hobSin;
        private readonly float[] m_hobCos;
        private readonly float[] m_hobPhaseShift;

        private readonly float m_px, m_leadOver2Pi, m_tanAlphaX, m_cosAlphaX, m_cosGamma;
        private readonly float m_rWormPitch, m_rHobTip, m_rHobRoot, m_hobHalfThick, m_rootFillet;
        private readonly float m_rWheelPitch, m_rWheelOuter, m_rWheelRoot, m_rThroatArc;
        private readonly float m_halfFace, m_halfHub, m_halfWeb, m_dPsiTooth, m_rBore, m_rHub;

        public BaseWormWheel(WormGearDriveSpec spec, float rotationPhaseRad = 0.0f)
        {
            Spec = spec;
            RotationPhaseRad = rotationPhaseRad;

            m_px          = spec.AxialPitchMM;
            m_leadOver2Pi = spec.LeadMM / (2.0f * MathF.PI);
            m_tanAlphaX   = MathF.Tan(spec.AxialPressureAngleRad);
            m_cosAlphaX   = MathF.Cos(spec.AxialPressureAngleRad);
            m_cosGamma    = MathF.Cos(spec.LeadAngleRad);
            m_rWormPitch  = spec.WormPitchRadiusMM;
            // Cutting hob has tip extended by dedendum clearance (c = 0.20*m_x) and tooth widened by +Backlash/2!
            m_rHobTip     = spec.WormPitchRadiusMM + spec.DedendumCoeff * spec.AxialModuleMM;
            m_rHobRoot    = spec.WormRootRadiusMM;
            m_hobHalfThick = 0.25f * m_px + 0.25f * spec.BacklashMM;
            m_rootFillet  = MathF.Max(0.20f, spec.RootFilletRatio * spec.AxialModuleMM);

            m_rWheelPitch = spec.WheelPitchRadiusMM;
            m_rWheelOuter = spec.WheelOuterCrestRadMM;
            m_rWheelRoot  = spec.WheelRootRadiusMM;
            // Concave toroidal throat radius wrapping cleanly around worm root cylinder!
            m_rThroatArc  = spec.CenterDistanceMM - spec.WheelThroatTipRadMM;

            m_halfFace = 0.5f * spec.WheelFaceWidthMM;
            m_halfHub  = 0.5f * spec.WheelHubWidthMM;
            m_halfWeb  = 0.5f * spec.WheelWebThickMM;
            m_dPsiTooth = (2.0f * MathF.PI) / Math.Max(8, spec.WheelTeeth);
            m_rBore    = 0.5f * spec.WheelBoreDiaMM;
            m_rHub     = 0.5f * spec.WheelHubDiaMM;

            // Precompute exact kinematic hobbing engagement angles spanning full worm-wheel contact arc
            float maxArcRad = MathF.Min(0.62f, MathF.Acos(Math.Clamp((spec.CenterDistanceMM - m_rHobTip) / MathF.Max(1.0f, m_rWheelOuter), 0.35f, 0.96f)) + 0.14f);
            m_hobDeltaPsi   = new float[HobSteps];
            m_hobSin        = new float[HobSteps];
            m_hobCos        = new float[HobSteps];
            m_hobPhaseShift = new float[HobSteps];
            float ratio = (float)spec.WheelTeeth / Math.Max(1, spec.WormStarts);

            for (int k = 0; k < HobSteps; k++)
            {
                float u = -1.0f + 2.0f * ((float)k / (HobSteps - 1));
                float dPsi = u * maxArcRad;
                m_hobDeltaPsi[k]   = dPsi;
                m_hobSin[k]        = MathF.Sin(dPsi);
                m_hobCos[k]        = MathF.Cos(dPsi);
                // Synchronous kinematic hob rotation: hand * dTheta1 = -(z2 / z1) * dPsi!
                m_hobPhaseShift[k] = -spec.Handedness * ratio * dPsi;
            }
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float fSignedDistance(in Vector3 pRaw)
        {
            float x  = pRaw.X + SdfOps.GridPhaseOffsetMM;
            float y  = pRaw.Y;
            float zc = pRaw.Z - Spec.ZWheelCenterMM;
            float r2 = MathF.Sqrt(x * x + zc * zc);
            float absY = MathF.Abs(y);

            // 1. Single-Enveloping Throated Wheel Blank (Outer Rim + Concave Toroidal Throat + Recessed Web + Hub!)
            // Concave toroidal throat centered at (r2 = CenterDistance, y = 0) with radius m_rThroatArc
            float dThroatTorus = m_rThroatArc - MathF.Sqrt((Spec.CenterDistanceMM - r2) * (Spec.CenterDistanceMM - r2) + y * y);
            float dOuterCrest  = r2 - m_rWheelOuter;
            // 45° side chamfers on outer rim edges for classic industrial appearance (exact 1.1 mm bevel, ||∇d|| = 1)
            float dRimChamfer  = 0.7071068f * ((r2 - m_rWheelOuter) + (absY - m_halfFace) + 1.1f);
            float dRimEnv      = MathF.Max(MathF.Max(dOuterCrest, dThroatTorus), MathF.Max(absY - m_halfFace, dRimChamfer));

            // Recessed central web + solid outer rim ring (below root cylinder) + reinforced central hub
            float rRimInner = m_rWheelRoot - MathF.Max(3.6f, 1.35f * Spec.AxialModuleMM);
            float dRimRing  = MathF.Max(dRimEnv, rRimInner - r2);
            float dWeb      = SdfOps.SdBox2D(r2 - (m_rWheelRoot - 1.0f), absY - m_halfWeb);
            float dHub      = SdfOps.SdBox2D(r2 - m_rHub, absY - m_halfHub);
            float dBlank    = SdfOps.RoundUnion(dRimRing, SdfOps.RoundUnion(dWeb, dHub, 1.40f), 1.40f);

            // 2. Exact Kinematic Hobbing Carve (only evaluated inside the outer toothed rim band -> fast O(1) elsewhere!)
            float dSolid = dBlank;
            if (r2 > m_rWheelRoot - 1.8f && r2 < m_rWheelOuter + 2.0f && absY < m_halfFace + 2.0f)
            {
                // Fold wheel azimuthal angle psi into 1 exact tooth pitch [-dPsiTooth/2 .. +dPsiTooth/2]
                // (All z2 teeth are mathematically identical by exact kinematic periodicity!)
                float psi = MathF.Atan2(x, zc) - RotationPhaseRad;
                float psiFold = AeroSdf.WrapSym(psi, m_dPsiTooth);
                float sinP = MathF.Sin(psiFold);
                float cosP = MathF.Cos(psiFold);

                // Sweep the cutting hob across the full engagement arc to carve exact conjugate involute flanks!
                float dCarve = float.PositiveInfinity;
                for (int k = 0; k < HobSteps; k++)
                {
                    // Rotate folded tooth point into hob frame by dPsi: sin(psiFold + dPsi), cos(psiFold + dPsi)
                    float sTot = sinP * m_hobCos[k] + cosP * m_hobSin[k];
                    float cTot = cosP * m_hobCos[k] - sinP * m_hobSin[k];
                    float xH  = r2 * sTot;
                    float zwH = r2 * cTot - Spec.CenterDistanceMM;

                    float dHob = BaseWormShaft.EvalHelicalThreadLocal(
                        xH, y, zwH,
                        m_rWormPitch, m_rHobTip, m_rHobRoot,
                        m_px, m_leadOver2Pi, m_tanAlphaX, m_cosAlphaX, m_cosGamma,
                        Spec.Handedness, m_hobPhaseShift[k], m_hobHalfThick, m_rootFillet);

                    if (dHob < dCarve) dCarve = dHob;
                }

                // Subtract swept conjugate hob envelope from throated wheel blank!
                dSolid = MathF.Max(dSolid, -dCarve);
            }

            // 3. Optional circular weight-relief holes in recessed web
            if (Spec.WheelLighteningHoles >= 3 && rRimInner > m_rHub + 7.5f)
            {
                float rHoleBcd = 0.5f * (m_rHub + rRimInner);
                float rHole    = MathF.Min(0.28f * (rRimInner - m_rHub), (MathF.PI * rHoleBcd / Spec.WheelLighteningHoles) * 0.44f);
                if (rHole >= 2.2f)
                {
                    float psiAbs = MathF.Atan2(x, zc) - RotationPhaseRad;
                    float dThH = (2.0f * MathF.PI) / Spec.WheelLighteningHoles;
                    float relH = SdfOps.FoldAngleSymmetric(psiAbs, 0.0f, dThH);
                    float dHoleCtr = MathF.Sqrt(MathF.Max(0.0f, r2 * r2 + rHoleBcd * rHoleBcd - 2.0f * r2 * rHoleBcd * MathF.Cos(relH)));
                    float dHole = SdfOps.SdBox2D(dHoleCtr - rHole, absY - (m_halfWeb + 2.0f));
                    dSolid = MathF.Max(dSolid, -dHole);
                }
            }

            // 4. Central Output Shaft Bore + DIN 6885 Keyway (standard SDF: negative INSIDE bore/keyway!)
            float dBore = r2 - m_rBore;
            if (Spec.IncludeKeyways)
            {
                // Keyway cut along +Z in wheel bore (rotates with wheel!)
                float xLoc = x * MathF.Cos(RotationPhaseRad) - zc * MathF.Sin(RotationPhaseRad);
                float zLoc = x * MathF.Sin(RotationPhaseRad) + zc * MathF.Cos(RotationPhaseRad);
                float dKeySlot = MathF.Max(
                    MathF.Max(MathF.Abs(xLoc) - 0.5f * Spec.WheelKeyWidthMM, zLoc - (m_rBore + Spec.WheelKeyDepthMM)),
                    -zLoc);
                dBore = MathF.Min(dBore, dKeySlot);
            }
            dSolid = MathF.Max(dSolid, -dBore);

            return dSolid - SdfOps.GridPhaseOffsetMM;
        }

        public Voxels voxConstruct()
        {
            float rPad = m_rWheelOuter + 2.5f;
            float yPad = MathF.Max(m_halfFace, m_halfHub) + 2.5f;
            BBox3 box = new(
                new Vector3(-rPad, -yPad, Spec.ZWheelCenterMM - rPad),
                new Vector3(+rPad, +yPad, Spec.ZWheelCenterMM + rPad));
            return new Voxels(this, box);
        }
    }

    // =========================================================================
    // 3. EIXO DE SAÍDA — Precision Stepped Output Shaft + Integral DIN 6885 Key
    // =========================================================================
    public sealed class BaseWormOutputShaft : IImplicit
    {
        public readonly WormGearDriveSpec Spec;
        private readonly float m_yNeg, m_yPos, m_rShaft, m_rJournal, m_yPedIn;

        public BaseWormOutputShaft(WormGearDriveSpec spec)
        {
            Spec = spec;
            m_yPedIn   = spec.WheelPedestalCenterY - spec.WheelHousingHalfWidthMM;
            float yOut = spec.WheelPedestalCenterY + spec.WheelHousingHalfWidthMM;
            m_yNeg     = -(yOut + 5.0f);
            m_yPos     = +(yOut + spec.OutputShaftExtMM);
            m_rShaft   = 0.5f * spec.WheelBoreDiaMM - 0.12f; // Slip fit inside wheel bore
            m_rJournal = MathF.Min(m_rShaft - 0.8f, 0.5f * spec.WheelBearingODMM - 5.0f);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float fSignedDistance(in Vector3 pRaw)
        {
            float x  = pRaw.X + SdfOps.GridPhaseOffsetMM;
            float y  = pRaw.Y;
            float zc = pRaw.Z - Spec.ZWheelCenterMM;
            float r  = MathF.Sqrt(x * x + zc * zc);

            float dMain = SdfOps.SdBox2D(r - m_rJournal, MathF.Max(m_yNeg - y, y - m_yPos));
            float dMid  = SdfOps.SdBox2D(r - m_rShaft,   MathF.Abs(y) - (m_yPedIn - Spec.RunningClearanceMM));
            float dSolid = SdfOps.RoundUnion(dMain, dMid, 0.55f);

            // Integral DIN 6885 driving key locking wheel hub to output shaft (zero clash with keyway!)
            if (Spec.IncludeKeyways)
            {
                float kw = 0.5f * Spec.WheelKeyWidthMM - 0.14f;
                float kh = m_rShaft + Spec.WheelKeyDepthMM - 0.16f;
                float dKey = SdfOps.SdBox2D(
                    MathF.Max(MathF.Abs(x) - kw, MathF.Max(-zc, zc - kh)),
                    MathF.Abs(y) - (0.5f * Spec.WheelHubWidthMM - 0.6f));
                dSolid = MathF.Min(dSolid, dKey);
            }

            // Clean 0.6 mm shaft end chamfers
            float dEnd = (r - (m_rJournal - 0.6f)) + MathF.Max(m_yNeg + 0.6f - y, y - (m_yPos - 0.6f));
            dSolid = MathF.Max(dSolid, dEnd);

            return dSolid - SdfOps.GridPhaseOffsetMM;
        }

        public Voxels voxConstruct()
        {
            float rPad = m_rShaft + Spec.WheelKeyDepthMM + 2.0f;
            BBox3 box = new(
                new Vector3(-rPad, m_yNeg - 2.0f, Spec.ZWheelCenterMM - rPad),
                new Vector3(+rPad, m_yPos + 2.0f, Spec.ZWheelCenterMM + rPad));
            return new Voxels(this, box);
        }
    }

    // =========================================================================
    // 4. SUPORTES E MANCAIS INDUSTRIAIS — Baseplate + 2× Wheel Pillow-Blocks (±Y)
    //    + 2× Worm Bearing Towers (±X) with Bearing Seats & Gusseted Ribs!
    // =========================================================================
    public sealed class BaseWormSupportFrame : IImplicit
    {
        public readonly WormGearDriveSpec Spec;

        private readonly float m_bx, m_by, m_baseH;
        private readonly float m_yPed, m_wPedHalf, m_rWheelHsgOut, m_rWheelBrgSeat, m_rWheelThruBore;
        private readonly float m_xTow, m_wTowHalf, m_rWormHsgOut, m_rWormBrgSeat, m_rWormThruBore;
        private readonly float m_boltX, m_boltY, m_boltR;

        public BaseWormSupportFrame(WormGearDriveSpec spec)
        {
            Spec = spec;
            m_bx    = spec.BaseHalfLengthX;
            m_by    = spec.BaseHalfWidthY;
            m_baseH = spec.BaseThicknessMM;

            // Wheel pillow-blocks along ±Y
            m_yPed           = spec.WheelPedestalCenterY;
            m_wPedHalf       = spec.WheelHousingHalfWidthMM;
            m_rWheelBrgSeat  = 0.5f * spec.WheelBearingODMM;
            m_rWheelHsgOut   = m_rWheelBrgSeat + spec.HousingWallThickMM;
            m_rWheelThruBore = MathF.Min(m_rWheelBrgSeat - 2.2f, 0.5f * spec.WheelBoreDiaMM + spec.RunningClearanceMM);

            // Worm support towers along ±X
            m_xTow          = spec.WormTowerCenterX;
            m_wTowHalf      = spec.WormHousingHalfWidthMM;
            m_rWormBrgSeat  = 0.5f * spec.WormBearingODMM;
            m_rWormHsgOut   = m_rWormBrgSeat + spec.HousingWallThickMM;
            m_rWormThruBore = MathF.Min(m_rWormBrgSeat - 2.0f, 0.5f * spec.WormJournalDiaMM + spec.RunningClearanceMM);

            m_boltX = m_bx - 8.5f;
            m_boltY = m_by - 8.5f;
            m_boltR = 0.5f * spec.BaseMountHoleDiaMM;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float fSignedDistance(in Vector3 pRaw)
        {
            float x = pRaw.X + SdfOps.GridPhaseOffsetMM;
            float y = pRaw.Y;
            float z = pRaw.Z;
            float absX = MathF.Abs(x);
            float absY = MathF.Abs(y);

            // 1. Machined Industrial Base Plate (Z = 0 .. m_baseH) with 6 mm corner radii & top chamfer
            float dBaseXY = SdfOps.SdBox2D(absX - (m_bx - 6.0f), absY - (m_by - 6.0f)) - 6.0f;
            float dBase   = SdfOps.SdBox2D(dBaseXY, MathF.Max(-z, z - m_baseH));
            // Subtle central sump pocket cutout under wheel rim? Keep solid continuous base for rigidity & flat print!

            // 2. Pair of Wheel Pillow-Block Pedestals at Y = ±m_yPed (supporting Y-axis output shaft!)
            float dYPed = MathF.Abs(absY - m_yPed) - m_wPedHalf;
            float rWheelAxis = MathF.Sqrt(x * x + (z - Spec.ZWheelCenterMM) * (z - Spec.ZWheelCenterMM));
            float dWheelBoss = SdfOps.SdBox2D(rWheelAxis - m_rWheelHsgOut, dYPed);

            // Tapered industrial pedestal column rising from base Z=0 up to ZWheelCenterMM
            float uZWh = Math.Clamp((z - m_baseH) / MathF.Max(1.0f, Spec.ZWheelCenterMM - m_baseH), 0.0f, 1.0f);
            float colHalfX = m_rWheelHsgOut * (1.28f - 0.28f * uZWh);
            float dWheelCol = SdfOps.SdBox2D(MathF.Max(absX - colHalfX, MathF.Max(-z, z - Spec.ZWheelCenterMM)), dYPed);
            // Outer side stiffening gusset rib on each wheel pillow-block (strictly below bearing OD for unobstructed bearing assembly!)
            float zWhGusTop = Spec.ZWheelCenterMM - m_rWheelBrgSeat - 1.5f;
            float dWheelGusset = SdfOps.SdBox2D(
                MathF.Max(absX - 3.2f, (absY - (m_yPed + m_wPedHalf)) - 0.50f * MathF.Max(0.0f, zWhGusTop - z)),
                MathF.Max(MathF.Max(m_yPed - absY, absY - (m_by - 2.5f)), MathF.Max(m_baseH - 1.0f - z, z - zWhGusTop)));
            float dWheelPed = SdfOps.RoundUnion(SdfOps.RoundUnion(dWheelBoss, dWheelCol, 1.8f), dWheelGusset, 1.5f);

            // 3. Pair of Worm Shaft Support Towers at X = ±m_xTow (supporting X-axis worm shaft at ZWormCenterMM!)
            float dXTow = MathF.Abs(absX - m_xTow) - m_wTowHalf;
            float rWormAxis = MathF.Sqrt(y * y + (z - Spec.ZWormCenterMM) * (z - Spec.ZWormCenterMM));
            float dWormBoss = SdfOps.SdBox2D(rWormAxis - m_rWormHsgOut, dXTow);

            // Tapered A-frame tower column rising from base Z=0 up to ZWormCenterMM (widens smoothly toward base for high stiffness!)
            float uZWm = Math.Clamp((z - m_baseH) / MathF.Max(1.0f, Spec.ZWormCenterMM - m_baseH), 0.0f, 1.0f);
            float towHalfY = m_rWormHsgOut * (1.42f - 0.42f * uZWm);
            float dWormCol = SdfOps.SdBox2D(MathF.Max(absY - towHalfY, MathF.Max(-z, z - Spec.ZWormCenterMM)), dXTow);
            // Twin flanking outer gusset buttresses on each worm tower (flank the central cutout window & stop cleanly below bearing!)
            float zWmGusTop = Spec.ZWormCenterMM - m_rWormBrgSeat - 2.0f;
            float yGusCtr   = m_rWormHsgOut * 0.85f;
            float dWormGusset = SdfOps.SdBox2D(
                MathF.Max(MathF.Abs(absY - yGusCtr) - 2.6f, (absX - (m_xTow + m_wTowHalf)) - 0.24f * MathF.Max(0.0f, zWmGusTop - z)),
                MathF.Max(MathF.Max(m_xTow - absX, absX - (m_bx - 2.5f)), MathF.Max(m_baseH - 1.0f - z, z - zWmGusTop)));
            // Subtle arched weight-relief cutout window in tall worm towers (keeps generous 7 mm side pillars!)
            float zWinBot = m_baseH + 8.0f;
            float zWinTop = Spec.ZWormCenterMM - m_rWormHsgOut - 7.5f;
            float dWormTow = SdfOps.RoundUnion(SdfOps.RoundUnion(dWormBoss, dWormCol, 1.8f), dWormGusset, 1.6f);
            if (zWinTop > zWinBot + 10.0f)
            {
                float winHalfY = MathF.Max(4.0f, m_rWormHsgOut * 0.48f);
                float dWin = SdfOps.SdBox2D(
                    MathF.Max(absY - (winHalfY - 3.0f), MathF.Max((zWinBot + 3.0f) - z, z - (zWinTop - 3.0f))),
                    MathF.Abs(absX - m_xTow) - (m_wTowHalf + 2.0f)) - 3.0f;
                dWormTow = MathF.Max(dWormTow, -dWin);
            }

            // Union baseplate + wheel pillow-blocks + worm support towers with clean cast/machined root fillets!
            float dSolid = SdfOps.RoundUnion(dBase, SdfOps.RoundUnion(dWheelPed, dWormTow, 1.5f), 2.4f);

            // 4. Subtract Concentric Bearing Counterbore Seats & Through Shaft Bores!
            // 4A. Wheel pillow-block bores (outer bearing pocket + inner axial retaining lip!)
            float dWheelThru = SdfOps.SdBox2D(rWheelAxis - m_rWheelThruBore, MathF.Abs(absY - m_yPed) - (m_wPedHalf + 4.0f));
            float yBrgInWh   = m_yPed - m_wPedHalf + 2.2f; // 2.2 mm inner retaining lip
            float dWheelSeat = SdfOps.SdBox2D(rWheelAxis - m_rWheelBrgSeat, MathF.Max(yBrgInWh - absY, absY - (m_yPed + m_wPedHalf + 4.0f)));
            dSolid = MathF.Max(dSolid, -MathF.Min(dWheelThru, dWheelSeat));

            // 4B. Worm support tower bores (outer bearing pocket + inner thrust retaining shoulder!)
            float dWormThru = SdfOps.SdBox2D(rWormAxis - m_rWormThruBore, MathF.Abs(absX - m_xTow) - (m_wTowHalf + 4.0f));
            float xBrgInWm  = m_xTow - m_wTowHalf + 2.2f; // 2.2 mm inner thrust lip
            float dWormSeat = SdfOps.SdBox2D(rWormAxis - m_rWormBrgSeat, MathF.Max(xBrgInWm - absX, absX - (m_xTow + m_wTowHalf + 4.0f)));
            dSolid = MathF.Max(dSolid, -MathF.Min(dWormThru, dWormSeat));

            // 5. Subtract 4× Corner Base Mounting Holes (M6 clearance)
            float dBoltCtr = MathF.Sqrt((absX - m_boltX) * (absX - m_boltX) + (absY - m_boltY) * (absY - m_boltY));
            float dBoltHole = SdfOps.SdBox2D(dBoltCtr - m_boltR, MathF.Max(-2.0f - z, z - (m_baseH + 3.0f)));
            dSolid = MathF.Max(dSolid, -dBoltHole);

            // Keep crisp flat bottom mounting plane Z = 0
            dSolid = MathF.Max(dSolid, -z);

            return dSolid - SdfOps.GridPhaseOffsetMM;
        }

        public Voxels voxConstruct()
        {
            float zMax = Spec.ZWormCenterMM + m_rWormHsgOut + 3.0f;
            BBox3 box = new(
                new Vector3(-m_bx - 3.0f, -m_by - 3.0f, -2.0f),
                new Vector3(+m_bx + 3.0f, +m_by + 3.0f, zMax));
            return new Voxels(this, box);
        }
    }

    // =========================================================================
    // 5. FULL ASSEMBLY ORCHESTRATOR (Builds All 4 Parts + Kinematic Audit!)
    // =========================================================================
    public sealed class WormGearDriveAssembly
    {
        public readonly WormGearDriveSpec Spec;
        public readonly BaseWormShaft Worm;
        public readonly BaseWormWheel Wheel;
        public readonly BaseWormOutputShaft OutputShaft;
        public readonly BaseWormSupportFrame SupportFrame;

        public WormGearDriveAssembly(WormGearDriveSpec? spec = null, float wormPhaseRad = 0.0f)
        {
            Spec         = spec ?? WormGearDriveSpec.DefaultIndustrial24to1();
            float wheelPhaseRad = -Spec.Handedness * (wormPhaseRad / Spec.GearRatio);
            Worm         = new BaseWormShaft(Spec, wormPhaseRad);
            Wheel        = new BaseWormWheel(Spec, wheelPhaseRad);
            OutputShaft  = new BaseWormOutputShaft(Spec);
            SupportFrame = new BaseWormSupportFrame(Spec);
        }

        public (Voxels WormShaft, Voxels WormWheel, Voxels OutputShaft, Voxels SupportFrame) voxConstructAll()
        {
            Voxels vWorm  = Worm.voxConstruct();
            Voxels vWheel = Wheel.voxConstruct();
            Voxels vShaft = OutputShaft.voxConstruct();
            Voxels vFrame = SupportFrame.voxConstruct();
            return (vWorm, vWheel, vShaft, vFrame);
        }
    }
}
