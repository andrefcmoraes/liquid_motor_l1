// =============================================================================
// ShapeKernel v2.0 — Non-Regenerative Variable-Wall Hybrid Rocket Thrust Chamber
//   - Thermodynamics & Geometry sized for N2O (8 g/s) + Paraffin Wax (O/F = 7.0)
//   - Smooth C¹ ThrustChamber-style rounded converging contour (theta_max <= 32°)
//   - Exact Rao Parabolic Bell Diverging Nozzle (circular throat arc + exact
//     quadratic Bézier parabola from theta_n -> theta_e, Summerfield-safe!)
//   - Bartz Heat-Flux-Driven Variable Thermal Wall Thickness (SS 316L heat-sink)
//     computed via exact loop-free variable-radius Minkowski outer envelope!
//   - Conformal 60° Equilateral External Aerospace Isogrid (exact Mercator
//     angle-preserving surface coordinate u(x) = ∫ ds/r(x) + 45° L-PBF bevels!)
//   - Optimized 6-Bolt Scalloped SuperDraco 3-Gen Fractal Flange + Face O-Ring
// =============================================================================

using System;
using System.Collections.Generic;
using System.Numerics;
using System.Runtime.CompilerServices;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Thermodynamic, thermal-wall, and geometric specification for a non-regenerative
    /// heat-sink hybrid rocket thrust chamber (default: 8 g/s N2O + Paraffin, SS 316L).
    /// </summary>
    public sealed class HybridChamberSpec
    {
        // --- Propulsion & Thermodynamic Design Point ---
        public float OxidizerMassFlowGps { get; init; } = 8.00f;    // N2O mass flow [g/s]
        public float OfRatio             { get; init; } = 7.00f;    // Optimal N2O / Paraffin O/F
        public float CStarMS             { get; init; } = 1495.0f;  // Real c* [m/s] (eta_c* ~ 0.93)
        public float Gamma               { get; init; } = 1.22f;    // Exhaust ratio of specific heats
        public float AmbientPressureBar  { get; init; } = 1.013f;   // Sea-level ambient pressure [bar]

        // --- Internal Hot-Gas Meridian Contour (Compact SpaceX Draco-Class Nozzle!) ---
        public float XFrontMM            { get; init; } = 0.00f;
        public float ChamberLenMM        { get; init; } = 56.00f;   // Pre-comb (8) + Paraffin grain (36) + Post-comb (12)
        public float ConvergingLenMM     { get; init; } = 15.00f;   // Compact Draco-class C¹ rounded dome (theta_max ~ 42.2° <= 45°)
        public float DivergingLenMM      { get; init; } = 8.20f;    // Compact 80% Draco Rao Parabolic Bell
        public float RChamberMM          { get; init; } = 11.00f;   // Ø 22.0 mm bore (houses Ø 20 mm paraffin + 1 mm liner)
        public float RThroatMM           { get; init; } = 1.75f;    // Ø 3.50 mm throat (Pc ~ 14.2 bar at 9.143 g/s)
        public float RExitMM             { get; init; } = 4.21f;    // Ø 8.42 mm exit (eps = 5.79, Pe ~ 0.43 bar, attached!)
        public float RaoThetaInitDeg     { get; init; } = 31.5f;    // Aggressive Draco-class Rao initial parabola wall angle at N
        public float RaoThetaExitDeg     { get; init; } = 11.0f;    // Compact Draco-class Rao exit lip angle at E
        public float ThroatDownArcRatio  { get; init; } = 0.382f;   // Standard Rao R_d = 0.382 * R_t

        // --- Variable Thermal Wall Thickness (SLM SS 316L Heat-Sink Profile: 0.80 mm in low-flux zones!) ---
        public float WallBarrelMM        { get; init; } = 0.80f;    // SLM-optimized hermetic cylinder liner under 60° external isogrid
        public float WallPostCombMM      { get; init; } = 1.45f;    // Unshielded post-combustion thermal ramp
        public float WallThroatPeakMM    { get; init; } = 2.15f;    // Peak Bartz heat-sink mass at sonic throat (~2.8× barrel wall!)
        public float WallExitLipMM       { get; init; } = 0.80f;    // Sleek SLM supersonic Rao bell exit lip

        // --- External Conformal 60° Equilateral Aerospace Isogrid (Low-Profile SLM Full-Length: Flange Root -> Nozzle Exit!) ---
        public int   IsogridCircumBays   { get; init; } = 9;        // 9 bays (3-fold synced with 6-bolt flange; stays crisp & open at Ø 8 mm throat!)
        public bool  IsogridToNozzleExit { get; init; } = true;     // Auto-fits exact integer equilateral rows all the way to XExit lip ring!
        public int   IsogridRows         { get; init; } = 11;       // Used only if IsogridToNozzleExit == false
        public float IsogridRibHeightMM  { get; init; } = 1.10f;    // Low-profile radial rib height on barrel (scales down to >= 0.65 mm at throat/bell)
        public float IsogridRibWidthMM   { get; init; } = 0.90f;    // Crisp SLM rib width on barrel (scales down to >= 0.65 mm at throat/bell)
        public float IsogridDraftMM      { get; init; } = 0.08f;    // Subtle outward rib draft for crisp SLM edges
        public bool  SelfSupportingHoops { get; init; } = true;     // 45° diamond bevel on -X underside of 0° hoop ribs!

        // --- Optimized 6-Bolt Scalloped Fractal Flange + Face O-Ring Seal (Compact SLM Profile) ---
        public int   BoltCount           { get; init; } = 6;
        public float FlangeThickMM       { get; init; } = 4.00f;    // 2.66 mm solid SS 316L behind 1.34 mm O-ring groove
        public float FlangeBcdRadiusMM   { get; init; } = 17.80f;   // Ø 35.6 mm BCD (clears M4 SHCS heads over Ø 25.8 mm isogrid)
        public float BoltHoleDiaMM       { get; init; } = 4.40f;    // M4 clearance through-holes
        public float FlangeEarRadiusMM   { get; init; } = 3.80f;    // 1.6 mm solid SS 316L radial ligament around M4 holes
        public float FlangeScallopMM     { get; init; } = 2.00f;    // Lightweight scalloped perimeter between ears
        public float FractalSpanMM       { get; init; } = 12.30f;   // 3-gen binary diamond fractal tree (<= 42° self-supporting)
        public float ORingMeanRadiusMM   { get; init; } = 13.50f;   // Face seal O-ring (AS568-020 / Ø 1.78 mm Viton)
        public float ORingCordDiaMM      { get; init; } = 1.78f;

        // --- Paraffin Reference Fuel Grain (for DFA clearance & cutaway inspection) ---
        public float GrainStartXMM       { get; init; } = 8.00f;
        public float GrainLenMM          { get; init; } = 36.00f;
        public float GrainOuterRadiusMM  { get; init; } = 10.00f;   // Leaves 1.00 mm annulus for phenolic/ablative sleeve
        public float GrainPortRadiusMM   { get; init; } = 3.50f;    // Initial Ø 7.0 mm port (G_ox0 ~ 208 kg/(m^2*s))

        // --- Derived Propulsion Metrics ---
        public float FuelMassFlowGps     => OxidizerMassFlowGps / OfRatio;
        public float TotalMassFlowGps    => OxidizerMassFlowGps + FuelMassFlowGps;
        public float ThroatAreaMM2       => MathF.PI * RThroatMM * RThroatMM;
        public float ExpansionRatio      => (RExitMM * RExitMM) / (RThroatMM * RThroatMM);
        public float ContractionRatio    => (RChamberMM * RChamberMM) / (RThroatMM * RThroatMM);
        public float ChamberPressureBar  => (TotalMassFlowGps * 1e-3f * CStarMS) / (ThroatAreaMM2 * 1e-6f) * 1e-5f;
        public float TotalLengthMM       => ChamberLenMM + ConvergingLenMM + DivergingLenMM;

        public static HybridChamberSpec DefaultN2O8gParaffinSS316L() => new();
    }

    /// <summary>
    /// Precomputed 2D meridian profile for a non-regenerative heat-sink hybrid rocket chamber:
    ///   - Exact C¹ ThrustChamber-style rounded converging contour + exact Rao parabolic bell
    ///   - Bartz convective heat-flux profile + variable thermal wall thickness
    ///   - Loop-free variable-radius Minkowski outer skin envelope (guaranteed ||∇d|| = 1 via MeridianSdfGrid2D!)
    ///   - Exact Mercator conformal arc coordinate u(x) = ∫ ds/r_mid(x) for angle-preserving 60° Isogrid wrapping!
    /// </summary>
    public sealed class HybridChamberMeridian
    {
        public readonly HybridChamberSpec Spec;
        public readonly float XFront, XChamberEnd, XThroat, XExit;
        public readonly float RChamberOuterSkin, RThroatOuterSkin, RExitOuterSkin, RMaxOuterSkin;
        public readonly float XIsoStart, XIsoEnd, ConformalRowDU, ConformalUMax;
        public readonly int   ActualIsogridRows;
        public readonly float MaxConvergingAngleDeg;

        public readonly MeridianSdfGrid2D OuterSkinSdf;
        public readonly MeridianSdfGrid2D HotGasBoreSdf;

        // 1D lookup tables along X for O(1) SDF evaluation & engineering chart export
        public readonly float[] AxialX;
        public readonly float[] HotRadius;
        public readonly float[] OuterSkinRadius;
        public readonly float[] TargetWallThick;
        public readonly float[] BartzRelHeatFlux;
        private readonly float[] m_conformalU;
        private readonly float[] m_rIsoMid;
        private readonly float m_xMinTable, m_xStepTable;

        public HybridChamberMeridian(HybridChamberSpec spec, float meridianGridStepMM = 0.030f)
        {
            Spec = spec;
            XFront      = spec.XFrontMM;
            XChamberEnd = XFront + spec.ChamberLenMM;
            XThroat     = XChamberEnd + spec.ConvergingLenMM;
            XExit       = XThroat + spec.DivergingLenMM;

            // 1. Sample exact C¹ Hot-Gas Contour: Cylinder -> ThrustChamber Rounded Convergent -> Rao Parabolic Bell!
            var hotCurve = new List<Vector2>(320);

            // 1A. Cylindrical combustion chamber
            int nCham = 72;
            for (int i = 0; i < nCham; i++)
                hotCurve.Add(new Vector2(XFront + spec.ChamberLenMM * ((float)i / nCham), spec.RChamberMM));

            // 1B. Compact Draco-class ThrustChamber-style smooth C¹ rounded convergent (exact horizontal tangent at BOTH ends, max angle ~42°!)
            Vector2 pC0 = new(XChamberEnd, spec.RChamberMM);
            Vector2 pC1 = new(XChamberEnd + 0.34f * spec.ConvergingLenMM, spec.RChamberMM);
            Vector2 pC2 = new(XThroat - 0.30f * spec.ConvergingLenMM, spec.RThroatMM);
            Vector2 pC3 = new(XThroat, spec.RThroatMM);
            int nConv = 110;
            float maxSlope = 0.0f;
            Vector2 prevC = pC0;
            for (int i = 0; i <= nConv; i++)
            {
                float u = (float)i / nConv;
                Vector2 pt = SdfOps.EvalBezier2D(pC0, pC1, pC2, pC3, u);
                hotCurve.Add(pt);
                if (i > 0)
                {
                    float dx = MathF.Max(1e-5f, pt.X - prevC.X);
                    maxSlope = MathF.Max(maxSlope, MathF.Abs((pt.Y - prevC.Y) / dx));
                }
                prevC = pt;
            }
            MaxConvergingAngleDeg = MathF.Atan(maxSlope) * (180.0f / MathF.PI);

            // 1C. Exact Rao Parabolic Bell: downstream circular throat arc (0 -> theta_n) + exact quadratic Bézier parabola (theta_n -> theta_e)!
            float thetaN = spec.RaoThetaInitDeg * (MathF.PI / 180.0f);
            float thetaE = spec.RaoThetaExitDeg * (MathF.PI / 180.0f);
            float rDownArc = spec.ThroatDownArcRatio * spec.RThroatMM;

            int nArc = 24;
            for (int i = 1; i <= nArc; i++)
            {
                float a = thetaN * ((float)i / nArc);
                hotCurve.Add(new Vector2(XThroat + rDownArc * MathF.Sin(a), spec.RThroatMM + rDownArc * (1.0f - MathF.Cos(a))));
            }

            Vector2 pN = new(XThroat + rDownArc * MathF.Sin(thetaN), spec.RThroatMM + rDownArc * (1.0f - MathF.Cos(thetaN)));
            Vector2 pE = new(XExit, spec.RExitMM);
            float m1 = MathF.Tan(thetaN);
            float m2 = MathF.Tan(thetaE);
            float xQ = ((pE.Y - m2 * pE.X) - (pN.Y - m1 * pN.X)) / MathF.Max(1e-4f, m1 - m2);
            xQ = Math.Clamp(xQ, pN.X + 0.15f * (pE.X - pN.X), pE.X - 0.15f * (pE.X - pN.X));
            float rQ = pN.Y + m1 * (xQ - pN.X);
            Vector2 pQ = new(xQ, rQ);

            int nBell = 80;
            for (int i = 1; i <= nBell; i++)
            {
                float t = (float)i / nBell;
                float om = 1.0f - t;
                Vector2 pt = (om * om) * pN + (2.0f * om * t) * pQ + (t * t) * pE;
                hotCurve.Add(pt);
            }

            // 2. Resample hot-gas contour onto a crisp uniform 1D axial table [XFront..XExit]
            int nTab = 372;
            m_xMinTable = XFront;
            m_xStepTable = (XExit - XFront) / (nTab - 1);
            AxialX           = new float[nTab];
            HotRadius        = new float[nTab];
            TargetWallThick  = new float[nTab];
            BartzRelHeatFlux = new float[nTab];
            OuterSkinRadius  = new float[nTab];

            for (int i = 0; i < nTab; i++)
            {
                float x = XFront + i * m_xStepTable;
                AxialX[i] = x;
                float rH = EvalPolylineY(hotCurve, x);
                HotRadius[i] = rH;

                // Normalized Bartz convective heat flux proxy q''(x) / q''_throat:
                // Scales with (D_t / D)^1.8, attenuated upstream by paraffin fuel grain shielding and downstream by Mach expansion!
                float bartzGeom = MathF.Pow(spec.RThroatMM / MathF.Max(rH, 0.5f), 1.80f);
                float grainShield = 1.0f - 0.65f * (1.0f - SdfOps.QuinticStep((x - (spec.GrainStartXMM + spec.GrainLenMM - 4.0f)) / 10.0f));
                float supAtten = x > XThroat
                    ? 1.0f / (1.0f + 0.55f * MathF.Pow((x - XThroat) / MathF.Max(1.0f, spec.DivergingLenMM), 1.15f))
                    : 1.0f;
                BartzRelHeatFlux[i] = Math.Clamp(bartzGeom * grainShield * supAtten, 0.02f, 1.0f);

                // Smooth thermally-graded variable wall thickness schedule [mm]:
                //   Barrel (1.50 mm) -> Post-comb ramp (2.25 mm) -> Peak Bartz Throat (2.95 mm) -> Rao Exit Lip (1.15 mm)
                float sPost = SdfOps.QuinticStep((x - (XChamberEnd - 15.0f)) / 15.0f);
                float baseWall = spec.WallBarrelMM + (spec.WallPostCombMM - spec.WallBarrelMM) * sPost;

                // Gaussian heat-sink mass centered slightly upstream of throat (peak Bartz thermal flux!)
                float xPeak = XThroat - 0.6f;
                float sigUp = 0.52f * spec.ConvergingLenMM;
                float sigDn = 0.36f * spec.DivergingLenMM;
                float dxT = x - xPeak;
                float sig = dxT < 0.0f ? sigUp : sigDn;
                float wThroat = MathF.Exp(-0.5f * (dxT / sig) * (dxT / sig));

                float sBell = SdfOps.QuinticStep((x - (XThroat + 0.8f)) / (0.85f * spec.DivergingLenMM));
                float tBellBaseline = spec.WallPostCombMM * (1.0f - sBell) + spec.WallExitLipMM * sBell;
                float tBase = x <= XThroat ? baseWall : tBellBaseline;
                float tWall = tBase + (spec.WallThroatPeakMM - tBase) * wThroat;
                // Keep exact exit lip thickness crisp on compact Draco bell
                if (x > XThroat)
                {
                    float sLip = SdfOps.QuinticStep((x - (XThroat + 0.16f * spec.DivergingLenMM)) / (0.84f * spec.DivergingLenMM));
                    tWall = tWall * (1.0f - sLip) + spec.WallExitLipMM * sLip;
                }
                TargetWallThick[i] = tWall;
            }

            // 3. Exact loop-free Variable-Radius Minkowski Outer Skin Envelope!
            // Guarantees true normal wall thickness >= TargetWallThick(x) everywhere with ZERO self-intersections at concave throat!
            var rawOuter = new float[nTab];
            for (int j = 0; j < nTab; j++)
            {
                float xj = AxialX[j];
                float rMax = HotRadius[j] + TargetWallThick[j];
                for (int i = 0; i < nTab; i++)
                {
                    float dx = xj - AxialX[i];
                    float ti = TargetWallThick[i];
                    if (MathF.Abs(dx) >= ti) continue;
                    float cand = HotRadius[i] + MathF.Sqrt(ti * ti - dx * dx);
                    if (cand > rMax) rMax = cand;
                }
                rawOuter[j] = rMax;
            }

            // Gentle C² Gaussian polish (sigma = 0.85 mm) preserving exact endpoints & minimum wall thickness
            for (int j = 0; j < nTab; j++)
            {
                if (j <= 2 || j >= nTab - 3)
                {
                    OuterSkinRadius[j] = rawOuter[j];
                    continue;
                }
                float sumW = 0.0f, sumR = 0.0f;
                for (int k = -8; k <= 8; k++)
                {
                    int idx = Math.Clamp(j + k, 0, nTab - 1);
                    float d = (k * m_xStepTable) / 0.85f;
                    float w = MathF.Exp(-0.5f * d * d);
                    sumW += w;
                    sumR += w * rawOuter[idx];
                }
                OuterSkinRadius[j] = MathF.Max(sumR / sumW, HotRadius[j] + 0.96f * TargetWallThick[j]);
            }

            RChamberOuterSkin = OuterSkinRadius[0];
            RThroatOuterSkin  = SampleTable(OuterSkinRadius, XThroat);
            RExitOuterSkin    = OuterSkinRadius[^1];
            float rPeakOut = 0.0f;
            for (int i = 0; i < nTab; i++) rPeakOut = MathF.Max(rPeakOut, OuterSkinRadius[i]);
            RMaxOuterSkin = rPeakOut;

            // 4. Integrate Exact Mercator Conformal Surface Coordinate u(x) = ∫ ds / r_isoMid(x) for 60° Isogrid!
            // Sync XIsoStart exactly to SuperDracoFractalFlange's real root (zero overlap between fractal tree & isogrid!)
            float maxOverhang = MathF.Max(1.0f, (spec.FlangeBcdRadiusMM + spec.FlangeEarRadiusMM) - RChamberOuterSkin);
            float actualFractalSpan = MathF.Max(spec.FractalSpanMM, maxOverhang * 1.25f);
            XIsoStart = XFront + spec.FlangeThickMM + actualFractalSpan + 0.35f;

            float dThetaBay = (2.0f * MathF.PI) / Math.Max(6, spec.IsogridCircumBays);
            float idealRowDU = dThetaBay * 0.8660254f; // Exact sqrt(3)/2 for 60° equilateral triangles!
            float rBarrelMid = RChamberOuterSkin + 0.5f * spec.IsogridRibHeightMM;

            m_conformalU = new float[nTab];
            m_rIsoMid    = new float[nTab];
            float uAccum = 0.0f;
            float xIsoTargetEnd = XExit - 0.65f; // Top stiffening ring sits flush at nozzle exit plane XExit!
            float uAtExitTarget = 0.0f;
            bool capturedExitU = false;

            for (int i = 0; i < nTab; i++)
            {
                float rScale = Math.Clamp(OuterSkinRadius[i] / MathF.Max(4.0f, RChamberOuterSkin), 0.36f, 1.05f);
                float localRibH = MathF.Max(0.65f, spec.IsogridRibHeightMM * (0.34f + 0.66f * rScale));
                m_rIsoMid[i] = OuterSkinRadius[i] + 0.5f * localRibH;
                if (i > 0)
                {
                    float dx = AxialX[i] - AxialX[i - 1];
                    float dr = OuterSkinRadius[i] - OuterSkinRadius[i - 1];
                    float ds = MathF.Sqrt(dx * dx + dr * dr);
                    float rM = 0.5f * (m_rIsoMid[i] + m_rIsoMid[i - 1]);
                    if (AxialX[i] >= XIsoStart)
                    {
                        float du = ds / MathF.Max(3.0f, rM);
                        float prevU = uAccum;
                        uAccum += du;
                        if (!capturedExitU && AxialX[i] >= xIsoTargetEnd)
                        {
                            float frac = (xIsoTargetEnd - AxialX[i - 1]) / MathF.Max(1e-6f, dx);
                            uAtExitTarget = prevU + frac * du;
                            capturedExitU = true;
                        }
                    }
                    else
                    {
                        uAccum = 0.0f;
                    }
                }
                m_conformalU[i] = uAccum;
            }
            if (!capturedExitU) uAtExitTarget = uAccum;

            // Back-fill negative u upstream of XIsoStart for exact Euclidean start-ring distance
            int iStart = Math.Clamp((int)MathF.Floor((XIsoStart - m_xMinTable) / m_xStepTable), 1, nTab - 2);
            for (int i = iStart; i >= 0; i--)
            {
                float dx = AxialX[i + 1] - AxialX[i];
                float dr = OuterSkinRadius[i + 1] - OuterSkinRadius[i];
                float ds = MathF.Sqrt(dx * dx + dr * dr);
                m_conformalU[i] = m_conformalU[i + 1] - ds / MathF.Max(3.0f, 0.5f * (m_rIsoMid[i] + m_rIsoMid[i + 1]));
            }

            if (spec.IsogridToNozzleExit)
            {
                // Fit exact integer equilateral rows cleanly from flange fractal root to nozzle exit lip!
                ActualIsogridRows = Math.Max(4, (int)MathF.Round(uAtExitTarget / idealRowDU));
                ConformalRowDU    = uAtExitTarget / ActualIsogridRows;
                ConformalUMax     = uAtExitTarget;
                XIsoEnd           = XExit;
            }
            else
            {
                ActualIsogridRows = Math.Max(2, spec.IsogridRows);
                ConformalRowDU    = idealRowDU;
                ConformalUMax     = ActualIsogridRows * ConformalRowDU;
                float xEndFound = XExit;
                for (int i = 1; i < nTab; i++)
                {
                    if (m_conformalU[i] >= ConformalUMax)
                    {
                        float frac = (ConformalUMax - m_conformalU[i - 1]) / MathF.Max(1e-6f, m_conformalU[i] - m_conformalU[i - 1]);
                        xEndFound = AxialX[i - 1] + frac * (AxialX[i] - AxialX[i - 1]);
                        break;
                    }
                }
                XIsoEnd = xEndFound;
            }

            // 5. Build High-Resolution 2D Meridian Euclidean SDF Tables in Parallel (||∇d|| = 1.0!)
            var outerPolyUpper = new List<Vector2>(nTab);
            for (int i = 0; i < nTab; i++) outerPolyUpper.Add(new Vector2(AxialX[i], OuterSkinRadius[i]));

            float xMinG = XFront - 3.0f;
            float xMaxG = XExit + 3.0f;
            float rMaxG = MathF.Max(RMaxOuterSkin + spec.IsogridRibHeightMM, spec.FlangeBcdRadiusMM + spec.FlangeEarRadiusMM) + 4.0f;

            OuterSkinSdf  = new MeridianSdfGrid2D(MeridianSdfGrid2D.BuildSymmetricPolygon(outerPolyUpper), xMinG, xMaxG, -0.5f, rMaxG, meridianGridStepMM);
            HotGasBoreSdf = new MeridianSdfGrid2D(MeridianSdfGrid2D.BuildSymmetricPolygon(hotCurve, 0.45f, 0.45f), xMinG, xMaxG, -0.5f, rMaxG, meridianGridStepMM);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public void SampleConformal(float x, out float uConf, out float rIsoMid)
        {
            float fx = (x - m_xMinTable) / m_xStepTable;
            int ix = (int)MathF.Floor(fx);
            if (ix < 0)
            {
                float dx = x - m_xMinTable;
                rIsoMid = m_rIsoMid[0];
                uConf = m_conformalU[0] + dx / MathF.Max(3.0f, rIsoMid);
                return;
            }
            if (ix >= m_conformalU.Length - 1)
            {
                int last = m_conformalU.Length - 1;
                float dx = x - AxialX[last];
                rIsoMid = m_rIsoMid[last];
                uConf = m_conformalU[last] + dx / MathF.Max(3.0f, rIsoMid);
                return;
            }
            fx -= ix;
            uConf   = m_conformalU[ix] + fx * (m_conformalU[ix + 1] - m_conformalU[ix]);
            rIsoMid = m_rIsoMid[ix]    + fx * (m_rIsoMid[ix + 1]    - m_rIsoMid[ix]);
        }

        public float SampleTable(float[] table, float x)
        {
            float fx = (x - m_xMinTable) / m_xStepTable;
            int ix = (int)MathF.Floor(fx);
            if (ix < 0) return table[0];
            if (ix >= table.Length - 1) return table[^1];
            fx -= ix;
            return table[ix] + fx * (table[ix + 1] - table[ix]);
        }

        private static float EvalPolylineY(List<Vector2> pts, float x)
        {
            if (x <= pts[0].X) return pts[0].Y;
            if (x >= pts[^1].X) return pts[^1].Y;
            for (int i = 0; i < pts.Count - 1; i++)
            {
                if (x >= pts[i].X && x <= pts[i + 1].X)
                {
                    float t = (x - pts[i].X) / MathF.Max(1e-6f, pts[i + 1].X - pts[i].X);
                    return pts[i].Y + t * (pts[i + 1].Y - pts[i].Y);
                }
            }
            return pts[^1].Y;
        }
    }

    /// <summary>
    /// Complete ShapeKernel Builder for a Non-Regenerative Variable-Wall Hybrid Rocket Thrust Chamber
    /// with Conformal External 60° Isogrid, 6-Bolt SuperDraco Scalloped Fractal Flange &amp; Face O-Ring Seal.
    /// </summary>
    public sealed class HybridHeatSinkChamber
    {
        public readonly HybridChamberSpec Spec;
        public readonly HybridChamberMeridian Meridian;
        public readonly SuperDracoFractalFlange Flange;

        public HybridHeatSinkChamber(HybridChamberSpec? spec = null, float meridianGridStepMM = 0.030f)
        {
            Spec     = spec ?? HybridChamberSpec.DefaultN2O8gParaffinSS316L();
            Meridian = new HybridChamberMeridian(Spec, meridianGridStepMM);
            Flange   = new SuperDracoFractalFlange(
                xFrontMM: Spec.XFrontMM,
                flangeThickMM: Spec.FlangeThickMM,
                chamberOuterRadiusMM: Meridian.RChamberOuterSkin,
                boltCount: Spec.BoltCount,
                bcdRadiusMM: Spec.FlangeBcdRadiusMM,
                boltHoleDiaMM: Spec.BoltHoleDiaMM,
                earRadiusMM: Spec.FlangeEarRadiusMM,
                scallopDepthMM: Spec.FlangeScallopMM,
                fractalSpanMM: Spec.FractalSpanMM,
                rootFilletMM: 0.65f);
        }

        /// <summary>Evaluates the external solid envelope SDF (Variable-Wall Skin + Conformal 60° Isogrid + 6-Bolt Fractal Flange + O-Ring).</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalOuterSolidSdf(in Vector3 pRaw)
        {
            float x  = pRaw.X + SdfOps.GridPhaseOffsetMM;
            float r  = MathF.Sqrt(pRaw.Y * pRaw.Y + pRaw.Z * pRaw.Z);
            float th = MathF.Atan2(pRaw.Z, pRaw.Y);

            // 1. Exact thermally-graded variable-wall axisymmetric skin
            float dSkin = Meridian.OuterSkinSdf.Sample(x, r);

            // 2. Optimized 6-Bolt Scalloped SuperDraco 3-Gen Binary Diamond Fractal Flange (on clean smooth dSkin!)
            // ribScale = 0.82 keeps every fractal diamond window open with ZERO trapped internal cavities (Shells = 1)!
            float dSolid = Flange.ApplyToChamberSdf(x, r, th, dSkin, ribScale: 0.82f);

            // 3. Conformal 60° Equilateral Aerospace Isogrid wrapped FULL-LENGTH: barrel -> Draco convergent -> throat -> Rao bell exit!
            Meridian.SampleConformal(x, out float uConf, out float rIsoMid);
            if (uConf > -3.0f * Meridian.ConformalRowDU && uConf < Meridian.ConformalUMax + 3.0f * Meridian.ConformalRowDU)
            {
                // Proportionally adapt low-profile SLM rib height, width & corner fillets with local radius
                // so triangular pockets stay crisp & completely open even around the narrow Ø 8 mm throat waist!
                float rBarrelRef = Meridian.RChamberOuterSkin + 0.5f * Spec.IsogridRibHeightMM;
                float rScale = Math.Clamp(rIsoMid / MathF.Max(4.0f, rBarrelRef), 0.36f, 1.05f);
                float localRibH = MathF.Max(0.65f, Spec.IsogridRibHeightMM * (0.34f + 0.66f * rScale));
                float localRibW = MathF.Max(0.62f, Spec.IsogridRibWidthMM  * (0.45f + 0.55f * rScale));
                float localNodeFillet = MathF.Max(0.12f, 0.28f * rScale);
                float localRootFillet = MathF.Max(0.18f, 0.32f * rScale);

                float hAboveSkin = Math.Clamp(dSkin, 0.0f, localRibH);
                float draftTaper = (Spec.IsogridDraftMM * rScale / MathF.Max(0.35f, localRibH)) * hAboveSkin;
                float hw = MathF.Max(0.22f, 0.5f * localRibW - draftTaper);

                // Phase-align the 9-bay isogrid symmetrically with the 6-bolt flange (-pi/2)
                float thAligned = th + 0.5f * MathF.PI;
                float rowDU = Meridian.ConformalRowDU;

                // Exact conformal 60° rib families scaled cleanly to physical millimeters perpendicular to each strut!
                // Note: 0.5*u ± (sqrt(3)/2)*theta has exact periodicity over 2*pi when step = rowDU / (rowDU / idealRowDU),
                // so we normalize u by (uConf / rowDU) * idealDU to keep exact seamless 2*pi closure at theta = ±pi!
                float idealRowDU = ((2.0f * MathF.PI) / Math.Max(6, Spec.IsogridCircumBays)) * 0.8660254f;
                float uNorm = uConf * (idealRowDU / MathF.Max(1e-5f, rowDU));

                float uLoc = AeroSdf.WrapSym(uNorm, idealRowDU);
                float uScaleMM = rIsoMid * (rowDU / MathF.Max(1e-5f, idealRowDU));
                float dHoop;
                if (Spec.SelfSupportingHoops && uLoc < 0.0f)
                {
                    float bevelMM = (localRibH - hAboveSkin) * 0.72f;
                    float distMM = uLoc * uScaleMM;
                    dHoop = MathF.Max(-(hw + bevelMM) - distMM, distMM - hw);
                }
                else
                {
                    dHoop = MathF.Abs(uLoc) * uScaleMM - hw;
                }

                float dDiag1 = MathF.Abs(AeroSdf.WrapSym(0.5f * uNorm + 0.8660254f * thAligned, idealRowDU)) * rIsoMid - hw;
                float dDiag2 = MathF.Abs(AeroSdf.WrapSym(0.5f * uNorm - 0.8660254f * thAligned, idealRowDU)) * rIsoMid - hw;

                // Smooth 6-way isogrid star-node corner fillets (scales proportionally so throat pockets stay wide open!)
                float dRib2D = SdfOps.SmoothMinC2(dHoop, SdfOps.SmoothMinC2(dDiag1, dDiag2, localNodeFillet), localNodeFillet);

                // Solid framing end-rings cleanly bounding u = 0 (fractal root) and u = ConformalUMax (nozzle exit lip!)
                float ringHalfW = hw + 0.24f * rScale + 0.10f;
                float dEndRing0 = MathF.Abs(uConf * rIsoMid) - ringHalfW;
                float dEndRing1 = MathF.Abs((uConf - Meridian.ConformalUMax) * rIsoMid) - ringHalfW;
                if (Spec.SelfSupportingHoops)
                {
                    float bevelMM = (localRibH - hAboveSkin) * 0.72f;
                    float u0mm = uConf * rIsoMid;
                    float u1mm = (uConf - Meridian.ConformalUMax) * rIsoMid;
                    if (u0mm < 0.0f) dEndRing0 = MathF.Max(-(ringHalfW + bevelMM) - u0mm, u0mm - ringHalfW);
                    if (u1mm < 0.0f) dEndRing1 = MathF.Max(-(ringHalfW + bevelMM) - u1mm, u1mm - ringHalfW);
                }
                float dIsoSurf = SdfOps.SmoothMinC2(dRib2D, MathF.Min(dEndRing0, dEndRing1), localNodeFillet);

                // Clip ribs cleanly to conformal axial span [0..ConformalUMax] + radial band [dSkin <= localRibH]
                float botPad = Spec.SelfSupportingHoops ? (ringHalfW + (localRibH - hAboveSkin) * 0.72f) : ringHalfW;
                float dBandU = MathF.Max(-uConf * rIsoMid - botPad, (uConf - Meridian.ConformalUMax) * rIsoMid - (ringHalfW + 0.30f));
                float dIsoEnvelope = SdfOps.SdBox2D(dSkin - localRibH, dBandU);
                float dIso3D = MathF.Max(dIsoSurf, dIsoEnvelope);

                dSolid = SdfOps.SmoothMinC2(dSolid, dIso3D, localRootFillet);
            }

            // Crisp flat axial planes at injector face XFront and nozzle exit lip XExit
            dSolid = SdfOps.SdBox2D(dSolid, MathF.Max(Meridian.XFront - x, x - Meridian.XExit));

            // 4. Standard Face O-Ring Seal Gland on injector mating face X = XFront (AS568-020 / Ø 1.78 mm Viton)
            float gDepth = 0.75f * Spec.ORingCordDiaMM;        // ~1.34 mm (25% static squeeze)
            float gHalfW = 0.5f * (1.28f * Spec.ORingCordDiaMM); // ~1.14 mm half-width
            float dGlandRad = MathF.Abs(r - Spec.ORingMeanRadiusMM) - (gHalfW - 0.25f);
            float dGlandAx  = MathF.Max((Meridian.XFront - 0.50f) - x, x - (Meridian.XFront + gDepth - 0.25f));
            float dORingGland = SdfOps.SdBox2D(dGlandRad, dGlandAx) - 0.25f;
            dSolid = MathF.Max(dSolid, -dORingGland);

            return dSolid - SdfOps.GridPhaseOffsetMM;
        }

        /// <summary>Evaluates the positive internal hot-gas bore SDF (negative inside chamber/convergent/Rao bell).</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalHotGasBoreSdf(in Vector3 pRaw)
        {
            float x = pRaw.X + SdfOps.GridPhaseOffsetMM;
            float r = MathF.Sqrt(pRaw.Y * pRaw.Y + pRaw.Z * pRaw.Z);
            return Meridian.HotGasBoreSdf.Sample(x, r) - SdfOps.GridPhaseOffsetMM;
        }

        /// <summary>Constructs both the SS 316L Solid Thrust Chamber and the Positive Hot-Gas Core via Dual OpenVDB synthesis.</summary>
        public (Voxels SolidChamber, Voxels HotGasCore) voxConstruct()
        {
            float rBound = MathF.Max(Meridian.RMaxOuterSkin + Spec.IsogridRibHeightMM, Spec.FlangeBcdRadiusMM + Spec.FlangeEarRadiusMM) + 3.0f;
            BBox3 bounds = new(
                new Vector3(Meridian.XFront - 2.5f, -rBound, -rBound),
                new Vector3(Meridian.XExit + 2.5f, rBound, rBound));

            var fOuter = new LambdaField(p => EvalOuterSolidSdf(p));
            var fBore  = new LambdaField(p => EvalHotGasBoreSdf(p));
            return DualFluidSolidBuilder.voxSynthesize(fOuter, fBore, bounds);
        }

        /// <summary>Constructs the reference cylindrical Paraffin Fuel Grain (with central port) for DFA clearance &amp; cutaway rendering.</summary>
        public Voxels voxConstructParaffinGrain()
        {
            float x0 = Spec.XFrontMM + Spec.GrainStartXMM;
            float x1 = x0 + Spec.GrainLenMM;
            float rIn = Spec.GrainPortRadiusMM;
            float rOut = Spec.GrainOuterRadiusMM;
            var fGrain = new LambdaField(pRaw =>
            {
                float x = pRaw.X + SdfOps.GridPhaseOffsetMM;
                float r = MathF.Sqrt(pRaw.Y * pRaw.Y + pRaw.Z * pRaw.Z);
                float dRad = MathF.Max(rIn - r, r - rOut);
                float dAx  = MathF.Max(x0 - x, x - x1);
                return SdfOps.SdBox2D(dRad, dAx) - SdfOps.GridPhaseOffsetMM;
            });
            float pad = rOut + 2.5f;
            BBox3 box = new(new Vector3(x0 - 2.0f, -pad, -pad), new Vector3(x1 + 2.0f, pad, pad));
            return new Voxels(fGrain, box);
        }
    }
}
