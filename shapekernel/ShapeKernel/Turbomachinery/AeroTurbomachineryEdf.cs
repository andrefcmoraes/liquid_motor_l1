// =============================================================================
// ShapeKernel v2.0 — Modular Ducted Fan (EDF) Turbomachinery Engine
// Aerodynamic Blade Design based on:
//   Guo, J.; Zhou, Z. "An Efficient Blade Design Method of a Ducted Fan Coupled
//   with the CFD Modification", MDPI Aerospace 2022, 9(5), 241.
//   https://www.mdpi.com/2226-4310/9/5/241
//
// Public Reusable Builders (works for ANY EDF size: 26 mm .. 120+ mm!):
//   - NacaAirfoilA08  : Exact NACA meanline a = 0.8 + NACA thickness closed loop
//   - BaseEdfRotor    : Standalone BEM hyperbolic-twist 3D cylindrical lofted fan rotor
//   - BaseEdfStator   : Standalone BEM-matched counter-swirl 3D lofted stator vanes
//   - MicroEdfSpec    : Parametric presets (E88-8520 Ø 30 mm, E88-716 Ø 26 mm, custom)
//   - MicroJetEdf     : Complete EDF assembly (BaseEdfRotor + BaseEdfStator + Conformal
//                       60° Equilateral Aerospace Isogrid Duct + Bellmouth + DFA Audit!)
// =============================================================================

using System;
using System.Numerics;
using System.Runtime.CompilerServices;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Exact NACA Meanline <c>a = 0.8</c> + NACA 4-Digit Thickness Airfoil Evaluator
    /// (Abbott &amp; von Doenhoff Eq. 6.5, used in Guo &amp; Zhou 2022, MDPI Aerospace 9(5), 241).
    /// </summary>
    public static class NacaAirfoilA08
    {
        private const float A = 0.8f;

        /// <summary>Evaluates the exact NACA a = 0.8 mean camber line y_c(xi) and slope dy_c/dxi for xi in [0, 1].</summary>
        public static void EvalMeanlineA08(float xi, float designCl, out float yc, out float dycdx)
        {
            xi = Math.Clamp(xi, 1e-5f, 1.0f - 1e-5f);
            float omA = 1.0f - A;

            float g = (-1.0f / omA) * (A * A * (0.5f * MathF.Log(A) - 0.25f) + 0.25f);
            float h = (1.0f / omA) * (0.5f * omA * omA * MathF.Log(omA) - 0.25f * omA * omA) + g;

            float dA = A - xi;
            float absDA = MathF.Max(MathF.Abs(dA), 1e-6f);
            float omX = 1.0f - xi;

            float termA = 0.5f * dA * dA * MathF.Log(absDA) - 0.25f * dA * dA;
            float term1 = 0.5f * omX * omX * MathF.Log(omX) - 0.25f * omX * omX;

            float scale = designCl / (2.0f * MathF.PI * (A + 1.0f));
            yc = scale * ((termA - term1) / omA - xi * MathF.Log(xi) + g - h * xi);

            float dTermA = -dA * MathF.Log(absDA);
            float dTerm1 = -omX * MathF.Log(omX);
            dycdx = scale * ((dTermA - dTerm1) / omA - (MathF.Log(xi) + 1.0f) - h);
        }

        /// <summary>Evaluates NACA half-thickness y_t(xi) for thickness-to-chord ratio <paramref name="tcRatio"/>.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float EvalHalfThickness(float xi, float tcRatio, float minTeHalfRatio = 0.012f)
        {
            xi = Math.Clamp(xi, 0.0f, 1.0f);
            float yt = 5.0f * tcRatio * (
                0.2969f * MathF.Sqrt(MathF.Max(xi, 0.0f))
                - 0.1260f * xi
                - 0.3516f * xi * xi
                + 0.2843f * xi * xi * xi
                - 0.1015f * xi * xi * xi * xi);
            float teFloor = minTeHalfRatio * MathF.Sqrt(MathF.Max(xi, 0.0f));
            return MathF.Max(yt, teFloor);
        }

        /// <summary>
        /// Generates a closed, cosine-clustered 2D airfoil loop (TE -> Upper -> LE -> Lower -> TE)
        /// centered on the stacking point <paramref name="stackFrac"/> (default 0.35).
        /// </summary>
        public static Vector2[] BuildClosedSection(
            float designCl,
            float tcRatio,
            float chordMM,
            float minPrintableHalfThickMM = 0.22f,
            float stackFrac = 0.35f,
            int nHalfPts = 32)
        {
            var pts = new Vector2[2 * nHalfPts];
            float minTeRatio = MathF.Min(minPrintableHalfThickMM / MathF.Max(chordMM, 1.0f), 0.5f * tcRatio);

            for (int i = 0; i <= nHalfPts; i++)
            {
                float beta = MathF.PI * ((float)i / nHalfPts);
                float xi = 0.5f * (1.0f + MathF.Cos(beta));

                EvalMeanlineA08(xi, designCl, out float yc, out float dycdx);
                float yt = EvalHalfThickness(xi, tcRatio, minTeRatio);
                float th = MathF.Atan(dycdx);
                float sinT = MathF.Sin(th), cosT = MathF.Cos(th);

                float xu = (xi - yt * sinT - stackFrac) * chordMM;
                float yu = (yc + yt * cosT) * chordMM;
                pts[i] = new Vector2(xu, yu);

                if (i > 0 && i < nHalfPts)
                {
                    float xl = (xi + yt * sinT - stackFrac) * chordMM;
                    float yl = (yc - yt * cosT) * chordMM;
                    pts[2 * nHalfPts - i] = new Vector2(xl, yl);
                }
            }
            return pts;
        }

        /// <summary>Stitches an array of closed cross-section vertex rings into a watertight capped <see cref="Mesh"/>.</summary>
        public static Mesh mshLoftClosedRings(Vector3[][] rings)
        {
            var msh = new Mesh();
            int nRings = rings.Length;
            int nPts = rings[0].Length;

            for (int i = 0; i < nRings - 1; i++)
            {
                var r0 = rings[i];
                var r1 = rings[i + 1];
                for (int k = 0; k < nPts; k++)
                {
                    int kn = (k + 1) % nPts;
                    msh.nAddTriangle(r0[k], r0[kn], r1[kn]);
                    msh.nAddTriangle(r0[k], r1[kn], r1[k]);
                }
            }

            Vector3 c0 = Vector3.Zero, c1 = Vector3.Zero;
            for (int k = 0; k < nPts; k++) { c0 += rings[0][k]; c1 += rings[nRings - 1][k]; }
            c0 /= nPts; c1 /= nPts;
            for (int k = 0; k < nPts; k++)
            {
                int kn = (k + 1) % nPts;
                msh.nAddTriangle(c0, rings[0][kn], rings[0][k]);
                msh.nAddTriangle(c1, rings[nRings - 1][k], rings[nRings - 1][kn]);
            }
            return msh;
        }
    }

    // =========================================================================
    // MODULAR REUSABLE EDF FAN ROTOR & STATOR BUILDERS (ANY EDF DIAMETER!)
    // =========================================================================

    /// <summary>
    /// Standalone Reusable Ducted Fan Rotor Builder (<c>BaseEdfRotor</c>) implementing
    /// Guo &amp; Zhou (MDPI Aerospace 2022, 9(5), 241):
    ///   - Exact 3D cylindrical stream-surface lofting of NACA <c>a = 0.8</c> airfoil sections
    ///   - BEM hyperbolic pitch distribution <c>beta(r) = atan(Va / (omega * r)) + alpha(r)</c>
    ///   - Ducted-fan chord curve peaking at ~62% span + linear root-to-tip thickness taper
    ///   - Integral hub-root fillet reinforcement (NEVER uses destructive <c>TripleOffset</c> on thin tips!)
    ///   - Optional CNC-style truncated conical nose spinner + precision motor shaft bore!
    /// </summary>
    public sealed class BaseEdfRotor
    {
        public float HubRadiusMM          { get; set; }
        public float TipRadiusMM          { get; set; }
        public int   BladeCount           { get; set; }
        public float DesignRpm            { get; set; }
        public float DesignAxialVelMS     { get; set; }
        public float RootChordMM          { get; set; }
        public float MaxChordMM           { get; set; }
        public float TipChordMM           { get; set; }
        public float RootThicknessRatio   { get; set; }
        public float TipThicknessRatio    { get; set; }
        public float RootDesignCl         { get; set; }
        public float TipDesignCl          { get; set; }
        public float RootAlphaDeg         { get; set; }
        public float TipAlphaDeg          { get; set; }
        public float StackZMM             { get; set; }
        public float HubStartZMM          { get; set; }
        public float HubEndZMM            { get; set; }
        public float SpinnerTipZMM        { get; set; }
        public float ShaftBoreDiaMM       { get; set; }
        public float ShaftBoreDepthMM     { get; set; }
        public float RotationDirSign      { get; set; }
        public float TipForwardSweepRad   { get; set; }
        public float MidSpanLeanMM        { get; set; }
        public float MinTeHalfThickMM     { get; set; }

        public BaseEdfRotor(
            float hubRadiusMM = 5.53f,
            float tipRadiusMM = 14.60f,
            int bladeCount = 7,
            float designRpm = 36000.0f,
            float designAxialVelMS = 17.5f,
            float rootChordMM = 5.40f,
            float maxChordMM = 7.40f,
            float tipChordMM = 6.20f,
            float rootThicknessRatio = 0.135f,
            float tipThicknessRatio = 0.080f,
            float rootDesignCl = 0.62f,
            float tipDesignCl = 0.38f,
            float rootAlphaDeg = 6.5f,
            float tipAlphaDeg = 3.5f,
            float stackZMM = 10.25f,
            float hubStartZMM = 7.10f,
            float hubEndZMM = 13.80f,
            float spinnerTipZMM = 1.40f,
            float shaftBoreDiaMM = 1.08f,
            float shaftBoreDepthMM = 5.50f,
            float rotationDirSign = -1.0f,
            float tipForwardSweepRad = 0.065f,
            float midSpanLeanMM = 0.25f,
            float minTeHalfThickMM = 0.22f)
        {
            HubRadiusMM = hubRadiusMM;
            TipRadiusMM = tipRadiusMM;
            BladeCount = Math.Max(2, bladeCount);
            DesignRpm = designRpm;
            DesignAxialVelMS = designAxialVelMS;
            RootChordMM = rootChordMM;
            MaxChordMM = maxChordMM;
            TipChordMM = tipChordMM;
            RootThicknessRatio = rootThicknessRatio;
            TipThicknessRatio = tipThicknessRatio;
            RootDesignCl = rootDesignCl;
            TipDesignCl = tipDesignCl;
            RootAlphaDeg = rootAlphaDeg;
            TipAlphaDeg = tipAlphaDeg;
            StackZMM = stackZMM;
            HubStartZMM = hubStartZMM;
            HubEndZMM = hubEndZMM;
            SpinnerTipZMM = spinnerTipZMM;
            ShaftBoreDiaMM = shaftBoreDiaMM;
            ShaftBoreDepthMM = shaftBoreDepthMM;
            RotationDirSign = rotationDirSign >= 0 ? 1.0f : -1.0f;
            TipForwardSweepRad = tipForwardSweepRad;
            MidSpanLeanMM = midSpanLeanMM;
            MinTeHalfThickMM = minTeHalfThickMM;
        }

        /// <summary>Computes exact BEM hyperbolic pitch angle beta(r) = atan(Va / (omega * r)) + alpha(r) in radians.</summary>
        public float EvalBemPitchRad(float rMM, float spanU)
        {
            float omega = DesignRpm * (2.0f * MathF.PI / 60.0f);
            float uTangMS = MathF.Max(omega * (rMM * 0.001f), 1.0f);
            float phiInflowRad = MathF.Atan2(DesignAxialVelMS, uTangMS);
            float alphaDeg = RootAlphaDeg + (TipAlphaDeg - RootAlphaDeg) * spanU;
            return phiInflowRad + alphaDeg * (MathF.PI / 180.0f);
        }

        /// <summary>Computes smooth ducted-fan BEM chord distribution c(spanU) peaking at 62% span.</summary>
        public float EvalBemChordMM(float spanU)
        {
            float u = Math.Clamp(spanU, 0.0f, 1.0f);
            const float uPeak = 0.62f;
            if (u <= uPeak)
            {
                float t = u / uPeak;
                return RootChordMM + (MaxChordMM - RootChordMM) * (t * t * (3.0f - 2.0f * t));
            }
            else
            {
                float t = (u - uPeak) / (1.0f - uPeak);
                return MaxChordMM + (TipChordMM - MaxChordMM) * (t * t * (3.0f - 2.0f * t));
            }
        }

        /// <summary>Builds a watertight 3D cylindrical stream-surface lofted <see cref="Mesh"/> for one rotor blade.</summary>
        public Mesh mshConstructSingleBlade(float thetaOffsetRad = 0.0f, int nSpanStations = 44, int nAirfoilHalfPts = 32)
        {
            float rEmbed = MathF.Min(1.40f, 0.30f * HubRadiusMM);
            float rStart = HubRadiusMM - rEmbed;
            float spanMM = MathF.Max(TipRadiusMM - HubRadiusMM, 1.0f);
            float rootFilletSpan = MathF.Max(1.40f, 0.14f * spanMM);
            int ringLen = 2 * nAirfoilHalfPts;

            var rings = new Vector3[nSpanStations][];
            for (int iz = 0; iz < nSpanStations; iz++)
            {
                float frac = (float)iz / (nSpanStations - 1);
                float r = rStart + (TipRadiusMM - rStart) * frac;
                float spanU = Math.Clamp((r - HubRadiusMM) / spanMM, 0.0f, 1.0f);

                float chord = EvalBemChordMM(spanU);
                float rootFilletBoost = 0.045f * MathF.Pow(1.0f - Math.Clamp((r - HubRadiusMM) / rootFilletSpan, 0.0f, 1.0f), 2.0f);
                float tc = RootThicknessRatio + (TipThicknessRatio - RootThicknessRatio) * spanU + rootFilletBoost;
                float cl = RootDesignCl + (TipDesignCl - RootDesignCl) * spanU;
                float betaRad = EvalBemPitchRad(MathF.Max(r, HubRadiusMM), spanU);
                float sinB = MathF.Sin(betaRad), cosB = MathF.Cos(betaRad);

                float sweepAngleRad = RotationDirSign * (TipForwardSweepRad * spanU * spanU);
                float zStack = StackZMM - MidSpanLeanMM * MathF.Sin(MathF.PI * spanU);

                Vector2[] sec = NacaAirfoilA08.BuildClosedSection(
                    designCl: cl, tcRatio: tc, chordMM: chord,
                    minPrintableHalfThickMM: MinTeHalfThickMM, stackFrac: 0.35f, nHalfPts: nAirfoilHalfPts);

                var ring = new Vector3[ringLen];
                for (int k = 0; k < ringLen; k++)
                {
                    float xA = sec[k].X, yA = sec[k].Y;
                    float zLoc =  xA * sinB - yA * cosB;
                    float sRot = -xA * cosB - yA * sinB;
                    float th = thetaOffsetRad + sweepAngleRad + RotationDirSign * (sRot / MathF.Max(r, 1.0f));
                    float zPos = MathF.Min(zStack + zLoc, HubEndZMM + 0.05f);
                    ring[k] = new Vector3(r * MathF.Cos(th), r * MathF.Sin(th), zPos);
                }
                rings[iz] = ring;
            }
            return NacaAirfoilA08.mshLoftClosedRings(rings);
        }

        /// <summary>Evaluates the CNC-style truncated conical spinner + cylindrical rotor hub SDF.</summary>
        public float EvalSpinnerHubSdf(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            float r = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float rNose = MathF.Max(0.8f, 0.20f * HubRadiusMM);
            float rHubAtZ = (p.Z < HubStartZMM)
                ? rNose + (HubRadiusMM - rNose) * MathF.Pow(Math.Clamp((p.Z - SpinnerTipZMM) / MathF.Max(HubStartZMM - SpinnerTipZMM, 1.0f), 0.0f, 1.0f), 0.92f)
                : HubRadiusMM;
            float dHub = SdfOps.SdBox2D(r - rHubAtZ, MathF.Max(SpinnerTipZMM - p.Z, p.Z - HubEndZMM));
            float dNoseCh = ((SpinnerTipZMM + 0.25f * rNose) - p.Z) + (r - rNose);
            return MathF.Max(dHub, dNoseCh * 0.7071f);
        }

        /// <summary>Constructs all N lofted rotor blades combined into a single <see cref="Voxels"/> field (without hub).</summary>
        public Voxels voxConstructBladesOnly(int nSpanStations = 44, int nAirfoilHalfPts = 32)
        {
            var vAll = new Voxels();
            for (int k = 0; k < BladeCount; k++)
            {
                float th0 = k * (2.0f * MathF.PI / BladeCount);
                using var mBlade = mshConstructSingleBlade(th0, nSpanStations, nAirfoilHalfPts);
                using var vBlade = new Voxels(mBlade);
                vAll += vBlade;
            }
            return vAll;
        }

        /// <summary>Constructs the complete monolithic EDF rotor (conical spinner hub + N lofted blades + shaft bore).</summary>
        public Voxels voxConstruct(int nSpanStations = 44, int nAirfoilHalfPts = 32)
        {
            BBox3 bHub = new(
                new Vector3(-(HubRadiusMM + 2f), -(HubRadiusMM + 2f), SpinnerTipZMM - 1.5f),
                new Vector3( (HubRadiusMM + 2f),  (HubRadiusMM + 2f), HubEndZMM + 1.5f));

            Voxels vRotor = new(new LambdaField(p => EvalSpinnerHubSdf(p)), bHub);
            using (var vBlades = voxConstructBladesOnly(nSpanStations, nAirfoilHalfPts))
                vRotor += vBlades;

            if (ShaftBoreDiaMM > 0.1f && ShaftBoreDepthMM > 0.1f)
            {
                using var vShaftCut = new Voxels(new LambdaField(p =>
                    AeroSdf.SdCylinderZ(AeroSdf.PhaseShift(p), 0.0f, 0.0f,
                        HubEndZMM - ShaftBoreDepthMM, HubEndZMM + 1.5f, 0.5f * ShaftBoreDiaMM)), bHub);
                vRotor -= vShaftCut;
            }
            return vRotor;
        }
    }

    /// <summary>
    /// Standalone Reusable BEM-Matched Deswirl Stator Cascade Builder (<c>BaseEdfStator</c>):
    /// Lofts N counter-cambered NACA <c>a = 0.8</c> outlet guide vanes that straighten rotor exhaust swirl into axial thrust!
    /// </summary>
    public sealed class BaseEdfStator
    {
        public float HubRadiusMM        { get; set; }
        public float OuterRadiusMM      { get; set; }
        public int   StatorCount        { get; set; }
        public float StartZMM           { get; set; }
        public float ChordMM            { get; set; }
        public float ThicknessRatio     { get; set; }
        public float DesignCl           { get; set; }
        public float RootSwirlDeg       { get; set; }
        public float TipSwirlDeg        { get; set; }
        public float SpanSweepZMM       { get; set; }
        public float RotationDirSign    { get; set; }
        public float MinTeHalfThickMM   { get; set; }

        public BaseEdfStator(
            float hubRadiusMM = 5.53f,
            float outerRadiusMM = 15.00f,
            int statorCount = 5,
            float startZMM = 16.50f,
            float chordMM = 9.20f,
            float thicknessRatio = 0.11f,
            float designCl = 0.85f,
            float rootSwirlDeg = 14.0f,
            float tipSwirlDeg = 9.0f,
            float spanSweepZMM = 1.10f,
            float rotationDirSign = -1.0f,
            float minTeHalfThickMM = 0.28f)
        {
            HubRadiusMM = hubRadiusMM;
            OuterRadiusMM = outerRadiusMM;
            StatorCount = Math.Max(3, statorCount);
            StartZMM = startZMM;
            ChordMM = chordMM;
            ThicknessRatio = thicknessRatio;
            DesignCl = designCl;
            RootSwirlDeg = rootSwirlDeg;
            TipSwirlDeg = tipSwirlDeg;
            SpanSweepZMM = spanSweepZMM;
            RotationDirSign = rotationDirSign >= 0 ? 1.0f : -1.0f;
            MinTeHalfThickMM = minTeHalfThickMM;
        }

        /// <summary>Builds a watertight 3D lofted <see cref="Mesh"/> for one deswirl stator vane.</summary>
        public Mesh mshConstructSingleVane(float thetaOffsetRad = 0.0f, int nSpanStations = 28, int nAirfoilHalfPts = 24)
        {
            float rStart = HubRadiusMM - 1.10f;
            float rEnd = OuterRadiusMM + 1.00f;
            int ringLen = 2 * nAirfoilHalfPts;

            var rings = new Vector3[nSpanStations][];
            for (int iz = 0; iz < nSpanStations; iz++)
            {
                float frac = (float)iz / (nSpanStations - 1);
                float r = rStart + (rEnd - rStart) * frac;
                float spanU = Math.Clamp((r - HubRadiusMM) / MathF.Max(OuterRadiusMM - HubRadiusMM, 1.0f), 0.0f, 1.0f);

                float swirlDeg = RootSwirlDeg + (TipSwirlDeg - RootSwirlDeg) * spanU;
                float betaStRad = (90.0f - 0.5f * swirlDeg) * (MathF.PI / 180.0f);
                float sinB = MathF.Sin(betaStRad), cosB = MathF.Cos(betaStRad);

                float zStack = StartZMM + 0.35f * ChordMM + SpanSweepZMM * spanU;
                Vector2[] sec = NacaAirfoilA08.BuildClosedSection(
                    designCl: DesignCl, tcRatio: ThicknessRatio, chordMM: ChordMM,
                    minPrintableHalfThickMM: MinTeHalfThickMM, stackFrac: 0.35f, nHalfPts: nAirfoilHalfPts);

                var ring = new Vector3[ringLen];
                for (int k = 0; k < ringLen; k++)
                {
                    float xA = sec[k].X, yA = sec[k].Y;
                    float zLoc = xA * sinB + yA * cosB;
                    float sRot = xA * cosB - yA * sinB;
                    float th = thetaOffsetRad + RotationDirSign * (sRot / MathF.Max(r, 1.0f));
                    ring[k] = new Vector3(r * MathF.Cos(th), r * MathF.Sin(th), zStack + zLoc);
                }
                rings[iz] = ring;
            }
            return NacaAirfoilA08.mshLoftClosedRings(rings);
        }

        /// <summary>Constructs all N lofted deswirl stator vanes combined into a single <see cref="Voxels"/> field.</summary>
        public Voxels voxConstruct(int nSpanStations = 28, int nAirfoilHalfPts = 24)
        {
            var vAll = new Voxels();
            for (int k = 0; k < StatorCount; k++)
            {
                float th0 = k * (2.0f * MathF.PI / StatorCount);
                using var mSt = mshConstructSingleVane(th0, nSpanStations, nAirfoilHalfPts);
                using var vSt = new Voxels(mSt);
                vAll.BoolAdd(vSt);
            }
            return vAll;
        }
    }

    // =========================================================================
    // COMPLETE MICRO JET EDF ASSEMBLY (E88-8520 / E88-716 + 60° ISOGRID DUCT)
    // =========================================================================

    /// <summary>
    /// Full parametric aerospace specification for a Micro Jet EDF (Electric Ducted Fan).
    /// Blade geometry follows Guo &amp; Zhou (MDPI Aerospace 2022, 9(5), 241).
    /// </summary>
    public sealed class MicroEdfSpec
    {
        public string MotorModel              { get; set; } = "E88-8520";
        public float MotorDiaMM               { get; set; } =  8.50f;
        public float MotorLengthMM            { get; set; } = 20.00f;
        public float MotorShaftDiaMM          { get; set; } =  1.00f;
        public float MotorShaftStickoutMM     { get; set; } =  5.00f;
        public float MotorFitClearanceMM      { get; set; } =  0.16f;

        public float DesignRpm                { get; set; } = 36000.0f;
        public float DesignAxialVelMS         { get; set; } =    17.5f;
        public float RootAngleOfAttackDeg     { get; set; } =     6.5f;
        public float TipAngleOfAttackDeg      { get; set; } =     3.5f;
        public float RootDesignCl             { get; set; } =     0.62f;
        public float TipDesignCl              { get; set; } =     0.38f;
        public float RootThicknessRatio       { get; set; } =     0.135f;
        public float TipThicknessRatio        { get; set; } =     0.080f;

        public float FanThroatRadiusMM        { get; set; } = 15.00f;
        public float IntakeLipFlareMM         { get; set; } =  2.10f;
        public float IntakeLengthMM           { get; set; } =  6.00f;
        public float NozzleStartZMM           { get; set; } = 22.00f;
        public float NozzleExitRadiusMM       { get; set; } = 12.75f;
        public float TotalLengthMM            { get; set; } = 46.00f;
        public float DuctSkinWallMM           { get; set; } =  1.05f;

        public float IsogridRibHeightMM       { get; set; } =  1.35f;
        public float IsogridRibWidthMM        { get; set; } =  0.88f;
        public int   IsogridCircumBays        { get; set; } = 14;
        public float IsogridStartZMM          { get; set; } =  6.20f;
        public float IsogridEndZMM            { get; set; } = 42.80f;

        public float PodWallThickMM           { get; set; } =  1.20f;
        public float PodStartZMM              { get; set; } = 14.60f;
        public float TailconeEndZMM           { get; set; } = 44.50f;
        public float HubRadiusMM              => 0.5f * (MotorDiaMM + MotorFitClearanceMM) + PodWallThickMM;

        public int   BladeCount               { get; set; } =  7;
        public float RotorStackZMM            { get; set; } = 10.25f;
        public float RotorHubStartZMM         { get; set; } =  7.10f;
        public float RotorHubEndZMM           { get; set; } = 13.80f;
        public float SpinnerTipZMM            { get; set; } =  1.40f;
        public float TipClearanceMM           { get; set; } =  0.40f;
        public float BladeRootChordMM         { get; set; } =  5.40f;
        public float BladeMaxChordMM          { get; set; } =  7.40f;
        public float BladeTipChordMM          { get; set; } =  6.20f;
        public float RotationDirSign          { get; set; } = -1.0f;

        public int   StatorCount              { get; set; } =  5;
        public float StatorStartZMM           { get; set; } = 16.50f;
        public float StatorChordMM            { get; set; } =  9.20f;
        public float StatorThicknessRatio     { get; set; } =  0.11f;

        public static MicroEdfSpec E88_8520() => new();

        public static MicroEdfSpec E88_716() => new()
        {
            MotorModel = "E88-716",
            MotorDiaMM = 7.00f,
            MotorLengthMM = 16.00f,
            MotorShaftDiaMM = 0.80f,
            DesignRpm = 42000.0f,
            FanThroatRadiusMM = 13.00f,
            NozzleExitRadiusMM = 11.05f,
            TotalLengthMM = 40.00f,
            NozzleStartZMM = 19.50f,
            IsogridEndZMM = 37.00f,
            IsogridCircumBays = 12,
            PodStartZMM = 13.90f,
            TailconeEndZMM = 38.80f,
            BladeRootChordMM = 4.60f,
            BladeMaxChordMM = 6.40f,
            BladeTipChordMM = 5.40f,
            StatorStartZMM = 15.60f,
            StatorChordMM = 8.00f
        };
    }

    public readonly struct MicroEdfDfaReport
    {
        public readonly float RotorVsDuctClashMM3;
        public readonly float MotorVsDuctClashMM3;
        public readonly float RotorShaftEngageMM3;

        public bool AllPassed => RotorVsDuctClashMM3 <= 0.001f && MotorVsDuctClashMM3 <= 0.001f;

        public MicroEdfDfaReport(float rotorDuct, float motorDuct, float shaftEngage)
        {
            RotorVsDuctClashMM3 = rotorDuct;
            MotorVsDuctClashMM3 = motorDuct;
            RotorShaftEngageMM3 = shaftEngage;
        }
    }

    public sealed class MicroEdfAssembly : IDisposable
    {
        public Voxels DuctIsogrid   { get; }
        public Voxels RotorBlades   { get; }
        public Voxels MotorE88Ref   { get; }
        public MicroEdfDfaReport DfaAudit { get; }

        internal MicroEdfAssembly(Voxels duct, Voxels rotor, Voxels motor, MicroEdfDfaReport dfa)
        {
            DuctIsogrid = duct;
            RotorBlades = rotor;
            MotorE88Ref = motor;
            DfaAudit = dfa;
        }

        public void Dispose()
        {
            DuctIsogrid.Dispose();
            RotorBlades.Dispose();
            MotorE88Ref.Dispose();
        }
    }

    /// <summary>
    /// Complete Micro Jet EDF Assembler composing <see cref="BaseEdfRotor"/>, <see cref="BaseEdfStator"/>,
    /// elliptical intake bellmouth, converging jet exhaust nozzle, central E88 motor pod &amp; conformal 60° Isogrid duct!
    /// </summary>
    public sealed class MicroJetEdf
    {
        public MicroEdfSpec Spec { get; }
        public BaseEdfRotor RotorBuilder { get; }
        public BaseEdfStator StatorBuilder { get; }

        public MicroJetEdf(MicroEdfSpec? spec = null)
        {
            Spec = spec ?? MicroEdfSpec.E88_8520();
            var s = Spec;
            RotorBuilder = new BaseEdfRotor(
                hubRadiusMM: s.HubRadiusMM,
                tipRadiusMM: s.FanThroatRadiusMM - s.TipClearanceMM,
                bladeCount: s.BladeCount,
                designRpm: s.DesignRpm,
                designAxialVelMS: s.DesignAxialVelMS,
                rootChordMM: s.BladeRootChordMM,
                maxChordMM: s.BladeMaxChordMM,
                tipChordMM: s.BladeTipChordMM,
                rootThicknessRatio: s.RootThicknessRatio,
                tipThicknessRatio: s.TipThicknessRatio,
                rootDesignCl: s.RootDesignCl,
                tipDesignCl: s.TipDesignCl,
                rootAlphaDeg: s.RootAngleOfAttackDeg,
                tipAlphaDeg: s.TipAngleOfAttackDeg,
                stackZMM: s.RotorStackZMM,
                hubStartZMM: s.RotorHubStartZMM,
                hubEndZMM: s.RotorHubEndZMM,
                spinnerTipZMM: s.SpinnerTipZMM,
                shaftBoreDiaMM: s.MotorShaftDiaMM + 0.08f,
                shaftBoreDepthMM: s.MotorShaftStickoutMM + 0.50f,
                rotationDirSign: s.RotationDirSign);

            StatorBuilder = new BaseEdfStator(
                hubRadiusMM: s.HubRadiusMM,
                outerRadiusMM: s.FanThroatRadiusMM,
                statorCount: s.StatorCount,
                startZMM: s.StatorStartZMM,
                chordMM: s.StatorChordMM,
                thicknessRatio: s.StatorThicknessRatio,
                rotationDirSign: s.RotationDirSign);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalDuctInnerRadius(float z)
        {
            var s = Spec;
            if (z <= s.IntakeLengthMM)
            {
                float u = Math.Clamp(z / MathF.Max(s.IntakeLengthMM, 0.5f), 0.0f, 1.0f);
                return s.FanThroatRadiusMM + s.IntakeLipFlareMM * (1.0f - MathF.Sqrt(MathF.Max(0.0f, 1.0f - (1.0f - u) * (1.0f - u))));
            }
            if (z >= s.NozzleStartZMM)
            {
                float u = AeroSdf.QuinticStep((z - s.NozzleStartZMM) / MathF.Max(s.TotalLengthMM - s.NozzleStartZMM, 1.0f));
                return s.FanThroatRadiusMM + (s.NozzleExitRadiusMM - s.FanThroatRadiusMM) * u;
            }
            return s.FanThroatRadiusMM;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalDuctSkinOuterRadius(float z)
        {
            var s = Spec;
            float rIn = EvalDuctInnerRadius(z);
            float baseSkin = rIn + s.DuctSkinWallMM;
            if (z < s.IntakeLengthMM + 2.5f)
            {
                float u = Math.Clamp(z / (s.IntakeLengthMM + 2.5f), 0.0f, 1.0f);
                float lipThick = 1.15f * MathF.Sin(MathF.PI * MathF.Pow(u, 0.65f));
                return MathF.Max(baseSkin, s.FanThroatRadiusMM + s.DuctSkinWallMM + 0.55f + lipThick);
            }
            return baseSkin;
        }

        public float EvalDuctShellAndPodSdf(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            var s = Spec;
            float r = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float theta = MathF.Atan2(p.Y, p.X);

            float zClamped = Math.Clamp(p.Z, 0.0f, s.TotalLengthMM);
            float rIn = EvalDuctInnerRadius(zClamped);
            float rSkin = EvalDuctSkinOuterRadius(zClamped);
            float rRibOut = rSkin + s.IsogridRibHeightMM;

            float dzEps = 0.25f;
            float drdz = (EvalDuctInnerRadius(Math.Min(s.TotalLengthMM, zClamped + dzEps))
                        - EvalDuctInnerRadius(Math.Max(0.0f, zClamped - dzEps))) / (2.0f * dzEps);
            float invSlope = 1.0f / MathF.Sqrt(1.0f + drdz * drdz);

            float rLipCenter = s.FanThroatRadiusMM + 0.5f * s.IntakeLipFlareMM + 0.85f;
            float dLipTorus = AeroSdf.SdTorusZ(p, 1.35f, rLipCenter, 1.35f);

            float dWallRadial = MathF.Max((rIn - r) * invSlope, (r - rSkin) * invSlope);
            float dDuctZ = MathF.Max(1.0f - p.Z, p.Z - s.TotalLengthMM);
            float dSkin = AeroSdf.SmoothMin(SdfOps.SdBox2D(dWallRadial, dDuctZ), dLipTorus, 0.90f);
            float dInletCarve = SdfOps.SdBox2D(r - rIn, MathF.Max(-2.0f - p.Z, p.Z - (s.TotalLengthMM + 2.0f)));
            dSkin = MathF.Max(dSkin, -dInletCarve);

            // Conformal 60° Equilateral Aerospace Isogrid
            float rRef = 0.5f * (s.FanThroatRadiusMM + s.NozzleExitRadiusMM) + s.DuctSkinWallMM + 0.5f * s.IsogridRibHeightMM;
            float aPitch = (2.0f * MathF.PI * rRef) / s.IsogridCircumBays;
            float hRow = aPitch * 0.8660254f;
            int nRows = Math.Max(2, (int)MathF.Round((s.IsogridEndZMM - s.IsogridStartZMM) / hRow));
            float zIsoEnd = s.IsogridStartZMM + nRows * hRow;

            float sArc = rRef * theta;
            float zRel = p.Z - s.IsogridStartZMM;
            float hAboveSkin = Math.Clamp((r - rSkin) * invSlope, 0.0f, s.IsogridRibHeightMM);
            float hw = 0.5f * s.IsogridRibWidthMM + 0.06f - 0.08f * hAboveSkin;

            float uPlus  = sArc * 0.8660254f - zRel * 0.5f;
            float uMinus = sArc * 0.8660254f + zRel * 0.5f;
            float dRibPlus  = MathF.Abs(AeroSdf.WrapSym(uPlus,  hRow)) - hw;
            float dRibMinus = MathF.Abs(AeroSdf.WrapSym(uMinus, hRow)) - hw;
            float dRibRing  = MathF.Abs(AeroSdf.WrapSym(zRel,   hRow)) - hw;
            float dFrontRing = MathF.Abs(p.Z - s.IsogridStartZMM) - (hw + 0.35f);
            float dRearRing  = MathF.Abs(p.Z - zIsoEnd) - (hw + 0.35f);

            float dIso2D = AeroSdf.SmoothMin(AeroSdf.SmoothMin(dRibPlus, dRibMinus, 0.24f), dRibRing, 0.24f);
            dIso2D = AeroSdf.SmoothMin(dIso2D, MathF.Min(dFrontRing, dRearRing), 0.28f);

            float dIsoBandR = MathF.Max((rSkin - 0.35f - r) * invSlope, (r - rRibOut) * invSlope);
            float dIsoBandZ = MathF.Max((s.IsogridStartZMM - 0.55f) - p.Z, p.Z - (zIsoEnd + 0.55f));
            float dIsogrid = MathF.Max(dIso2D, SdfOps.SdBox2D(dIsoBandR, dIsoBandZ));
            float dDuct = AeroSdf.SmoothMin(dSkin, dIsogrid, 0.30f);

            // Central E88 Coreless Motor Pod + Exhaust Tailcone
            float rHub = s.HubRadiusMM;
            float zPodEnd = s.PodStartZMM + s.MotorLengthMM;
            float rPodAtZ = (p.Z <= zPodEnd)
                ? rHub
                : rHub * MathF.Pow(1.0f - MathF.Pow(Math.Clamp((p.Z - zPodEnd) / MathF.Max(s.TailconeEndZMM - zPodEnd, 1.0f), 0.0f, 1.0f), 2.0f), 0.80f);
            float dPodOuter = SdfOps.SdBox2D(r - rPodAtZ, MathF.Max(s.PodStartZMM - p.Z, p.Z - s.TailconeEndZMM));

            return AeroSdf.SmoothMin(dDuct, dPodOuter, 0.50f);
        }

        public float EvalMotorE88RefSdf(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            var s = Spec;
            float zFront = s.PodStartZMM + 0.25f;
            float zRear  = zFront + s.MotorLengthMM - 0.30f;
            float dCan   = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, zFront, zRear, 0.5f * s.MotorDiaMM);
            float dShaft = AeroSdf.SdCylinderZ(p, 0.0f, 0.0f, zFront - s.MotorShaftStickoutMM, zFront + 1.0f, 0.5f * s.MotorShaftDiaMM);
            return MathF.Min(dCan, dShaft);
        }

        public MicroEdfAssembly voxConstructAssembly()
        {
            var s = Spec;
            float padR = s.FanThroatRadiusMM + s.IntakeLipFlareMM + s.DuctSkinWallMM + s.IsogridRibHeightMM + 3.0f;

            BBox3 bDuct  = new(new Vector3(-padR, -padR, -1.5f), new Vector3(padR, padR, s.TotalLengthMM + 1.5f));
            BBox3 bMotor = new(new Vector3(-(0.5f * s.MotorDiaMM + 1.5f), -(0.5f * s.MotorDiaMM + 1.5f), s.PodStartZMM - s.MotorShaftStickoutMM - 1f),
                               new Vector3( (0.5f * s.MotorDiaMM + 1.5f),  (0.5f * s.MotorDiaMM + 1.5f), s.PodStartZMM + s.MotorLengthMM + 1.5f));

            // 1. Duct + Pod + BaseEdfStator (trimmed cleanly inside duct outer envelope)
            Voxels vDuct = new(new LambdaField(p => EvalDuctShellAndPodSdf(p)), bDuct);
            using (var vAllStators = StatorBuilder.voxConstruct())
            using (var vDuctEnvelope = new Voxels(new LambdaField(p =>
            {
                Vector3 q = AeroSdf.PhaseShift(p);
                float r = MathF.Sqrt(q.X * q.X + q.Y * q.Y);
                float rOut = EvalDuctSkinOuterRadius(Math.Clamp(q.Z, 0, s.TotalLengthMM)) - 0.20f;
                return SdfOps.SdBox2D(r - rOut, MathF.Max(2.0f - q.Z, q.Z - (s.TotalLengthMM - 1.0f)));
            }), bDuct))
            using (var vTrimmedStators = vAllStators & vDuctEnvelope)
            {
                vDuct += vTrimmedStators;
            }

            // Subtract E88 Motor Cavity + Rear Wire/Cooling Vent
            float zPodEnd = s.PodStartZMM + s.MotorLengthMM;
            float rMotorBore = 0.5f * (s.MotorDiaMM + s.MotorFitClearanceMM);
            using (var vMotorCut = new Voxels(new LambdaField(p =>
            {
                Vector3 q = AeroSdf.PhaseShift(p);
                float dBore = AeroSdf.SdCylinderZ(q, 0.0f, 0.0f, s.PodStartZMM - 1.5f, zPodEnd, rMotorBore);
                float dWire = AeroSdf.SdCylinderZ(q, 0.0f, 0.0f, zPodEnd - 1.0f, s.TailconeEndZMM + 2.0f, 2.00f);
                return MathF.Min(dBore, dWire);
            }), bDuct))
            {
                vDuct -= vMotorCut;
            }

            // 2. Rotor via reusable BaseEdfRotor (conical spinner + N lofted NACA a=0.8 blades + shaft bore)
            Voxels vRotor = RotorBuilder.voxConstruct();

            // 3. E88 Motor Reference + Automated DFA Audits
            Voxels vMotor = new(new LambdaField(p => EvalMotorE88RefSdf(p)), bMotor);
            float clashRotorDuct = vRotor.fClashVolumeMM3(vDuct);
            float clashMotorDuct = vMotor.fClashVolumeMM3(vDuct);
            float clashMotorRot  = vMotor.fClashVolumeMM3(vRotor);

            return new MicroEdfAssembly(vDuct, vRotor, vMotor,
                new MicroEdfDfaReport(clashRotorDuct, clashMotorDuct, clashMotorRot));
        }
    }
}
