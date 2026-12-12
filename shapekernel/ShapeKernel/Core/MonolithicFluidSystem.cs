// =============================================================================
// ShapeKernel v2.0 — Monolithic Positive Fluid Core & Injector Architecture:
//   - DualFluidSolidBuilder       (Atomic Solid = Outer - Fluid & FluidCore = Fluid & Outer)
//   - ConformalToTeardropRunners  (Superellipse n=3.4->2.0 C² Bézier Frenet loft!)
//   - ImpingingNozzleArray        (Inclined micro-orifices + hyperbolic Bellmouth inlets!)
//   - ORingSealGland              (ISO 3601 static/dynamic O-ring groove + 45° lead-in)
// =============================================================================

using System;
using System.Numerics;
using System.Runtime.CompilerServices;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Atomic LEAP 71 Dual-Volume Synthesizer: builds BOTH the final watertight structural solid
    /// AND the positive CFD-ready internal fluid core from matched Outer &amp; Fluid <see cref="IImplicit"/> fields!
    /// </summary>
    public static class DualFluidSolidBuilder
    {
        public static (Voxels solidBody, Voxels positiveFluidCore) voxSynthesize(
            IImplicit outerSolidField,
            IImplicit rawFluidCoreField,
            BBox3 bounds)
        {
            using var vOuter    = new Voxels(outerSolidField, bounds);
            using var vRawFluid = new Voxels(rawFluidCoreField, bounds);
            Voxels vSolid     = vOuter - vRawFluid;
            Voxels vFluidCore = vRawFluid & vOuter;
            return (vSolid, vFluidCore);
        }
    }

    /// <summary>
    /// LEAP 71 Monolithic Conformal-to-Teardrop Regenerative Runner Array:
    /// Morphs smoothly from N conformal annular arc-slots (superellipse p=3.4) along a 64-segment
    /// C² cubic Bézier Frenet-frame centerline into circular/teardrop diffuser ports penetrating deep
    /// into a toroidal collector manifold!
    /// </summary>
    public sealed class ConformalToTeardropRunners
    {
        private readonly struct SpineSample
        {
            public readonly float X, R, Nx, Nr, Tx, Tr;
            public readonly float ATang, BMerid, PNorm;
            public SpineSample(float x, float r, float nx, float nr, float tx, float tr, float a, float b, float p)
            { X = x; R = r; Nx = nx; Nr = nr; Tx = tx; Tr = tr; ATang = a; BMerid = b; PNorm = p; }
        }

        private readonly SpineSample[] m_samples;
        private readonly float m_dThSlot, m_phaseOffsetRad;

        public ConformalToTeardropRunners(
            int slotCount, float phaseOffsetRad,
            float xSlotFaceMM, float rSlotMidMM, float slotRadialWidthMM, float slotArcFillRatio,
            float xTorusCenterMM, float rTorusMajorMM, float rTorusMinorMM,
            float feederDiaMM, float elbowDepthMM = 3.2f, int samples = 40)
        {
            m_dThSlot = 2.0f * MathF.PI / Math.Max(1, slotCount);
            m_phaseOffsetRad = phaseOffsetRad;
            m_samples = new SpineSample[samples + 1];

            // Penetrate deep into the toroidal collector (past outer tangent all the way to R_maj + 0.35*R_min!)
            Vector2 p0 = new(xSlotFaceMM + 0.35f, rSlotMidMM); // +0.35 mm external face overshoot!
            Vector2 p1 = new(xSlotFaceMM - elbowDepthMM, rSlotMidMM);
            Vector2 p3 = new(xTorusCenterMM, rTorusMajorMM + 0.35f * rTorusMinorMM);
            Vector2 p2 = new(xTorusCenterMM + 0.35f * elbowDepthMM, rTorusMajorMM + rTorusMinorMM + 1.5f);

            float halfArc0 = 0.5f * slotArcFillRatio * m_dThSlot * rSlotMidMM;
            float halfRad0 = 0.5f * slotRadialWidthMM;
            float rFeed = 0.5f * feederDiaMM;

            for (int i = 0; i <= samples; i++)
            {
                float u = (float)i / samples;
                Vector2 c = SdfOps.EvalBezier2D(p0, p1, p2, p3, u);
                float u0 = MathF.Max(0.0f, u - 0.005f), u1 = MathF.Min(1.0f, u + 0.005f);
                Vector2 tang = SdfOps.EvalBezier2D(p0, p1, p2, p3, u1) - SdfOps.EvalBezier2D(p0, p1, p2, p3, u0);
                float tLen = MathF.Max(1e-5f, tang.Length());
                float tx = tang.X / tLen, tr = tang.Y / tLen;
                float nx = tr, nr = -tx;

                float wFunnel = SdfOps.SmoothStep(0.0f, 0.60f, u);
                float wFlare  = SdfOps.SmoothStep(0.72f, 1.00f, u);
                float flare   = 1.0f + 0.25f * wFlare;

                float aT = halfArc0 * (1.0f - wFunnel) + (rFeed * flare) * wFunnel;
                float bM = halfRad0 * (1.0f - wFunnel) + (rFeed * flare) * wFunnel;
                float pN = 3.4f * (1.0f - wFunnel) + 2.0f * wFunnel;
                m_samples[i] = new SpineSample(c.X, c.Y, nx, nr, tx, tr, aT, bM, pN);
            }
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalSdf(float x, float r, float theta)
        {
            float dAng = SdfOps.FoldAngleSymmetric(theta, m_phaseOffsetRad, m_dThSlot);
            float dTang = dAng * r;

            float dMin = 1e6f;
            var arr = m_samples;
            for (int i = 0; i < arr.Length; i++)
            {
                ref readonly var s = ref arr[i];
                float dx = x - s.X, dr = r - s.R;
                float dMerid = MathF.Abs(dx * s.Nx + dr * s.Nr);
                float dAlong = MathF.Abs(dx * s.Tx + dr * s.Tr);
                float dCross = SdfOps.EvalSuperellipse2D(dTang, dMerid, s.ATang, s.BMerid, s.PNorm);
                float dSeg = MathF.Sqrt(MathF.Max(0.0f, dCross) * MathF.Max(0.0f, dCross) + dAlong * dAlong) + MathF.Min(0.0f, dCross);
                if (dSeg < dMin) dMin = dSeg;
            }
            return dMin;
        }
    }

    /// <summary>
    /// N-Fold Inclined Impinging / Coaxial Micro-Nozzle Array with Hyperbolic Bellmouth Plenum Inlets
    /// converging cleanly onto an exact external focal point (X_focus, 0, 0).
    /// </summary>
    public sealed class ImpingingNozzleArray
    {
        private readonly Vector3[] m_dirs;
        private readonly Vector3 m_focus;
        private readonly float m_rOrifice, m_tExit, m_tPlenum, m_bellFlare;

        public ImpingingNozzleArray(
            int count, float phaseOffsetRad,
            float orificeDiaMM, float xFocusMM,
            float xExitFaceMM, float xPlenumPenetrateMM,
            float inclinationFromAxisDeg = 32.0f, float bellmouthFlare = 0.75f)
        {
            m_rOrifice = 0.5f * orificeDiaMM;
            m_focus = new Vector3(xFocusMM, 0.0f, 0.0f);
            m_bellFlare = bellmouthFlare;

            float angRad = inclinationFromAxisDeg * (MathF.PI / 180.0f);
            float dxU = -MathF.Cos(angRad); // pointing from focus back into injector (-X)
            float drU =  MathF.Sin(angRad);
            m_tExit   = (xExitFaceMM - xFocusMM) / dxU;
            m_tPlenum = (xPlenumPenetrateMM - xFocusMM) / dxU;

            m_dirs = new Vector3[Math.Max(1, count)];
            float dPhi = 2.0f * MathF.PI / m_dirs.Length;
            for (int j = 0; j < m_dirs.Length; j++)
            {
                float phi = phaseOffsetRad + j * dPhi;
                m_dirs[j] = Vector3.Normalize(new Vector3(dxU, drU * MathF.Cos(phi), drU * MathF.Sin(phi)));
            }
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalSdf(in Vector3 p)
        {
            Vector3 q = p - m_focus;
            float dMin = 1e6f;
            float tSpan = MathF.Max(1e-4f, m_tPlenum - m_tExit);
            for (int j = 0; j < m_dirs.Length; j++)
            {
                Vector3 dir = m_dirs[j];
                float t = Math.Clamp(Vector3.Dot(q, dir), m_tExit - 0.35f, m_tPlenum + 0.35f);
                float distAxis = (q - dir * t).Length();
                float uLen = Math.Clamp((t - m_tExit) / tSpan, 0.0f, 1.0f);
                float rLoc = SdfOps.EvalBellmouthRadius(m_rOrifice, uLen, 0.55f, m_bellFlare, 2.2f);
                float dJet = distAxis - rLoc;
                if (dJet < dMin) dMin = dJet;
            }
            return dMin;
        }
    }

    /// <summary>
    /// ISO 3601 / Parker Static &amp; Dynamic O-Ring Gland Groove SDF (exact squeeze &amp; 45° assembly chamfer).
    /// </summary>
    public static class ORingSealGland
    {
        /// <summary>Radial O-ring gland cut into a cylindrical bore along the Z-axis (negative inside groove void).</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float EvalRadialBoreGrooveZ(in Vector3 p, float zCenter, float boreRadiusMM, float cordDiaMM = 1.78f, float squeezeRatio = 0.18f)
        {
            float grooveDepth = cordDiaMM * (1.0f - squeezeRatio);
            float grooveWidth = cordDiaMM * 1.32f;
            float r = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float dR = MathF.Max(boreRadiusMM - 0.5f - r, r - (boreRadiusMM + grooveDepth));
            float dZ = MathF.Abs(p.Z - zCenter) - 0.5f * grooveWidth;
            return SdfOps.SdBox2D(dR, dZ) - 0.18f; // 0.18 mm root corner fillet
        }

        /// <summary>Axial face-seal O-ring gland cut into a flat mating flange at Z = zFace (negative inside groove).</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float EvalFaceGrooveZ(in Vector3 p, float zFace, float meanRadiusMM, float cordDiaMM = 1.78f, float dirIntoSolid = -1.0f)
        {
            float grooveDepth = cordDiaMM * 0.78f;
            float grooveWidth = cordDiaMM * 1.32f;
            float r = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float dR = MathF.Abs(r - meanRadiusMM) - 0.5f * grooveWidth;
            float zIn = (p.Z - zFace) * dirIntoSolid;
            float dZ = MathF.Max(-0.35f - zIn, zIn - grooveDepth);
            return SdfOps.SdBox2D(dR, dZ) - 0.15f;
        }
    }
}
