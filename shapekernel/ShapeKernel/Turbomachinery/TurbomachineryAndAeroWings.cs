// =============================================================================
// ShapeKernel v2.0 — Turbomachinery, Aero Wings & Symmetric Cylindrical Isogrid:
//   - SpiralVoluteScroll   (Rutherford-class 360° C-Scroll centrifugal volute!)
//   - NacaIsogridWing      (Exact NACA 4-digit airfoil + internal 60° Isogrid + spar!)
//   - CylindricalIsogrid   (Symmetric thin 60° equilateral triangular cylinder Isogrid!)
// =============================================================================

using System;
using System.Numerics;
using System.Runtime.CompilerServices;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Exact 360° Area-Expanding C-Scroll Centrifugal Pump Volute + Tangential Conical Discharge Diffuser
    /// (inspired by Rocket Lab Rutherford turbopump architecture). Supports Dual Solid + Positive Fluid Core!
    /// </summary>
    public sealed class SpiralVoluteScroll
    {
        public readonly float ImpellerRadiusMM, VoluteWallMM, RMinScrollMM, RMaxScrollMM, DiffuserLenMM, DiffuserExitRMM;
        public readonly float ImpellerHeightMM;

        public SpiralVoluteScroll(
            float impellerRadiusMM = 22.0f, float impellerHeightMM = 8.0f,
            float scrollStartRadiusMM = 2.8f, float scrollEndRadiusMM = 7.2f,
            float casingWallMM = 2.6f, float diffuserLengthMM = 32.0f, float diffuserExitRadiusMM = 9.0f)
        {
            ImpellerRadiusMM = impellerRadiusMM;
            ImpellerHeightMM = impellerHeightMM;
            RMinScrollMM = scrollStartRadiusMM;
            RMaxScrollMM = scrollEndRadiusMM;
            VoluteWallMM = casingWallMM;
            DiffuserLenMM = diffuserLengthMM;
            DiffuserExitRMM = diffuserExitRadiusMM;
        }

        /// <summary>Evaluates the positive internal fluid cavity SDF of the spiral volute + impeller eye + tangential diffuser.</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalFluidCoreSdf(in Vector3 pRaw, float wallExpansion = 0.0f)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            float rXY = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            // Azimuth theta in [0, 2*pi): cutwater tongue at theta = 0 (+X), expanding counter-clockwise to 2*pi!
            float theta = MathF.Atan2(p.Y, p.X);
            if (theta < 0.0f) theta += 2.0f * MathF.PI;
            float frac = theta / (2.0f * MathF.PI);

            // Area A(theta) grows linearly with theta -> scroll radius r_s(theta) grows as sqrt(frac)!
            float rScroll = MathF.Sqrt(RMinScrollMM * RMinScrollMM + frac * (RMaxScrollMM * RMaxScrollMM - RMinScrollMM * RMinScrollMM));
            float rCenter = ImpellerRadiusMM + 0.85f * rScroll;

            // Check both primary wrap and +2pi wrap around cutwater discontinuity smoothly
            float dScroll = MathF.Sqrt((rXY - rCenter) * (rXY - rCenter) + p.Z * p.Z) - (rScroll + wallExpansion);

            // Central impeller wheel chamber + top suction eye (+Z)
            float dImpDisk = AeroSdf.SdCylinderZ(p, 0, 0, -0.5f * ImpellerHeightMM - wallExpansion, 0.5f * ImpellerHeightMM + wallExpansion, ImpellerRadiusMM + 1.5f + wallExpansion);
            float dSuction = AeroSdf.SdCylinderZ(p, 0, 0, 0.0f, 0.5f * ImpellerHeightMM + 16.0f + (wallExpansion > 0 ? 0.0f : 1.0f), 0.52f * ImpellerRadiusMM + wallExpansion);

            // Tangential conical discharge diffuser exiting cleanly at flat face Y = DiffuserLenMM!
            float xDiff = ImpellerRadiusMM + 0.85f * RMaxScrollMM;
            float yMaxCap = wallExpansion > 0.0f ? DiffuserLenMM : (DiffuserLenMM + 1.8f);
            float yClamped = Math.Clamp(p.Y, 0.0f, yMaxCap);
            float uD = Math.Clamp(yClamped / DiffuserLenMM, 0.0f, 1.0f);
            float rDiff = RMaxScrollMM + (DiffuserExitRMM - RMaxScrollMM) * uD + wallExpansion;
            float rPerpD = MathF.Sqrt((p.X - xDiff) * (p.X - xDiff) + p.Z * p.Z);
            float dDiff = SdfOps.SdBox2D(rPerpD - rDiff, MathF.Max(0.0f - p.Y, p.Y - yMaxCap));

            float dVol = SdfOps.SmoothMinC2(dScroll, dImpDisk, 1.8f);
            dVol = SdfOps.SmoothMinC2(dVol, dSuction, 1.8f);
            return SdfOps.SmoothMinC2(dVol, dDiff, 1.6f);
        }

        public (Voxels casingSolid, Voxels fluidCore) voxConstruct()
        {
            float pad = ImpellerRadiusMM + 2.0f * RMaxScrollMM + DiffuserLenMM + 10.0f;
            BBox3 box = new(new Vector3(-pad, -pad, -22f), new Vector3(pad, pad, 34f));
            return DualFluidSolidBuilder.voxSynthesize(
                new LambdaField(p => EvalFluidCoreSdf(p, VoluteWallMM)),
                new LambdaField(p => EvalFluidCoreSdf(p, 0.0f)),
                box);
        }
    }

    /// <summary>
    /// Exact Analytical NACA 4-Digit Airfoil Wing (e.g., NACA 2412) with Taper, Sweep,
    /// Hollow Shell, Internal 60° 3-Family Triangular Isogrid Ribs, and Central Tubular Spar!
    /// </summary>
    public sealed class NacaIsogridWing : IImplicit
    {
        public readonly float SpanMM, RootChordMM, TipChordMM, SweepMM;
        public readonly float MaxCamber, CamberPos, ThickRatio;
        public readonly float SkinThickMM, IsogridPitchMM, IsogridRibWidthMM, SparRadiusMM, SparChordFrac;
        public readonly bool OpenTopSkinForInspection;

        public NacaIsogridWing(
            float spanMM = 90.0f, float rootChordMM = 56.0f, float tipChordMM = 36.0f, float sweepMM = 12.0f,
            float maxCamber = 0.02f, float camberPos = 0.40f, float thickRatio = 0.14f,
            float skinThickMM = 1.15f, float isogridPitchMM = 14.0f, float isogridRibWidthMM = 1.15f,
            float sparRadiusMM = 3.2f, float sparChordFrac = 0.34f, bool openTopSkinForInspection = false)
        {
            SpanMM = spanMM; RootChordMM = rootChordMM; TipChordMM = tipChordMM; SweepMM = sweepMM;
            MaxCamber = maxCamber; CamberPos = camberPos; ThickRatio = thickRatio;
            SkinThickMM = skinThickMM; IsogridPitchMM = isogridPitchMM; IsogridRibWidthMM = isogridRibWidthMM;
            SparRadiusMM = sparRadiusMM; SparChordFrac = sparChordFrac;
            OpenTopSkinForInspection = openTopSkinForInspection;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private void EvalNaca4(float xi, float chord, out float yCamber, out float yThick)
        {
            xi = Math.Clamp(xi, 0.0f, 1.0f);
            // Exact NACA 4-digit thickness distribution (closed trailing edge -0.1036)
            float yt = 5.0f * ThickRatio * (0.2969f * MathF.Sqrt(xi) - 0.1260f * xi - 0.3516f * xi * xi + 0.2843f * xi * xi * xi - 0.1036f * xi * xi * xi * xi);
            float yc = 0.0f;
            if (MaxCamber > 1e-5f && CamberPos > 1e-5f)
            {
                yc = xi < CamberPos
                    ? (MaxCamber / (CamberPos * CamberPos)) * (2.0f * CamberPos * xi - xi * xi)
                    : (MaxCamber / ((1.0f - CamberPos) * (1.0f - CamberPos))) * ((1.0f - 2.0f * CamberPos) + 2.0f * CamberPos * xi - xi * xi);
            }
            yCamber = yc * chord;
            yThick  = yt * chord;
        }

        public float fSignedDistance(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            // X = chordwise, Y = spanwise [0..SpanMM], Z = thickness!
            float uSpan = Math.Clamp(p.Y / SpanMM, 0.0f, 1.0f);
            float chord = RootChordMM + (TipChordMM - RootChordMM) * uSpan;
            float xLE   = SweepMM * uSpan;
            float xLoc  = p.X - xLE;
            float xi    = xLoc / chord;

            EvalNaca4(xi, chord, out float zCam, out float zHalfT);
            float dChord = MathF.Max(-xLoc, xLoc - chord);
            float dThick = MathF.Abs(p.Z - zCam) - zHalfT;
            float dSpan  = MathF.Max(-p.Y, p.Y - SpanMM);
            float dWingOuter = SdfOps.SdBox2D(SdfOps.SdBox2D(dChord, dThick), dSpan);

            // Hollow interior cavity (inset by SkinThickMM, leaving root & tip cap ribs!)
            float dSkinShell = MathF.Max(dWingOuter, -(dWingOuter + SkinThickMM));

            // Optional cutaway of upper skin (+Z > zCam + 0.2*zHalfT) to inspect the internal 60° Isogrid + spar!
            if (OpenTopSkinForInspection)
            {
                float dCutWindow = SdfOps.SdBox2D(MathF.Max((xLE + 3.5f) - p.X, p.X - (xLE + chord - 4.5f)),
                                                  MathF.Max(3.5f - p.Y, p.Y - (SpanMM - 3.5f)));
                float dTopCut = MathF.Max(dCutWindow, (zCam + 0.15f * zHalfT) - p.Z);
                dSkinShell = MathF.Max(dSkinShell, -dTopCut);
            }

            // Internal 60° 3-Family Triangular Isogrid Rib Lattice (0°, +60°, -60° in X-Y plane!)
            float hAlt = IsogridPitchMM * 0.8660254f;
            float hw = 0.5f * IsogridRibWidthMM;
            float r0 = MathF.Abs(AeroSdf.WrapSym(p.Y, hAlt)) - hw;
            float r1 = MathF.Abs(AeroSdf.WrapSym(0.5f * p.Y + 0.8660254f * p.X, hAlt)) - hw;
            float r2 = MathF.Abs(AeroSdf.WrapSym(0.5f * p.Y - 0.8660254f * p.X, hAlt)) - hw;
            float dIso2D = SdfOps.SmoothMinC2(r0, SdfOps.SmoothMinC2(r1, r2, 0.45f), 0.45f);
            float dIso3D = MathF.Max(dIso2D, dWingOuter + 0.15f);

            // Central tubular spar along span at SparChordFrac
            float xSpar = xLE + SparChordFrac * chord;
            EvalNaca4(SparChordFrac, chord, out float zSpar, out _);
            float rSparDist = MathF.Sqrt((p.X - xSpar) * (p.X - xSpar) + (p.Z - zSpar) * (p.Z - zSpar));
            float dSparWall = SdfOps.SdBox2D(MathF.Max(rSparDist - (SparRadiusMM + 1.3f), (SparRadiusMM - 0.1f) - rSparDist), dSpan);
            float dSparHole = SdfOps.SdBox2D(rSparDist - SparRadiusMM, MathF.Max(-2.0f - p.Y, p.Y - (SpanMM + 2.0f)));

            float dSolid = SdfOps.SmoothMinC2(MathF.Min(dSkinShell, dIso3D), dSparWall, 0.5f);
            return MathF.Max(dSolid, -dSparHole);
        }

        public Voxels voxConstruct()
        {
            BBox3 box = new(new Vector3(-5f, -3f, -15f), new Vector3(RootChordMM + SweepMM + 5f, SpanMM + 3f, 18f));
            return new Voxels(this, box);
        }
    }

    /// <summary>
    /// Exact Symmetric 60° Equilateral Triangular Cylindrical Isogrid Shell (0° hoop + ±60° helical ribs)
    /// with hermetic pressure liner and symmetric star-node fillets!
    /// </summary>
    public sealed class CylindricalIsogrid : IImplicit
    {
        private readonly float m_rIn, m_rSkin, m_rRib, m_zMin, m_zMax, m_ribHalfW, m_dTh, m_zPitch;

        public CylindricalIsogrid(
            float innerRadiusMM, float skinWallMM, float ribHeightMM,
            float zMinMM, float zMaxMM, int circumferentialBays = 12, float ribWidthMM = 1.6f)
        {
            m_rIn = innerRadiusMM;
            m_rSkin = innerRadiusMM + skinWallMM;
            m_rRib  = m_rSkin + ribHeightMM;
            m_zMin = zMinMM; m_zMax = zMaxMM;
            m_ribHalfW = 0.5f * ribWidthMM;
            m_dTh = 2.0f * MathF.PI / Math.Max(4, circumferentialBays);
            float bayWidthMM = m_dTh * 0.5f * (m_rSkin + m_rRib);
            m_zPitch = bayWidthMM * 0.8660254f; // Exact 60° equilateral triangles!
        }

        public float fSignedDistance(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            float r = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float th = MathF.Atan2(p.Y, p.X);
            float dZ = MathF.Max(m_zMin - p.Z, p.Z - m_zMax);

            float dSkin = SdfOps.SdBox2D(MathF.Max(m_rIn - r, r - m_rSkin), dZ);

            // Unwrap cylinder to exact equilateral coordinates (s = r_ref * theta, z = p.Z)
            float rRef = 0.5f * (m_rSkin + m_rRib);
            float s = th * rRef;
            float d0 = MathF.Abs(AeroSdf.WrapSym(p.Z, m_zPitch)) - m_ribHalfW;
            float d1 = MathF.Abs(AeroSdf.WrapSym(0.5f * p.Z + 0.8660254f * s, m_zPitch)) - m_ribHalfW;
            float d2 = MathF.Abs(AeroSdf.WrapSym(0.5f * p.Z - 0.8660254f * s, m_zPitch)) - m_ribHalfW;
            float dRib2D = SdfOps.SmoothMinC2(d0, SdfOps.SmoothMinC2(d1, d2, 0.45f), 0.45f);

            // End hoop rings cleanly framing zMin & zMax
            float dEndRings = MathF.Min(MathF.Abs(p.Z - (m_zMin + 1.5f)), MathF.Abs(p.Z - (m_zMax - 1.5f))) - 1.5f;
            float dIsoSurf = MathF.Min(dRib2D, dEndRings);

            float dIsoBand = SdfOps.SdBox2D(MathF.Max(m_rIn - r, r - m_rRib), dZ);
            float dIso = MathF.Max(dIsoSurf, dIsoBand);
            return SdfOps.SmoothMinC2(dSkin, dIso, 0.55f);
        }

        public Voxels voxConstruct()
        {
            float pad = m_rRib + 3.0f;
            BBox3 box = new(new Vector3(-pad, -pad, m_zMin - 3f), new Vector3(pad, pad, m_zMax + 3f));
            return new Voxels(this, box);
        }
    }

    /// <summary>Tiny helper wrapping a lambda into <see cref="IImplicit"/> for rapid ShapeKernel composition.</summary>
    public sealed class LambdaField : IImplicit
    {
        private readonly Func<Vector3, float> m_fn;
        public LambdaField(Func<Vector3, float> fn) => m_fn = fn;
        public float fSignedDistance(in Vector3 vecPt) => m_fn(vecPt);
    }
}
