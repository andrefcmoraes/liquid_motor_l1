// =============================================================================
// ShapeKernel — Aerospace L-PBF Feature Builders:
//   - BaseFlange          (Bolted circular/scalloped aerospace mounting flanges)
//   - BaseBspPort         (ISO 228-1 G 1/8" .. G 1" boss + bore + 45° teardrop)
//   - BaseIsogridShell    (Exact O(1) Geodesic Spherical Isogrid)
//   - BaseCoolingJacket   (Helical regenerative cooling channels on any contour!)
//   (See LatticesAndOrthogrids.cs for Orthogrids & full Sheet/Skeletal TPMS!)
// =============================================================================

using System;
using System.Numerics;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Aerospace bolted flange with automatic N× bolt holes on BCD + optional scalloped weight-relief pockets.
    /// </summary>
    public sealed class BaseFlange
    {
        private readonly LocalFrame m_frame;
        private readonly float m_innerR, m_outerR, m_thick, m_bcdR, m_boltHoleR;
        private readonly int m_nBolts;
        private readonly float m_startAngleRad;
        private readonly float m_scallopDepthMM;

        public BaseFlange(
            LocalFrame frame,
            float innerRadiusMM, float outerRadiusMM, float thicknessMM,
            int nBolts, float bcdRadiusMM, float boltHoleRadiusMM,
            float startAngleDeg = 0.0f, float scallopDepthMM = 0.0f)
        {
            m_frame = frame;
            m_innerR = innerRadiusMM; m_outerR = outerRadiusMM; m_thick = thicknessMM;
            m_nBolts = Math.Max(0, nBolts); m_bcdR = bcdRadiusMM; m_boltHoleR = boltHoleRadiusMM;
            m_startAngleRad = startAngleDeg * (MathF.PI / 180.0f);
            m_scallopDepthMM = scallopDepthMM;
        }

        public Voxels voxConstruct()
        {
            SurfaceModulation outerMod = m_scallopDepthMM > 0.01f && m_nBolts > 0
                ? new SurfaceModulation((phi, _) =>
                {
                    float period = 2.0f * MathF.PI / m_nBolts;
                    float rel = AeroSdf.WrapSym(phi - m_startAngleRad - 0.5f * period, period);
                    float drop = m_scallopDepthMM * MathF.Exp(-MathF.Pow(rel / (0.23f * period), 2.0f));
                    return m_outerR - drop;
                })
                : new SurfaceModulation(m_outerR);

            var pipe = new BasePipe(m_frame, m_thick, m_innerR, m_outerR)
                .SetRadius(m_innerR, outerMod)
                .SetResolution(160, 8);
            Voxels vFlange = pipe.voxConstruct();

            if (m_nBolts > 0 && m_boltHoleR > 0.1f)
            {
                for (int k = 0; k < m_nBolts; k++)
                {
                    float ang = m_startAngleRad + k * (2.0f * MathF.PI / m_nBolts);
                    LocalFrame fHole = new LocalFrame(
                        m_frame.vecPolarToWorld(m_bcdR, ang, -2.0f),
                        m_frame.vecLocalZ, m_frame.vecLocalX);
                    using var vHole = new BaseCylinder(fHole, m_thick + 4.0f, m_boltHoleR).SetResolution(36, 4).voxConstruct();
                    vFlange -= vHole;
                }
            }
            return vFlange;
        }
    }

    /// <summary>
    /// ISO 228-1 Parallel BSP (G-series) Port Builder: creates matched solid boss (flat Dowty seal face + chamfer)
    /// and internal bore void (tap-drill + lead-in chamfer + throat).
    /// </summary>
    public sealed class BaseBspPort
    {
        private readonly LocalFrame m_faceFrame; // Origin ON flat seal face; +Z points OUTWARD from part!
        private readonly BspPortSpec m_spec;
        private readonly float m_bossEmbedMM;
        private readonly float m_throatDepthMM;

        public BaseBspPort(LocalFrame outerSealFaceFrame, BspPortSpec spec, float bossEmbedLengthMM = 24.0f, float totalThroatDepthMM = 32.0f)
        {
            m_faceFrame = outerSealFaceFrame;
            m_spec = spec;
            m_bossEmbedMM = bossEmbedLengthMM;
            m_throatDepthMM = totalThroatDepthMM;
        }

        public Voxels voxConstructBoss()
        {
            // Cylinder extending from -m_bossEmbedMM up to 0 (flat seal face) with 0.8 mm outer 45° chamfer
            LocalFrame start = m_faceFrame.oTranslateLocal(0, 0, -m_bossEmbedMM);
            float r = m_spec.BossOuterRadiusMM;
            float uCh = Math.Clamp(1.0f - 0.8f / m_bossEmbedMM, 0.85f, 0.99f);
            var mod = LineModulation.PiecewiseLinear((0.0f, r), (uCh, r), (1.0f, r - 0.8f));
            return new BaseCylinder(start, m_bossEmbedMM, r).SetRadius(mod).SetResolution(72, 16).voxConstruct();
        }

        public Voxels voxConstructBoreVoid()
        {
            float thrStart = -m_throatDepthMM;
            float tapStart = -m_spec.ThreadDepthMM;
            float over = 4.0f;
            float totalLen = m_throatDepthMM + over;
            LocalFrame start = m_faceFrame.oTranslateLocal(0, 0, thrStart);

            float uTap = (tapStart - thrStart) / totalLen;
            float uCh0 = (0.0f - m_spec.LeadInChamferMM - thrStart) / totalLen;
            float uFace = (0.0f - thrStart) / totalLen;

            var mod = LineModulation.PiecewiseLinear(
                (0.0f, m_spec.RecommendedThroatRadiusMM),
                (Math.Max(0.01f, uTap - 0.01f), m_spec.RecommendedThroatRadiusMM),
                (uTap, m_spec.TapDrillRadiusMM),
                (uCh0, m_spec.TapDrillRadiusMM),
                (uFace, m_spec.TapDrillRadiusMM + m_spec.LeadInChamferMM),
                (1.0f, m_spec.TapDrillRadiusMM + m_spec.LeadInChamferMM));
            return new BaseCylinder(start, totalLen, m_spec.TapDrillRadiusMM).SetRadius(mod).SetResolution(72, 24).voxConstruct();
        }
    }

    /// <summary>
    /// Exact O(1) Geodesic Spherical Isogrid Shell (with self-supporting 45° north polar ogive + hermetic skin!).
    /// </summary>
    public sealed class BaseSphericalIsogrid
    {
        private readonly LocalFrame m_frame;
        private readonly float m_rIn, m_wall, m_ribH, m_ribHalfW, m_zMin, m_zMax;
        private readonly int m_freq;

        public BaseSphericalIsogrid(
            LocalFrame frame,
            float innerRadiusMM, float wallThickMM,
            float ribHeightMM, float ribWidthMM,
            int frequency = 4, float ribZMinMM = -1e5f, float ribZMaxMM = 1e5f)
        {
            m_frame = frame; m_rIn = innerRadiusMM; m_wall = wallThickMM;
            m_ribH = ribHeightMM; m_ribHalfW = 0.5f * ribWidthMM;
            m_freq = frequency; m_zMin = ribZMinMM; m_zMax = ribZMaxMM;
        }

        private sealed class IsoField : IImplicit
        {
            private readonly LocalFrame m_f;
            private readonly float m_rSkin, m_rRib, m_ribH, m_hw, m_zMin, m_zMax;
            private readonly GeodesicIsogrid m_iso;

            public IsoField(LocalFrame f, float rSkin, float rRib, float hw, int freq, float zMin, float zMax)
            {
                m_f = f; m_rSkin = rSkin; m_rRib = rRib; m_ribH = rRib - rSkin; m_hw = hw;
                m_zMin = zMin; m_zMax = zMax;
                m_iso = new GeodesicIsogrid(freq, 0.5f * (rSkin + rRib));
            }

            public float fSignedDistance(in Vector3 pRaw)
            {
                Vector3 p = m_f.vecToLocal(AeroSdf.PhaseShift(pRaw));
                float r3D = p.Length();
                float dSkin = AeroSdf.SdSelfSupportingSphere(p, m_rSkin);
                if (r3D > m_rSkin - 3.0f && r3D < m_rRib + 4.5f && p.Z > m_zMin - 5.0f && p.Z < m_zMax + 5.0f)
                {
                    Vector3 uDir = p / MathF.Max(r3D, 1e-5f);
                    float h = Math.Clamp(r3D - m_rSkin, 0.0f, m_ribH);
                    float dIsoSurf = m_iso.EvalRibSurfaceDistance(uDir, m_hw + 0.08f - 0.06f * h, 0.50f);
                    float dIsoOut  = AeroSdf.SdSelfSupportingSphere(p, m_rRib);
                    float dBand    = MathF.Max(m_zMin - p.Z, p.Z - m_zMax);
                    float dIso     = MathF.Max(MathF.Max(dIsoSurf, dIsoOut), dBand);
                    return AeroSdf.SmoothMin(dSkin, dIso, 0.65f);
                }
                return dSkin;
            }
        }

        public Voxels voxConstructOuter()
        {
            float rSkin = m_rIn + m_wall;
            float rRib  = rSkin + m_ribH;
            float pad = rRib * 1.48f + 4.0f;
            BBox3 box = new BBox3(m_frame.vecPosition - new Vector3(pad), m_frame.vecPosition + new Vector3(pad));
            return new Voxels(new IsoField(m_frame, rSkin, rRib, m_ribHalfW, m_freq, m_zMin, m_zMax), box);
        }

        public Voxels voxConstructHollowShell()
        {
            using var vOuter = voxConstructOuter();
            using var vInner = new BaseOgiveSphere(m_frame, m_rIn).voxConstruct();
            return vOuter - vInner;
        }
    }

    /// <summary>
    /// Helical Regenerative Cooling Channel Builder around any modulated rocket chamber/nozzle contour R_in(u)!
    /// </summary>
    public sealed class BaseCoolingJacket
    {
        private readonly Frames m_frames;
        private readonly LineModulation m_innerContour;
        private readonly float m_innerWallMM, m_channelHeightMM, m_channelWidthRatio, m_twistTurns;
        private readonly int m_nChannels;

        public BaseCoolingJacket(
            Frames chamberFrames,
            LineModulation innerChamberRadius,
            int nChannels = 24,
            float innerLinerWallMM = 1.4f,
            float channelHeightMM = 2.4f,
            float channelWidthRatio = 0.55f,
            float twistTurns = 0.45f)
        {
            m_frames = chamberFrames;
            m_innerContour = innerChamberRadius;
            m_nChannels = Math.Max(4, nChannels);
            m_innerWallMM = innerLinerWallMM;
            m_channelHeightMM = channelHeightMM;
            m_channelWidthRatio = Math.Clamp(channelWidthRatio, 0.2f, 0.8f);
            m_twistTurns = twistTurns;
        }

        public Voxels voxConstructChannelVoids(float uStart = 0.08f, float uEnd = 0.92f)
        {
            // Sub-frame span for cooling channels (kept cleanly inside top/bottom manifolds)
            var pts = new Vector3[64];
            for (int i = 0; i < 64; i++)
            {
                float u = uStart + (uEnd - uStart) * ((float)i / 63.0f);
                pts[i] = m_frames.vecGetSpinePoint(u);
            }
            var subFrames = new Frames(pts, m_frames.First.vecLocalX);

            var rIn  = new SurfaceModulation((_, uLoc) => m_innerContour.fGetModulation(uStart + (uEnd - uStart) * uLoc) + m_innerWallMM);
            var rOut = new SurfaceModulation((_, uLoc) => m_innerContour.fGetModulation(uStart + (uEnd - uStart) * uLoc) + m_innerWallMM + m_channelHeightMM);
            float spanPhi = (2.0f * MathF.PI / m_nChannels) * m_channelWidthRatio;

            Voxels vAll = new Voxels();
            for (int k = 0; k < m_nChannels; k++)
            {
                float phi0 = k * (2.0f * MathF.PI / m_nChannels);
                var phiMid = new LineModulation(uLoc => phi0 + m_twistTurns * 2.0f * MathF.PI * uLoc);
                var seg = new BasePipeSegment(subFrames, rIn, rOut, phiMid, spanPhi).SetResolution(6, 72);
                using var vCh = seg.voxConstruct();
                vAll += vCh;
            }
            return vAll;
        }
    }
}
