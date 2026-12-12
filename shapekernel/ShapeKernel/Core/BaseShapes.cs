// =============================================================================
// ShapeKernel — Core Parametric Base Shapes (Cylinder, Pipe, PipeSegment, Box,
// Sphere, Self-Supporting 45° OgiveSphere, Torus, and Spline Lattice)
// Every shape constructs clean watertight Mesh & Voxels directly via PicoGK!
// =============================================================================

using System;
using System.Collections.Generic;
using System.Numerics;
using PicoGK;

namespace ShapeKernel
{
    public abstract class BaseShape
    {
        public abstract Mesh mshConstruct();
        public virtual Voxels voxConstruct()
        {
            using var msh = mshConstruct();
            return new Voxels(msh);
        }
    }

    /// <summary>
    /// Modulated solid cylinder swept along any <see cref="LocalFrame"/> or curved <see cref="Frames"/> spine.
    /// </summary>
    public class BaseCylinder : BaseShape
    {
        protected Frames m_frames;
        protected SurfaceModulation m_radius;
        protected int m_nRadialSteps = 128;
        protected int m_nLengthSteps = 64;

        public BaseCylinder(LocalFrame frame, float lengthMM, float radiusMM = 10.0f)
        {
            m_frames = new Frames(lengthMM, frame, 64);
            m_radius = radiusMM;
        }

        public BaseCylinder(Frames frames, float radiusMM = 10.0f)
        {
            m_frames = frames;
            m_radius = radiusMM;
        }

        public BaseCylinder SetRadius(SurfaceModulation mod) { m_radius = mod; return this; }
        public BaseCylinder SetResolution(int radialSteps, int lengthSteps) { m_nRadialSteps = Math.Max(8, radialSteps); m_nLengthSteps = Math.Max(2, lengthSteps); return this; }

        public override Mesh mshConstruct()
        {
            var msh = new Mesh();
            int nPhi = m_nRadialSteps;
            int nL   = m_nLengthSteps;
            int[,] ring = new int[nL, nPhi];

            for (int iz = 0; iz < nL; iz++)
            {
                float u = (float)iz / (nL - 1);
                LocalFrame f = m_frames.oGetFrameAt(u);
                for (int ip = 0; ip < nPhi; ip++)
                {
                    float phi = (2.0f * MathF.PI * ip) / nPhi;
                    float r = MathF.Max(m_radius.fGetModulation(phi, u), 0.01f);
                    Vector3 v = f.vecPolarToWorld(r, phi);
                    ring[iz, ip] = msh.nAddVertex(in v);
                }
            }

            // Outer lateral wall
            for (int iz = 0; iz < nL - 1; iz++)
            {
                for (int ip = 0; ip < nPhi; ip++)
                {
                    int ipN = (ip + 1) % nPhi;
                    msh.AddQuad(ring[iz, ip], ring[iz, ipN], ring[iz + 1, ipN], ring[iz + 1, ip]);
                }
            }

            // Bottom & top center caps (watertight closed manifold!)
            Vector3 cBot = m_frames.oGetFrameAt(0.0f).vecPosition;
            Vector3 cTop = m_frames.oGetFrameAt(1.0f).vecPosition;
            int iBot = msh.nAddVertex(in cBot);
            int iTop = msh.nAddVertex(in cTop);
            for (int ip = 0; ip < nPhi; ip++)
            {
                int ipN = (ip + 1) % nPhi;
                msh.nAddTriangle(iBot, ring[0, ipN], ring[0, ip]);
                msh.nAddTriangle(iTop, ring[nL - 1, ip], ring[nL - 1, ipN]);
            }
            return msh;
        }
    }

    /// <summary>
    /// Hollow modulated pipe with independent inner &amp; outer <see cref="SurfaceModulation"/> along any straight
    /// or 3D curved <see cref="Frames"/> spine (rocket nozzles, thrust chambers, curved propellant manifolds!).
    /// </summary>
    public class BasePipe : BaseShape
    {
        protected Frames m_frames;
        protected SurfaceModulation m_innerRadius;
        protected SurfaceModulation m_outerRadius;
        protected int m_nRadialSteps = 128;
        protected int m_nLengthSteps = 96;

        public BasePipe(LocalFrame frame, float lengthMM, float innerRadiusMM = 10.0f, float outerRadiusMM = 15.0f)
        {
            m_frames = new Frames(lengthMM, frame, 64);
            m_innerRadius = innerRadiusMM;
            m_outerRadius = outerRadiusMM;
        }

        public BasePipe(Frames frames, float innerRadiusMM = 10.0f, float outerRadiusMM = 15.0f)
        {
            m_frames = frames;
            m_innerRadius = innerRadiusMM;
            m_outerRadius = outerRadiusMM;
        }

        public BasePipe SetRadius(SurfaceModulation inner, SurfaceModulation outer)
        {
            m_innerRadius = inner;
            m_outerRadius = outer;
            return this;
        }

        public BasePipe SetResolution(int radialSteps, int lengthSteps)
        {
            m_nRadialSteps = Math.Max(8, radialSteps);
            m_nLengthSteps = Math.Max(2, lengthSteps);
            return this;
        }

        public override Mesh mshConstruct()
        {
            var msh = new Mesh();
            int nPhi = m_nRadialSteps;
            int nL   = m_nLengthSteps;
            int[,] rIn  = new int[nL, nPhi];
            int[,] rOut = new int[nL, nPhi];

            for (int iz = 0; iz < nL; iz++)
            {
                float u = (float)iz / (nL - 1);
                LocalFrame f = m_frames.oGetFrameAt(u);
                for (int ip = 0; ip < nPhi; ip++)
                {
                    float phi = (2.0f * MathF.PI * ip) / nPhi;
                    float ri = MathF.Max(m_innerRadius.fGetModulation(phi, u), 0.05f);
                    float ro = MathF.Max(m_outerRadius.fGetModulation(phi, u), ri + 0.05f);
                    Vector3 vi = f.vecPolarToWorld(ri, phi);
                    Vector3 vo = f.vecPolarToWorld(ro, phi);
                    rIn[iz, ip]  = msh.nAddVertex(in vi);
                    rOut[iz, ip] = msh.nAddVertex(in vo);
                }
            }

            for (int iz = 0; iz < nL - 1; iz++)
            {
                for (int ip = 0; ip < nPhi; ip++)
                {
                    int ipN = (ip + 1) % nPhi;
                    // Outer surface (outward normal)
                    msh.AddQuad(rOut[iz, ip], rOut[iz, ipN], rOut[iz + 1, ipN], rOut[iz + 1, ip]);
                    // Inner surface (inward normal toward centerline)
                    msh.AddQuad(rIn[iz, ipN], rIn[iz, ip], rIn[iz + 1, ip], rIn[iz + 1, ipN]);
                }
            }

            // Annular start & end caps
            for (int ip = 0; ip < nPhi; ip++)
            {
                int ipN = (ip + 1) % nPhi;
                msh.AddQuad(rIn[0, ip], rIn[0, ipN], rOut[0, ipN], rOut[0, ip]);
                msh.AddQuad(rOut[nL - 1, ip], rOut[nL - 1, ipN], rIn[nL - 1, ipN], rIn[nL - 1, ip]);
            }
            return msh;
        }
    }

    /// <summary>
    /// Angular sector of a modulated pipe (phiMid(u) ± 0.5*phiSpan(u)) — ideal for helical cooling channels,
    /// split baffles, and bayonet lugs!
    /// </summary>
    public class BasePipeSegment : BaseShape
    {
        private readonly Frames m_frames;
        private SurfaceModulation m_innerRadius;
        private SurfaceModulation m_outerRadius;
        private LineModulation m_phiMid;
        private LineModulation m_phiSpan;
        private int m_nPhiSteps = 12;
        private int m_nLSteps   = 96;

        public BasePipeSegment(
            Frames frames,
            SurfaceModulation innerRadius, SurfaceModulation outerRadius,
            LineModulation phiMidRad, LineModulation phiSpanRad)
        {
            m_frames = frames;
            m_innerRadius = innerRadius;
            m_outerRadius = outerRadius;
            m_phiMid = phiMidRad;
            m_phiSpan = phiSpanRad;
        }

        public BasePipeSegment SetResolution(int phiSteps, int lengthSteps)
        {
            m_nPhiSteps = Math.Max(2, phiSteps);
            m_nLSteps = Math.Max(2, lengthSteps);
            return this;
        }

        public override Mesh mshConstruct()
        {
            var msh = new Mesh();
            int nP = m_nPhiSteps;
            int nL = m_nLSteps;
            int[,] rIn  = new int[nL, nP];
            int[,] rOut = new int[nL, nP];

            for (int iz = 0; iz < nL; iz++)
            {
                float u = (float)iz / (nL - 1);
                LocalFrame f = m_frames.oGetFrameAt(u);
                float pMid = m_phiMid.fGetModulation(u);
                float pHalf = 0.5f * MathF.Max(m_phiSpan.fGetModulation(u), 0.01f);
                for (int ip = 0; ip < nP; ip++)
                {
                    float frac = (float)ip / (nP - 1);
                    float phi = (pMid - pHalf) + 2.0f * pHalf * frac;
                    float ri = MathF.Max(m_innerRadius.fGetModulation(phi, u), 0.05f);
                    float ro = MathF.Max(m_outerRadius.fGetModulation(phi, u), ri + 0.05f);
                    Vector3 vi = f.vecPolarToWorld(ri, phi);
                    Vector3 vo = f.vecPolarToWorld(ro, phi);
                    rIn[iz, ip]  = msh.nAddVertex(in vi);
                    rOut[iz, ip] = msh.nAddVertex(in vo);
                }
            }

            for (int iz = 0; iz < nL - 1; iz++)
            {
                for (int ip = 0; ip < nP - 1; ip++)
                {
                    msh.AddQuad(rOut[iz, ip], rOut[iz, ip + 1], rOut[iz + 1, ip + 1], rOut[iz + 1, ip]);
                    msh.AddQuad(rIn[iz, ip + 1], rIn[iz, ip], rIn[iz + 1, ip], rIn[iz + 1, ip + 1]);
                }
                // Two radial side walls (at ip=0 and ip=nP-1)
                msh.AddQuad(rIn[iz, 0], rOut[iz, 0], rOut[iz + 1, 0], rIn[iz + 1, 0]);
                msh.AddQuad(rOut[iz, nP - 1], rIn[iz, nP - 1], rIn[iz + 1, nP - 1], rOut[iz + 1, nP - 1]);
            }

            // Start & end caps
            for (int ip = 0; ip < nP - 1; ip++)
            {
                msh.AddQuad(rIn[0, ip], rIn[0, ip + 1], rOut[0, ip + 1], rOut[0, ip]);
                msh.AddQuad(rOut[nL - 1, ip], rOut[nL - 1, ip + 1], rIn[nL - 1, ip + 1], rIn[nL - 1, ip]);
            }
            return msh;
        }
    }

    /// <summary>Modulated rectangular prism / beam swept along any <see cref="LocalFrame"/> or <see cref="Frames"/>.</summary>
    public class BaseBox : BaseShape
    {
        private readonly Frames m_frames;
        private LineModulation m_widthX;
        private LineModulation m_depthY;
        private int m_nLSteps = 32;

        public BaseBox(LocalFrame frame, float lengthMM, float widthXMM, float depthYMM)
        {
            m_frames = new Frames(lengthMM, frame, 32);
            m_widthX = widthXMM;
            m_depthY = depthYMM;
        }

        public BaseBox(Frames frames, LineModulation widthXMM, LineModulation depthYMM, int lengthSteps = 48)
        {
            m_frames = frames;
            m_widthX = widthXMM;
            m_depthY = depthYMM;
            m_nLSteps = Math.Max(2, lengthSteps);
        }

        public BaseBox SetWidthDepth(LineModulation wX, LineModulation dY) { m_widthX = wX; m_depthY = dY; return this; }

        public override Mesh mshConstruct()
        {
            var msh = new Mesh();
            int nL = m_nLSteps;
            int[,] v = new int[nL, 4];
            for (int iz = 0; iz < nL; iz++)
            {
                float u = (float)iz / (nL - 1);
                LocalFrame f = m_frames.oGetFrameAt(u);
                float hx = 0.5f * MathF.Max(m_widthX.fGetModulation(u), 0.05f);
                float hy = 0.5f * MathF.Max(m_depthY.fGetModulation(u), 0.05f);
                Vector3 p0 = f.vecToWorld(-hx, -hy, 0), p1 = f.vecToWorld(+hx, -hy, 0);
                Vector3 p2 = f.vecToWorld(+hx, +hy, 0), p3 = f.vecToWorld(-hx, +hy, 0);
                v[iz, 0] = msh.nAddVertex(in p0); v[iz, 1] = msh.nAddVertex(in p1);
                v[iz, 2] = msh.nAddVertex(in p2); v[iz, 3] = msh.nAddVertex(in p3);
            }
            for (int iz = 0; iz < nL - 1; iz++)
            {
                for (int c = 0; c < 4; c++)
                {
                    int cn = (c + 1) % 4;
                    msh.AddQuad(v[iz, c], v[iz, cn], v[iz + 1, cn], v[iz + 1, c]);
                }
            }
            msh.AddQuad(v[0, 3], v[0, 2], v[0, 1], v[0, 0]);
            msh.AddQuad(v[nL - 1, 0], v[nL - 1, 1], v[nL - 1, 2], v[nL - 1, 3]);
            return msh;
        }
    }

    /// <summary>Exact torus / annular ring around a <see cref="LocalFrame"/> Z-axis (manifolds, girth thrust rings).</summary>
    public class BaseTorus : BaseShape
    {
        private readonly LocalFrame m_frame;
        private readonly float m_majorR;
        private SurfaceModulation m_minorR;
        private int m_nMajor = 128;
        private int m_nMinor = 48;

        public BaseTorus(LocalFrame frame, float majorRadiusMM, float minorRadiusMM)
        {
            m_frame = frame; m_majorR = majorRadiusMM; m_minorR = minorRadiusMM;
        }

        public BaseTorus SetMinorRadius(SurfaceModulation mod) { m_minorR = mod; return this; }
        public BaseTorus SetResolution(int nMajor, int nMinor) { m_nMajor = Math.Max(12, nMajor); m_nMinor = Math.Max(8, nMinor); return this; }

        public override Mesh mshConstruct()
        {
            var msh = new Mesh();
            int[,] grid = new int[m_nMajor, m_nMinor];
            for (int i = 0; i < m_nMajor; i++)
            {
                float th = (2.0f * MathF.PI * i) / m_nMajor;
                float u = (float)i / m_nMajor;
                float cT = MathF.Cos(th), sT = MathF.Sin(th);
                for (int j = 0; j < m_nMinor; j++)
                {
                    float ph = (2.0f * MathF.PI * j) / m_nMinor;
                    float rMin = MathF.Max(m_minorR.fGetModulation(ph, u), 0.05f);
                    float r = m_majorR + rMin * MathF.Cos(ph);
                    float z = rMin * MathF.Sin(ph);
                    Vector3 p = m_frame.vecToWorld(r * cT, r * sT, z);
                    grid[i, j] = msh.nAddVertex(in p);
                }
            }
            for (int i = 0; i < m_nMajor; i++)
            {
                int iN = (i + 1) % m_nMajor;
                for (int j = 0; j < m_nMinor; j++)
                {
                    int jN = (j + 1) % m_nMinor;
                    msh.AddQuad(grid[i, j], grid[iN, j], grid[iN, jN], grid[i, jN]);
                }
            }
            return msh;
        }
    }

    /// <summary>
    /// Self-supporting 45° North-Polar Ogive-Sphere (exact SDF via PicoGK.Aero) — 100% support-free L-PBF pressure vessel!
    /// </summary>
    public class BaseOgiveSphere : BaseShape
    {
        private readonly LocalFrame m_frame;
        private readonly float m_radius;

        public BaseOgiveSphere(LocalFrame frame, float radiusMM)
        {
            m_frame = frame; m_radius = radiusMM;
        }

        private sealed class OgiveField : IImplicit
        {
            private readonly LocalFrame m_f;
            private readonly float m_r;
            public OgiveField(LocalFrame f, float r) { m_f = f; m_r = r; }
            public float fSignedDistance(in Vector3 pRaw)
                => AeroSdf.SdSelfSupportingSphere(m_f.vecToLocal(AeroSdf.PhaseShift(pRaw)), m_r);
        }

        public override Voxels voxConstruct()
        {
            float pad = m_radius * 1.48f + 4.0f;
            BBox3 box = new BBox3(m_frame.vecPosition - new Vector3(pad), m_frame.vecPosition + new Vector3(pad));
            return new Voxels(new OgiveField(m_frame, m_radius), box);
        }

        public override Mesh mshConstruct()
        {
            using var vox = voxConstruct();
            return new Mesh(vox);
        }
    }

    /// <summary>
    /// Modular beam lattice builder wrapping PicoGK.Lattice with spline sweeps &amp; Wolff's Law cortical arches.
    /// </summary>
    public class BaseLattice
    {
        private readonly Lattice m_lat = new();

        public BaseLattice AddBeam(Vector3 a, Vector3 b, float rA, float rB, bool roundCap = true)
        {
            m_lat.AddBeam(a, rA, b, rB, roundCap);
            return this;
        }

        public BaseLattice AddSpline(ISpline spline, LineModulation radiusMM, int segments = 24, bool roundCap = true)
        {
            var pts = spline.aGetPoints(segments + 1);
            for (int i = 0; i < segments; i++)
            {
                float u0 = (float)i / segments;
                float u1 = (float)(i + 1) / segments;
                m_lat.AddBeam(pts[i], radiusMM.fGetModulation(u0), pts[i + 1], radiusMM.fGetModulation(u1), roundCap);
            }
            return this;
        }

        public BaseLattice AddCorticalArch(Vector3 a, Vector3 ctrl, Vector3 b, float rA, float rWaist, float rB, int segments = 12)
        {
            Vector3 Pos(float t) { float mt = 1f - t; return mt * mt * a + 2f * mt * t * ctrl + t * t * b; }
            float Rad(float t) { float s = MathF.Sin(MathF.PI * t); return (rA + (rB - rA) * t) * (1f - s * s) + rWaist * (s * s); }
            Vector3 p0 = Pos(0); float r0 = Rad(0);
            for (int i = 1; i <= segments; i++)
            {
                float t = (float)i / segments;
                Vector3 p1 = Pos(t); float r1 = Rad(t);
                m_lat.AddBeam(p0, r0, p1, r1, true);
                p0 = p1; r0 = r1;
            }
            return this;
        }

        public Voxels voxConstruct() => new Voxels(m_lat);
    }
}
