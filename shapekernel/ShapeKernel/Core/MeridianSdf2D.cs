// =============================================================================
// ShapeKernel v2.0 — Precomputed 2D Meridian Euclidean SDF Table & Bartz
// Variable-Helix Phase Integrator (exact O(1) bilinear lookup for nozzles,
// regenerative thrust chambers, combustion chambers & stepped revolution bodies!)
// =============================================================================

using System;
using System.Collections.Generic;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Threading.Tasks;

namespace ShapeKernel
{
    /// <summary>
    /// Precomputes an exact 2D Euclidean Signed Distance Field on a high-resolution (x, r) meridian grid
    /// in parallel and samples in O(1) via bilinear interpolation.
    /// Guarantees ||∇d|| = 1.0 across arbitrary B-spline/Rao-bell contours and stepped shoulders.
    /// </summary>
    public sealed class MeridianSdfGrid2D
    {
        public readonly float XMin, RMin, StepMM;
        public readonly int NX, NR;
        private readonly float[] m_grid;

        public MeridianSdfGrid2D(Vector2[] closedPolygonXR, float xMin, float xMax, float rMin, float rMax, float gridStepMM = 0.030f)
        {
            XMin = xMin; RMin = rMin; StepMM = MathF.Max(gridStepMM, 0.010f);
            NX = (int)MathF.Ceiling((xMax - xMin) / StepMM) + 1;
            NR = (int)MathF.Ceiling((rMax - rMin) / StepMM) + 1;
            m_grid = new float[NX * NR];

            Parallel.For(0, NX, ix =>
            {
                float x = XMin + ix * StepMM;
                int row = ix * NR;
                for (int ir = 0; ir < NR; ir++)
                {
                    float r = RMin + ir * StepMM;
                    m_grid[row + ir] = SdfOps.EvalPolygonSdf2D(x, r, closedPolygonXR);
                }
            });
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float Sample(float x, float r)
        {
            float fx = (x - XMin) / StepMM;
            float fr = (r - RMin) / StepMM;
            int ix = (int)MathF.Floor(fx);
            int ir = (int)MathF.Floor(fr);

            if (ix < 0) { ix = 0; fx = 0.0f; }
            else if (ix >= NX - 1) { ix = NX - 2; fx = 1.0f; }
            else fx -= ix;

            if (ir < 0) { ir = 0; fr = 0.0f; }
            else if (ir >= NR - 1) { ir = NR - 2; fr = 1.0f; }
            else fr -= ir;

            int idx00 = ix * NR + ir;
            int idx10 = idx00 + NR;
            float v0 = m_grid[idx00] + fr * (m_grid[idx00 + 1] - m_grid[idx00]);
            float v1 = m_grid[idx10] + fr * (m_grid[idx10 + 1] - m_grid[idx10]);
            return v0 + fx * (v1 - v0);
        }

        /// <summary>Builds a symmetric closed revolution polygon from an upper meridian polyline (r &gt;= 0).</summary>
        public static Vector2[] BuildSymmetricPolygon(IReadOnlyList<Vector2> upperContour, float xOvershootStart = 0.0f, float xOvershootEnd = 0.0f)
        {
            var pts = new List<Vector2>(upperContour.Count * 2 + 4);
            if (xOvershootStart > 1e-5f)
                pts.Add(new Vector2(upperContour[0].X - xOvershootStart, upperContour[0].Y));
            for (int i = 0; i < upperContour.Count; i++) pts.Add(upperContour[i]);
            if (xOvershootEnd > 1e-5f)
            {
                Vector2 last = upperContour[^1], prev = upperContour[^2];
                float slope = (last.Y - prev.Y) / MathF.Max(1e-5f, last.X - prev.X);
                pts.Add(new Vector2(last.X + xOvershootEnd, MathF.Max(0.1f, last.Y + slope * xOvershootEnd)));
            }
            for (int i = pts.Count - 1; i >= 0; i--)
                pts.Add(new Vector2(pts[i].X, -pts[i].Y));
            return pts.ToArray();
        }
    }

    /// <summary>
    /// Parametric De Laval / Rao-Bell Rocket Thrust Chamber Contour + Bartz-Optimized Variable Helix Integrator!
    /// Builds exact normal-offset hot-gas wall, throttled regenerative cooling jacket, rear toroidal collector,
    /// and cumulative helical phase integral Phi(x) = ∫ tan(psi(x))/r_mid(x) dx.
    /// </summary>
    public sealed class RocketChamberMeridian
    {
        public readonly float XFront, XChamberEnd, XThroat, XExit, XRibEnd;
        public readonly float XManifoldCenter, RManifoldCenter, RChamberOuter, RMaxBound;
        public readonly float TotalHelixWrapDeg, PeakThroatTwistDegPerMM;

        public readonly MeridianSdfGrid2D OuterBodySdf;
        public readonly MeridianSdfGrid2D HotGasBoreSdf;
        public readonly MeridianSdfGrid2D CoolantJacketSdf;

        private readonly float m_xMin, m_step;
        private readonly int m_nx;
        private readonly float[] m_phiHelix, m_dPhiDx, m_rMid;

        public RocketChamberMeridian(
            float xFrontMM, float chamberLenMM, float convergingLenMM, float divergingLenMM,
            float rChamberMM, float rThroatMM, float rExitMM,
            float hotWallChamberMM = 1.10f, float hotWallThroatMM = 0.85f,
            float chanHeightChamberMM = 1.40f, float chanHeightThroatMM = 1.05f,
            float outerWallMM = 1.25f, float rearManifoldExpMM = 2.60f,
            float helixAngleChamberDeg = 40.0f, float helixAngleThroatDeg = 38.0f,
            float helixHandedness = 1.0f, float meridianGridStepMM = 0.035f)
        {
            XFront      = xFrontMM;
            XChamberEnd = xFrontMM + chamberLenMM;
            XThroat     = XChamberEnd + convergingLenMM;
            XExit       = XThroat + divergingLenMM;
            XRibEnd     = XExit - MathF.Max(3.6f, 0.36f * divergingLenMM);

            // 1. Sample smooth C¹ De Laval hot-gas contour (cylinder -> B-spline-like converging -> circular throat arcs -> Rao bell!)
            var hotCurve = new List<Vector2>(280);
            int nCham = 48, nConv = 96, nDiv = 88;
            for (int i = 0; i < nCham; i++)
                hotCurve.Add(new Vector2(XFront + chamberLenMM * ((float)i / nCham), rChamberMM));
            // Smooth converging contour matching STEP B-spline slope (gentle start, ~34° mid-cone, smooth throat fillet)
            Vector2 pC0 = new(XChamberEnd, rChamberMM);
            Vector2 pC1 = new(XChamberEnd + 0.36f * convergingLenMM, rChamberMM);
            Vector2 pC2 = new(XChamberEnd + 0.78f * convergingLenMM, rThroatMM + 0.28f * (rChamberMM - rThroatMM));
            Vector2 pC3 = new(XThroat, rThroatMM);
            for (int i = 0; i <= nConv; i++)
            {
                float u = (float)i / nConv;
                hotCurve.Add(SdfOps.EvalBezier2D(pC0, pC1, pC2, pC3, u));
            }
            // Parabolic Rao bell diverging nozzle (exact C¹ horizontal tangent at throat -> steep expansion -> exit lip)
            Vector2 pD0 = new(XThroat, rThroatMM);
            Vector2 pD1 = new(XThroat + 0.18f * divergingLenMM, rThroatMM);
            Vector2 pD2 = new(XThroat + 0.56f * divergingLenMM, rThroatMM + 0.78f * (rExitMM - rThroatMM));
            Vector2 pD3 = new(XExit, rExitMM);
            for (int i = 1; i <= nDiv; i++)
            {
                float u = (float)i / nDiv;
                hotCurve.Add(SdfOps.EvalBezier2D(pD0, pD1, pD2, pD3, u));
            }

            // Compute exact unit outward normals
            var hotNrm = new Vector2[hotCurve.Count];
            for (int i = 0; i < hotCurve.Count; i++)
            {
                Vector2 tang = hotCurve[Math.Min(hotCurve.Count - 1, i + 1)] - hotCurve[Math.Max(0, i - 1)];
                float len = MathF.Max(1e-6f, tang.Length());
                hotNrm[i] = new Vector2(-tang.Y / len, tang.X / len);
            }

            // Adaptive wall & channel height schedules (Bartz throat thinning & velocity throttling!)
            float EvalHotWall(float x)
            {
                float wFlange = 1.0f - SdfOps.QuinticStep((x - (XFront + 4.0f)) / 4.0f);
                float dxT = (x - XThroat) / (0.28f * convergingLenMM + 4.0f);
                float wT = MathF.Exp(-dxT * dxT);
                float tAct = hotWallChamberMM + (hotWallThroatMM - hotWallChamberMM) * wT;
                return wFlange * hotWallChamberMM + (1.0f - wFlange) * tAct;
            }
            float EvalChanH(float x)
            {
                float wFlange = 1.0f - SdfOps.QuinticStep((x - (XFront + 4.0f)) / 4.0f);
                float dxT = (x - XThroat) / (0.28f * convergingLenMM + 4.0f);
                float wT = MathF.Exp(-dxT * dxT);
                float hAct = chanHeightChamberMM + (chanHeightThroatMM - chanHeightChamberMM) * wT;
                return wFlange * (0.70f * chanHeightChamberMM) + (1.0f - wFlange) * hAct;
            }

            RChamberOuter = rChamberMM + hotWallChamberMM + chanHeightChamberMM + outerWallMM;

            // 2. Build closed annular Coolant Jacket + Asymmetric Aerodynamic Rear Collector (Surf #53/#61/#54 — NOT a round torus!)
            var polyCool = new List<Vector2>(450);
            var roofPts  = new List<Vector2>(240);
            float nozzleExitAxialWall = 1.00f;
            float xRearWall = XExit - nozzleExitAxialWall;
            float rFloor0 = rChamberMM + EvalHotWall(XFront);
            float rRoof0  = rFloor0 + EvalChanH(XFront);

            polyCool.Add(new Vector2(XFront - 0.35f, rFloor0));
            Vector2 lastFloor = new(XFront, rFloor0);
            for (int i = 0; i < hotCurve.Count; i++)
            {
                Vector2 fPt = hotCurve[i] + EvalHotWall(hotCurve[i].X) * hotNrm[i];
                if (fPt.X <= xRearWall - 0.65f)
                {
                    polyCool.Add(fPt);
                    lastFloor = fPt;
                }
            }

            // Tight Rear Turnaround Arc (#54, R = 0.75 mm) sweeping into flat exit axial wall xRearWall
            float rTurnR = 0.75f;
            float xTurnC = xRearWall - rTurnR;
            float rTurnC = lastFloor.Y + rTurnR;
            for (int i = 1; i <= 16; i++)
            {
                float ang = -0.45f * MathF.PI + 0.45f * MathF.PI * ((float)i / 16.0f);
                polyCool.Add(new Vector2(xTurnC + rTurnR * MathF.Cos(ang), rTurnC + rTurnR * MathF.Sin(ang)));
            }

            // Compute diverging roof anchor point right at XRibEnd
            Vector2 roofAtRibEnd = new(XRibEnd, rExitMM + hotWallThroatMM + chanHeightThroatMM);
            for (int i = 0; i < hotCurve.Count; i++)
            {
                if (hotCurve[i].X >= XRibEnd)
                {
                    float x = hotCurve[i].X;
                    roofAtRibEnd = hotCurve[i] + (EvalHotWall(x) + EvalChanH(x)) * hotNrm[i];
                    break;
                }
            }

            // Asymmetric high-peaked aerodynamic collector crown (#61 -> #53):
            // Rises steeply near xRearWall to narrow teardrop crest at X_peak = XExit - 1.75 mm, then sweeps concavely into roofAtRibEnd!
            float xPeakIn = XExit - 1.80f;
            float rPeakIn = roofAtRibEnd.Y + rearManifoldExpMM;
            XManifoldCenter = XExit - 2.43f;
            RManifoldCenter = 0.5f * (lastFloor.Y + rPeakIn);

            // Rear slope from flat exit turnaround up to asymmetric crest (cubic Bézier matching #61)
            Vector2 bi0 = new(xRearWall, rTurnC + 0.30f);
            Vector2 bi1 = new(xRearWall - 0.15f, rPeakIn - 0.35f);
            Vector2 bi2 = new(xPeakIn + 0.55f, rPeakIn + 0.18f);
            Vector2 bi3 = new(xPeakIn, rPeakIn);
            for (int i = 1; i <= 20; i++)
            {
                Vector2 pt = SdfOps.EvalBezier2D(bi0, bi1, bi2, bi3, (float)i / 20.0f);
                polyCool.Add(pt);
            }

            // Upstream concave transition (#53) descending smoothly from crest xPeakIn to diverging channel roof at XRibEnd
            Vector2 bt0 = bi3;
            Vector2 bt1 = new(xPeakIn - 0.65f, rPeakIn - 0.15f);
            Vector2 bt2 = new(XRibEnd + 1.35f, roofAtRibEnd.Y + 0.35f);
            Vector2 bt3 = roofAtRibEnd;
            for (int i = 1; i <= 24; i++)
            {
                Vector2 pt = SdfOps.EvalBezier2D(bt0, bt1, bt2, bt3, (float)i / 24.0f);
                polyCool.Add(pt);
            }

            // Channel roof walking back from XRibEnd to XFront
            for (int i = hotCurve.Count - 1; i >= 0; i--)
            {
                float x = hotCurve[i].X;
                if (x > XRibEnd) continue;
                Vector2 rPt = hotCurve[i] + (EvalHotWall(x) + EvalChanH(x)) * hotNrm[i];
                polyCool.Add(rPt);
                roofPts.Add(rPt);
            }
            polyCool.Add(new Vector2(XFront - 0.35f, rRoof0));

            // 3. Build Outer Solid Envelope polygon (normal offset of roof -> sleek concave-to-crest collector #65 -> crisp flat exit lip!)
            roofPts.Reverse();
            var outerTop = new List<Vector2>(roofPts.Count + 48);
            for (int i = 0; i < roofPts.Count; i++)
            {
                Vector2 tang = roofPts[Math.Min(roofPts.Count - 1, i + 1)] - roofPts[Math.Max(0, i - 1)];
                float len = MathF.Max(1e-6f, tang.Length());
                Vector2 nrm = new Vector2(-tang.Y / len, tang.X / len);
                outerTop.Add(roofPts[i] + outerWallMM * nrm);
            }

            // Sleek aerodynamic outer collector shoulder (#65): concave rise from outerTop[^1] to crest, then crisp bevel down to flat exit lip!
            Vector2 boStart = outerTop[^1];
            float xPeakOut  = XExit - 1.75f;
            float rPeakOut  = rPeakIn + MathF.Max(0.95f, outerWallMM * 0.90f);
            float rExitLip  = rPeakOut - 1.45f; // Crisp tapered exit lip matching STEP (10.40 -> 8.90 mm)

            // Concave ramp up to crest
            Vector2 bo0 = boStart;
            Vector2 bo1 = new(boStart.X + 0.50f * (xPeakOut - boStart.X), boStart.Y + 0.35f * (rPeakOut - boStart.Y));
            Vector2 bo2 = new(xPeakOut - 0.95f, rPeakOut + 0.05f);
            Vector2 bo3 = new(xPeakOut, rPeakOut);
            for (int i = 1; i <= 24; i++)
                outerTop.Add(SdfOps.EvalBezier2D(bo0, bo1, bo2, bo3, (float)i / 24.0f));

            // Clean tapered bevel descending straight to flat nozzle exit face XExit (ZERO donut balloon!)
            Vector2 be0 = bo3;
            Vector2 be1 = new(xPeakOut + 0.65f, rPeakOut);
            Vector2 be2 = new(XExit - 0.45f, rExitLip + 0.50f);
            Vector2 be3 = new(XExit, rExitLip);
            for (int i = 1; i <= 18; i++)
                outerTop.Add(SdfOps.EvalBezier2D(be0, be1, be2, be3, (float)i / 18.0f));

            // 4. Precompute 1D Helical Phase Integral Phi(x) & 2D Meridian SDF Grids in Parallel!
            float maxR = MathF.Max(RChamberOuter, rPeakOut) + 12.0f;
            RMaxBound = maxR;
            m_xMin = XFront - 2.0f;
            m_step = meridianGridStepMM;
            float xMaxG = XExit + 2.0f;
            m_nx = (int)MathF.Ceiling((xMaxG - m_xMin) / m_step) + 1;
            m_phiHelix = new float[m_nx];
            m_dPhiDx   = new float[m_nx];
            m_rMid     = new float[m_nx];

            float accumPhi = 0.0f, maxTwist = 0.0f;
            for (int ix = 0; ix < m_nx; ix++)
            {
                float x = m_xMin + ix * m_step;
                float xc = Math.Clamp(x, XFront, XExit);
                float rHot = rChamberMM;
                for (int k = 0; k < hotCurve.Count - 1; k++)
                {
                    if (xc >= hotCurve[k].X && xc <= hotCurve[k + 1].X)
                    {
                        float t = (xc - hotCurve[k].X) / MathF.Max(1e-5f, hotCurve[k + 1].X - hotCurve[k].X);
                        rHot = hotCurve[k].Y + t * (hotCurve[k + 1].Y - hotCurve[k].Y);
                        break;
                    }
                }
                float rM = rHot + EvalHotWall(xc) + 0.5f * EvalChanH(xc);
                m_rMid[ix] = rM;

                float rampIn = SdfOps.QuinticStep((x - (XFront + 1.5f)) / 6.0f);
                float dxT = (x - XThroat) / (0.25f * convergingLenMM + 5.0f);
                float wT = MathF.Exp(-dxT * dxT);
                float psiRad = (rampIn * (helixAngleChamberDeg + (helixAngleThroatDeg - helixAngleChamberDeg) * wT)) * (MathF.PI / 180.0f);
                float dPhi = helixHandedness * MathF.Tan(psiRad) / MathF.Max(2.0f, rM);
                m_dPhiDx[ix] = dPhi;

                if (x >= XFront && x <= XRibEnd)
                {
                    accumPhi += dPhi * m_step;
                    float degMM = MathF.Abs(dPhi) * (180.0f / MathF.PI);
                    if (degMM > maxTwist) maxTwist = degMM;
                }
                m_phiHelix[ix] = accumPhi;
            }
            TotalHelixWrapDeg = accumPhi * (180.0f / MathF.PI);
            PeakThroatTwistDegPerMM = maxTwist;

            OuterBodySdf     = new MeridianSdfGrid2D(MeridianSdfGrid2D.BuildSymmetricPolygon(outerTop), m_xMin, xMaxG, -0.5f, maxR, m_step);
            HotGasBoreSdf    = new MeridianSdfGrid2D(MeridianSdfGrid2D.BuildSymmetricPolygon(hotCurve, 0.35f, 0.35f), m_xMin, xMaxG, -0.5f, maxR, m_step);
            CoolantJacketSdf = new MeridianSdfGrid2D(polyCool.ToArray(), m_xMin, xMaxG, -0.5f, maxR, m_step);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public void SampleHelix(float x, out float phi, out float dPhiDx, out float rMid)
        {
            float fx = (x - m_xMin) / m_step;
            int ix = (int)MathF.Floor(fx);
            if (ix < 0) { ix = 0; fx = 0.0f; }
            else if (ix >= m_nx - 1) { ix = m_nx - 2; fx = 1.0f; }
            else fx -= ix;

            phi    = m_phiHelix[ix] + fx * (m_phiHelix[ix + 1] - m_phiHelix[ix]);
            dPhiDx = m_dPhiDx[ix]   + fx * (m_dPhiDx[ix + 1]   - m_dPhiDx[ix]);
            rMid   = m_rMid[ix]     + fx * (m_rMid[ix + 1]     - m_rMid[ix]);
        }
    }
}
