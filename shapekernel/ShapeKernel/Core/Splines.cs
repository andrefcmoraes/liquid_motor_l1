// =============================================================================
// ShapeKernel — Control-Point B-Splines & Tangential Hermite/Cubic Spines
// =============================================================================

using System;
using System.Collections.Generic;
using System.Numerics;

namespace ShapeKernel
{
    public interface ISpline
    {
        List<Vector3> aGetPoints(int nSamples);
        Frames oGetFrames(int nSamples, Vector3? initialXHint = null);
    }

    /// <summary>
    /// Uniform clamped B-Spline (degree 2 or 3) through 3D control points (matches LEAP 71 ControlPointSpline).
    /// </summary>
    public sealed class ControlPointSpline : ISpline
    {
        private readonly List<Vector3> m_ctrl;
        private readonly int m_degree;

        public ControlPointSpline(IEnumerable<Vector3> controlPoints, int degree = 3)
        {
            m_ctrl = new List<Vector3>(controlPoints);
            if (m_ctrl.Count < 2) throw new ArgumentException("Spline requires at least 2 control points.");
            m_degree = Math.Clamp(degree, 1, m_ctrl.Count - 1);
        }

        public Vector3 vecEvaluate(float u)
        {
            u = Math.Clamp(u, 0.0f, 1.0f);
            int n = m_ctrl.Count - 1;
            int p = m_degree;
            int m = n + p + 1;

            // Clamped uniform knot vector
            Span<float> knots = stackalloc float[m + 1];
            for (int i = 0; i <= m; i++)
            {
                if (i <= p) knots[i] = 0.0f;
                else if (i >= m - p) knots[i] = 1.0f;
                else knots[i] = (float)(i - p) / (m - 2 * p);
            }

            // Find knot span
            int span = p;
            if (u >= 1.0f) span = n;
            else
            {
                for (int i = p; i <= n; i++)
                {
                    if (u >= knots[i] && u < knots[i + 1]) { span = i; break; }
                }
            }

            // De Boor evaluation
            Span<Vector3> d = stackalloc Vector3[p + 1];
            for (int j = 0; j <= p; j++) d[j] = m_ctrl[span - p + j];
            for (int r = 1; r <= p; r++)
            {
                for (int j = p; j >= r; j--)
                {
                    float denom = knots[j + 1 + span - r] - knots[j + span - p];
                    float alpha = denom > 1e-8f ? (u - knots[j + span - p]) / denom : 0.0f;
                    d[j] = (1.0f - alpha) * d[j - 1] + alpha * d[j];
                }
            }
            return d[p];
        }

        public List<Vector3> aGetPoints(int nSamples)
        {
            nSamples = Math.Max(2, nSamples);
            var pts = new List<Vector3>(nSamples);
            for (int i = 0; i < nSamples; i++)
                pts.Add(vecEvaluate((float)i / (nSamples - 1)));
            return pts;
        }

        public Frames oGetFrames(int nSamples, Vector3? initialXHint = null)
            => new Frames(aGetPoints(nSamples), initialXHint);
    }

    /// <summary>
    /// Smooth C¹ tangential cubic Bezier connector between two oriented frames/ports
    /// (ideal for connecting rocket manifolds, injectors, valves &amp; feed pipes!).
    /// </summary>
    public sealed class TangentialSpline : ISpline
    {
        private readonly Vector3 m_p0, m_p1, m_p2, m_p3;

        public TangentialSpline(
            Vector3 startPos, Vector3 startDir, float startTangentLenMM,
            Vector3 endPos,   Vector3 endDir,   float endTangentLenMM)
        {
            m_p0 = startPos;
            m_p1 = startPos + Vector3.Normalize(startDir) * startTangentLenMM;
            m_p2 = endPos   - Vector3.Normalize(endDir)   * endTangentLenMM;
            m_p3 = endPos;
        }

        public TangentialSpline(LocalFrame startFrame, float startTangentLenMM, LocalFrame endFrame, float endTangentLenMM)
            : this(startFrame.vecPosition, startFrame.vecLocalZ, startTangentLenMM,
                   endFrame.vecPosition,   endFrame.vecLocalZ,   endTangentLenMM) { }

        public Vector3 vecEvaluate(float t)
        {
            t = Math.Clamp(t, 0.0f, 1.0f);
            float mt = 1.0f - t;
            return (mt * mt * mt) * m_p0
                 + (3.0f * mt * mt * t) * m_p1
                 + (3.0f * mt * t * t) * m_p2
                 + (t * t * t) * m_p3;
        }

        public List<Vector3> aGetPoints(int nSamples)
        {
            nSamples = Math.Max(2, nSamples);
            var pts = new List<Vector3>(nSamples);
            for (int i = 0; i < nSamples; i++)
                pts.Add(vecEvaluate((float)i / (nSamples - 1)));
            return pts;
        }

        public Frames oGetFrames(int nSamples, Vector3? initialXHint = null)
            => new Frames(aGetPoints(nSamples), initialXHint);
    }
}
