// =============================================================================
// ShapeKernel — Local Coordinate Frames & Rotation-Minimizing Bishop Frames
// =============================================================================

using System;
using System.Collections.Generic;
using System.Numerics;

namespace ShapeKernel
{
    /// <summary>
    /// Orthonormal 3D right-handed coordinate frame (Position + Local X, Y, Z axes).
    /// </summary>
    public readonly struct LocalFrame
    {
        public readonly Vector3 vecPosition;
        public readonly Vector3 vecLocalX;
        public readonly Vector3 vecLocalY;
        public readonly Vector3 vecLocalZ;

        public static readonly LocalFrame World = new(Vector3.Zero, Vector3.UnitZ, Vector3.UnitX);

        public LocalFrame(Vector3 position) : this(position, Vector3.UnitZ, Vector3.UnitX) { }

        public LocalFrame(Vector3 position, Vector3 localZ)
        {
            vecPosition = position;
            vecLocalZ = Vector3.Normalize(localZ.LengthSquared() > 1e-12f ? localZ : Vector3.UnitZ);
            Vector3 refAxis = MathF.Abs(Vector3.Dot(vecLocalZ, Vector3.UnitX)) < 0.9f ? Vector3.UnitX : Vector3.UnitY;
            vecLocalY = Vector3.Normalize(Vector3.Cross(vecLocalZ, refAxis));
            vecLocalX = Vector3.Normalize(Vector3.Cross(vecLocalY, vecLocalZ));
        }

        public LocalFrame(Vector3 position, Vector3 localZ, Vector3 localXHint)
        {
            vecPosition = position;
            vecLocalZ = Vector3.Normalize(localZ.LengthSquared() > 1e-12f ? localZ : Vector3.UnitZ);
            Vector3 projX = localXHint - Vector3.Dot(localXHint, vecLocalZ) * vecLocalZ;
            if (projX.LengthSquared() < 1e-10f)
            {
                Vector3 refAxis = MathF.Abs(Vector3.Dot(vecLocalZ, Vector3.UnitX)) < 0.9f ? Vector3.UnitX : Vector3.UnitY;
                projX = refAxis - Vector3.Dot(refAxis, vecLocalZ) * vecLocalZ;
            }
            vecLocalX = Vector3.Normalize(projX);
            vecLocalY = Vector3.Normalize(Vector3.Cross(vecLocalZ, vecLocalX));
        }

        public Vector3 vecToWorld(in Vector3 local)
            => vecPosition + local.X * vecLocalX + local.Y * vecLocalY + local.Z * vecLocalZ;

        public Vector3 vecToWorld(float x, float y, float z)
            => vecPosition + x * vecLocalX + y * vecLocalY + z * vecLocalZ;

        public Vector3 vecToLocal(in Vector3 world)
        {
            Vector3 d = world - vecPosition;
            return new Vector3(Vector3.Dot(d, vecLocalX), Vector3.Dot(d, vecLocalY), Vector3.Dot(d, vecLocalZ));
        }

        public Vector3 vecPolarToWorld(float radius, float phiRad, float z = 0.0f)
            => vecPosition + (radius * MathF.Cos(phiRad)) * vecLocalX + (radius * MathF.Sin(phiRad)) * vecLocalY + z * vecLocalZ;

        public LocalFrame oTranslate(in Vector3 deltaWorld)
            => new(vecPosition + deltaWorld, vecLocalZ, vecLocalX);

        public LocalFrame oTranslateLocal(float dx, float dy, float dz)
            => new(vecToWorld(dx, dy, dz), vecLocalZ, vecLocalX);

        public LocalFrame oRotate(float angleRad, in Vector3 axisWorld)
        {
            Quaternion q = Quaternion.CreateFromAxisAngle(Vector3.Normalize(axisWorld), angleRad);
            return new(vecPosition, Vector3.Transform(vecLocalZ, q), Vector3.Transform(vecLocalX, q));
        }

        public LocalFrame oRotateLocalZ(float angleRad) => oRotate(angleRad, vecLocalZ);
        public LocalFrame oInvertZ() => new(vecPosition, -vecLocalZ, vecLocalX);
    }

    /// <summary>
    /// Parameterized sequence of smooth 3D frames along a curve u in [0, 1] using
    /// Rotation-Minimizing Parallel Transport (Bishop Frames) — zero gimbal-lock twisting!
    /// </summary>
    public sealed class Frames
    {
        private readonly LocalFrame[] m_frames;
        private readonly float[] m_u;
        private readonly float m_totalLength;

        public int Count => m_frames.Length;
        public float TotalLengthMM => m_totalLength;
        public LocalFrame First => m_frames[0];
        public LocalFrame Last  => m_frames[^1];

        /// <summary>Straight axial frame spine of length <paramref name="lengthMM"/> along <paramref name="origin"/>.vecLocalZ.</summary>
        public Frames(float lengthMM, LocalFrame origin, int samples = 64)
        {
            samples = Math.Max(2, samples);
            m_frames = new LocalFrame[samples];
            m_u = new float[samples];
            m_totalLength = MathF.Abs(lengthMM);
            for (int i = 0; i < samples; i++)
            {
                float u = (float)i / (samples - 1);
                m_u[i] = u;
                m_frames[i] = origin.oTranslateLocal(0.0f, 0.0f, u * lengthMM);
            }
        }

        /// <summary>Builds twist-free Bishop frames from an ordered polyline of 3D spine points.</summary>
        public Frames(IReadOnlyList<Vector3> spinePoints, Vector3? initialXHint = null)
        {
            if (spinePoints.Count < 2)
                throw new ArgumentException("Frames requires at least 2 spine points.");

            int n = spinePoints.Count;
            m_frames = new LocalFrame[n];
            m_u = new float[n];

            // Cumulative arc length
            float[] cum = new float[n];
            cum[0] = 0.0f;
            for (int i = 1; i < n; i++)
                cum[i] = cum[i - 1] + Vector3.Distance(spinePoints[i], spinePoints[i - 1]);
            m_totalLength = MathF.Max(cum[n - 1], 1e-6f);
            for (int i = 0; i < n; i++) m_u[i] = cum[i] / m_totalLength;

            // Compute unit tangents
            var tangs = new Vector3[n];
            for (int i = 0; i < n; i++)
            {
                Vector3 t = i == 0 ? (spinePoints[1] - spinePoints[0])
                          : i == n - 1 ? (spinePoints[n - 1] - spinePoints[n - 2])
                          : (spinePoints[i + 1] - spinePoints[i - 1]);
                tangs[i] = Vector3.Normalize(t.LengthSquared() > 1e-12f ? t : Vector3.UnitZ);
            }

            // Initial frame
            m_frames[0] = initialXHint.HasValue
                ? new LocalFrame(spinePoints[0], tangs[0], initialXHint.Value)
                : new LocalFrame(spinePoints[0], tangs[0]);

            // Double-reflection / minimal-rotation parallel transport (Wang et al. 2008)
            for (int i = 1; i < n; i++)
            {
                Vector3 t0 = m_frames[i - 1].vecLocalZ;
                Vector3 t1 = tangs[i];
                Vector3 xPrev = m_frames[i - 1].vecLocalX;
                Vector3 rotAxis = Vector3.Cross(t0, t1);
                float sinA = rotAxis.Length();
                Vector3 xNew = xPrev;
                if (sinA > 1e-6f)
                {
                    float cosA = Math.Clamp(Vector3.Dot(t0, t1), -1.0f, 1.0f);
                    float ang = MathF.Atan2(sinA, cosA);
                    Quaternion q = Quaternion.CreateFromAxisAngle(rotAxis / sinA, ang);
                    xNew = Vector3.Transform(xPrev, q);
                }
                m_frames[i] = new LocalFrame(spinePoints[i], t1, xNew);
            }
        }

        public LocalFrame oGetFrameAt(float u)
        {
            u = Math.Clamp(u, 0.0f, 1.0f);
            int hi = Array.BinarySearch(m_u, u);
            if (hi >= 0) return m_frames[hi];
            hi = ~hi;
            if (hi <= 0) return m_frames[0];
            if (hi >= m_frames.Length) return m_frames[^1];
            int lo = hi - 1;
            float denom = MathF.Max(m_u[hi] - m_u[lo], 1e-8f);
            float t = (u - m_u[lo]) / denom;
            Vector3 p = Vector3.Lerp(m_frames[lo].vecPosition, m_frames[hi].vecPosition, t);
            Vector3 z = Vector3.Normalize(Vector3.Lerp(m_frames[lo].vecLocalZ, m_frames[hi].vecLocalZ, t));
            Vector3 x = Vector3.Normalize(Vector3.Lerp(m_frames[lo].vecLocalX, m_frames[hi].vecLocalX, t));
            return new LocalFrame(p, z, x);
        }

        public Vector3 vecGetSpinePoint(float u) => oGetFrameAt(u).vecPosition;
        public LocalFrame this[int idx] => m_frames[idx];
    }
}
