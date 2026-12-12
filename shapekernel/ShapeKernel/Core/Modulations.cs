// =============================================================================
// ShapeKernel — 1D LineModulation & 2D SurfaceModulation Functional Engine
// =============================================================================

using System;
using System.Collections.Generic;
using System.Linq;

namespace ShapeKernel
{
    /// <summary>
    /// 1D parametric scalar function f(u) for u in [0, 1] (nozzle contours, thickness profiles, tapers).
    /// </summary>
    public sealed class LineModulation
    {
        private readonly Func<float, float> m_func;

        public LineModulation(float constantValue) => m_func = _ => constantValue;
        public LineModulation(Func<float, float> func) => m_func = func;

        public float fGetModulation(float u) => m_func(Math.Clamp(u, 0.0f, 1.0f));

        public static implicit operator LineModulation(float val) => new(val);

        public static LineModulation Linear(float v0, float v1)
            => new(u => v0 + (v1 - v0) * u);

        public static LineModulation SmoothStep(float v0, float v1)
            => new(u => { float s = u * u * u * (u * (u * 6f - 15f) + 10f); return v0 + (v1 - v0) * s; });

        /// <summary>Piecewise smooth/linear profile through (u_i, value_i) knots (e.g., rocket chamber + throat + Rao bell!).</summary>
        public static LineModulation PiecewiseLinear(params (float u, float value)[] knots)
        {
            var sorted = knots.OrderBy(k => k.u).ToArray();
            return new LineModulation(u =>
            {
                if (u <= sorted[0].u) return sorted[0].value;
                if (u >= sorted[^1].u) return sorted[^1].value;
                for (int i = 0; i < sorted.Length - 1; i++)
                {
                    if (u >= sorted[i].u && u <= sorted[i + 1].u)
                    {
                        float t = (u - sorted[i].u) / MathF.Max(sorted[i + 1].u - sorted[i].u, 1e-8f);
                        return sorted[i].value + (sorted[i + 1].value - sorted[i].value) * t;
                    }
                }
                return sorted[^1].value;
            });
        }

        /// <summary>Smooth Catmull-Rom spline profile through (u_i, value_i) knots for C¹ aerodynamic contours!</summary>
        public static LineModulation PiecewiseSmooth(params (float u, float value)[] knots)
        {
            var sorted = knots.OrderBy(k => k.u).ToArray();
            return new LineModulation(u =>
            {
                if (u <= sorted[0].u) return sorted[0].value;
                if (u >= sorted[^1].u) return sorted[^1].value;
                for (int i = 0; i < sorted.Length - 1; i++)
                {
                    if (u >= sorted[i].u && u <= sorted[i + 1].u)
                    {
                        float t = (u - sorted[i].u) / MathF.Max(sorted[i + 1].u - sorted[i].u, 1e-8f);
                        float s = t * t * (3.0f - 2.0f * t);
                        return sorted[i].value + (sorted[i + 1].value - sorted[i].value) * s;
                    }
                }
                return sorted[^1].value;
            });
        }

        public LineModulation Add(LineModulation other) => new(u => fGetModulation(u) + other.fGetModulation(u));
        public LineModulation Add(float offset)         => new(u => fGetModulation(u) + offset);
    }

    /// <summary>
    /// 2D parametric scalar function f(phiRad, u) for phi in [0, 2*pi], u in [0, 1]
    /// (fluted/polygonal shells, helical ribs, non-circular cross-sections).
    /// </summary>
    public sealed class SurfaceModulation
    {
        private readonly Func<float, float, float> m_func;

        public SurfaceModulation(float constantValue) => m_func = (_, _) => constantValue;
        public SurfaceModulation(LineModulation axialProfile) => m_func = (_, u) => axialProfile.fGetModulation(u);
        public SurfaceModulation(Func<float, float, float> func) => m_func = func;

        public float fGetModulation(float phiRad, float u) => m_func(phiRad, Math.Clamp(u, 0.0f, 1.0f));

        public static implicit operator SurfaceModulation(float val) => new(val);
        public static implicit operator SurfaceModulation(LineModulation line) => new(line);

        /// <summary>Adds helical exterior/interior ribs or flutes to any base profile.</summary>
        public SurfaceModulation WithHelicalFlutes(int nFlutes, float amplitudeMM, float twistTurns = 0.0f)
            => new((phi, u) => fGetModulation(phi, u) + amplitudeMM * MathF.Cos(nFlutes * (phi - twistTurns * 2.0f * MathF.PI * u)));

        /// <summary>Adds a constant radial wall thickness offset to a surface profile.</summary>
        public SurfaceModulation Offset(float deltaMM)
            => new((phi, u) => fGetModulation(phi, u) + deltaMM);

        /// <summary>Adds a modulated wall thickness profile t(u) to a surface profile.</summary>
        public SurfaceModulation Offset(LineModulation thickness)
            => new((phi, u) => fGetModulation(phi, u) + thickness.fGetModulation(u));
    }
}
