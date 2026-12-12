// =============================================================================
// ShapeKernel v2.1 (Newton-Class Core) — Fluent Algebraic SDF Field Graph
//   - Composable operator-overloaded implicit geometry: | (union), & (intersect),
//     - (subtract), ~ (invert), plus C² smooth/round/chamfer Booleans!
//   - Spatial transforms, symmetry mirroring, polar arrays, shells, offsets &
//     functionally graded wall modulations with automatic sub-micron PhaseShift!
// =============================================================================

using System;
using System.Numerics;
using System.Runtime.CompilerServices;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Composable, operator-overloaded Signed Distance Field (SDF) node implementing <see cref="IImplicit"/>.
    /// Enables Newton-style declarative geometry algebra without manual <see cref="LambdaField"/> boilerplate.
    /// </summary>
    public sealed class SdfField : IImplicit
    {
        private readonly Func<Vector3, float> m_eval;

        public SdfField(Func<Vector3, float> eval) => m_eval = eval ?? throw new ArgumentNullException(nameof(eval));

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float Eval(in Vector3 p) => m_eval(p);

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float fSignedDistance(in Vector3 vecPt) => m_eval(vecPt);

        public static SdfField From(IImplicit field) => new(p => field.fSignedDistance(p));

        // ---------------------------------------------------------------------
        // EXACT ||∇d|| = 1 PRIMITIVE FACTORIES
        // ---------------------------------------------------------------------

        public static SdfField Sphere(Vector3 center, float radiusMM)
            => new(p => (p - center).Length() - radiusMM);

        public static SdfField Box(Vector3 center, Vector3 halfExtentsMM, float cornerRadiusMM = 0.0f)
            => cornerRadiusMM > 1e-5f
                ? new(p => AeroSdf.SdRoundedBox(p, center, halfExtentsMM, cornerRadiusMM))
                : new(p =>
                {
                    Vector3 q = Vector3.Abs(p - center) - halfExtentsMM;
                    return Vector3.Max(q, Vector3.Zero).Length() + MathF.Min(MathF.Max(q.X, MathF.Max(q.Y, q.Z)), 0.0f);
                });

        /// <summary>Exact Euclidean finite cylinder along the X-axis spanning [xMin..xMax] with radius R.</summary>
        public static SdfField CylinderX(float xMinMM, float xMaxMM, float radiusMM, float centerY = 0f, float centerZ = 0f)
            => new(p =>
            {
                float dy = p.Y - centerY, dz = p.Z - centerZ;
                float r = MathF.Sqrt(dy * dy + dz * dz);
                return SdfOps.SdBox2D(r - radiusMM, MathF.Max(xMinMM - p.X, p.X - xMaxMM));
            });

        /// <summary>Exact Euclidean finite cylinder along the Z-axis spanning [zMin..zMax] with radius R.</summary>
        public static SdfField CylinderZ(float zMinMM, float zMaxMM, float radiusMM, float centerX = 0f, float centerY = 0f)
            => new(p =>
            {
                float dx = p.X - centerX, dy = p.Y - centerY;
                float r = MathF.Sqrt(dx * dx + dy * dy);
                return SdfOps.SdBox2D(r - radiusMM, MathF.Max(zMinMM - p.Z, p.Z - zMaxMM));
            });

        /// <summary>Exact frustum/cone along the X-axis spanning [x0..x1] from radius r0 to r1.</summary>
        public static SdfField FrustumX(float x0MM, float r0MM, float x1MM, float r1MM)
        {
            float len = MathF.Max(1e-4f, x1MM - x0MM);
            float dr  = r1MM - r0MM;
            float invSlope = 1.0f / MathF.Sqrt(1.0f + (dr / len) * (dr / len));
            return new(p =>
            {
                float r = MathF.Sqrt(p.Y * p.Y + p.Z * p.Z);
                float t = Math.Clamp((p.X - x0MM) / len, 0.0f, 1.0f);
                float rAtX = r0MM + t * dr;
                float dLat = (r - rAtX) * invSlope;
                float dAx  = MathF.Max(x0MM - p.X, p.X - x1MM);
                return SdfOps.SdBox2D(dLat, dAx);
            });
        }

        /// <summary>Toroidal ring about the X-axis centered at xCenterMM, with optional 45° self-supporting L-PBF teardrop crown!</summary>
        public static SdfField TorusX(float xCenterMM, float majorRadiusMM, float minorRadiusMM, bool selfSupport45 = false, float crownDirSign = -1.0f)
            => new(p =>
            {
                float r = MathF.Sqrt(p.Y * p.Y + p.Z * p.Z);
                return SdfOps.EvalTeardropTorus(p.X - xCenterMM, r - majorRadiusMM, minorRadiusMM, selfSupport45, crownDirSign);
            });

        /// <summary>Oriented capsule (rounded cylinder) from point A to point B with radius R.</summary>
        public static SdfField Capsule(Vector3 a, Vector3 b, float radiusMM)
        {
            Vector3 ab = b - a;
            float abLenSq = MathF.Max(1e-8f, ab.LengthSquared());
            return new(p =>
            {
                float t = Math.Clamp(Vector3.Dot(p - a, ab) / abLenSq, 0.0f, 1.0f);
                return (p - (a + t * ab)).Length() - radiusMM;
            });
        }

        /// <summary>Half-space where Dot(p - point, unitNormal) &lt;= 0 is solid.</summary>
        public static SdfField HalfSpace(Vector3 point, Vector3 outwardNormal)
        {
            Vector3 n = Vector3.Normalize(outwardNormal);
            return new(p => Vector3.Dot(p - point, n));
        }

        // ---------------------------------------------------------------------
        // ALGEBRAIC BOOLEAN OPERATORS (SHARP & C¹/C² SMOOTH)
        // ---------------------------------------------------------------------

        public static SdfField operator |(SdfField a, SdfField b) => new(p => MathF.Min(a.Eval(p), b.Eval(p)));
        public static SdfField operator &(SdfField a, SdfField b) => new(p => MathF.Max(a.Eval(p), b.Eval(p)));
        public static SdfField operator -(SdfField a, SdfField b) => new(p => MathF.Max(a.Eval(p), -b.Eval(p)));
        public static SdfField operator ~(SdfField a)             => new(p => -a.Eval(p));

        /// <summary>Exact circular-arc Euclidean fillet union (true radius <paramref name="filletMM"/>, ||∇d|| = 1).</summary>
        public SdfField RoundUnion(SdfField other, float filletMM)
            => new(p => SdfOps.RoundUnion(m_eval(p), other.Eval(p), filletMM));

        /// <summary>C² cubic polynomial smooth union.</summary>
        public SdfField SmoothUnion(SdfField other, float blendMM)
            => new(p => SdfOps.SmoothMinC2(m_eval(p), other.Eval(p), blendMM));

        /// <summary>C² smooth subtraction (carves <paramref name="cutter"/> out of this field with smooth edge blend).</summary>
        public SdfField SmoothSubtract(SdfField cutter, float blendMM)
            => new(p => -SdfOps.SmoothMinC2(-m_eval(p), cutter.Eval(p), blendMM));

        /// <summary>C² smooth intersection.</summary>
        public SdfField SmoothIntersect(SdfField other, float blendMM)
            => new(p => -SdfOps.SmoothMinC2(-m_eval(p), -other.Eval(p), blendMM));

        /// <summary>45° chamfered union of two SDF bodies.</summary>
        public SdfField ChamferUnion(SdfField other, float chamferMM)
            => new(p =>
            {
                float d1 = m_eval(p), d2 = other.Eval(p);
                return MathF.Min(MathF.Min(d1, d2), (d1 + d2 - chamferMM) * 0.70710678f);
            });

        // ---------------------------------------------------------------------
        // MORPHOLOGICAL, SYMMETRY & FUNCTIONAL-GRADING TRANSFORMS
        // ---------------------------------------------------------------------

        /// <summary>Offsets the isosurface outward (+dMM) or inward (-dMM).</summary>
        public SdfField Offset(float deltaMM) => new(p => m_eval(p) - deltaMM);

        /// <summary>Converts a solid volume into a hollow thin-walled shell of thickness <paramref name="wallMM"/>.</summary>
        public SdfField Shell(float wallMM)
        {
            float halfW = 0.5f * MathF.Max(0.1f, wallMM);
            return new(p => MathF.Abs(m_eval(p)) - halfW);
        }

        /// <summary>Functionally graded surface modulation: adds spatially varying thickness delta(p) [mm].</summary>
        public SdfField ModulateOffset(Func<Vector3, float> offsetMM)
            => new(p => m_eval(p) - offsetMM(p));

        /// <summary>Translates the geometry by <paramref name="shift"/> in world coordinates.</summary>
        public SdfField Translate(Vector3 shift) => new(p => m_eval(p - shift));

        /// <summary>Transforms this field from local coordinates into the given <see cref="LocalFrame"/>.</summary>
        public SdfField InFrame(LocalFrame frame) => new(p => m_eval(frame.vecToLocal(p)));

        public SdfField MirrorX() => new(p => m_eval(new Vector3(MathF.Abs(p.X), p.Y, p.Z)));
        public SdfField MirrorY() => new(p => m_eval(new Vector3(p.X, MathF.Abs(p.Y), p.Z)));
        public SdfField MirrorZ() => new(p => m_eval(new Vector3(p.X, p.Y, MathF.Abs(p.Z))));

        /// <summary>Exact symmetric N-fold polar repetition around the X-axis (ideal for flanges, bolt holes &amp; injectors!).</summary>
        public SdfField PolarRepeatX(int count, float phaseOffsetRad = 0.0f)
        {
            float dTh = (2.0f * MathF.PI) / Math.Max(1, count);
            return new(p =>
            {
                float r  = MathF.Sqrt(p.Y * p.Y + p.Z * p.Z);
                float th = MathF.Atan2(p.Z, p.Y);
                float rel = SdfOps.FoldAngleSymmetric(th, phaseOffsetRad, dTh);
                return m_eval(new Vector3(p.X, r * MathF.Cos(rel), r * MathF.Sin(rel)));
            });
        }

        /// <summary>Exact symmetric N-fold polar repetition around the Z-axis.</summary>
        public SdfField PolarRepeatZ(int count, float phaseOffsetRad = 0.0f)
        {
            float dTh = (2.0f * MathF.PI) / Math.Max(1, count);
            return new(p =>
            {
                float r  = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
                float th = MathF.Atan2(p.Y, p.X);
                float rel = SdfOps.FoldAngleSymmetric(th, phaseOffsetRad, dTh);
                return m_eval(new Vector3(r * MathF.Cos(rel), r * MathF.Sin(rel), p.Z));
            });
        }

        /// <summary>Applies sub-micron irrational OpenVDB phase shift to eliminate planar grid-aligned sliver triangles.</summary>
        public SdfField WithAutoPhaseShift()
            => new(p => m_eval(AeroSdf.PhaseShift(p)) - SdfOps.GridPhaseOffsetMM);

        /// <summary>Voxelizes this composed SDF graph directly into an OpenVDB <see cref="Voxels"/> field.</summary>
        public Voxels Voxelize(BBox3 bounds, bool autoPhaseShift = true)
            => new(autoPhaseShift ? WithAutoPhaseShift() : this, bounds);
    }
}
