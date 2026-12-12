// =============================================================================
// ShapeKernel v2.0 — Aerospace Orthogrids & Full Analytic-Gradient TPMS Engine:
//   - CylindricalOrthogrid  (90° Axial Stringers + Hoop Rings w/ 45° L-PBF Bevel!)
//   - PlanarOrthogrid       (90° Orthogonal Waffle Bulkhead / Avionics Deck!)
//   - TpmsType              (Gyroid, SchwarzP/Schwarz, Diamond/SchwarzD, SplitP, Lidinoid)
//   - TpmsTopology          (Sheet-Based, Skeletal-Based, SkeletalComplementary)
//   - BaseTpmsVolume        (Exact ||∇f|| Taubin SDF normalization, anisotropic cells,
//                            functional grading, Cartesian & Cylindrical polar mapping!)
// =============================================================================

using System;
using System.Numerics;
using System.Runtime.CompilerServices;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Supported Triply Periodic Minimal Surface (TPMS) families in ShapeKernel.
    /// Includes aliases (<see cref="Schwarz"/> = <see cref="SchwarzP"/>, <see cref="SchwarzD"/> = <see cref="Diamond"/>).
    /// </summary>
    public enum TpmsType
    {
        /// <summary>Schoen Gyroid: sin(x)cos(y) + sin(y)cos(z) + sin(z)cos(x) = 0.</summary>
        Gyroid = 0,
        /// <summary>Schwarz Diamond (Schwarz-D): tetrahedral minimal surface.</summary>
        Diamond = 1,
        /// <summary>Alias for <see cref="Diamond"/> (backward compatibility).</summary>
        SchwarzD = 1,
        /// <summary>Schwarz Primitive (Schwarz-P): cos(x) + cos(y) + cos(z) = 0.</summary>
        SchwarzP = 2,
        /// <summary>Alias for <see cref="SchwarzP"/>.</summary>
        Schwarz = 2,
        /// <summary>Schoen Split-P: high-stiffness split primitive minimal surface for heat exchangers &amp; aerospace shells.</summary>
        SplitP = 3,
        /// <summary>Sven Lidinoid: triple-junction chiral minimal surface with high isotropic stiffness.</summary>
        Lidinoid = 4
    }

    /// <summary>
    /// Topological realization of a TPMS implicit field.
    /// </summary>
    public enum TpmsTopology
    {
        /// <summary>
        /// TPMS Sheet-Based (Shell / Double-Gyroid Wall): thickens the zero level-set |f(p)|/||∇f(p)|| &lt;= t/2,
        /// creating a continuous uniform-thickness wall dividing space into two non-intersecting fluid channels.
        /// </summary>
        Sheet = 0,

        /// <summary>
        /// TPMS Skeletal-Based (Network / Solid Struts): fills one labyrinth f(p) &lt;= c calibrated to a target
        /// relative density (volume fraction), forming an open-cell solid truss network.
        /// </summary>
        Skeletal = 1,

        /// <summary>
        /// Complementary TPMS Skeletal-Based Network: fills the inverse labyrinth -f(p) &lt;= c.
        /// </summary>
        SkeletalComplementary = 2
    }

    /// <summary>
    /// Coordinate mapping mode for <see cref="BaseTpmsVolume"/>.
    /// </summary>
    public enum TpmsMapping
    {
        /// <summary>Standard 3D Cartesian (X, Y, Z) periodicity.</summary>
        Cartesian = 0,
        /// <summary>Cylindrical polar wrapping (r, r_ref * theta, z) for conformal rocket jackets &amp; cylindrical heat exchangers.</summary>
        Cylindrical = 1
    }

    /// <summary>
    /// High-precision analytic-gradient TPMS implicit field supporting Gyroid, Schwarz-P (Schwarz),
    /// Diamond (Schwarz-D), Split-P, and Lidinoid in both Sheet-Based and Skeletal-Based topologies!
    /// Uses exact first-order Taubin distance normalization <c>d = f / ||∇f||</c> so sheet wall thicknesses
    /// are uniform in millimeters across the entire unit cell and ||∇d|| ≈ 1 inside OpenVDB's narrow band.
    /// </summary>
    public sealed class TpmsField : IImplicit
    {
        public TpmsType Type { get; }
        public TpmsTopology Topology { get; }
        public TpmsMapping Mapping { get; }
        public Vector3 CellSizeMM { get; }
        public float WallThickMM { get; }
        public float RelativeDensity { get; }
        public float SkeletalIsoLevel { get; }

        private readonly Vector3 m_k;
        private readonly float m_minGradFloor;
        private readonly float m_cylRefRadiusMM;
        private readonly LocalFrame m_frame;
        private readonly Func<Vector3, float>? m_wallOrDensityModulator;

        public TpmsField(
            TpmsType type,
            TpmsTopology topology,
            Vector3 cellSizeMM,
            float wallThickMM = 1.2f,
            float relativeDensity = 0.35f,
            float? explicitIsoLevel = null,
            TpmsMapping mapping = TpmsMapping.Cartesian,
            float cylindricalRefRadiusMM = 25.0f,
            LocalFrame? frame = null,
            Func<Vector3, float>? wallOrDensityModulator = null)
        {
            Type = type;
            Topology = topology;
            Mapping = mapping;
            CellSizeMM = new Vector3(
                MathF.Max(cellSizeMM.X, 1.5f),
                MathF.Max(cellSizeMM.Y, 1.5f),
                MathF.Max(cellSizeMM.Z, 1.5f));
            WallThickMM = MathF.Max(wallThickMM, 0.25f);
            RelativeDensity = Math.Clamp(relativeDensity, 0.12f, 0.88f);
            m_k = new Vector3(
                (2.0f * MathF.PI) / CellSizeMM.X,
                (2.0f * MathF.PI) / CellSizeMM.Y,
                (2.0f * MathF.PI) / CellSizeMM.Z);
            m_cylRefRadiusMM = MathF.Max(cylindricalRefRadiusMM, 2.0f);
            m_frame = frame ?? LocalFrame.World;
            m_wallOrDensityModulator = wallOrDensityModulator;

            // Safe gradient floor prevents division blow-up at interior saddle points away from the isosurface
            float kMean = (m_k.X + m_k.Y + m_k.Z) / 3.0f;
            m_minGradFloor = type switch
            {
                TpmsType.SplitP   => 0.70f * kMean,
                TpmsType.Lidinoid => 0.55f * kMean,
                _                 => 0.40f * kMean
            };

            SkeletalIsoLevel = explicitIsoLevel ?? CalibrateSkeletalIsoLevel(type, RelativeDensity);
        }

        /// <summary>
        /// Calibrates the implicit iso-level threshold <c>c</c> for <c>f(p) &lt;= c</c> to match a target
        /// relative density (volume fraction) while remaining strictly inside the single-shell connected regime!
        /// </summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static float CalibrateSkeletalIsoLevel(TpmsType type, float relativeDensity)
        {
            float dRho = Math.Clamp(relativeDensity, 0.12f, 0.88f) - 0.50f;
            return type switch
            {
                TpmsType.Gyroid   => Math.Clamp(3.00f * dRho, -1.25f, 1.25f),
                TpmsType.Diamond  => Math.Clamp(2.25f * dRho, -0.66f, 0.66f),
                TpmsType.SchwarzP => Math.Clamp(3.35f * dRho, -0.90f, 0.90f),
                TpmsType.SplitP   => Math.Clamp(3.15f * dRho, -1.05f, 1.05f),
                TpmsType.Lidinoid => Math.Clamp(0.15f + 1.45f * dRho, -0.22f, 0.80f),
                _                 => 3.00f * dRho
            };
        }

        /// <summary>Evaluates the raw dimensionless TPMS function f(X,Y,Z) and its dimensionless partial derivatives (fX, fY, fZ).</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static void EvalValueAndGrad(TpmsType type, float x, float y, float z, out float val, out float gx, out float gy, out float gz)
        {
            float sx = MathF.Sin(x), cx = MathF.Cos(x);
            float sy = MathF.Sin(y), cy = MathF.Cos(y);
            float sz = MathF.Sin(z), cz = MathF.Cos(z);

            switch (type)
            {
                case TpmsType.Gyroid:
                    val = sx * cy + sy * cz + sz * cx;
                    gx  = cx * cy - sz * sx;
                    gy  = -sx * sy + cy * cz;
                    gz  = -sy * sz + cz * cx;
                    return;

                case TpmsType.Diamond: // Schwarz-D
                    val = sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz;
                    gx  = cx * sy * sz + cx * cy * cz - sx * sy * cz - sx * cy * sz;
                    gy  = sx * cy * sz - sx * sy * cz + cx * cy * cz - cx * sy * sz;
                    gz  = sx * sy * cz - sx * cy * sz - cx * sy * sz + cx * cy * cz;
                    return;

                case TpmsType.SchwarzP: // Schwarz Primitive
                    val = cx + cy + cz;
                    gx  = -sx;
                    gy  = -sy;
                    gz  = -sz;
                    return;

                case TpmsType.SplitP:
                {
                    float s2x = 2.0f * sx * cx, c2x = cx * cx - sx * sx;
                    float s2y = 2.0f * sy * cy, c2y = cy * cy - sy * sy;
                    float s2z = 2.0f * sz * cz, c2z = cz * cz - sz * sz;

                    val = 1.1f * (s2x * sz * cy + s2y * sx * cz + s2z * sy * cx)
                        - 0.2f * (c2x * c2y + c2y * c2z + c2z * c2x)
                        - 0.4f * (c2x + c2y + c2z);

                    gx = 1.1f * (2.0f * c2x * sz * cy + s2y * cx * cz - s2z * sy * sx) + 0.4f * s2x * (c2y + c2z) + 0.8f * s2x;
                    gy = 1.1f * (-s2x * sz * sy + 2.0f * c2y * sx * cz + s2z * cy * cx) + 0.4f * s2y * (c2z + c2x) + 0.8f * s2y;
                    gz = 1.1f * (s2x * cz * cy - s2y * sx * sz + 2.0f * c2z * sy * cx) + 0.4f * s2z * (c2x + c2y) + 0.8f * s2z;
                    return;
                }

                case TpmsType.Lidinoid:
                {
                    float s2x = 2.0f * sx * cx, c2x = cx * cx - sx * sx;
                    float s2y = 2.0f * sy * cy, c2y = cy * cy - sy * sy;
                    float s2z = 2.0f * sz * cz, c2z = cz * cz - sz * sz;

                    val = 0.5f * (s2x * cy * sz + s2y * cz * sx + s2z * cx * sy)
                        - 0.5f * (c2x * c2y + c2y * c2z + c2z * c2x)
                        + 0.15f;

                    gx = 0.5f * (2.0f * c2x * cy * sz + s2y * cz * cx - s2z * sx * sy) + s2x * (c2y + c2z);
                    gy = 0.5f * (-s2x * sy * sz + 2.0f * c2y * cz * sx + s2z * cx * cy) + s2y * (c2z + c2x);
                    gz = 0.5f * (s2x * cy * cz - s2y * sz * sx + 2.0f * c2z * cx * sy) + s2z * (c2x + c2y);
                    return;
                }

                default:
                    val = cx + cy + cz;
                    gx = -sx; gy = -sy; gz = -sz;
                    return;
            }
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float fSignedDistance(in Vector3 pRaw)
        {
            Vector3 pWorld = AeroSdf.PhaseShift(pRaw);
            Vector3 p = m_frame.vecToLocal(pWorld);

            float px, py, pz;
            if (Mapping == TpmsMapping.Cylindrical)
            {
                px = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
                py = m_cylRefRadiusMM * MathF.Atan2(p.Y, p.X);
                pz = p.Z;
            }
            else
            {
                px = p.X; py = p.Y; pz = p.Z;
            }

            EvalValueAndGrad(Type, px * m_k.X, py * m_k.Y, pz * m_k.Z, out float val, out float gx, out float gy, out float gz);

            // Physical gradient magnitude ||∇f|| in 1/mm
            float dgx = gx * m_k.X;
            float dgy = gy * m_k.Y;
            float dgz = gz * m_k.Z;
            float gradMag = MathF.Max(MathF.Sqrt(dgx * dgx + dgy * dgy + dgz * dgz), m_minGradFloor);

            if (Topology == TpmsTopology.Sheet)
            {
                float halfW = 0.5f * (m_wallOrDensityModulator != null
                    ? MathF.Max(m_wallOrDensityModulator(p), 0.25f)
                    : WallThickMM);
                return (MathF.Abs(val) / gradMag) - halfW;
            }

            // Skeletal (solid labyrinth network) or Complementary Skeletal network
            float level = m_wallOrDensityModulator != null
                ? CalibrateSkeletalIsoLevel(Type, m_wallOrDensityModulator(p))
                : SkeletalIsoLevel;

            float signedVal = (Topology == TpmsTopology.SkeletalComplementary) ? (-val - level) : (val - level);
            return signedVal / gradMag;
        }
    }

    /// <summary>
    /// Unified ShapeKernel TPMS Volume Generator supporting:
    ///   - <see cref="TpmsType.Gyroid"/>, <see cref="TpmsType.SchwarzP"/> (<see cref="TpmsType.Schwarz"/>),
    ///     <see cref="TpmsType.Diamond"/> (<see cref="TpmsType.SchwarzD"/>), <see cref="TpmsType.SplitP"/>,
    ///     and <see cref="TpmsType.Lidinoid"/>
    ///   - Both <b>TPMS Sheet-Based</b> (<see cref="TpmsTopology.Sheet"/>) and <b>TPMS Skeletal-Based</b>
    ///     (<see cref="TpmsTopology.Skeletal"/> / <see cref="TpmsTopology.SkeletalComplementary"/>)
    ///   - Uniform or anisotropic cell sizes, functional grading, and Cartesian or Cylindrical polar wrapping!
    /// </summary>
    public sealed class BaseTpmsVolume
    {
        public TpmsField Field { get; }

        /// <summary>Backward-compatible constructor (sheetMode = true -> Sheet-Based, false -> Skeletal-Based).</summary>
        public BaseTpmsVolume(
            TpmsType type,
            float cellSizeMM = 12.0f,
            float wallThickMM = 1.2f,
            bool sheetMode = true,
            float skeletalRelativeDensity = 0.38f,
            LocalFrame? frame = null)
            : this(type,
                   sheetMode ? TpmsTopology.Sheet : TpmsTopology.Skeletal,
                   new Vector3(cellSizeMM),
                   wallThickMM,
                   skeletalRelativeDensity,
                   null,
                   TpmsMapping.Cartesian,
                   25.0f,
                   frame,
                   null)
        { }

        /// <summary>Full-control TPMS constructor supporting anisotropic cells, Sheet/Skeletal topologies, polar wrapping &amp; functional grading.</summary>
        public BaseTpmsVolume(
            TpmsType type,
            TpmsTopology topology,
            Vector3 cellSizeMM,
            float wallThickMM = 1.2f,
            float relativeDensity = 0.35f,
            float? explicitIsoLevel = null,
            TpmsMapping mapping = TpmsMapping.Cartesian,
            float cylindricalRefRadiusMM = 25.0f,
            LocalFrame? frame = null,
            Func<Vector3, float>? wallOrDensityModulator = null)
        {
            Field = new TpmsField(
                type, topology, cellSizeMM, wallThickMM, relativeDensity,
                explicitIsoLevel, mapping, cylindricalRefRadiusMM, frame, wallOrDensityModulator);
        }

        /// <summary>Creates a <b>TPMS Sheet-Based</b> lattice (uniform physical wall thickness separating two fluid domains).</summary>
        public static BaseTpmsVolume Sheet(
            TpmsType type,
            float cellSizeMM = 12.0f,
            float wallThickMM = 1.2f,
            LocalFrame? frame = null,
            Func<Vector3, float>? wallThickModulator = null)
            => new(type, TpmsTopology.Sheet, new Vector3(cellSizeMM), wallThickMM, 0.5f, null, TpmsMapping.Cartesian, 25.0f, frame, wallThickModulator);

        /// <summary>Creates a <b>TPMS Skeletal-Based</b> solid network lattice calibrated to a target relative density (e.g. 0.35 = 35%).</summary>
        public static BaseTpmsVolume Skeletal(
            TpmsType type,
            float cellSizeMM = 12.0f,
            float relativeDensity = 0.35f,
            bool complementary = false,
            LocalFrame? frame = null,
            Func<Vector3, float>? densityModulator = null)
            => new(type,
                   complementary ? TpmsTopology.SkeletalComplementary : TpmsTopology.Skeletal,
                   new Vector3(cellSizeMM),
                   1.0f, relativeDensity, null, TpmsMapping.Cartesian, 25.0f, frame, densityModulator);

        /// <summary>Creates a cylindrically wrapped TPMS lattice (ideal for annular rocket cooling jackets &amp; cylindrical cores).</summary>
        public static BaseTpmsVolume Cylindrical(
            TpmsType type,
            TpmsTopology topology,
            float radialCellMM,
            float circumCellMM,
            float axialCellMM,
            float refRadiusMM,
            float wallThickMM = 1.2f,
            float relativeDensity = 0.35f,
            LocalFrame? frame = null)
            => new(type, topology, new Vector3(radialCellMM, circumCellMM, axialCellMM),
                   wallThickMM, relativeDensity, null, TpmsMapping.Cylindrical, refRadiusMM, frame, null);

        /// <summary>Intersects the continuous TPMS field cleanly inside any <paramref name="vBoundingDomain"/>.</summary>
        public Voxels voxConstructInside(Voxels vBoundingDomain)
        {
            BBox3 box = vBoundingDomain.oCalculateBoundingBox();
            BBox3 expBox = new(box.vecMin - new Vector3(2.0f), box.vecMax + new Vector3(2.0f));
            using var vTpms = new Voxels(Field, expBox);
            return vTpms & vBoundingDomain;
        }

        /// <summary>Constructs a standalone TPMS cube/prism specimen cleanly bounded by <paramref name="bounds"/>.</summary>
        public Voxels voxConstructInBox(BBox3 bounds)
        {
            Vector3 c = 0.5f * (bounds.vecMin + bounds.vecMax);
            Vector3 h = 0.5f * (bounds.vecMax - bounds.vecMin);
            BBox3 expBox = new(bounds.vecMin - new Vector3(1.5f), bounds.vecMax + new Vector3(1.5f));
            var bounded = new LambdaField(p => MathF.Max(Field.fSignedDistance(p), AeroSdf.SdRoundedBox(p, c, h, 0.25f)));
            return new Voxels(bounded, expBox);
        }
    }

    // =========================================================================
    // AEROSPACE ORTHOGRIDS (90° AXIAL STRINGERS + CIRCUMFERENTIAL HOOP RINGS)
    // =========================================================================

    /// <summary>
    /// Aerospace 90° Cylindrical Orthogrid Pressure-Vessel Shell (Saturn V / SLS / Falcon 9 architecture):
    ///   - Continuous solid pressure-tight inner hermetic skin
    ///   - 0° axial stringer ribs + 90° circumferential hoop rings (independently tunable widths for 2:1 hoop stress!)
    ///   - Exact integer axial bay framing with end rings at [zMin, zMax]
    ///   - Optional 45° self-supporting diamond-beveled underside on hoop rings for 100% support-free L-PBF metal printing (+Z)!
    /// </summary>
    public sealed class CylindricalOrthogrid : IImplicit
    {
        public readonly float InnerRadiusMM, SkinOuterRadiusMM, RibOuterRadiusMM;
        public readonly float ZMinMM, ZMaxMM, RibHeightMM;
        public readonly int AxialStringers, HoopBays;
        public readonly float StringerHalfWidthMM, HoopHalfWidthMM, HoopPitchMM, StringerArcPitchMM;
        public readonly float DraftSlope, NodeFilletMM, RootFilletMM;
        public readonly bool SelfSupportingHoopBevel;
        public readonly LocalFrame Frame;

        public CylindricalOrthogrid(
            float innerRadiusMM = 24.0f,
            float skinWallMM = 1.4f,
            float ribHeightMM = 2.6f,
            float zMinMM = 0.0f,
            float zMaxMM = 72.0f,
            int axialStringers = 16,
            int hoopBays = 6,
            float stringerWidthMM = 1.4f,
            float hoopWidthMM = 1.8f,
            float draftTaperMM = 0.18f,
            bool selfSupportingHoopBevel = true,
            float nodeFilletMM = 0.75f,
            float rootFilletMM = 0.45f,
            LocalFrame? frame = null)
        {
            InnerRadiusMM = innerRadiusMM;
            SkinOuterRadiusMM = innerRadiusMM + MathF.Max(skinWallMM, 0.4f);
            RibHeightMM = MathF.Max(ribHeightMM, 0.4f);
            RibOuterRadiusMM = SkinOuterRadiusMM + RibHeightMM;
            ZMinMM = zMinMM;
            ZMaxMM = MathF.Max(zMaxMM, zMinMM + 4.0f);
            AxialStringers = Math.Max(4, axialStringers);
            HoopBays = Math.Max(1, hoopBays);
            StringerHalfWidthMM = 0.5f * MathF.Max(stringerWidthMM, 0.4f);
            HoopHalfWidthMM = 0.5f * MathF.Max(hoopWidthMM, 0.4f);
            DraftSlope = MathF.Max(draftTaperMM, 0.0f) / RibHeightMM;
            SelfSupportingHoopBevel = selfSupportingHoopBevel;
            NodeFilletMM = nodeFilletMM;
            RootFilletMM = rootFilletMM;
            Frame = frame ?? LocalFrame.World;

            float rRef = 0.5f * (SkinOuterRadiusMM + RibOuterRadiusMM);
            StringerArcPitchMM = (2.0f * MathF.PI * rRef) / AxialStringers;
            // Frame cleanly so first & last hoop rings land symmetrically inside [ZMin, ZMax]
            float effectiveSpan = (ZMaxMM - ZMinMM) - 2.0f * (HoopHalfWidthMM + 0.6f);
            HoopPitchMM = MathF.Max(effectiveSpan / HoopBays, 2.5f);
        }

        /// <summary>Evaluates the outer Orthogrid + skin SDF (without inner hollow bore, useful for custom internal cavities).</summary>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float EvalOuterSignedDistance(in Vector3 pRaw)
        {
            Vector3 p = Frame.vecToLocal(AeroSdf.PhaseShift(pRaw));
            float r = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float theta = MathF.Atan2(p.Y, p.X);
            float dZ = MathF.Max(ZMinMM - p.Z, p.Z - ZMaxMM);

            float dSkin = SdfOps.SdBox2D(r - SkinOuterRadiusMM, dZ);

            float rRef = 0.5f * (SkinOuterRadiusMM + RibOuterRadiusMM);
            float hAboveSkin = Math.Clamp(r - SkinOuterRadiusMM, 0.0f, RibHeightMM);
            float taper = DraftSlope * hAboveSkin;

            // 1. 0° Axial Stringers (vertical ribs around circumference)
            float sArc = rRef * theta;
            float dStringer = MathF.Abs(AeroSdf.WrapSym(sArc, StringerArcPitchMM)) - MathF.Max(StringerHalfWidthMM - taper, 0.20f);

            // 2. 90° Circumferential Hoop Rings (aligned to exact integer bays between ZMin and ZMax)
            float zFirstRing = ZMinMM + HoopHalfWidthMM + 0.6f;
            float zRel = p.Z - zFirstRing;
            float zRingLocal = AeroSdf.WrapSym(zRel, HoopPitchMM);
            float hwHoop = MathF.Max(HoopHalfWidthMM - taper, 0.20f);
            float dHoop;
            if (SelfSupportingHoopBevel && zRingLocal < 0.0f)
            {
                // 45° self-supporting diamond bevel on lower overhang (-Z side) of every horizontal hoop ring!
                // As radius grows outward by hAboveSkin, the lower face slopes up at 45° (zero flat overhangs in L-PBF!).
                float zSlopeLimit = -(hwHoop + (RibHeightMM - hAboveSkin) * 0.72f);
                dHoop = MathF.Max(zSlopeLimit - zRingLocal, zRingLocal - hwHoop);
            }
            else
            {
                dHoop = MathF.Abs(zRingLocal) - hwHoop;
            }

            // Clean top & bottom end-framing flanges so pocket walls never break open at ZMin / ZMax
            float dEndRingBot = MathF.Abs(p.Z - (ZMinMM + HoopHalfWidthMM + 0.6f)) - (HoopHalfWidthMM + 0.6f);
            float dEndRingTop = MathF.Abs(p.Z - (ZMaxMM - HoopHalfWidthMM - 0.6f)) - (HoopHalfWidthMM + 0.6f);
            dHoop = MathF.Min(dHoop, MathF.Min(dEndRingBot, dEndRingTop));

            // Smooth 4-way pocket corner fillets reducing stress concentration factor K_t!
            float dGrid2D = SdfOps.SmoothMinC2(dStringer, dHoop, NodeFilletMM);
            float dRibBand = SdfOps.SdBox2D(r - RibOuterRadiusMM, dZ);
            float dRibs = MathF.Max(dGrid2D, dRibBand);

            return SdfOps.SmoothMinC2(dSkin, dRibs, RootFilletMM);
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float fSignedDistance(in Vector3 pRaw)
        {
            Vector3 p = Frame.vecToLocal(AeroSdf.PhaseShift(pRaw));
            float r = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float dOuter = EvalOuterSignedDistance(pRaw);
            float dInnerBore = InnerRadiusMM - r;
            return MathF.Max(dOuter, dInnerBore);
        }

        public Voxels voxConstruct()
        {
            float pad = RibOuterRadiusMM + 3.0f;
            Vector3 c = Frame.vecPosition + Frame.vecLocalZ * (0.5f * (ZMinMM + ZMaxMM));
            float halfZ = 0.5f * (ZMaxMM - ZMinMM) + 3.0f;
            float ext = MathF.Max(pad, halfZ) + 2.0f;
            BBox3 box = new(c - new Vector3(ext), c + new Vector3(ext));
            return new Voxels(this, box);
        }
    }

    /// <summary>
    /// Aerospace 90° Planar Orthogrid Waffle Bulkhead / Avionics Deck Panel in any <see cref="LocalFrame"/>:
    ///   - Continuous flat skin plate + orthogonal X &amp; Y stiffener ribs + solid perimeter frame + smooth pocket fillets!
    /// </summary>
    public sealed class PlanarOrthogrid : IImplicit
    {
        public readonly float SizeXMM, SizeYMM, SkinThickMM, RibHeightMM;
        public readonly int BaysX, BaysY;
        public readonly float RibHalfWidthXMM, RibHalfWidthYMM, BorderWidthMM;
        public readonly float CornerFilletMM, RootFilletMM, PitchXMM, PitchYMM;
        public readonly LocalFrame Frame;

        public PlanarOrthogrid(
            float sizeXMM = 72.0f,
            float sizeYMM = 72.0f,
            float skinThickMM = 1.4f,
            float ribHeightMM = 4.6f,
            int baysX = 5,
            int baysY = 5,
            float ribWidthXMM = 1.6f,
            float ribWidthYMM = 1.6f,
            float borderWidthMM = 2.6f,
            float cornerFilletMM = 1.2f,
            float rootFilletMM = 0.55f,
            LocalFrame? frame = null)
        {
            SizeXMM = MathF.Max(sizeXMM, 8.0f);
            SizeYMM = MathF.Max(sizeYMM, 8.0f);
            SkinThickMM = MathF.Max(skinThickMM, 0.4f);
            RibHeightMM = MathF.Max(ribHeightMM, 0.4f);
            BaysX = Math.Max(1, baysX);
            BaysY = Math.Max(1, baysY);
            RibHalfWidthXMM = 0.5f * MathF.Max(ribWidthXMM, 0.4f);
            RibHalfWidthYMM = 0.5f * MathF.Max(ribWidthYMM, 0.4f);
            BorderWidthMM = MathF.Max(borderWidthMM, 0.6f);
            CornerFilletMM = cornerFilletMM;
            RootFilletMM = rootFilletMM;
            Frame = frame ?? LocalFrame.World;

            PitchXMM = (SizeXMM - 2.0f * BorderWidthMM) / BaysX;
            PitchYMM = (SizeYMM - 2.0f * BorderWidthMM) / BaysY;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float fSignedDistance(in Vector3 pRaw)
        {
            Vector3 p = Frame.vecToLocal(AeroSdf.PhaseShift(pRaw));
            float hx = 0.5f * SizeXMM, hy = 0.5f * SizeYMM;
            float totalH = SkinThickMM + RibHeightMM;

            // Outer panel envelope [ -hx..hx, -hy..hy, 0..totalH ] with subtle 1.5 mm exterior corner rounding
            float dXYOuter = SdfOps.SdBox2D(MathF.Abs(p.X) - (hx - 1.5f), MathF.Abs(p.Y) - (hy - 1.5f)) - 1.5f;
            float dSkin = SdfOps.SdBox2D(dXYOuter, MathF.Max(-p.Z, p.Z - SkinThickMM));

            // Orthogonal interior ribs aligned cleanly to integer bays inside the border frame
            float xOrigin = -hx + BorderWidthMM;
            float yOrigin = -hy + BorderWidthMM;
            float dRibX = MathF.Abs(AeroSdf.WrapSym(p.X - xOrigin, PitchXMM)) - RibHalfWidthXMM;
            float dRibY = MathF.Abs(AeroSdf.WrapSym(p.Y - yOrigin, PitchYMM)) - RibHalfWidthYMM;

            // Solid perimeter border frame
            float dInnerPocketDomain = SdfOps.SdBox2D(MathF.Abs(p.X) - (hx - BorderWidthMM), MathF.Abs(p.Y) - (hy - BorderWidthMM));
            float dBorder = -dInnerPocketDomain;

            float dGrid2D = SdfOps.SmoothMinC2(SdfOps.SmoothMinC2(dRibX, dRibY, CornerFilletMM), dBorder, CornerFilletMM);
            float dRibBand = SdfOps.SdBox2D(dXYOuter, MathF.Max(-p.Z, p.Z - totalH));
            float dRibs = MathF.Max(dGrid2D, dRibBand);

            return SdfOps.SmoothMinC2(dSkin, dRibs, RootFilletMM);
        }

        public Voxels voxConstruct()
        {
            float ext = 0.5f * MathF.Sqrt(SizeXMM * SizeXMM + SizeYMM * SizeYMM) + SkinThickMM + RibHeightMM + 4.0f;
            Vector3 c = Frame.vecPosition + Frame.vecLocalZ * (0.5f * (SkinThickMM + RibHeightMM));
            BBox3 box = new(c - new Vector3(ext), c + new Vector3(ext));
            return new Voxels(this, box);
        }
    }

    /// <summary>
    /// Conformal 90° Aerospace Orthogrid wrapped onto ANY curved axisymmetric contour <see cref="LineModulation"/> R(u)
    /// (vases, rocket nozzles, ogive fairings, contoured tanks!).
    /// Supports both hermetic inner-skin mode (<c>solidInnerSkin = true</c>) and open waffle-cage mode (<c>solidInnerSkin = false</c>).
    /// </summary>
    public sealed class ConformalOrthogridShell : IImplicit
    {
        public readonly LineModulation OuterContour;
        public readonly float HeightMM, SkinWallMM, RibHeightMM;
        public readonly int MeridianStringers, HoopBays;
        public readonly float StringerHalfWMM, HoopHalfWMM, HoopPitchMM, AngularPitchRad;
        public readonly float NodeFilletMM, RootFilletMM, MaxRadiusMM;
        public readonly bool SolidInnerSkin, SelfSupportingHoopBevel;

        public ConformalOrthogridShell(
            LineModulation outerContour,
            float heightMM = 100.0f,
            float skinWallMM = 1.6f,
            float ribHeightMM = 2.8f,
            int meridianStringers = 16,
            int hoopBays = 8,
            float stringerWidthMM = 2.0f,
            float hoopWidthMM = 2.2f,
            bool solidInnerSkin = true,
            bool selfSupportingHoopBevel = true,
            float nodeFilletMM = 0.85f,
            float rootFilletMM = 0.50f)
        {
            OuterContour = outerContour;
            HeightMM = MathF.Max(heightMM, 8.0f);
            SkinWallMM = MathF.Max(skinWallMM, 0.5f);
            RibHeightMM = MathF.Max(ribHeightMM, 0.5f);
            MeridianStringers = Math.Max(4, meridianStringers);
            HoopBays = Math.Max(2, hoopBays);
            StringerHalfWMM = 0.5f * MathF.Max(stringerWidthMM, 0.5f);
            HoopHalfWMM = 0.5f * MathF.Max(hoopWidthMM, 0.5f);
            SolidInnerSkin = solidInnerSkin;
            SelfSupportingHoopBevel = selfSupportingHoopBevel;
            NodeFilletMM = nodeFilletMM;
            RootFilletMM = rootFilletMM;

            AngularPitchRad = (2.0f * MathF.PI) / MeridianStringers;
            HoopPitchMM = (HeightMM - 2.0f * (HoopHalfWMM + 1.0f)) / HoopBays;

            float rMax = 0.0f;
            for (int i = 0; i <= 64; i++) rMax = MathF.Max(rMax, outerContour.fGetModulation(i / 64.0f));
            MaxRadiusMM = rMax;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public float fSignedDistance(in Vector3 pRaw)
        {
            Vector3 p = AeroSdf.PhaseShift(pRaw);
            float r = MathF.Sqrt(p.X * p.X + p.Y * p.Y);
            float theta = MathF.Atan2(p.Y, p.X);
            float u = Math.Clamp(p.Z / HeightMM, 0.0f, 1.0f);

            float rOuter = OuterContour.fGetModulation(u);
            float rSkinOut = rOuter - RibHeightMM;
            float rInner = rSkinOut - SkinWallMM;

            // Approximate slope factor cos(alpha) so wall thickness stays uniform along steep curves!
            float du = 0.008f;
            float drdz = (OuterContour.fGetModulation(Math.Min(1.0f, u + du)) - OuterContour.fGetModulation(Math.Max(0.0f, u - du)))
                       / (MathF.Max(Math.Min(1.0f, u + du) - Math.Max(0.0f, u - du), 1e-4f) * HeightMM);
            float invSlope = 1.0f / MathF.Sqrt(1.0f + drdz * drdz);

            float dZ = MathF.Max(-p.Z, p.Z - HeightMM);

            // 1. Meridian (0°) stringers maintaining physical rib width along curved contour
            float sArc = r * AeroSdf.WrapSym(theta, AngularPitchRad);
            float dStringer = MathF.Abs(sArc) - StringerHalfWMM;

            // 2. Latitude (90°) hoop rings along Z with optional 45° self-supporting bevel
            float zFirst = HoopHalfWMM + 1.0f;
            float zLocal = AeroSdf.WrapSym(p.Z - zFirst, HoopPitchMM);
            float hAboveSkin = Math.Clamp((r - rSkinOut) * invSlope, 0.0f, RibHeightMM);
            float dHoop = (SelfSupportingHoopBevel && zLocal < 0.0f)
                ? MathF.Max(-(HoopHalfWMM + (RibHeightMM - hAboveSkin) * 0.65f) - zLocal, zLocal - HoopHalfWMM)
                : MathF.Abs(zLocal) - HoopHalfWMM;

            float dGrid2D = SdfOps.SmoothMinC2(dStringer, dHoop, NodeFilletMM);

            // Rib radial band: [rSkinOut..rOuter] if solid skin, or full [rInner..rOuter] if open waffle cage!
            float rBandIn = SolidInnerSkin ? (rSkinOut - 0.5f * SkinWallMM) : rInner;
            float dRibRadial = MathF.Max((rBandIn - r) * invSlope, (r - rOuter) * invSlope);
            float dRibs = MathF.Max(dGrid2D, SdfOps.SdBox2D(dRibRadial, dZ));

            if (!SolidInnerSkin) return dRibs;

            float dSkinRadial = MathF.Max((rInner - r) * invSlope, (r - rSkinOut) * invSlope);
            float dSkin = SdfOps.SdBox2D(dSkinRadial, dZ);
            return SdfOps.SmoothMinC2(dSkin, dRibs, RootFilletMM);
        }

        public Voxels voxConstruct()
        {
            float pad = MaxRadiusMM + 4.0f;
            BBox3 box = new(new Vector3(-pad, -pad, -2.5f), new Vector3(pad, pad, HeightMM + 2.5f));
            return new Voxels(this, box);
        }
    }
}
