// =============================================================================
// PicoGK.Aero — Aerospace Materials, QEM Precision Presets, BSP ISO 228-1 Specs
// and Comprehensive Mesh Audit Reports (directly inside namespace PicoGK!)
// =============================================================================

using System;
using System.Numerics;

namespace PicoGK
{
    /// <summary>
    /// Precision presets for Adaptive Garland-Heckbert QEM Mesh Optimization.
    /// Tolerance is physical RMS perpendicular surface deviation in millimeters.
    /// </summary>
    public readonly struct QemPreset
    {
        public readonly string Name;
        public readonly double MaxErrorMM;
        public readonly double MinTriangleRatio;

        public QemPreset(string name, double maxErrorMM, double minTriangleRatio = 0.04)
        {
            Name = name;
            MaxErrorMM = maxErrorMM;
            MinTriangleRatio = minTriangleRatio;
        }

        /// <summary>Lossless coplanar-only simplification (2 um limit) — collapses flat faces with near-zero deviation.</summary>
        public static readonly QemPreset LosslessFlatOnly = new("LosslessFlatOnly", 0.002, 0.04);

        /// <summary>Ultra-high metrological fidelity (10 um limit) — precision O-ring grooves, threads &amp; seals.</summary>
        public static readonly QemPreset Metrological     = new("Metrological",     0.010, 0.04);

        /// <summary>Recommended default for Metal 3D Printing L-PBF (25 um limit — 4x tighter than ±100 um L-PBF tolerance, -80% to -92% STL size).</summary>
        public static readonly QemPreset MetalLPBF        = new("MetalLPBF",        0.025, 0.04);

        /// <summary>Ultra-lightweight web/CAD/quoting preview (45 um limit, -88% to -95% STL size).</summary>
        public static readonly QemPreset LightweightCad   = new("LightweightCad",   0.045, 0.03);

        /// <summary>Disabled — raw OpenVDB mesh sanitized only (zero edge collapses).</summary>
        public static readonly QemPreset RawSanitizedOnly = new("RawSanitizedOnly", 0.000, 1.00);
    }

    /// <summary>
    /// Aerospace L-PBF alloy &amp; propellant physical property definitions.
    /// </summary>
    public readonly struct AeroMaterial
    {
        public readonly string Name;
        public readonly double DensityGPerCm3;
        public readonly double YoungsModulusGPa;
        public readonly double PoissonsRatio;
        public readonly double YieldStrengthMPa;
        public readonly double UltimateStrengthMPa;

        public AeroMaterial(string name, double rho, double eGpa, double nu, double syMpa, double sutMpa)
        {
            Name = name;
            DensityGPerCm3 = rho;
            YoungsModulusGPa = eGpa;
            PoissonsRatio = nu;
            YieldStrengthMPa = syMpa;
            UltimateStrengthMPa = sutMpa;
        }

        public static readonly AeroMaterial Al6061_RAM2  = new("Al6061-T6",   2.70,  68.9, 0.33,  250.0,  310.0);
        public static readonly AeroMaterial AlSi10Mg     = new("AlSi10Mg",    2.67,  71.0, 0.33,  240.0,  360.0);
        public static readonly AeroMaterial Ti6Al4V      = new("Ti6Al4V",     4.43, 114.0, 0.34,  950.0, 1050.0);
        public static readonly AeroMaterial Inconel718   = new("Inconel718",  8.19, 200.0, 0.29, 1035.0, 1240.0);
        public static readonly AeroMaterial SS316L       = new("SS316L",      7.99, 193.0, 0.30,  450.0,  620.0);
        public static readonly AeroMaterial CuCrZr       = new("CuCrZr",      8.90, 128.0, 0.34,  280.0,  390.0);
        public static readonly AeroMaterial N2O_Liq_20C  = new("N2O@20C",     0.785,  0.0, 0.00,    0.0,    0.0);
        public static readonly AeroMaterial N2O_Liq_10C  = new("N2O@10C",     0.856,  0.0, 0.00,    0.0,    0.0);
    }

    /// <summary>
    /// ISO 228-1 Parallel BSP (G-series) threaded port dimensional specifications for L-PBF bosses + Dowty bonded seals.
    /// </summary>
    public readonly struct BspPortSpec
    {
        public readonly string Designation;
        public readonly float TapDrillRadiusMM;
        public readonly float RecommendedThroatRadiusMM;
        public readonly float BossOuterRadiusMM;
        public readonly float ThreadDepthMM;
        public readonly float LeadInChamferMM;

        public BspPortSpec(string designation, float tapDrillDiaMM, float throatDiaMM, float bossOdMM, float threadDepthMM, float chamferMM = 1.0f)
        {
            Designation = designation;
            TapDrillRadiusMM = 0.5f * tapDrillDiaMM;
            RecommendedThroatRadiusMM = 0.5f * throatDiaMM;
            BossOuterRadiusMM = 0.5f * bossOdMM;
            ThreadDepthMM = threadDepthMM;
            LeadInChamferMM = chamferMM;
        }

        public static readonly BspPortSpec G_1_8 = new("G 1/8\" BSP",  8.80f,  6.00f, 18.0f, 10.0f, 0.8f);
        public static readonly BspPortSpec G_1_4 = new("G 1/4\" BSP", 11.80f,  8.50f, 23.0f, 12.5f, 0.9f);
        public static readonly BspPortSpec G_3_8 = new("G 3/8\" BSP", 15.25f, 11.50f, 28.0f, 14.0f, 1.0f);
        public static readonly BspPortSpec G_1_2 = new("G 1/2\" BSP", 18.65f, 15.00f, 33.0f, 16.0f, 1.1f);
        public static readonly BspPortSpec G_3_4 = new("G 3/4\" BSP", 24.10f, 20.00f, 40.0f, 18.0f, 1.2f);
        public static readonly BspPortSpec G_1   = new("G 1\" BSP",   30.30f, 25.00f, 48.0f, 20.0f, 1.4f);
    }

    /// <summary>
    /// Full topological, geometric accuracy, mass, and file-size audit report returned by PicoGK.Aero exports.
    /// </summary>
    public struct MeshAuditReport
    {
        public string FileName;
        public int OriginalTriangles;
        public int FinalTriangles;
        public int SanitizedSlivers;
        public int Vertices;
        public int ManifoldEdges;
        public int OpenBoundaryEdges;
        public int NonManifoldEdges;
        public int ConnectedShells;
        public long EulerCharacteristic;

        public double OriginalVolumeMM3;
        public double VolumeMM3;
        public double SurfaceAreaMM2;
        public double RmsErrorUm;
        public double MaxErrorUm;
        public double VolumeDiffPct;

        public long StlFileBytes;
        public long ThreeMfFileBytes;
        public double ElapsedSeconds;

        public Vector3 MinBounds;
        public Vector3 MaxBounds;
        public bool IsWatertight2Manifold;

        public readonly double VolumeCm3 => VolumeMM3 / 1000.0;
        public readonly double StlSizeMB => StlFileBytes / 1048576.0;
        public readonly double ThreeMfSizeMB => ThreeMfFileBytes / 1048576.0;
        public readonly double TriangleReductionPct => OriginalTriangles > 0 ? 100.0 * (1.0 - (double)FinalTriangles / OriginalTriangles) : 0.0;
        public readonly double MassGrams(AeroMaterial mat) => VolumeCm3 * mat.DensityGPerCm3;

        public readonly string FormatSummary(AeroMaterial mat)
        {
            string status = IsWatertight2Manifold ? "PASS 100%" : "FAIL";
            string optTag = OriginalTriangles > FinalTriangles
                ? $"-{TriangleReductionPct:F1}% ({OriginalTriangles:N0}->{FinalTriangles:N0}) | RMS={RmsErrorUm:F1}um"
                : $"F={FinalTriangles:N0} (raw)";
            string mfTag = ThreeMfFileBytes > 0 ? $" | 3MF={ThreeMfSizeMB:F2}MB" : "";
            return $"  {FileName,-38} | {status,-9} | {optTag,-34} | Open/NM={OpenBoundaryEdges}/{NonManifoldEdges} | Shells={ConnectedShells} | {mat.Name}={MassGrams(mat),7:F1}g | STL={StlSizeMB,5:F2}MB{mfTag}";
        }
    }
}
