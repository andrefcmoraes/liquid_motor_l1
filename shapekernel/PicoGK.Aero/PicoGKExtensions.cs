// =============================================================================
// PicoGK.Aero — First-Class Extension Methods on PicoGK.Mesh & PicoGK.Voxels!
// Directly inside namespace PicoGK: zero extra `using` required!
// =============================================================================

using System;
using System.Diagnostics;
using System.IO;

namespace PicoGK
{
    /// <summary>
    /// Seamless aerospace extensions directly on <see cref="Mesh"/> and <see cref="Voxels"/>.
    /// </summary>
    public static class PicoGKAeroExtensions
    {
        // =====================================================================
        // MESH EXTENSIONS: QEM DECIMATION, .STL / .3MF EXPORT & CONTINUITY AUDIT
        // =====================================================================

        /// <summary>
        /// Decimates a <see cref="Mesh"/> in memory using Adaptive Garland-Heckbert QEM with strict
        /// 2-Manifold Link Condition preservation, returning a new watertight <see cref="Mesh"/>.
        /// </summary>
        public static Mesh mshDecimateQem(this Mesh msh, QemPreset preset, out MeshAuditReport report)
            => msh.mshDecimateQem(preset.MaxErrorMM, preset.MinTriangleRatio, out report);

        /// <summary>
        /// Decimates a <see cref="Mesh"/> in memory up to <paramref name="fMaxErrorMM"/> RMS surface error
        /// (e.g., 0.025 mm = 25 um for L-PBF metal printing) while guaranteeing Open/NM = 0/0.
        /// </summary>
        public static Mesh mshDecimateQem(
            this Mesh msh,
            double fMaxErrorMM,
            double fMinTriRatio,
            out MeshAuditReport report)
        {
            var sw = Stopwatch.StartNew();
            var raw = AeroMeshCore.ExtractFromPicoGK(msh);
            var stRaw = AeroMeshCore.AnalyzeBuffer(raw, "InMemoryMesh");
            var (opt, maxAccMM, rmsMM) = AeroMeshCore.DecimateQem(raw, fMaxErrorMM, fMinTriRatio);
            var stOpt = AeroMeshCore.AnalyzeBuffer(opt, "InMemoryMesh");
            sw.Stop();

            stOpt.OriginalTriangles = stRaw.FinalTriangles;
            stOpt.OriginalVolumeMM3 = stRaw.VolumeMM3;
            stOpt.RmsErrorUm = rmsMM * 1000.0;
            stOpt.MaxErrorUm = maxAccMM * 1000.0;
            stOpt.VolumeDiffPct = stRaw.VolumeMM3 > 1e-9 ? 100.0 * Math.Abs(stOpt.VolumeMM3 - stRaw.VolumeMM3) / stRaw.VolumeMM3 : 0.0;
            stOpt.ElapsedSeconds = sw.Elapsed.TotalSeconds;
            report = stOpt;

            return AeroMeshCore.ToPicoGKMesh(opt);
        }

        /// <summary>
        /// Keeps only the largest watertight connected shell (strips any stray sub-voxel specks).
        /// </summary>
        public static Mesh mshKeepLargestShell(this Mesh msh, out int nRemovedShells)
        {
            var buf = AeroMeshCore.ExtractFromPicoGK(msh);
            var filtered = AeroMeshCore.FilterShells(buf, keepOnlyLargest: true, minShellAbsVolMM3: 0.0, out nRemovedShells);
            return AeroMeshCore.ToPicoGKMesh(filtered);
        }

        /// <summary>
        /// Removes micro-cavities or floating specks smaller than <paramref name="fMinShellVolMM3"/>.
        /// </summary>
        public static Mesh mshRemoveMicroShells(this Mesh msh, double fMinShellVolMM3, out int nRemovedShells)
        {
            var buf = AeroMeshCore.ExtractFromPicoGK(msh);
            var filtered = AeroMeshCore.FilterShells(buf, keepOnlyLargest: false, minShellAbsVolMM3: fMinShellVolMM3, out nRemovedShells);
            return AeroMeshCore.ToPicoGKMesh(filtered);
        }

        /// <summary>
        /// Runs a full topological continuity audit (Open/Non-Manifold edges, Connected Shells, Volume, Euler characteristic).
        /// </summary>
        public static MeshAuditReport AnalyzeContinuity(this Mesh msh, string strLabel = "Mesh")
        {
            var buf = AeroMeshCore.ExtractFromPicoGK(msh);
            return AeroMeshCore.AnalyzeBuffer(buf, strLabel);
        }

        /// <summary>
        /// Exports a <see cref="Mesh"/> directly to standard compressed indexed <c>.3mf</c> format.
        /// </summary>
        public static long SaveTo3mfFile(this Mesh msh, string strPath, string strPartName = "PicoGK_Aero_Part")
        {
            var buf = AeroMeshCore.ExtractFromPicoGK(msh);
            return AeroMeshCore.Write3mf(buf, strPath, strPartName);
        }

        /// <summary>
        /// Sanitizes, adaptively optimizes via QEM, audits watertightness, and writes Binary <c>.stl</c>
        /// (plus optional indexed <c>.3mf</c>) in a single call!
        /// </summary>
        public static MeshAuditReport SaveOptimizedStl(
            this Mesh msh,
            string strStlPath,
            QemPreset preset,
            bool bAlsoSave3mf = true,
            string strHeaderTag = "PicoGK.Aero Optimized Watertight 2-Manifold STL")
        {
            return msh.SaveOptimizedStl(strStlPath, preset.MaxErrorMM, preset.MinTriangleRatio, bAlsoSave3mf, strHeaderTag);
        }

        /// <summary>
        /// Sanitizes, adaptively optimizes via QEM (default <c>0.025 mm = 25 um</c> L-PBF tolerance),
        /// audits watertightness (<c>Open/NM = 0/0</c>), and writes Binary <c>.stl</c> + optional <c>.3mf</c>.
        /// </summary>
        public static MeshAuditReport SaveOptimizedStl(
            this Mesh msh,
            string strStlPath,
            double fMaxErrorMM = 0.025,
            double fMinTriRatio = 0.04,
            bool bAlsoSave3mf = true,
            string strHeaderTag = "PicoGK.Aero Optimized Watertight 2-Manifold STL")
        {
            var sw = Stopwatch.StartNew();
            string fileName = Path.GetFileName(strStlPath);
            var raw = AeroMeshCore.ExtractFromPicoGK(msh);
            // Strip microscopic sub-voxel OpenVDB rounding pinpricks (< 0.05 mm³) while preserving all real shells/cavities!
            raw = AeroMeshCore.FilterShells(raw, keepOnlyLargest: false, minShellAbsVolMM3: 0.05, out _);
            var stRaw = AeroMeshCore.AnalyzeBuffer(raw, fileName);

            var (opt, maxAccMM, rmsMM) = AeroMeshCore.DecimateQem(raw, fMaxErrorMM, fMinTriRatio);
            var report = AeroMeshCore.AnalyzeBuffer(opt, fileName);

            report.OriginalTriangles = stRaw.FinalTriangles;
            report.OriginalVolumeMM3 = stRaw.VolumeMM3;
            report.RmsErrorUm = rmsMM * 1000.0;
            report.MaxErrorUm = maxAccMM * 1000.0;
            report.VolumeDiffPct = stRaw.VolumeMM3 > 1e-9 ? 100.0 * Math.Abs(report.VolumeMM3 - stRaw.VolumeMM3) / stRaw.VolumeMM3 : 0.0;

            report.StlFileBytes = AeroMeshCore.WriteBinaryStl(opt, strStlPath, strHeaderTag);
            if (bAlsoSave3mf)
            {
                string mfPath = Path.ChangeExtension(strStlPath, ".3mf");
                report.ThreeMfFileBytes = AeroMeshCore.Write3mf(opt, mfPath, Path.GetFileNameWithoutExtension(strStlPath));
            }
            sw.Stop();
            report.ElapsedSeconds = sw.Elapsed.TotalSeconds;
            return report;
        }

        // =====================================================================
        // VOXELS EXTENSIONS: 1-LINE OPTIMIZED EXPORT, BOOLEAN CLASH & MASS AUDIT
        // =====================================================================

        /// <summary>
        /// Converts <see cref="Voxels"/> to a watertight mesh, applies QEM optimization (<see cref="QemPreset"/>),
        /// verifies <c>Open/NM = 0/0</c>, and writes Binary <c>.stl</c> (+ optional <c>.3mf</c>) in one call!
        /// </summary>
        public static MeshAuditReport SaveOptimizedStl(
            this Voxels vox,
            string strStlPath,
            QemPreset preset,
            bool bAlsoSave3mf = true,
            string strHeaderTag = "PicoGK.Aero Optimized Watertight 2-Manifold STL")
        {
            using var msh = new Mesh(vox);
            return msh.SaveOptimizedStl(strStlPath, preset, bAlsoSave3mf, strHeaderTag);
        }

        /// <summary>
        /// Converts <see cref="Voxels"/> to a watertight mesh, applies QEM optimization (default 25 um),
        /// verifies <c>Open/NM = 0/0</c>, and writes Binary <c>.stl</c> (+ optional <c>.3mf</c>).
        /// </summary>
        public static MeshAuditReport SaveOptimizedStl(
            this Voxels vox,
            string strStlPath,
            double fMaxErrorMM = 0.025,
            double fMinTriRatio = 0.04,
            bool bAlsoSave3mf = true,
            string strHeaderTag = "PicoGK.Aero Optimized Watertight 2-Manifold STL")
        {
            using var msh = new Mesh(vox);
            return msh.SaveOptimizedStl(strStlPath, fMaxErrorMM, fMinTriRatio, bAlsoSave3mf, strHeaderTag);
        }

        /// <summary>
        /// Returns an optimized watertight <see cref="Mesh"/> directly from <see cref="Voxels"/> (ready for Viewer or export).
        /// </summary>
        public static Mesh mshAsOptimizedMesh(this Voxels vox, QemPreset preset, out MeshAuditReport report)
        {
            using var raw = new Mesh(vox);
            return raw.mshDecimateQem(preset, out report);
        }

        /// <summary>
        /// Computes exact Boolean intersection clash volume in mm³ between two <see cref="Voxels"/> bodies.
        /// </summary>
        public static float fClashVolumeMM3(this Voxels vA, Voxels vB)
        {
            using var vInt = vA & vB;
            vInt.CalculateProperties(out float volMM3, out _);
            return volMM3;
        }

        /// <summary>
        /// Returns true if two <see cref="Voxels"/> bodies have zero physical collision (within optional tolerance in mm³).
        /// </summary>
        public static bool bHasZeroClash(this Voxels vA, Voxels vB, float fToleranceMM3 = 0.0f)
            => vA.fClashVolumeMM3(vB) <= fToleranceMM3;

        /// <summary>
        /// Computes exact solid volume (cm³) and mass (grams) for an <see cref="AeroMaterial"/>.
        /// </summary>
        public static double fMassGrams(this Voxels vox, AeroMaterial mat, out double volCm3)
        {
            vox.CalculateProperties(out float volMM3, out _);
            volCm3 = volMM3 / 1000.0;
            return volCm3 * mat.DensityGPerCm3;
        }
    }
}
