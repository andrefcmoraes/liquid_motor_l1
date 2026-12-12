// =============================================================================
// ShapeKernel — Concise Static Operations & Export Helpers (`Sh`, LEAP 71 style!)
// =============================================================================

using System;
using System.Globalization;
using System.IO;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Concise static helper class (<c>Sh.*</c>) for launching ShapeKernel (<see cref="Run(float, Action{string}, bool, string?)"/>),
    /// Voxels Booleans, morphological fillets, wall shelling, and 1-line PicoGK.Aero QEM-optimized exports.
    /// </summary>
    public static class Sh
    {
        /// <summary>
        /// Zero-boilerplate ShapeKernel entry point: configures OpenVDB voxel size, Output_STL directory,
        /// PicoGK.log file, and runs your geometry callback cleanly (closing viewer if <paramref name="bExitWhenDone"/> is true).
        /// </summary>
        public static void Run(float fVoxelSizeMM, Action<string> fnBuild, bool bExitWhenDone = true, string? strOutputDir = null)
        {
            float vox = Math.Clamp(fVoxelSizeMM, 0.05f, 2.0f);
            string outDir = strOutputDir ?? Path.Combine(AppContext.BaseDirectory, "Output_STL");
            Directory.CreateDirectory(outDir);
            string logPath = Path.Combine(outDir, "PicoGK.log");
            Library.Go(vox, () => fnBuild(outDir), logPath, bEndAppWithTask: bExitWhenDone);
        }

        /// <summary>
        /// CLI-aware ShapeKernel entry point: parses optional voxel size (InvariantCulture) and <c>--exit</c> / <c>--viewer</c> flags.
        /// </summary>
        public static void Run(string[] args, float fDefaultVoxelMM, Action<string> fnBuild, bool bExitByDefault = true, string? strOutputDir = null)
        {
            float vox = fDefaultVoxelMM;
            if (args.Length > 0 && float.TryParse(args[0], NumberStyles.Float, CultureInfo.InvariantCulture, out float custom))
                vox = custom;
            bool exit = bExitByDefault;
            if (Array.Exists(args, a => a.Equals("--viewer", StringComparison.OrdinalIgnoreCase))) exit = false;
            if (Array.Exists(args, a => a.Equals("--exit",   StringComparison.OrdinalIgnoreCase))) exit = true;
            Run(vox, fnBuild, exit, strOutputDir);
        }
        public static Voxels voxUnion(params Voxels[] parts)
        {
            var res = new Voxels();
            foreach (var p in parts) res += p;
            return res;
        }

        public static Voxels voxSubtract(Voxels basePart, params Voxels[] cutters)
        {
            var res = basePart.voxDuplicate();
            foreach (var c in cutters) res -= c;
            return res;
        }

        public static Voxels voxIntersect(Voxels a, Voxels b) => a & b;

        /// <summary>Applies a morphological concave/convex fillet via positive-then-negative OpenVDB offset.</summary>
        public static Voxels voxFilletUnion(Voxels a, Voxels b, float filletRadiusMM)
        {
            Voxels u = a + b;
            if (filletRadiusMM > 0.05f)
            {
                u.TripleOffset(filletRadiusMM);
            }
            return u;
        }

        /// <summary>Creates a hollow shell of exact thickness <paramref name="wallThickMM"/> around <paramref name="innerCore"/>.</summary>
        public static Voxels voxShellOutward(Voxels innerCore, float wallThickMM)
        {
            using var vOut = innerCore.voxOffset(wallThickMM);
            return vOut - innerCore;
        }

        /// <summary>
        /// 1-line aerospace export: QEM optimization (&lt;= 25 um default) + strict 2-manifold audit + .STL + .3MF!
        /// </summary>
        public static MeshAuditReport ExportPart(
            Voxels vPart,
            string strStlPath,
            AeroMaterial material,
            QemPreset? preset = null,
            bool bAlsoSave3mf = true)
        {
            var p = preset ?? QemPreset.MetalLPBF;
            var rep = vPart.SaveOptimizedStl(strStlPath, p, bAlsoSave3mf);
            Console.WriteLine(rep.FormatSummary(material));
            return rep;
        }
    }
}
