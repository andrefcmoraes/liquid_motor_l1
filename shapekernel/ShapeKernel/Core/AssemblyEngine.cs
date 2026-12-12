// =============================================================================
// ShapeKernel v2.1 (Newton-Class Core) — Parametric Assembly Engine &
// Typed Mating Interfaces:
//   - MatingInterface: strongly typed mechanical/fluid flange interface contract
//     so downstream subsystems (injectors, valves, ducts) auto-adapt 1:1!
//   - EngineeringAssembly: automated NxN Boolean DFA clash matrix + QEM export
//     + L-PBF DfAM Physics Audit + unified Newton Certification Report!
// =============================================================================

using System;
using System.Collections.Generic;
using System.IO;
using System.Numerics;
using System.Text;
using PicoGK;

namespace ShapeKernel
{
    /// <summary>
    /// Typed mechanical &amp; sealing interface contract exported by one subsystem (e.g., a Thrust Chamber)
    /// and consumed by a mating subsystem (e.g., a Monolithic Injector Head) for 1:1 automatic sizing!
    /// </summary>
    public sealed class MatingInterface
    {
        public string     Name               { get; init; } = "Interface";
        public LocalFrame Frame              { get; init; } = LocalFrame.World;
        public int        BoltCount          { get; init; } = 6;
        public float      BoltPhaseOffsetRad { get; init; } = -0.5f * MathF.PI;
        public float      BcdRadiusMM        { get; init; } = 18.0f;
        public float      BoltHoleDiaMM      { get; init; } = 4.4f;
        public float      EarRadiusMM        { get; init; } = 3.8f;
        public float      RimBaseRadiusMM    { get; init; } = 15.5f;
        public float      BoreRadiusMM       { get; init; } = 11.0f;
        public float      OuterBodyRadiusMM  { get; init; } = 12.0f;
        public float      ORingMeanRadiusMM  { get; init; } = 13.5f;
        public float      ORingCordDiaMM     { get; init; } = 1.78f;
    }

    /// <summary>Registered hardware or fluid component inside an <see cref="EngineeringAssembly"/>.</summary>
    public sealed class AssemblyPart
    {
        public string         Name          { get; init; } = "";
        public string         FileNameStl   { get; init; } = "";
        public Voxels         Voxels        { get; init; } = null!;
        public AeroMaterial   Material      { get; init; } = AeroMaterial.SS316L;
        public QemPreset      QemPreset     { get; init; } = QemPreset.Metrological;
        public DfamBuildSpec? DfamSpec      { get; init; } // Null = skip DfAM (e.g., fluid cores or consumable grains)
        public IImplicit?     SourceSdf     { get; init; }
        public bool           CheckClashes  { get; init; } = true;
    }

    /// <summary>
    /// Newton-class system assembly verifier: runs full N×N Boolean DFA clash matrix,
    /// QEM .STL/.3MF export, and L-PBF DfAM overhang/wall certification in a single call!
    /// </summary>
    public sealed class EngineeringAssembly
    {
        public string AssemblyName { get; }
        private readonly List<AssemblyPart> m_parts = new();
        private readonly HashSet<(string, string)> m_ignoreClashPairs = new();

        public EngineeringAssembly(string assemblyName) => AssemblyName = assemblyName;

        public EngineeringAssembly Add(AssemblyPart part)
        {
            m_parts.Add(part ?? throw new ArgumentNullException(nameof(part)));
            return this;
        }

        /// <summary>Exempts a specific pair from the clash check (e.g., fluid core intentionally inside a solid envelope).</summary>
        public EngineeringAssembly IgnoreClashBetween(string nameA, string nameB)
        {
            m_ignoreClashPairs.Add((nameA, nameB));
            m_ignoreClashPairs.Add((nameB, nameA));
            return this;
        }

        public bool CertifyAndExport(string outDir, string? headerNotes = null, string reportFileName = "Newton_System_Certification_Report.txt")
        {
            Directory.CreateDirectory(outDir);
            var sb = new StringBuilder();
            sb.AppendLine("==============================================================================================================");
            sb.AppendLine($" SHAPEKERNEL v2.1 (NEWTON-CLASS CEM) — SYSTEM CERTIFICATION REPORT: {AssemblyName}");
            sb.AppendLine($" Voxel Resolution = {Library.fVoxelSizeMM:F3} mm | Registered Parts = {m_parts.Count}");
            sb.AppendLine("==============================================================================================================");
            if (!string.IsNullOrWhiteSpace(headerNotes))
            {
                sb.AppendLine(headerNotes.TrimEnd());
                sb.AppendLine("--------------------------------------------------------------------------------------------------------------");
            }

            // 1. Export all parts with QEM + Watertight Mesh Audit
            var meshReports = new Dictionary<string, MeshAuditReport>();
            bool allMeshPass = true;
            double totalHardwareMassG = 0.0;

            sb.AppendLine(" [1. MESH TOPOLOGY, QEM OPTIMIZATION & MASS AUDIT]");
            foreach (var p in m_parts)
            {
                string stlPath = Path.Combine(outDir, p.FileNameStl);
                var rep = Sh.ExportPart(p.Voxels, stlPath, p.Material, p.QemPreset);
                meshReports[p.Name] = rep;
                if (rep.OpenBoundaryEdges != 0 || rep.NonManifoldEdges != 0) allMeshPass = false;
                if (p.DfamSpec != null) totalHardwareMassG += rep.MassGrams(p.Material);
                sb.AppendLine("   " + rep.FormatSummary(p.Material));
            }
            sb.AppendLine($"   Total Certified Metallic/Structural Hardware Mass = {totalHardwareMassG:F1} g");
            sb.AppendLine("--------------------------------------------------------------------------------------------------------------");

            // 2. Automated L-PBF DfAM Physics Gate (Overhang %, Min-Wall %, Trapped Powder)
            bool allDfamPass = true;
            sb.AppendLine(" [2. AUTOMATED L-PBF / SLM DFAM PHYSICS GATE]");
            foreach (var p in m_parts)
            {
                if (p.DfamSpec == null) continue;
                var dfam = DfamPhysicsAuditor.Audit(p.Name, p.Voxels, p.Material, p.DfamSpec, p.SourceSdf, meshReports[p.Name]);
                if (!dfam.AllPassed) allDfamPass = false;
                sb.AppendLine("   " + dfam.FormatSummaryLine());
                if (dfam.OverhangAreaMM2 > 0.1)
                    sb.AppendLine($"       Worst Overhang = {dfam.WorstOverhangAngleDeg:F1}° @ ({dfam.WorstOverhangPointMM.X:F1}, {dfam.WorstOverhangPointMM.Y:F1}, {dfam.WorstOverhangPointMM.Z:F1}) mm");
            }
            sb.AppendLine("--------------------------------------------------------------------------------------------------------------");

            // 3. Full N×N Boolean DFA Clash Matrix
            bool allClashPass = true;
            int pairsChecked = 0, pairsPassed = 0;
            sb.AppendLine(" [3. N×N BOOLEAN DESIGN-FOR-ASSEMBLY (DFA) CLASH MATRIX]");
            for (int i = 0; i < m_parts.Count; i++)
            {
                if (!m_parts[i].CheckClashes) continue;
                for (int j = i + 1; j < m_parts.Count; j++)
                {
                    if (!m_parts[j].CheckClashes) continue;
                    if (m_ignoreClashPairs.Contains((m_parts[i].Name, m_parts[j].Name))) continue;

                    float clash = m_parts[i].Voxels.fClashVolumeMM3(m_parts[j].Voxels);
                    pairsChecked++;
                    bool ok = clash == 0.0f;
                    if (ok) pairsPassed++; else allClashPass = false;
                    sb.AppendLine($"   [{(ok ? "PASS" : "CLASH")}] {m_parts[i].Name} <-> {m_parts[j].Name} : {clash:F4} mm³");
                }
            }
            sb.AppendLine($"   DFA Clash Score: {pairsPassed}/{pairsChecked} pairs ZERO interference");
            sb.AppendLine("==============================================================================================================");
            bool overall = allMeshPass && allDfamPass && allClashPass;
            sb.AppendLine($" OVERALL NEWTON v2.1 SYSTEM VERDICT: {(overall ? "CERTIFIED PASS 100%" : "REVIEW WARNINGS ABOVE")}");
            sb.AppendLine("==============================================================================================================");

            string text = sb.ToString();
            File.WriteAllText(Path.Combine(outDir, reportFileName), text);
            Console.WriteLine("\n" + text);
            return overall;
        }
    }
}
