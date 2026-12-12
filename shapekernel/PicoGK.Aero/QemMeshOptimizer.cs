// =============================================================================
// PicoGK.Aero — High-Performance In-Memory Adaptive QEM Mesh Optimizer,
// Strict 2-Manifold Link-Condition Guard, Continuity Auditor & .STL/.3MF IO
// =============================================================================

using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text;

namespace PicoGK
{
    internal struct AeroSymMat4
    {
        public double M00, M01, M02, M03;
        public double M11, M12, M13;
        public double M22, M23;
        public double M33;

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public void AddPlane(double nx, double ny, double nz, double d, double w)
        {
            double wnx = w * nx, wny = w * ny, wnz = w * nz, wd = w * d;
            M00 += wnx * nx; M01 += wnx * ny; M02 += wnx * nz; M03 += wnx * d;
            M11 += wny * ny; M12 += wny * nz; M13 += wny * d;
            M22 += wnz * nz; M23 += wnz * d;
            M33 += wd  * d;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public static AeroSymMat4 Add(in AeroSymMat4 a, in AeroSymMat4 b) => new AeroSymMat4
        {
            M00 = a.M00 + b.M00, M01 = a.M01 + b.M01, M02 = a.M02 + b.M02, M03 = a.M03 + b.M03,
            M11 = a.M11 + b.M11, M12 = a.M12 + b.M12, M13 = a.M13 + b.M13,
            M22 = a.M22 + b.M22, M23 = a.M23 + b.M23,
            M33 = a.M33 + b.M33
        };

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public readonly double Evaluate(double x, double y, double z)
        {
            double val =
                M00 * x * x + 2.0 * M01 * x * y + 2.0 * M02 * x * z + 2.0 * M03 * x +
                M11 * y * y + 2.0 * M12 * y * z + 2.0 * M13 * y +
                M22 * z * z + 2.0 * M23 * z +
                M33;
            return val < 0.0 ? 0.0 : val;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        public readonly bool TrySolveOptimal(out double x, out double y, out double z)
        {
            double c00 = M11 * M22 - M12 * M12;
            double c01 = M02 * M12 - M01 * M22;
            double c02 = M01 * M12 - M02 * M11;
            double det = M00 * c00 + M01 * c01 + M02 * c02;

            double trace = M00 + M11 + M22;
            double scale = trace * trace * trace;
            if (Math.Abs(det) <= 1e-10 * Math.Max(scale, 1e-18))
            {
                x = y = z = 0.0;
                return false;
            }

            double c11 = M00 * M22 - M02 * M02;
            double c12 = M01 * M02 - M00 * M12;
            double c22 = M00 * M11 - M01 * M01;

            double invDet = -1.0 / det;
            x = (c00 * M03 + c01 * M13 + c02 * M23) * invDet;
            y = (c01 * M03 + c11 * M13 + c12 * M23) * invDet;
            z = (c02 * M03 + c12 * M13 + c22 * M23) * invDet;
            return double.IsFinite(x) && double.IsFinite(y) && double.IsFinite(z);
        }
    }

    internal readonly struct AeroEdgeOp
    {
        public readonly int U, V, VerU, VerV;
        public readonly float Px, Py, Pz;
        public AeroEdgeOp(int u, int v, int vu, int vv, float px, float py, float pz)
        {
            U = u; V = v; VerU = vu; VerV = vv; Px = px; Py = py; Pz = pz;
        }
    }

    internal readonly struct AeroQV : IEquatable<AeroQV>
    {
        public readonly long X, Y, Z;
        public AeroQV(in Vector3 v)
        {
            X = (long)Math.Round(v.X * 100000.0);
            Y = (long)Math.Round(v.Y * 100000.0);
            Z = (long)Math.Round(v.Z * 100000.0);
        }
        public bool Equals(AeroQV o) => X == o.X && Y == o.Y && Z == o.Z;
        public override bool Equals(object? obj) => obj is AeroQV q && Equals(q);
        public override int GetHashCode() => HashCode.Combine(X, Y, Z);
    }

    internal readonly struct AeroEK : IEquatable<AeroEK>
    {
        public readonly int A, B;
        public AeroEK(int u, int v) { if (u < v) { A = u; B = v; } else { A = v; B = u; } }
        public bool Equals(AeroEK o) => A == o.A && B == o.B;
        public override bool Equals(object? obj) => obj is AeroEK e && Equals(e);
        public override int GetHashCode() => HashCode.Combine(A, B);
    }

    internal sealed class IndexedMeshBuffer
    {
        public Vector3[] Verts;
        public int[] TriA, TriB, TriC;
        public int SanitizedSlivers;
        public int TriCount => TriA.Length;

        public IndexedMeshBuffer(Vector3[] verts, int[] ta, int[] tb, int[] tc, int slivers = 0)
        {
            Verts = verts; TriA = ta; TriB = tb; TriC = tc; SanitizedSlivers = slivers;
        }
    }

    /// <summary>
    /// Core engine for PicoGK.Aero: direct PicoGK.Mesh extraction, Garland-Heckbert QEM decimation,
    /// strict 2-manifold link preservation, shell filtering, Binary STL and indexed .3MF export.
    /// </summary>
    internal static class AeroMeshCore
    {
        public static IndexedMeshBuffer ExtractFromPicoGK(Mesh msh)
        {
            int nRaw = msh.nTriangleCount();
            int estV = Math.Max(1024, nRaw / 2 + 64);
            var vmap = new Dictionary<AeroQV, int>(estV);
            var verts = new List<Vector3>(estV);
            var ta = new List<int>(nRaw);
            var tb = new List<int>(nRaw);
            var tc = new List<int>(nRaw);

            int AddV(in Vector3 v)
            {
                var q = new AeroQV(v);
                if (!vmap.TryGetValue(q, out int id)) { id = verts.Count; vmap[q] = id; verts.Add(v); }
                return id;
            }

            int slivers = 0;
            for (int i = 0; i < nRaw; i++)
            {
                msh.GetTriangle(i, out Vector3 v0, out Vector3 v1, out Vector3 v2);
                int i0 = AddV(v0), i1 = AddV(v1), i2 = AddV(v2);
                if (i0 == i1 || i1 == i2 || i2 == i0) { slivers++; continue; }
                Vector3 cross = Vector3.Cross(verts[i1] - verts[i0], verts[i2] - verts[i0]);
                if (cross.LengthSquared() <= 1e-22f) { slivers++; continue; }
                ta.Add(i0); tb.Add(i1); tc.Add(i2);
            }
            return new IndexedMeshBuffer(verts.ToArray(), ta.ToArray(), tb.ToArray(), tc.ToArray(), slivers);
        }

        public static Mesh ToPicoGKMesh(IndexedMeshBuffer buf)
        {
            var msh = new Mesh();
            var verts = buf.Verts;
            for (int i = 0; i < verts.Length; i++)
            {
                Vector3 v = verts[i];
                msh.nAddVertex(in v);
            }
            for (int t = 0; t < buf.TriCount; t++)
            {
                msh.nAddTriangle(buf.TriA[t], buf.TriB[t], buf.TriC[t]);
            }
            return msh;
        }

        public static (IndexedMeshBuffer decimated, double maxAccMM, double rmsMM) DecimateQem(
            IndexedMeshBuffer src, double maxErrMM, double minTriRatio, int maxValence = 24)
        {
            if (maxErrMM <= 0.0 || minTriRatio >= 1.0 || src.TriCount < 16)
                return (src, 0.0, 0.0);

            int nV = src.Verts.Length;
            int nT = src.TriCount;

            var pos = (Vector3[])src.Verts.Clone();
            var tA  = (int[])src.TriA.Clone();
            var tB  = (int[])src.TriB.Clone();
            var tC  = (int[])src.TriC.Clone();
            var triAlive  = new bool[nT]; Array.Fill(triAlive, true);
            var vertAlive = new bool[nV]; Array.Fill(vertAlive, true);
            var vertVer   = new int[nV];

            var Q     = new AeroSymMat4[nV];
            var vArea = new double[nV];
            var vTris = new List<int>[nV];
            for (int i = 0; i < nV; i++) vTris[i] = new List<int>(8);

            // 1. Area-weighted fundamental plane quadrics & adjacency
            for (int t = 0; t < nT; t++)
            {
                int a = tA[t], b = tB[t], c = tC[t];
                vTris[a].Add(t); vTris[b].Add(t); vTris[c].Add(t);

                Vector3 va = pos[a], vb = pos[b], vc = pos[c];
                double ux = vb.X - va.X, uy = vb.Y - va.Y, uz = vb.Z - va.Z;
                double vx = vc.X - va.X, vy = vc.Y - va.Y, vz = vc.Z - va.Z;
                double nx = uy * vz - uz * vy;
                double ny = uz * vx - ux * vz;
                double nz = ux * vy - uy * vx;
                double len = Math.Sqrt(nx * nx + ny * ny + nz * nz);
                if (len <= 1e-18) continue;
                double area = 0.5 * len;
                double invL = 1.0 / len;
                nx *= invL; ny *= invL; nz *= invL;
                double d = -(nx * va.X + ny * va.Y + nz * va.Z);

                Q[a].AddPlane(nx, ny, nz, d, area); vArea[a] += area;
                Q[b].AddPlane(nx, ny, nz, d, area); vArea[b] += area;
                Q[c].AddPlane(nx, ny, nz, d, area); vArea[c] += area;
            }

            double maxErrSq = maxErrMM * maxErrMM;
            var pq = new PriorityQueue<AeroEdgeOp, double>(nT * 2);

            bool EvaluateEdge(int u, int v, out AeroEdgeOp op, out double priority)
            {
                AeroSymMat4 qSum = AeroSymMat4.Add(Q[u], Q[v]);
                double aSum = Math.Max(vArea[u] + vArea[v], 1e-12);
                Vector3 pu = pos[u], pv = pos[v];
                Vector3 pm = 0.5f * (pu + pv);

                double bx = pm.X, by = pm.Y, bz = pm.Z;
                double bestVal = qSum.Evaluate(bx, by, bz);

                double eu = qSum.Evaluate(pu.X, pu.Y, pu.Z);
                if (eu < bestVal) { bestVal = eu; bx = pu.X; by = pu.Y; bz = pu.Z; }
                double ev = qSum.Evaluate(pv.X, pv.Y, pv.Z);
                if (ev < bestVal) { bestVal = ev; bx = pv.X; by = pv.Y; bz = pv.Z; }

                double edgeLenSq = Vector3.DistanceSquared(pu, pv);
                if (qSum.TrySolveOptimal(out double ox, out double oy, out double oz))
                {
                    double dx = ox - pm.X, dy = oy - pm.Y, dz = oz - pm.Z;
                    if (dx * dx + dy * dy + dz * dz <= Math.Max(1.56 * edgeLenSq, 1e-6))
                    {
                        double eo = qSum.Evaluate(ox, oy, oz);
                        if (eo < bestVal) { bestVal = eo; bx = ox; by = oy; bz = oz; }
                    }
                }

                double errSq = bestVal / aSum;
                priority = errSq + 1e-9 * edgeLenSq; // uniform flat-face collapse tie-breaker
                op = new AeroEdgeOp(u, v, vertVer[u], vertVer[v], (float)bx, (float)by, (float)bz);
                return errSq <= maxErrSq;
            }

            // 2. Seed unique edges using xxHash32 AeroEK (zero u^v collision!)
            var seenEdges = new HashSet<AeroEK>(nT * 2);
            for (int t = 0; t < nT; t++)
            {
                int a = tA[t], b = tB[t], c = tC[t];
                void TrySeed(int u, int v)
                {
                    if (seenEdges.Add(new AeroEK(u, v)) && EvaluateEdge(u, v, out var op, out double pri))
                        pq.Enqueue(op, pri);
                }
                TrySeed(a, b); TrySeed(b, c); TrySeed(c, a);
            }
            seenEdges.Clear();

            var nbU = new HashSet<int>(32);
            var nbV = new HashSet<int>(32);
            var sharedTris = new List<int>(4);
            var affected = new List<int>(32);

            int aliveTris = nT;
            int minTargetTris = Math.Max(16, (int)(nT * minTriRatio));
            double maxAccSq = 0.0, sumAccSq = 0.0;
            int collapses = 0;

            static void SwapRemove(List<int> list, int val)
            {
                int idx = list.IndexOf(val);
                if (idx >= 0) { int last = list.Count - 1; list[idx] = list[last]; list.RemoveAt(last); }
            }

            // 3. Priority-queue edge collapse loop with strict 2-manifold Link Condition
            while (pq.TryDequeue(out AeroEdgeOp op, out double pri))
            {
                if (aliveTris <= minTargetTris) break;
                if (pri > maxErrSq * 1.05) break;

                int u = op.U, v = op.V;
                if (!vertAlive[u] || !vertAlive[v] || vertVer[u] != op.VerU || vertVer[v] != op.VerV)
                    continue;
                if (vTris[u].Count + vTris[v].Count > maxValence) continue;

                nbU.Clear(); nbV.Clear(); sharedTris.Clear();
                var listU = vTris[u];
                for (int i = 0; i < listU.Count; i++)
                {
                    int t = listU[i];
                    if (!triAlive[t]) continue;
                    int a = tA[t], b = tB[t], c = tC[t];
                    if (a == v || b == v || c == v) sharedTris.Add(t);
                    if (a != u) nbU.Add(a);
                    if (b != u) nbU.Add(b);
                    if (c != u) nbU.Add(c);
                }
                if (sharedTris.Count != 2) continue;

                var listV = vTris[v];
                for (int i = 0; i < listV.Count; i++)
                {
                    int t = listV[i];
                    if (!triAlive[t]) continue;
                    int a = tA[t], b = tB[t], c = tC[t];
                    if (a != v) nbV.Add(a);
                    if (b != v) nbV.Add(b);
                    if (c != v) nbV.Add(c);
                }

                // Exact Link Condition: |N(u) ∩ N(v)| == 2 guarantees zero non-manifold edges or shell pinches!
                int commonNb = 0, opp0 = -1, opp1 = -1;
                foreach (int w in nbU)
                {
                    if (nbV.Contains(w))
                    {
                        if (commonNb == 0) opp0 = w; else if (commonNb == 1) opp1 = w;
                        commonNb++;
                        if (commonNb > 2) break;
                    }
                }
                if (commonNb != 2) continue;
                if (nbU.Count <= 3 || nbV.Count <= 3) continue;
                if (vTris[opp0].Count <= 3 || vTris[opp1].Count <= 3) continue;

                // Normal-flip & aspect-ratio sliver guard
                Vector3 pNew = new Vector3(op.Px, op.Py, op.Pz);
                int sh0 = sharedTris[0], sh1 = sharedTris[1];

                bool CheckList(List<int> tList)
                {
                    for (int i = 0; i < tList.Count; i++)
                    {
                        int t = tList[i];
                        if (!triAlive[t] || t == sh0 || t == sh1) continue;
                        int a = tA[t], b = tB[t], c = tC[t];
                        Vector3 oa = pos[a], ob = pos[b], oc = pos[c];
                        Vector3 na = (a == u || a == v) ? pNew : oa;
                        Vector3 nb = (b == u || b == v) ? pNew : ob;
                        Vector3 nc = (c == u || c == v) ? pNew : oc;

                        Vector3 nOld = Vector3.Cross(ob - oa, oc - oa);
                        Vector3 nNew = Vector3.Cross(nb - na, nc - na);
                        float lOldSq = nOld.LengthSquared();
                        float lNewSq = nNew.LengthSquared();
                        if (lNewSq <= 1e-14f) return false;
                        float dot = Vector3.Dot(nOld, nNew);
                        if (dot <= 0.0f || dot * dot < 0.52f * lOldSq * lNewSq) return false;

                        float e0 = Vector3.DistanceSquared(nb, na);
                        float e1 = Vector3.DistanceSquared(nc, nb);
                        float e2 = Vector3.DistanceSquared(na, nc);
                        float maxE = MathF.Max(e0, MathF.Max(e1, e2));
                        if (lNewSq < 1e-4f * maxE * maxE) return false;
                    }
                    return true;
                }

                if (!CheckList(listU) || !CheckList(listV)) continue;

                // Execute collapse v -> u at pNew
                triAlive[sh0] = false;
                triAlive[sh1] = false;
                aliveTris -= 2;
                vertAlive[v] = false;
                pos[u] = pNew;
                Q[u] = AeroSymMat4.Add(Q[u], Q[v]);
                vArea[u] += vArea[v];
                vertVer[u]++;
                vertVer[v]++;

                SwapRemove(vTris[opp0], sh0); SwapRemove(vTris[opp0], sh1);
                SwapRemove(vTris[opp1], sh0); SwapRemove(vTris[opp1], sh1);

                int wIdx = 0;
                for (int i = 0; i < listU.Count; i++)
                {
                    int t = listU[i];
                    if (triAlive[t]) listU[wIdx++] = t;
                }
                if (wIdx < listU.Count) listU.RemoveRange(wIdx, listU.Count - wIdx);

                for (int i = 0; i < listV.Count; i++)
                {
                    int t = listV[i];
                    if (!triAlive[t]) continue;
                    if (tA[t] == v) tA[t] = u;
                    else if (tB[t] == v) tB[t] = u;
                    else if (tC[t] == v) tC[t] = u;
                    listU.Add(t);
                }
                listV.Clear();

                double trueErrSq = Q[u].Evaluate(pNew.X, pNew.Y, pNew.Z) / Math.Max(vArea[u], 1e-12);
                if (trueErrSq > maxAccSq) maxAccSq = trueErrSq;
                sumAccSq += trueErrSq;
                collapses++;

                affected.Clear();
                foreach (int w in nbU) if (w != v && vertAlive[w]) affected.Add(w);
                foreach (int w in nbV) if (w != u && vertAlive[w] && !nbU.Contains(w)) affected.Add(w);
                for (int i = 0; i < affected.Count; i++)
                {
                    int w = affected[i];
                    if (EvaluateEdge(u, w, out var newOp, out double newPri))
                        pq.Enqueue(newOp, newPri);
                }
            }

            var remap = new int[nV];
            Array.Fill(remap, -1);
            var outVerts = new List<Vector3>(aliveTris / 2 + 64);
            var outA = new List<int>(aliveTris);
            var outB = new List<int>(aliveTris);
            var outC = new List<int>(aliveTris);

            int MapV(int oldIdx)
            {
                int id = remap[oldIdx];
                if (id < 0) { id = outVerts.Count; remap[oldIdx] = id; outVerts.Add(pos[oldIdx]); }
                return id;
            }

            for (int t = 0; t < nT; t++)
            {
                if (!triAlive[t]) continue;
                int a = MapV(tA[t]), b = MapV(tB[t]), c = MapV(tC[t]);
                if (a == b || b == c || c == a) continue;
                outA.Add(a); outB.Add(b); outC.Add(c);
            }

            double rmsMM = collapses > 0 ? Math.Sqrt(sumAccSq / collapses) : 0.0;
            return (new IndexedMeshBuffer(outVerts.ToArray(), outA.ToArray(), outB.ToArray(), outC.ToArray(), src.SanitizedSlivers),
                    Math.Sqrt(maxAccSq), rmsMM);
        }

        public static IndexedMeshBuffer FilterShells(IndexedMeshBuffer src, bool keepOnlyLargest, double minShellAbsVolMM3, out int removedShells)
        {
            int nV = src.Verts.Length, nT = src.TriCount;
            int[] parent = new int[nV];
            for (int i = 0; i < nV; i++) parent[i] = i;
            int Find(int x) { while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; }
            void Union(int x, int y) { int rx = Find(x), ry = Find(y); if (rx != ry) parent[rx] = ry; }

            for (int t = 0; t < nT; t++) { Union(src.TriA[t], src.TriB[t]); Union(src.TriB[t], src.TriC[t]); }

            var shellVol = new Dictionary<int, double>();
            for (int t = 0; t < nT; t++)
            {
                int r = Find(src.TriA[t]);
                Vector3 a = src.Verts[src.TriA[t]], b = src.Verts[src.TriB[t]], c = src.Verts[src.TriC[t]];
                double dv = Vector3.Dot(a, Vector3.Cross(b, c)) / 6.0;
                shellVol.TryGetValue(r, out double cur);
                shellVol[r] = cur + dv;
            }

            int bestRoot = -1;
            double bestVol = -1.0;
            foreach (var kv in shellVol)
            {
                double av = Math.Abs(kv.Value);
                if (av > bestVol) { bestVol = av; bestRoot = kv.Key; }
            }

            var keepRoots = new HashSet<int>();
            foreach (var kv in shellVol)
            {
                bool keep = keepOnlyLargest ? (kv.Key == bestRoot) : (Math.Abs(kv.Value) >= minShellAbsVolMM3);
                if (keep) keepRoots.Add(kv.Key);
            }
            removedShells = shellVol.Count - keepRoots.Count;
            if (removedShells == 0) return src;

            var remap = new int[nV]; Array.Fill(remap, -1);
            var outV = new List<Vector3>(nV);
            var outA = new List<int>(nT); var outB = new List<int>(nT); var outC = new List<int>(nT);
            int MapV(int idx) { int id = remap[idx]; if (id < 0) { id = outV.Count; remap[idx] = id; outV.Add(src.Verts[idx]); } return id; }

            for (int t = 0; t < nT; t++)
            {
                if (!keepRoots.Contains(Find(src.TriA[t]))) continue;
                outA.Add(MapV(src.TriA[t])); outB.Add(MapV(src.TriB[t])); outC.Add(MapV(src.TriC[t]));
            }
            return new IndexedMeshBuffer(outV.ToArray(), outA.ToArray(), outB.ToArray(), outC.ToArray(), src.SanitizedSlivers);
        }

        public static MeshAuditReport AnalyzeBuffer(IndexedMeshBuffer m, string fileName)
        {
            int nV = m.Verts.Length, nT = m.TriCount;
            var emap = new Dictionary<AeroEK, int>(nT * 3 / 2);
            double vol = 0.0, area = 0.0;
            Vector3 mn = new Vector3(float.PositiveInfinity), mx = new Vector3(float.NegativeInfinity);
            for (int i = 0; i < nV; i++) { mn = Vector3.Min(mn, m.Verts[i]); mx = Vector3.Max(mx, m.Verts[i]); }

            int[] parent = new int[nV];
            for (int i = 0; i < nV; i++) parent[i] = i;
            int Find(int x) { while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; }
            void Union(int x, int y) { int rx = Find(x), ry = Find(y); if (rx != ry) parent[rx] = ry; }
            void AddE(int u, int v) { var k = new AeroEK(u, v); emap.TryGetValue(k, out int c); emap[k] = c + 1; }

            for (int t = 0; t < nT; t++)
            {
                int a = m.TriA[t], b = m.TriB[t], c = m.TriC[t];
                AddE(a, b); AddE(b, c); AddE(c, a);
                Union(a, b); Union(b, c);
                Vector3 va = m.Verts[a], vb = m.Verts[b], vc = m.Verts[c];
                area += 0.5 * Vector3.Cross(vb - va, vc - va).Length();
                vol += Vector3.Dot(va, Vector3.Cross(vb, vc)) / 6.0;
            }

            int nMan = 0, nOpen = 0, nNon = 0;
            foreach (var c in emap.Values) { if (c == 2) nMan++; else if (c == 1) nOpen++; else nNon++; }
            var roots = new HashSet<int>();
            for (int t = 0; t < nT; t++) roots.Add(Find(m.TriA[t]));

            return new MeshAuditReport
            {
                FileName = fileName,
                OriginalTriangles = nT,
                FinalTriangles = nT,
                SanitizedSlivers = m.SanitizedSlivers,
                Vertices = nV,
                ManifoldEdges = nMan,
                OpenBoundaryEdges = nOpen,
                NonManifoldEdges = nNon,
                ConnectedShells = roots.Count,
                EulerCharacteristic = (long)nV - emap.Count + nT,
                OriginalVolumeMM3 = Math.Abs(vol),
                VolumeMM3 = Math.Abs(vol),
                SurfaceAreaMM2 = area,
                MinBounds = mn,
                MaxBounds = mx,
                IsWatertight2Manifold = (nOpen == 0 && nNon == 0 && nT > 0)
            };
        }

        public static long WriteBinaryStl(IndexedMeshBuffer m, string path, string headerTag)
        {
            string? dir = Path.GetDirectoryName(path);
            if (!string.IsNullOrEmpty(dir)) Directory.CreateDirectory(dir);

            using (var fs = new FileStream(path, FileMode.Create, FileAccess.Write, FileShare.None, 1 << 20))
            using (var bw = new BinaryWriter(fs))
            {
                byte[] hdr = new byte[80];
                byte[] tag = Encoding.ASCII.GetBytes(headerTag);
                Array.Copy(tag, hdr, Math.Min(tag.Length, 80));
                bw.Write(hdr);
                bw.Write((uint)m.TriCount);
                var verts = m.Verts;
                for (int i = 0; i < m.TriCount; i++)
                {
                    Vector3 a = verts[m.TriA[i]], b = verts[m.TriB[i]], c = verts[m.TriC[i]];
                    Vector3 n = Vector3.Cross(b - a, c - a);
                    float len = n.Length();
                    if (len > 1e-12f) n /= len; else n = Vector3.UnitZ;
                    bw.Write(n.X); bw.Write(n.Y); bw.Write(n.Z);
                    bw.Write(a.X); bw.Write(a.Y); bw.Write(a.Z);
                    bw.Write(b.X); bw.Write(b.Y); bw.Write(b.Z);
                    bw.Write(c.X); bw.Write(c.Y); bw.Write(c.Z);
                    bw.Write((ushort)0);
                }
            }
            return new FileInfo(path).Length;
        }

        public static long Write3mf(IndexedMeshBuffer m, string path, string partName)
        {
            string? dir = Path.GetDirectoryName(path);
            if (!string.IsNullOrEmpty(dir)) Directory.CreateDirectory(dir);
            if (File.Exists(path)) File.Delete(path);

            using (var zip = ZipFile.Open(path, ZipArchiveMode.Create))
            {
                using (var sw = new StreamWriter(zip.CreateEntry("[Content_Types].xml", CompressionLevel.Optimal).Open(), Encoding.UTF8))
                {
                    sw.Write("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n" +
                             "<Types xmlns=\"http://schemas.openxmlformats.org/package/2006/content-types\">\n" +
                             "  <Default Extension=\"rels\" ContentType=\"application/vnd.openxmlformats-package.relationships+xml\"/>\n" +
                             "  <Default Extension=\"model\" ContentType=\"application/vnd.ms-package.3dmanufacturing-3dmodel+xml\"/>\n" +
                             "</Types>\n");
                }
                using (var sw = new StreamWriter(zip.CreateEntry("_rels/.rels", CompressionLevel.Optimal).Open(), Encoding.UTF8))
                {
                    sw.Write("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n" +
                             "<Relationships xmlns=\"http://schemas.openxmlformats.org/package/2006/relationships\">\n" +
                             "  <Relationship Target=\"/3D/3dmodel.model\" Id=\"rel0\" Type=\"http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel\"/>\n" +
                             "</Relationships>\n");
                }
                using (var sw = new StreamWriter(zip.CreateEntry("3D/3dmodel.model", CompressionLevel.Optimal).Open(), Encoding.UTF8, 1 << 18))
                {
                    var ic = CultureInfo.InvariantCulture;
                    sw.WriteLine("<?xml version=\"1.0\" encoding=\"UTF-8\"?>");
                    sw.WriteLine("<model unit=\"millimeter\" xml:lang=\"en-US\" xmlns=\"http://schemas.microsoft.com/3dmanufacturing/core/2015/02\">");
                    sw.WriteLine("  <resources>");
                    sw.WriteLine($"    <object id=\"1\" name=\"{partName}\" type=\"model\">");
                    sw.WriteLine("      <mesh>");
                    sw.WriteLine("        <vertices>");
                    for (int i = 0; i < m.Verts.Length; i++)
                    {
                        Vector3 v = m.Verts[i];
                        sw.Write("          <vertex x=\""); sw.Write(v.X.ToString("F4", ic));
                        sw.Write("\" y=\""); sw.Write(v.Y.ToString("F4", ic));
                        sw.Write("\" z=\""); sw.Write(v.Z.ToString("F4", ic));
                        sw.WriteLine("\"/>");
                    }
                    sw.WriteLine("        </vertices>");
                    sw.WriteLine("        <triangles>");
                    for (int i = 0; i < m.TriCount; i++)
                    {
                        sw.Write("          <triangle v1=\""); sw.Write(m.TriA[i]);
                        sw.Write("\" v2=\""); sw.Write(m.TriB[i]);
                        sw.Write("\" v3=\""); sw.Write(m.TriC[i]);
                        sw.WriteLine("\"/>");
                    }
                    sw.WriteLine("        </triangles>");
                    sw.WriteLine("      </mesh>");
                    sw.WriteLine("    </object>");
                    sw.WriteLine("  </resources>");
                    sw.WriteLine("  <build><item objectid=\"1\"/></build>");
                    sw.WriteLine("</model>");
                }
            }
            return new FileInfo(path).Length;
        }
    }
}
