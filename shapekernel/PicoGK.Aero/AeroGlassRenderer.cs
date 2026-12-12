// =============================================================================
// PicoGK.Aero — Per-Pixel Phong + 14-Layer Depth-Sorted K-Buffer Optical Glass
// Studio Renderer (LEAP 71 Translucent Glass Aesthetic — ZERO STL Mesh Lines!)
//
// Features:
//   - Welded smooth area-weighted vertex normals with 42° crease-angle splitting
//   - Exact 2D top-left sub-pixel rasterization rule (0% shared-edge double-alpha!)
//   - Exact per-pixel 14-layer depth-sorted K-buffer (Order-Independent Transparency)
//   - Physical Beer-Lambert tinted transmission + Schlick Fresnel + Twin Softbox Specular
//   - LEAP 71 light pearl-to-silver studio cyclorama gradient + 2x2 SSAA anti-aliasing
//   - Zero external dependencies (native .NET ZLibStream PNG encoder + JSON scene CLI)
// =============================================================================

using System;
using System.Collections.Generic;
using System.IO;
using System.IO.Compression;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Text.Json;
using System.Threading.Tasks;

namespace PicoGK
{
    public sealed class GlassRenderPart
    {
        public string StlPath { get; set; } = "";
        public float[] ColorRgb { get; set; } = new[] { 0.08f, 0.70f, 0.84f };
        public float AlphaCore { get; set; } = 0.14f;     // Ultra-translucent crystal glass at normal incidence
        public float AlphaRim { get; set; } = 0.78f;      // Rich Fresnel glass contour at grazing angles
        public float TintStrength { get; set; } = 1.15f;  // Beer-Lambert optical glass color absorption
        public float SpecularK { get; set; } = 0.55f;     // Glossy studio softbox reflection
        public float Shininess { get; set; } = 72.0f;
        public float FrostStrength { get; set; } = 0.0f;  // 0 = crystal glass, 0.5..1.0 = sandblasted frosted glass texture!
        public bool IsOpaque { get; set; } = false;       // true = 100% solid opaque material (blocks all background/behind layers!)
        public bool KeepBackFaces { get; set; } = true;
        public float[] Translate { get; set; } = new[] { 0f, 0f, 0f };
        public int ClipAxis { get; set; } = -1;           // -1 = none, 0=X, 1=Y, 2=Z
        public float ClipVal { get; set; } = 0.0f;
        public bool ClipKeepGreater { get; set; } = true;
        public float ClipZMin { get; set; } = -1e9f;      // Optional lower Z slab clip
        public float ClipZMax { get; set; } =  1e9f;      // Optional upper Z slab clip
        public float CreaseAngleDeg { get; set; } = 42.0f;
    }

    public sealed class GlassRenderScene
    {
        public int Width { get; set; } = 900;
        public int Height { get; set; } = 760;
        public int Ssaa { get; set; } = 2;                // 2x2 supersampling anti-aliasing!
        public float AzimDeg { get; set; } = -36.0f;
        public float ElevDeg { get; set; } = 22.0f;
        public bool HorizontalZ { get; set; } = false;
        public bool SwapXZ { get; set; } = false;         // Maps X-axis rocket chamber upright along +Z!
        public float PaddingScale { get; set; } = 1.14f;
        // Signature LEAP 71 bright silver-pearl studio cyclorama gradient + global page UV window for seamless panels!
        public float[] BgTopRgb { get; set; } = new[] { 0.968f, 0.974f, 0.984f };
        public float[] BgBotRgb { get; set; } = new[] { 0.835f, 0.862f, 0.896f };
        public float BgX0 { get; set; } = -1.0f;
        public float BgX1 { get; set; } =  1.0f;
        public float BgY0 { get; set; } =  0.0f;
        public float BgY1 { get; set; } =  1.0f;
        public List<GlassRenderPart> Parts { get; set; } = new();
    }

    public static class AeroGlassRenderer
    {
        private readonly struct QV : IEquatable<QV>
        {
            public readonly long X, Y, Z;
            public QV(in Vector3 v)
            {
                X = (long)Math.Round(v.X * 10000.0);
                Y = (long)Math.Round(v.Y * 10000.0);
                Z = (long)Math.Round(v.Z * 10000.0);
            }
            public bool Equals(QV o) => X == o.X && Y == o.Y && Z == o.Z;
            public override bool Equals(object? obj) => obj is QV q && Equals(q);
            public override int GetHashCode() => HashCode.Combine(X, Y, Z);
        }

        private struct TriData
        {
            public Vector3 P0, P1, P2;
            public Vector3 N0, N1, N2;
            public int PartIdx;
            public bool IsBackFace;
            public float MinX, MaxX, MinY, MaxY;
        }

        private struct Frag
        {
            public float Z;
            public float R, G, B;
            public float SurfAlpha;
            public float GlassR, GlassG, GlassB, Tint;
            public float Spec;
            public int PartIdx;
        }

        public static void RenderSceneJsonToPng(string jsonPath, string outPngPath)
        {
            string json = File.ReadAllText(jsonPath);
            var scene = JsonSerializer.Deserialize<GlassRenderScene>(json, new JsonSerializerOptions { PropertyNameCaseInsensitive = true })
                        ?? throw new InvalidDataException("Invalid GlassRenderScene JSON.");
            byte[] rgb = RenderSceneRgb(scene, out int w, out int h);
            WritePngRgb(outPngPath, rgb, w, h);
        }

        public static byte[] RenderSceneRgb(GlassRenderScene scene, out int outW, out int outH)
        {
            outW = Math.Max(64, scene.Width);
            outH = Math.Max(64, scene.Height);
            int ssaa = Math.Clamp(scene.Ssaa, 1, 2);
            int W = outW * ssaa;
            int H = outH * ssaa;

            // Build camera rotation matrix (right, up, view)
            BuildCameraMatrix(scene.AzimDeg, scene.ElevDeg, scene.HorizontalZ, scene.SwapXZ,
                out Vector3 camR, out Vector3 camU, out Vector3 camV);

            // 1. Load, clip, compute smooth crease-preserving vertex normals & transform all parts
            var tris = new List<TriData>(131072);
            float minX = float.PositiveInfinity, maxX = float.NegativeInfinity;
            float minY = float.PositiveInfinity, maxY = float.NegativeInfinity;

            for (int pIdx = 0; pIdx < scene.Parts.Count; pIdx++)
            {
                var part = scene.Parts[pIdx];
                if (!File.Exists(part.StlPath)) continue;

                var rawTris = LoadBinaryStl(part.StlPath, part.Translate);
                if (part.ClipAxis >= 0 && part.ClipAxis <= 2)
                    rawTris = ClipTrianglesPlane(rawTris, part.ClipAxis, part.ClipVal, part.ClipKeepGreater);
                if (part.ClipZMin > -1e8f)
                    rawTris = ClipTrianglesPlane(rawTris, 2, part.ClipZMin, true);
                if (part.ClipZMax <  1e8f)
                    rawTris = ClipTrianglesPlane(rawTris, 2, part.ClipZMax, false);
                if (rawTris.Count == 0) continue;

                // Compute smooth area-weighted vertex normals with crease angle preservation!
                var smoothNorms = ComputeCreaseSmoothNormals(rawTris, part.CreaseAngleDeg);

                for (int i = 0; i < rawTris.Count; i++)
                {
                    var (a, b, c) = rawTris[i];
                    var (na, nb, nc) = smoothNorms[i];

                    Vector3 pa = TransformPt(a, camR, camU, camV);
                    Vector3 pb = TransformPt(b, camR, camU, camV);
                    Vector3 pc = TransformPt(c, camR, camU, camV);

                    // Signed 2D screen area determines front vs back face
                    float area2 = (pb.X - pa.X) * (pc.Y - pa.Y) - (pb.Y - pa.Y) * (pc.X - pa.X);
                    if (MathF.Abs(area2) < 1e-12f) continue;

                    bool isBack = area2 < 0.0f;
                    if (isBack && !part.KeepBackFaces) continue;

                    Vector3 n0 = Vector3.Normalize(TransformPt(na, camR, camU, camV));
                    Vector3 n1 = Vector3.Normalize(TransformPt(nb, camR, camU, camV));
                    Vector3 n2 = Vector3.Normalize(TransformPt(nc, camR, camU, camV));

                    if (isBack)
                    {
                        // Flip winding to CCW for rasterizer & flip normals toward viewer
                        (pb, pc) = (pc, pb);
                        (n1, n2) = (n2, n1);
                        n0 = -n0; n1 = -n1; n2 = -n2;
                    }

                    float tMinX = MathF.Min(pa.X, MathF.Min(pb.X, pc.X));
                    float tMaxX = MathF.Max(pa.X, MathF.Max(pb.X, pc.X));
                    float tMinY = MathF.Min(pa.Y, MathF.Min(pb.Y, pc.Y));
                    float tMaxY = MathF.Max(pa.Y, MathF.Max(pb.Y, pc.Y));
                    if (tMinX < minX) minX = tMinX;
                    if (tMaxX > maxX) maxX = tMaxX;
                    if (tMinY < minY) minY = tMinY;
                    if (tMaxY > maxY) maxY = tMaxY;

                    tris.Add(new TriData
                    {
                        P0 = pa, P1 = pb, P2 = pc,
                        N0 = n0, N1 = n1, N2 = n2,
                        PartIdx = pIdx,
                        IsBackFace = isBack
                    });
                }
            }

            if (tris.Count == 0)
                return RenderEmptyGradient(outW, outH, scene.BgTopRgb, scene.BgBotRgb);

            // 2. Fit orthographic viewport cleanly to pixel coordinates [0..W, 0..H]
            float cx = 0.5f * (minX + maxX);
            float cy = 0.5f * (minY + maxY);
            float spanX = MathF.Max(maxX - minX, 1e-3f) * scene.PaddingScale;
            float spanY = MathF.Max(maxY - minY, 1e-3f) * scene.PaddingScale;
            float scale = MathF.Min(W / spanX, H / spanY);
            float halfW = 0.5f * W, halfH = 0.5f * H;

            // Project all triangles to screen pixel space (Y flipped so +Y_cam is UP on image!)
            var triArr = tris.ToArray();
            Parallel.For(0, triArr.Length, i =>
            {
                ref var t = ref triArr[i];
                t.P0 = new Vector3((t.P0.X - cx) * scale + halfW, halfH - (t.P0.Y - cy) * scale, t.P0.Z);
                t.P1 = new Vector3((t.P1.X - cx) * scale + halfW, halfH - (t.P1.Y - cy) * scale, t.P1.Z);
                t.P2 = new Vector3((t.P2.X - cx) * scale + halfW, halfH - (t.P2.Y - cy) * scale, t.P2.Z);
                // Because Y was flipped, swap P1/P2 & N1/N2 so 2D screen triangle stays CCW in pixel coords!
                (t.P1, t.P2) = (t.P2, t.P1);
                (t.N1, t.N2) = (t.N2, t.N1);
                t.MinX = MathF.Min(t.P0.X, MathF.Min(t.P1.X, t.P2.X));
                t.MaxX = MathF.Max(t.P0.X, MathF.Max(t.P1.X, t.P2.X));
                t.MinY = MathF.Min(t.P0.Y, MathF.Min(t.P1.Y, t.P2.Y));
                t.MaxY = MathF.Max(t.P0.Y, MathF.Max(t.P1.Y, t.P2.Y));
            });

            // 3. Bin triangles into 64x64 screen tiles for lock-free parallel K-buffer rasterization!
            const int TileSize = 64;
            int nTilesX = (W + TileSize - 1) / TileSize;
            int nTilesY = (H + TileSize - 1) / TileSize;
            int nTiles = nTilesX * nTilesY;
            var tileBins = new List<int>[nTiles];
            for (int t = 0; t < nTiles; t++) tileBins[t] = new List<int>(256);

            for (int i = 0; i < triArr.Length; i++)
            {
                ref readonly var tri = ref triArr[i];
                int tx0 = Math.Clamp((int)MathF.Floor(tri.MinX / TileSize), 0, nTilesX - 1);
                int tx1 = Math.Clamp((int)MathF.Floor(tri.MaxX / TileSize), 0, nTilesX - 1);
                int ty0 = Math.Clamp((int)MathF.Floor(tri.MinY / TileSize), 0, nTilesY - 1);
                int ty1 = Math.Clamp((int)MathF.Floor(tri.MaxY / TileSize), 0, nTilesY - 1);
                for (int ty = ty0; ty <= ty1; ty++)
                {
                    int row = ty * nTilesX;
                    for (int tx = tx0; tx <= tx1; tx++)
                        tileBins[row + tx].Add(i);
                }
            }

            // 4. Studio HDRI softbox lighting directions (camera space: +Z toward viewer, +Y up)
            Vector3 L1 = Vector3.Normalize(new Vector3( 0.42f,  0.62f, 0.66f)); // Main overhead-right softbox
            Vector3 L2 = Vector3.Normalize(new Vector3(-0.62f,  0.34f, 0.70f)); // Left cool studio fill
            Vector3 L3 = Vector3.Normalize(new Vector3( 0.05f, -0.55f, 0.83f)); // Subtle bottom cyclorama bounce
            Vector3 H1 = Vector3.Normalize(L1 + Vector3.UnitZ);
            Vector3 H2 = Vector3.Normalize(L2 + Vector3.UnitZ);

            float bgTopR = scene.BgTopRgb[0], bgTopG = scene.BgTopRgb[1], bgTopB = scene.BgTopRgb[2];
            float bgBotR = scene.BgBotRgb[0], bgBotG = scene.BgBotRgb[1], bgBotB = scene.BgBotRgb[2];
            var partsArr = scene.Parts.ToArray();

            // Supersampled linear float RGB buffer
            float[] hiRgb = new float[W * H * 3];
            const int MaxK = 14;

            // 5. Parallel Tile Rasterization with Exact Sub-Pixel Top-Left Rule & 14-Layer K-Buffer!
            Parallel.For(0, nTiles, tileId =>
            {
                int tx = tileId % nTilesX;
                int ty = tileId / nTilesX;
                int x0Tile = tx * TileSize;
                int y0Tile = ty * TileSize;
                int tw = Math.Min(TileSize, W - x0Tile);
                int th = Math.Min(TileSize, H - y0Tile);
                int tilePix = tw * th;

                var kBuf = new Frag[tilePix * MaxK];
                var kCnt = new int[tilePix];

                var bin = tileBins[tileId];
                for (int bi = 0; bi < bin.Count; bi++)
                {
                    ref readonly var tri = ref triArr[bin[bi]];
                    var part = partsArr[tri.PartIdx];

                    // Fixed-point 4-bit (16x) integer sub-pixel coordinates for exact top-left fill rule!
                    long x0 = (long)MathF.Round(tri.P0.X * 16.0f);
                    long y0 = (long)MathF.Round(tri.P0.Y * 16.0f);
                    long x1 = (long)MathF.Round(tri.P1.X * 16.0f);
                    long y1 = (long)MathF.Round(tri.P1.Y * 16.0f);
                    long x2 = (long)MathF.Round(tri.P2.X * 16.0f);
                    long y2 = (long)MathF.Round(tri.P2.Y * 16.0f);

                    long area = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0);
                    if (area <= 0) continue; // Degenerate sub-pixel triangle
                    float invArea = 1.0f / area;

                    // Exact Direct3D/OpenGL Top-Left edge fill rule biases:
                    // Guarantees ZERO overlap & ZERO gaps along every shared STL triangle edge!
                    long b0 = IsTopLeft(x1, y1, x2, y2) ? 0L : -1L;
                    long b1 = IsTopLeft(x2, y2, x0, y0) ? 0L : -1L;
                    long b2 = IsTopLeft(x0, y0, x1, y1) ? 0L : -1L;

                    int pxMin = Math.Max(x0Tile, (int)MathF.Floor(tri.MinX));
                    int pxMax = Math.Min(x0Tile + tw - 1, (int)MathF.Ceiling(tri.MaxX));
                    int pyMin = Math.Max(y0Tile, (int)MathF.Floor(tri.MinY));
                    int pyMax = Math.Min(y0Tile + th - 1, (int)MathF.Ceiling(tri.MaxY));

                    float cr = part.ColorRgb[0], cg = part.ColorRgb[1], cb = part.ColorRgb[2];
                    float aCore = part.AlphaCore, aRim = part.AlphaRim;
                    float tintStr = part.TintStrength, specK = part.SpecularK, shine = part.Shininess;
                    float frost = Math.Clamp(part.FrostStrength, 0.0f, 1.0f);
                    bool isOpaque = part.IsOpaque;

                    for (int py = pyMin; py <= pyMax; py++)
                    {
                        long sy = (py << 4) + 8; // Pixel center (py + 0.5)
                        int rowOff = (py - y0Tile) * tw;
                        for (int px = pxMin; px <= pxMax; px++)
                        {
                            long sx = (px << 4) + 8; // Pixel center (px + 0.5)

                            long e0 = (x2 - x1) * (sy - y1) - (y2 - y1) * (sx - x1);
                            if (e0 + b0 < 0) continue;
                            long e1 = (x0 - x2) * (sy - y2) - (y0 - y2) * (sx - x2);
                            if (e1 + b1 < 0) continue;
                            long e2 = (x1 - x0) * (sy - y0) - (y1 - y0) * (sx - x0);
                            if (e2 + b2 < 0) continue;

                            float w0 = e0 * invArea;
                            float w1 = e1 * invArea;
                            float w2 = 1.0f - w0 - w1;
                            float z = w0 * tri.P0.Z + w1 * tri.P1.Z + w2 * tri.P2.Z;

                            int pLoc = rowOff + (px - x0Tile);
                            int baseSlot = pLoc * MaxK;
                            int cnt = kCnt[pLoc];

                            // De-duplicate micro-coincident hits on the same part (prevents any seam doubling!)
                            bool dup = false;
                            for (int s = 0; s < cnt; s++)
                            {
                                ref readonly var ex = ref kBuf[baseSlot + s];
                                if (ex.PartIdx == tri.PartIdx && MathF.Abs(ex.Z - z) < 0.015f) { dup = true; break; }
                            }
                            if (dup) continue;

                            // Smooth Phong per-pixel interpolated normal!
                            Vector3 n = w0 * tri.N0 + w1 * tri.N1 + w2 * tri.N2;
                            float nLenSq = n.LengthSquared();
                            if (nLenSq > 1e-10f) n /= MathF.Sqrt(nLenSq); else n = Vector3.UnitZ;
                            if (isOpaque && tri.IsBackFace) n = -n;

                            // Micro-crystalline sandblasted frosted-glass surface texture!
                            float frostGrain = 0.0f;
                            if (frost > 1e-3f)
                            {
                                uint h1 = (uint)(px * 374761393 + py * 668265263 + tri.PartIdx * 2147483647);
                                h1 = (h1 ^ (h1 >> 13)) * 1274126177u;
                                float jx = ((h1 & 0xFFFFu) / 32768.0f) - 1.0f;
                                float jy = (((h1 >> 16) & 0xFFFFu) / 32768.0f) - 1.0f;
                                uint h2 = (h1 ^ (h1 >> 15)) * 2246822519u;
                                frostGrain = ((h2 & 0xFFFFu) / 65535.0f) - 0.5f;

                                float nPerturb = 0.22f * frost;
                                n = Vector3.Normalize(new Vector3(n.X + jx * nPerturb, n.Y + jy * nPerturb, n.Z));
                            }

                            float ndotv = Math.Clamp(MathF.Abs(n.Z), 0.0f, 1.0f);
                            // Schlick-style Fresnel curve: crystal-clear center, luminous defined glass rim!
                            float fresnel = MathF.Pow(1.0f - ndotv, frost > 0.01f ? 1.65f : 2.05f);

                            float nd1 = Math.Clamp(Vector3.Dot(n, L1), 0.0f, 1.0f);
                            float nd2 = Math.Clamp(Vector3.Dot(n, L2), 0.0f, 1.0f);
                            float nd3 = Math.Clamp(Vector3.Dot(n, L3), 0.0f, 1.0f);

                            float effShine = frost > 0.01f ? MathF.Max(10.0f, shine * (1.0f - 0.72f * frost)) : shine;
                            float specSharp = MathF.Pow(Math.Clamp(Vector3.Dot(n, H1), 0.0f, 1.0f), effShine) * specK;
                            float specSoft  = MathF.Pow(Math.Clamp(Vector3.Dot(n, H2), 0.0f, 1.0f), frost > 0.01f ? 10.0f : 22.0f) * (specK * (0.28f + 0.34f * frost));
                            float specTotal = tri.IsBackFace ? (specSharp * 0.16f) : (specSharp + specSoft);

                            // Rich optical glass / satin frosted / 100% solid opaque shading
                            float sr, sg, sb, surfAlpha, tintVal;
                            if (isOpaque)
                            {
                                // 100% solid opaque satin material (blocks all background/rear layers completely!)
                                float shade = 0.44f + 0.50f * nd1 + 0.22f * nd2 + 0.12f * nd3 + 0.04f * frost * frostGrain;
                                sr = Math.Clamp(cr * shade, 0.0f, 1.0f);
                                sg = Math.Clamp(cg * shade, 0.0f, 1.0f);
                                sb = Math.Clamp(cb * shade, 0.0f, 1.0f);
                                surfAlpha = 1.0f;
                                tintVal = 0.0f;
                                specTotal *= 0.45f;
                            }
                            else
                            {
                                float edgeDark = 1.0f - (0.36f - 0.14f * frost) * fresnel;
                                float shade = (0.42f + 0.16f * frost) + 0.48f * nd1 + 0.24f * nd2 + 0.12f * nd3;
                                // Milky satin internal light scatter + subtle sandblasted frosted-glass micro-sparkle
                                float milk = frost * (0.28f + 0.10f * nd1 + 0.09f * frostGrain);
                                sr = Math.Clamp(cr * edgeDark * shade * (1.0f - milk) + (0.86f + 0.14f * cr) * milk, 0.0f, 1.0f);
                                sg = Math.Clamp(cg * edgeDark * shade * (1.0f - milk) + (0.95f + 0.05f * cg) * milk, 0.0f, 1.0f);
                                sb = Math.Clamp(cb * edgeDark * shade * (1.0f - milk) + (0.90f + 0.10f * cb) * milk, 0.0f, 1.0f);

                                float alpha = Math.Clamp(aCore + (aRim - aCore) * fresnel + 0.05f * frost * frostGrain, 0.03f, 0.96f);
                                if (tri.IsBackFace) alpha *= (0.68f - 0.08f * frost);
                                surfAlpha = alpha * (0.62f + 0.16f * frost);
                                tintVal = Math.Clamp(alpha * tintStr, 0.0f, 0.85f);
                            }

                            var frag = new Frag
                            {
                                Z = z,
                                R = sr, G = sg, B = sb,
                                SurfAlpha = surfAlpha,
                                GlassR = cr, GlassG = cg, GlassB = cb,
                                Tint = tintVal,
                                Spec = specTotal,
                                PartIdx = tri.PartIdx
                            };

                            if (cnt < MaxK)
                            {
                                kBuf[baseSlot + cnt] = frag;
                                kCnt[pLoc] = cnt + 1;
                            }
                            else
                            {
                                // Keep frontmost/most-significant layers if > 14 layers intersect
                                int minSlot = 0;
                                float minZ = kBuf[baseSlot].Z;
                                for (int s = 1; s < MaxK; s++)
                                    if (kBuf[baseSlot + s].Z < minZ) { minZ = kBuf[baseSlot + s].Z; minSlot = s; }
                                if (z > minZ) kBuf[baseSlot + minSlot] = frag;
                            }
                        }
                    }
                }

                // 6. Composite sorted back-to-front K-buffer over seamless global LEAP 71 studio cyclorama gradient!
                float gx0 = scene.BgX0, gxSpan = scene.BgX1 - scene.BgX0;
                float gy0 = scene.BgY0, gySpan = scene.BgY1 - scene.BgY0;
                for (int ly = 0; ly < th; ly++)
                {
                    int py = y0Tile + ly;
                    float ny = gy0 + gySpan * ((float)py / (H - 1));
                    for (int lx = 0; lx < tw; lx++)
                    {
                        int px = x0Tile + lx;
                        float nx = gx0 + gxSpan * ((float)px / (W - 1));
                        // Signature LEAP 71 bright architectural silver-pearl radial+vertical studio gradient
                        float r2 = Math.Clamp(0.30f * nx * nx + 0.82f * (ny - 0.16f) * (ny - 0.16f), 0.0f, 1.0f);
                        float tBg = Math.Clamp(0.62f * ny + 0.38f * r2, 0.0f, 1.0f);

                        float rCol = bgTopR * (1.0f - tBg) + bgBotR * tBg;
                        float gCol = bgTopG * (1.0f - tBg) + bgBotG * tBg;
                        float bCol = bgTopB * (1.0f - tBg) + bgBotB * tBg;

                        int pLoc = ly * tw + lx;
                        int cnt = kCnt[pLoc];
                        if (cnt > 0)
                        {
                            int bSlot = pLoc * MaxK;
                            // Insertion sort back-to-front (ascending Z; +Z points toward viewer!)
                            for (int a = 1; a < cnt; a++)
                            {
                                Frag key = kBuf[bSlot + a];
                                int b = a - 1;
                                while (b >= 0 && kBuf[bSlot + b].Z > key.Z)
                                {
                                    kBuf[bSlot + b + 1] = kBuf[bSlot + b];
                                    b--;
                                }
                                kBuf[bSlot + b + 1] = key;
                            }

                            // Physical Beer-Lambert multiplicative colored glass transmission + Fresnel reflection + white softbox specular!
                            for (int s = 0; s < cnt; s++)
                            {
                                ref readonly var f = ref kBuf[bSlot + s];
                                float tn = f.Tint;
                                rCol *= (1.0f - tn * (1.0f - f.GlassR));
                                gCol *= (1.0f - tn * (1.0f - f.GlassG));
                                bCol *= (1.0f - tn * (1.0f - f.GlassB));

                                float sa = f.SurfAlpha;
                                rCol = rCol * (1.0f - sa) + f.R * sa + f.Spec;
                                gCol = gCol * (1.0f - sa) + f.G * sa + f.Spec;
                                bCol = bCol * (1.0f - sa) + f.B * sa + f.Spec;
                            }
                        }

                        int dst = (py * W + px) * 3;
                        hiRgb[dst]     = Math.Clamp(rCol, 0.0f, 1.0f);
                        hiRgb[dst + 1] = Math.Clamp(gCol, 0.0f, 1.0f);
                        hiRgb[dst + 2] = Math.Clamp(bCol, 0.0f, 1.0f);
                    }
                }
            });

            // 7. Downsample 2x2 SSAA -> final 8-bit RGB image
            int fw = outW, fh = outH;
            byte[] outRgb = new byte[fw * fh * 3];
            float invSs = 1.0f / (ssaa * ssaa);
            Parallel.For(0, fh, y =>
            {
                for (int x = 0; x < fw; x++)
                {
                    float sr = 0, sg = 0, sb = 0;
                    for (int dy = 0; dy < ssaa; dy++)
                    {
                        int hy = y * ssaa + dy;
                        for (int dx = 0; dx < ssaa; dx++)
                        {
                            int idx = (hy * W + (x * ssaa + dx)) * 3;
                            sr += hiRgb[idx]; sg += hiRgb[idx + 1]; sb += hiRgb[idx + 2];
                        }
                    }
                    int o = (y * fw + x) * 3;
                    outRgb[o]     = (byte)Math.Clamp((int)MathF.Round(sr * invSs * 255.0f), 0, 255);
                    outRgb[o + 1] = (byte)Math.Clamp((int)MathF.Round(sg * invSs * 255.0f), 0, 255);
                    outRgb[o + 2] = (byte)Math.Clamp((int)MathF.Round(sb * invSs * 255.0f), 0, 255);
                }
            });
            return outRgb;
        }

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static bool IsTopLeft(long ax, long ay, long bx, long by)
            => (ay == by && bx < ax) || (by > ay);

        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private static Vector3 TransformPt(in Vector3 p, in Vector3 r, in Vector3 u, in Vector3 v)
            => new Vector3(Vector3.Dot(p, r), Vector3.Dot(p, u), Vector3.Dot(p, v));

        private static void BuildCameraMatrix(float azimDeg, float elevDeg, bool horizontalZ, bool swapXZ,
            out Vector3 rowR, out Vector3 rowU, out Vector3 rowV)
        {
            float az = azimDeg * (MathF.PI / 180.0f);
            float el = elevDeg * (MathF.PI / 180.0f);
            Vector3 view = new(MathF.Cos(el) * MathF.Cos(az), MathF.Cos(el) * MathF.Sin(az), MathF.Sin(el));
            Vector3 right = Vector3.Cross(Vector3.UnitZ, view);
            right = right.LengthSquared() < 1e-10f ? Vector3.UnitX : Vector3.Normalize(right);
            Vector3 up = Vector3.Normalize(Vector3.Cross(view, right));

            if (swapXZ)
            {
                // Swap world X <-> Z so X-axis rocket thrust chamber stands upright along +Z!
                rowR = new Vector3(right.Z, right.Y, right.X);
                rowU = new Vector3(up.Z,    up.Y,    up.X);
                rowV = new Vector3(view.Z,  view.Y,  view.X);
                return;
            }
            if (!horizontalZ)
            {
                rowR = right; rowU = up; rowV = view;
                return;
            }
            // Swap (X,Y,Z) -> (Z,X,Y) so +Z axis flows left-to-right horizontally!
            rowR = new Vector3(right.Y, right.Z, right.X);
            rowU = new Vector3(up.Y,    up.Z,    up.X);
            rowV = new Vector3(view.Y,  view.Z,  view.X);
        }

        private static List<(Vector3 A, Vector3 B, Vector3 C)> LoadBinaryStl(string path, float[] tr)
        {
            float tx = tr.Length > 0 ? tr[0] : 0f;
            float ty = tr.Length > 1 ? tr[1] : 0f;
            float tz = tr.Length > 2 ? tr[2] : 0f;
            Vector3 shift = new(tx, ty, tz);

            using var fs = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read, 65536);
            using var br = new BinaryReader(fs);
            fs.Seek(80, SeekOrigin.Begin);
            uint n = br.ReadUInt32();
            var list = new List<(Vector3, Vector3, Vector3)>((int)n);
            for (uint i = 0; i < n; i++)
            {
                br.ReadSingle(); br.ReadSingle(); br.ReadSingle(); // skip stored face normal
                Vector3 a = new Vector3(br.ReadSingle(), br.ReadSingle(), br.ReadSingle()) + shift;
                Vector3 b = new Vector3(br.ReadSingle(), br.ReadSingle(), br.ReadSingle()) + shift;
                Vector3 c = new Vector3(br.ReadSingle(), br.ReadSingle(), br.ReadSingle()) + shift;
                br.ReadUInt16();
                list.Add((a, b, c));
            }
            return list;
        }

        private static List<(Vector3 A, Vector3 B, Vector3 C)> ClipTrianglesPlane(
            List<(Vector3 A, Vector3 B, Vector3 C)> src, int axis, float val, bool keepGreater)
        {
            float EvalD(in Vector3 v)
            {
                float c = axis == 0 ? v.X : (axis == 1 ? v.Y : v.Z);
                return keepGreater ? (c - val) : (val - c);
            }

            var dst = new List<(Vector3, Vector3, Vector3)>(src.Count);
            foreach (var (a, b, c) in src)
            {
                float da = EvalD(a), db = EvalD(b), dc = EvalD(c);
                bool ia = da >= 0, ib = db >= 0, ic = dc >= 0;
                int nIn = (ia ? 1 : 0) + (ib ? 1 : 0) + (ic ? 1 : 0);
                if (nIn == 0) continue;
                if (nIn == 3) { dst.Add((a, b, c)); continue; }

                // Rotate tuple so inside vertices come first
                Vector3 v0 = a, v1 = b, v2 = c;
                float d0 = da, d1 = db, d2 = dc;
                if (nIn == 1)
                {
                    if (ib) { v0 = b; v1 = c; v2 = a; d0 = db; d1 = dc; d2 = da; }
                    else if (ic) { v0 = c; v1 = a; v2 = b; d0 = dc; d1 = da; d2 = db; }
                    Vector3 p01 = v0 + (d0 / (d0 - d1)) * (v1 - v0);
                    Vector3 p02 = v0 + (d0 / (d0 - d2)) * (v2 - v0);
                    dst.Add((v0, p01, p02));
                }
                else // nIn == 2
                {
                    if (!ia) { v0 = b; v1 = c; v2 = a; d0 = db; d1 = dc; d2 = da; }
                    else if (!ib) { v0 = c; v1 = a; v2 = b; d0 = dc; d1 = da; d2 = db; }
                    Vector3 p02 = v0 + (d0 / (d0 - d2)) * (v2 - v0);
                    Vector3 p12 = v1 + (d1 / (d1 - d2)) * (v2 - v1);
                    dst.Add((v0, v1, p12));
                    dst.Add((v0, p12, p02));
                }
            }
            return dst;
        }

        private static (Vector3 N0, Vector3 N1, Vector3 N2)[] ComputeCreaseSmoothNormals(
            List<(Vector3 A, Vector3 B, Vector3 C)> tris, float creaseDeg)
        {
            int nT = tris.Count;
            var faceN = new Vector3[nT];
            var faceW = new float[nT];
            var vMap = new Dictionary<QV, int>(nT / 2 + 16);
            var vTris = new List<List<int>>(nT / 2 + 16);
            var triV = new (int I0, int I1, int I2)[nT];

            int GetV(in Vector3 p)
            {
                var q = new QV(p);
                if (!vMap.TryGetValue(q, out int idx))
                {
                    idx = vTris.Count;
                    vMap[q] = idx;
                    vTris.Add(new List<int>(8));
                }
                return idx;
            }

            for (int i = 0; i < nT; i++)
            {
                var (a, b, c) = tris[i];
                Vector3 cr = Vector3.Cross(b - a, c - a);
                float len = cr.Length();
                faceW[i] = len;
                faceN[i] = len > 1e-12f ? cr / len : Vector3.UnitZ;
                int i0 = GetV(a), i1 = GetV(b), i2 = GetV(c);
                triV[i] = (i0, i1, i2);
                vTris[i0].Add(i); vTris[i1].Add(i); vTris[i2].Add(i);
            }

            float cosThresh = MathF.Cos(creaseDeg * (MathF.PI / 180.0f));
            var res = new (Vector3, Vector3, Vector3)[nT];

            Parallel.For(0, nT, i =>
            {
                Vector3 fn = faceN[i];
                Vector3 EvalCorner(int vIdx)
                {
                    Vector3 acc = Vector3.Zero;
                    var adj = vTris[vIdx];
                    for (int k = 0; k < adj.Count; k++)
                    {
                        int ti = adj[k];
                        if (Vector3.Dot(faceN[ti], fn) >= cosThresh)
                            acc += faceN[ti] * faceW[ti];
                    }
                    float l = acc.Length();
                    return l > 1e-12f ? acc / l : fn;
                }
                var (i0, i1, i2) = triV[i];
                res[i] = (EvalCorner(i0), EvalCorner(i1), EvalCorner(i2));
            });
            return res;
        }

        private static byte[] RenderEmptyGradient(int w, int h, float[] top, float[] bot)
        {
            byte[] rgb = new byte[w * h * 3];
            for (int y = 0; y < h; y++)
            {
                float t = (float)y / Math.Max(1, h - 1);
                byte r = (byte)Math.Clamp((int)((top[0] * (1 - t) + bot[0] * t) * 255), 0, 255);
                byte g = (byte)Math.Clamp((int)((top[1] * (1 - t) + bot[1] * t) * 255), 0, 255);
                byte b = (byte)Math.Clamp((int)((top[2] * (1 - t) + bot[2] * t) * 255), 0, 255);
                for (int x = 0; x < w; x++) { int o = (y * w + x) * 3; rgb[o] = r; rgb[o + 1] = g; rgb[o + 2] = b; }
            }
            return rgb;
        }

        // --- Zero-Dependency Native .NET PNG Encoder (RGB 8-bit via ZLibStream!) ---
        public static void WritePngRgb(string path, byte[] rgb, int width, int height)
        {
            using var fs = new FileStream(path, FileMode.Create, FileAccess.Write, FileShare.None, 65536);
            fs.Write(new byte[] { 137, 80, 78, 71, 13, 10, 26, 10 }); // PNG signature

            byte[] ihdr = new byte[13];
            WriteBE32(ihdr, 0, width);
            WriteBE32(ihdr, 4, height);
            ihdr[8] = 8; // bit depth
            ihdr[9] = 2; // color type = Truecolor RGB
            WriteChunk(fs, "IHDR", ihdr);

            using var msZ = new MemoryStream();
            using (var zs = new ZLibStream(msZ, CompressionLevel.Fastest, leaveOpen: true))
            {
                int stride = width * 3;
                byte[] scanline = new byte[stride + 1];
                scanline[0] = 0; // Filter type 0 (None)
                for (int y = 0; y < height; y++)
                {
                    Buffer.BlockCopy(rgb, y * stride, scanline, 1, stride);
                    zs.Write(scanline, 0, scanline.Length);
                }
            }
            WriteChunk(fs, "IDAT", msZ.ToArray());
            WriteChunk(fs, "IEND", Array.Empty<byte>());
        }

        private static void WriteBE32(byte[] buf, int off, int v)
        {
            buf[off] = (byte)(v >> 24); buf[off + 1] = (byte)(v >> 16);
            buf[off + 2] = (byte)(v >> 8); buf[off + 3] = (byte)v;
        }

        private static void WriteChunk(Stream s, string type, byte[] data)
        {
            byte[] hdr = new byte[8];
            WriteBE32(hdr, 0, data.Length);
            hdr[4] = (byte)type[0]; hdr[5] = (byte)type[1]; hdr[6] = (byte)type[2]; hdr[7] = (byte)type[3];
            s.Write(hdr, 0, 8);
            if (data.Length > 0) s.Write(data, 0, data.Length);
            uint crc = ComputeCrc32(hdr, 4, 4, data);
            byte[] crcBytes = new byte[4];
            WriteBE32(crcBytes, 0, (int)crc);
            s.Write(crcBytes, 0, 4);
        }

        private static readonly uint[] s_crcTable = BuildCrcTable();
        private static uint[] BuildCrcTable()
        {
            var t = new uint[256];
            for (uint n = 0; n < 256; n++)
            {
                uint c = n;
                for (int k = 0; k < 8; k++) c = (c & 1) != 0 ? (0xEDB88320u ^ (c >> 1)) : (c >> 1);
                t[n] = c;
            }
            return t;
        }

        private static uint ComputeCrc32(byte[] hdr, int hOff, int hLen, byte[] data)
        {
            uint c = 0xFFFFFFFFu;
            for (int i = 0; i < hLen; i++) c = s_crcTable[(c ^ hdr[hOff + i]) & 0xFF] ^ (c >> 8);
            for (int i = 0; i < data.Length; i++) c = s_crcTable[(c ^ data[i]) & 0xFF] ^ (c >> 8);
            return c ^ 0xFFFFFFFFu;
        }
    }
}
