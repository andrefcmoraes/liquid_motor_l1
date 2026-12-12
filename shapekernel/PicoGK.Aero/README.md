# PicoGK.Aero (Versão Personalizada do PicoGK 2.4.0)

Edição aeroespacial personalizada sobre o **PicoGK 2.4.0**, integrada diretamente no namespace `PicoGK` (sem `using` adicional).

## Principais Melhorias Integradas

1. **Decimação Adaptativa QEM em Memória (`Mesh.mshDecimateQem` / `Voxels.SaveOptimizedStl`)**
   - Reduz STLs do OpenVDB em **80% a 94%** (e até **95–98%** em `.3MF`) mantendo desvio médio `< 10 µm` (`≤ 25 µm` máx.).
   - Garantia topológica estrita (*2-Manifold Link Condition* + proteção anti-inversão de normais + limite de valência): **`Open/NM = 0/0`** e **`Shells` preservados**.
   - Presets prontos: `QemPreset.LosslessFlatOnly (2 µm)`, `QemPreset.Metrological (10 µm)`, `QemPreset.MetalLPBF (25 µm)`, `QemPreset.LightweightCad (45 µm)`.
2. **Exportação Nativa `.3MF` (`Mesh.SaveTo3mfFile`) & Auditoria Automática (`MeshAuditReport`)**
   - Verifica arestas abertas, não-manifold, cascas desconectadas, Euler $\chi$, volume exato, erro RMS em `µm`, massa por liga e tamanho final em MB.
3. **Auditoria Booleana de Folgas e Massa em 1 Linha (`Voxels.fClashVolumeMM3`, `Voxels.bHasZeroClash`, `Voxels.fMassGrams`)**
4. **Biblioteca SDF Aeroespacial DfAM (`AeroSdf`, `AeroSegmentGroup`, `GeodesicIsogrid`, `BspPortSpec`, `AeroMaterial`)**
   - Primitivas contínuas `||∇d|| = 1`, perfil gota autoportante 45° (`SdTeardropPortX`), esfera-ogiva polar 45° (`SdSelfSupportingSphere`), anel de empuxo (`SdTorusZ`), arcos corticais com AABB culling, Isogrid Geodésico analítico `O(1)` (`GeodesicIsogrid`) e tabela `ISO 228-1` de roscas BSP (`G 1/8"` a `G 1"`).

## Exemplo de Uso (1 linha no projeto)

```csharp
using PicoGK;

// Exporta .STL otimizado (~80% menor) + .3MF (~95% menor) + auditoria completa Open/NM=0/0:
MeshAuditReport rep = vTank.SaveOptimizedStl("Tank.stl", QemPreset.MetalLPBF, bAlsoSave3mf: true);
Console.WriteLine(rep.FormatSummary(AeroMaterial.Al6061_RAM2));

// Auditoria booleana de colisão entre conectores e estrutura:
float clashMM3 = vFittings.fClashVolumeMM3(vTank);
```
