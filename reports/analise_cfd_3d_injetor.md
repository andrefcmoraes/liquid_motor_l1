# Simulação CFD 3D de Fluido — Plenum Anular + Impingimento dos 16 Jatos (`liquid_motor_l1`)

Foram executados **dois solvers de Volumes Finitos 3D cilíndricos em C++ (`-O3 -fopenmp`)** acoplados diretamente sobre a geometria real da sua peça impressa (`Bloco 15b_v7` com furos `Ø 1,0 mm` + `Injector Plate` 7-parafusos girado em `+22,5°` + cabeça da câmara `Ø 21,04 mm`), com exportação de campos volumétricos **`.vtk` prontos para abrir em ParaView/Blender**:

1. **CFD 3D-A — Plenum Anular Fuel+Film ([cfd3d_plenum.cpp](../cfd/cfd_3d_injector/cfd3d_plenum.cpp)):**
   - Malha cilíndrica 3D exata (`16 × 96 × 12 = 18.432` células, $L_2 = 9{,}7 \times 10^{-5}$) simulando a entrada assimétrica do seu furo único **`1× Ø 1,0 mm` de EtOH 70% (`8,75 g/s`, `~18,3 m/s`) em `0°` (3 horas)** alimentando os 12 orifícios do piso (`4× Fuel Ø 0,95 mm` + `8× Film Ø 0,55 mm`), comparando **Fase `0°`** vs. **Fase `+22,5°`**.
2. **CFD 3D-B — Câmara 16 Jatos Multi-Espécie ([cfd3d_chamber_spray.cpp](../cfd/cfd_3d_injector/cfd3d_chamber_spray.cpp)):**
   - Malha cilíndrica 3D (`20 × 48 × 40 = 38.400` células, $L_2 = 4{,}52 \times 10^{-3}$) sobre `X = -11,0` a `+18,0 mm` (`z = 0..29 mm`), acoplada às **12 vazões individuais reais** calculadas pelo CFD 3D-A + `4× N₂O Ø 1,05 mm` (`+22°`), resolvendo os **4 pontos de impingimento *unlike-doublet* em `z = +3,24 mm`** e a **coalescência 360° dos 8 jatos de filme na parede**.

---

## Síntese Quantitativa CFD 3D

| Métrica CFD 3D | **Fase `0,0°` (Original)** | **Fase `+22,5°` (Girado — Atual)** | Ganho 3D Comprovado |
| :--- | :---: | :---: | :--- |
| **Desequilíbrio 4× Fuel ($\dot{m}_{\max}/\dot{m}_{\min}$ / desvio $\sigma$)** | `1,160×` (`σ = 6,3%`) | **`1,043×` (`σ = 1,6%`)** | Redução de **`~4×`** na assimetria azimutal! |
| **Desequilíbrio 8× Film ($\dot{m}_{\max}/\dot{m}_{\min}$ / desvio $\sigma$)** | `1,154×` (`σ = 4,7%`) | **`1,039×` (`σ = 1,5%`)** | Proteção térmica uniforme nos 360° |
| **Fração de EtOH direcionada ao Filme (Efeito Centrífugo 3D)** | `48,7%` | **`49,0%`** (`~16,4%` do total!) | Pressão centrífuga `+23 mbar` em `R = 8,95 mm` reforça o filme! |
| **Cobertura Filme na Parede em `z = +14,5 mm` (Mín / Méd / Máx)** | — | **`34,0%` / `51,6%` / `71,2%`** | Zero *hot streaks* secos entre os 8 furos |
| **Uniformidade 360° do Filme em `z = +29,0 mm` (Mín / Máx)** | — | **`14,1%` / `15,8%` (`89,0%` unif.)** | Anel de filme contínuo antes da seção convergente |

---

## Visualizações 3D & Mapas de Campo

![CFD 3D-A: Escoamento no Plenum Anular 0° vs +22,5°, Pressão no Piso e Vazão Individual nos 12 Orifícios](../docs/images/cfd3d_fig1_plenum_distribuicao.png)

![CFD 3D-B: Pluma 3D dos 16 Jatos, Corte Meridiano, Mapa Planificado 360° da Parede e Seções Axiais de Impingimento](../docs/images/cfd3d_fig2_camara_impingement_filme_3d.png)

---

## Arquivos Volumétricos 3D para ParaView (`.vtk`)
- **Plenum 3D (`Fase +22,5°`):** [cfd3d_plenum_phase_22d5deg.vtk](../cfd/cfd_3d_injector/results/cfd3d_plenum_phase_22d5deg.vtk) (`1,0 MB`)
- **Câmara 16 Jatos 3D:** [cfd3d_chamber_spray.vtk](../cfd/cfd_3d_injector/results/cfd3d_chamber_spray.vtk) (`2,5 MB`)
