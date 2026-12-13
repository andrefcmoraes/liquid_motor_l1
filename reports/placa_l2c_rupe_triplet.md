# Placa Injetora L2c — Triplet O-F-O Ótimo de Rupe ($N_R = 0{,}504$, $\beta = 0{,}0^\circ$) e Comparativo CFD 3D vs. L1

Projeto CAD B-Rep *drop-in* (`7× M3` + 5 rasgos regenerativos passantes, `25,34 g` SS 316L, `0,0000 mm³` clash) + simulação CFD 3D acoplada comparando **L1 (*Unlike-Doublet*, $N_R = 0{,}93$)** vs. **L2c (*Triplet O-F-O*, $N_R = 0{,}504$, $\beta = 0^\circ$)**.

![CAD 3D Placa L2c Triplet O-F-O](../docs/images/L2c_RupeTriplet_CAD_Showcase.png)

![Comparação Direta CFD 3D L1 vs L2c](../docs/images/L1_vs_L2c_Rupe_CFD3D_Comparacao.png)

## Tabela Comparativa L1 vs. L2c

| Parâmetro | L1 Atual (*Doublet*) | L2c *Drop-In* (*Triplet O-F-O*) |
| :--- | :---: | :---: |
| **Orifícios (100% SLM $\ge 0{,}55\text{ mm}$)** | `4× Ox Ø1,05` + `4× Fuel Ø0,95` + `8× Film Ø0,55` | **`6× Ox Ø1,32` + `3× Fuel Ø0,80` + `6× Film Ø0,55`** |
| **Fator de Rupe $N_R$ / Deflexão $\beta$** | `0,932` / `+19,5°` | **`0,5035` / `0,00°`** |
| **Uniformidade 3D Plenum (Fuel / Filme)** | `1,043 (1,6%)` / `1,039 (1,5%)` | **`1,017 (0,8%)` / `1,023 (0,9%)`** |
| **Filme Real 3D (% propelente total)** | `16,4%` (`13,7%` nom.) | **`18,2%` (`16,6%` nom.)** |
| **$T_{w,\max}$ Bancada Água (`100 g/s`)** | `789 K` | **`724 K` (`−65 K`)** |
| **$T_{w,\max}$ Voo EtOH (`8,75 g/s`, *Drop-In*)** | `1454 K` | **`1349 K` (`−105 K`)** |
| **$T_{w,\max}$ Voo EtOH (`L2c + Canal 0,42 mm`)** | — | **`1113 K` (`< 1150 K` contínuo!)** |
