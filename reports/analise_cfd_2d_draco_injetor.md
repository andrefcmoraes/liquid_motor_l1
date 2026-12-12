# Análise CFD 2D Axissimétrica — Câmara Draco SS 316L + Injector Plate com Filme ($\text{N}_2\text{O}$ / Etanol 70%)

**Relatório em PDF (2 páginas A4 pronto para impressão/compartilhamento):** [Analise_CFD_2D_Draco_Injetor_Filme.pdf](file:///home/antigravity/andrefcmoraes/ShapeKernel-Aero/ShapeKernel.FilmCoolingInjector/Analise_CFD_2D_Draco_Injetor_Filme.pdf) *(cópia em [Analise_CFD_2D_Draco_Injetor_Filme.pdf](./Analise_CFD_2D_Draco_Injetor_Filme.pdf))*

**Arquivos CAD/Fabricação calibrados para `13,7%` de filme ($\text{N}_2\text{O}$ / Etanol 70%):**
- **STEP B-Rep analítico (AP214, `73` faces, `Valid = True`):** [FilmCoolingInjector_Plate_SS316L.step](file:///home/antigravity/andrefcmoraes/ShapeKernel-Aero/ShapeKernel.FilmCoolingInjector/FilmCoolingInjector_Plate_SS316L.step) (`615 KB`) | Fluido CFD 2 circuitos: [FilmCoolingInjector_06_CompleteFluid_CFD.step](file:///home/antigravity/andrefcmoraes/ShapeKernel-Aero/ShapeKernel.FilmCoolingInjector/bin/Release/net9.0/Output_STL/FilmCoolingInjector_06_CompleteFluid_CFD.step) (`126 KB`)
- **STL / 3MF metrológico (`0,085 mm`, `RMS = 0,4 µm`, `0,00%` overhang > 45°):** [FilmCoolingInjector_01_Plate_SS316L.stl](file:///home/antigravity/andrefcmoraes/ShapeKernel-Aero/ShapeKernel.FilmCoolingInjector/bin/Release/net9.0/Output_STL/FilmCoolingInjector_01_Plate_SS316L.stl) / [FilmCoolingInjector_01_Plate_SS316L.3mf](file:///home/antigravity/andrefcmoraes/ShapeKernel-Aero/ShapeKernel.FilmCoolingInjector/bin/Release/net9.0/Output_STL/FilmCoolingInjector_01_Plate_SS316L.3mf)

---

## 1. Recalibração do Injector Plate (`13,7%` Filme Total) & Formulação CFD 2D

- **Orifícios calibrados ($\text{N}_2\text{O}$ / Etanol 70% em $O/F_{\text{núcleo}} = 3{,}20$):**
  - **4× $\text{N}_2\text{O}$**: `Ø 1,05 mm` (`+22°` outward, $A_{\text{ox}} = 3{,}46\text{ mm}^2$)
  - **4× Etanol 70% núcleo**: `Ø 0,95 mm` (`-22°` inward, $A_{\text{fuel}} = 2{,}84\text{ mm}^2$, impingimento em `z = +3,05 mm`, `R = 4,50 mm`, ligamento metálico `1,39 mm`)
  - **8× Etanol 70% Film Cooling**: `Ø 0,55 mm` (`+14°` outward, $A_{\text{film}} = 1{,}90\text{ mm}^2$ → `40,1%` da área do lado combustível = **`13,77%` da vazão mássica total**, atingindo a parede interna `Ø 22,0 mm` em `z = +3,02 mm`)
- **Solver CFD 2D em C++ (`-O3 -fopenmp`, [cfd_2d_axisym.cpp](file:///home/antigravity/andrefcmoraes/ShapeKernel-Aero/ShapeKernel.FilmCoolingInjector/cfd/cfd_2d_axisym.cpp)):**
  - Navier-Stokes 2D axissimétrico compressível + transporte de espécie do filme ($\mathbf{U} = [\rho, \rho u, \rho v, \rho E, \rho Y_{\text{filme}}]^T$) sobre o contorno B-rep exato da Câmara Draco (`X = 0..79,2 mm`, `Ø 22,0 → Ø 3,50 → Ø 8,42 mm`, $\varepsilon = 5{,}79$).
  - Fluxos invíscidos via **Riemann Solver HLLC** + reconstrução **MUSCL 2ª ordem** (*van Leer*), integração **TVD RK2** (`20.000` iterações, *Local Time Stepping*) + difusão radial implícita (Thomas tridiagonal) com dissipação viscosa conservativa de entalpia total.
  - Malha estruturada curvilínea *body-fitted* (`140 × 40 = 5.600` células) com refinamento hiperbólico junto à parede ($\beta = 1{,}85$, $\Delta r_{\text{parede}} \approx 19\,\mu\text{m}$ na garganta) e turbulência *mixing-length* com amortecimento de *Van Driest* ($\text{Pr}_t = \text{Sc}_t = 0{,}85$).

---

## 2. Síntese Quantitativa dos Resultados CFD 2D

| Métrica CFD 2D Axissimétrica | **SEM Filme (0%)** | **COM Filme (14,3%)** | Interpretação Física |
| :--- | :---: | :---: | :--- |
| **Pressão de Câmara $P_c$ / Empuxo 2D (SL)** | `13,10 bar` / `14,1 N` | **`15,28 bar` / `17,9 N`** | Expansão supersônica livre sem separação na saída |
| **Mach na Saída (Eixo) / Garganta (Eixo→Pico)** | `M = 3,57` / `0,93→1,19` | **`M = 3,57` / `0,92→1,22`** | Linha sônica $M = 1,0$ **curva** ($R_d/R_t = 0{,}382$) |
| **Temp. do Gás Junto à Parede na Garganta** | `1.024 K` | **`783 K`** | Redução de **`−242 K`** na subcamada térmica |
| **Fração do Filme na Parede (Garganta / Saída)** | `0,0%` / `0,0%` | **`65,6%` / `59,2%`** | Barreira fria de EtOH 70% atravessa a garganta até a saída |
| **Pico de Fluxo Térmico 2D CFD ($q''_{\max}$)** | `10,77 MW/m²` | **`4,02 MW/m²`** | Redução de **`−62,6%`** no pico térmico da garganta |
| **Fluxo Térmico Médio no Barril (`0,80 mm`)** | `0,92 MW/m²` | **`0,07 MW/m²`** | Redução de **`−92,2%`** na carga térmica do barril |
| **Margem Heat-Sink SS 316L ($\Delta T = 900\text{ K}$)** | `1,33 s` | **`3,54 s`** | Aumento de **`2,66×`** no tempo seguro de queima contínua |
| **Cisalhamento Máximo na Parede ($\tau_{w,\max}$)** | `5.157 Pa` (`X = 71,0 mm`) | **`3.430 Pa` (`X = 71,3 mm`)** | Redução de **`−33,5%`** no pico de cisalhamento |
| **Resíduo Final Relativo $L_2$ (20k iter.)** | `1,13 × 10⁻³` | **`7,25 × 10⁻⁴`** | Convergência monotônica profunda |

---

## 3. Gráficos e Campos CFD 2D

````carousel
![Campos CFD 2D: Mach, Temperatura Espelhada (COM vs SEM filme), Fração do Filme e Pressão + Malha Body-Fitted](../docs/images/Draco_CFD_Fig1_Campos_2D.png)
<!-- slide -->
![Perfis Quantitativos CFD 2D: Fluxo Térmico, Perfis Radiais na Garganta, Margem Heat-Sink SS 316L e Convergência](../docs/images/Draco_CFD_Fig2_Perfis_Validacao.png)
````

---

## 4. Fenômenos 2D e Recomendações de Engenharia

1. **Preservação Integral do Filme Periférico até a Saída Supersônica:** A camada fria de Etanol 70% (`65,6%` junto à parede na garganta e `59,2%` na saída) acompanha toda a contração convergente de `42,2°` sem descolamento, reduzindo o fluxo térmico na garganta em **`−62,6%`** e no barril de `0,80 mm` em **`−92,2%`**.
2. **Extensão de `2,66×` na Duração de Queima da Câmara Draco SS 316L:** Combinado à parede variável Bartz da câmara (`0,80 → 2,40 mm` na garganta), o tempo seguro de queima não-regenerativa ($\Delta T = 900\text{ K}$) sobe de `1,33 s` para **`3,54 s`**.
3. **Curvatura da Linha Sônica na Garganta:** Com `R_d / R_t = 0,382`, o perfil radial em `X = 71,0 mm` atinge `M = 1,22` junto à parede enquanto o eixo ainda está subsônico em `M = 0,92`; a tubeira parabólica Rao ($\varepsilon = 5,79$) opera livre de separação ao nível do mar (`M_eixo = 3,57`).
4. **Nota Hidráulica de Bancada:** Os diâmetros `Ø 1,05 / 0,95 / 0,55 mm` garantem imprimibilidade direta em L-PBF SS 316L (`0,00%` overhang) preservando a razão exata de `13,7%` de filme; para a vazão compacta da garganta `Ø 3,50 mm` (`~11–13 g/s`), caso se deseje rigidez hidráulica $\Delta P \ge 20\%\,P_c$ diretamente na linha de combustível, recomenda-se restritor a montante ou micro-EDM/pós-furação mantendo a mesma razão de áreas `40,1%` entre filme e núcleo.
