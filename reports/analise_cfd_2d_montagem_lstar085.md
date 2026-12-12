# Análise CFD 2D Integrada — Montagem `Lstar_085` + Injector Plate 7-Parafusos com Filme + Bloco `15b_v7`

- **Relatório em PDF (2 páginas A4 pronto para impressão):** [`Analise_CFD_2D_Montagem_Lstar085_InjetorFilme.pdf`](./Analise_CFD_2D_Montagem_Lstar085_InjetorFilme.pdf)
- **Montagem B-Rep 3D completa (3 sólidos, `0,0000 mm³` interferência):** [`Montagem_Completa_Camara_InjetorFilme_Bloco15b.step`](../cad/assembly_7bolt_Lstar085/Montagem_Completa_Camara_InjetorFilme_Bloco15b.step)

---

## 1. Estrutura Integrada Simulada & Formulação dos Solvers CFD 2D

Foram executados **dois solvers de Volumes Finitos 2D escritos em C++ (`-O3`)** acoplados a uma **rede térmica conjugada da parede de SS 316L** diretamente sobre os contornos B-Rep extraídos da montagem integrada das 3 peças ([`extract_brep_contours.py`](../cfd/assembly_Lstar085/extract_brep_contours.py)):

1. **CFD 1 — Escoamento Interno Compressível + Transporte de Filme ([`cfd1_hotgas_Lstar085.cpp`](../cfd/assembly_Lstar085/cfd1_hotgas_Lstar085.cpp)):**
   - Domínio B-Rep exato da câmara `Lstar_085` acoplada ao novo Injector Plate 7-Parafusos em `X = -11,00 mm` até a saída da tubeira em `X = +45,67 mm` (`Ø 21,04 → Ø 5,26 → Ø 11,92 mm`, razão de contração `16,0:1`, razão de expansão $\varepsilon = 5{,}13$).
   - Equações de **Navier-Stokes 2D axissimétricas compressíveis** + espécie passiva do filme ($\mathbf{U} = [\rho, \rho u, \rho v, \rho E, \rho Y_{\text{filme}}]^T$), Riemann solver **HLLC** + reconstrução **MUSCL 2ª ordem** (*van Leer*) + integração **TVD RK2** com passo uniforme por coluna + difusão radial implícita (`45.000 iterações`, conservação global de massa `< 0,92%`).
   - Malha estruturada curvilínea *body-fitted* `120 × 36 = 4.320` células ($\beta = 1{,}65$, $\Delta r_{\text{parede}} \approx 32\,\mu\text{m}$ na garganta) com turbulência *mixing-length* + amortecimento de *Van Driest* ($\text{Pr}_t = \text{Sc}_t = 0{,}85$).
   - Comparação em pressão de câmara idêntica ($P_c = 15{,}5\text{ bar}$, $F \approx 41{,}5\text{ N}$, $\text{N}_2\text{O}$ / Etanol 70%): **COM Filme** (`13,0%` efetivo na fenda periférica de `0,50 mm`) vs **SEM Filme** (`0%` baseline).
2. **CFD 2 — Canal Regenerativo Viscoso 2D na Garganta + Auditoria Hidráulica das 3 Peças ([`cfd2_regen_circuit.cpp`](../cfd/assembly_Lstar085/cfd2_regen_circuit.cpp)):**
   - **Navier-Stokes incompressível viscoso 2D** (compressibilidade artificial de Chorin, malha curvilínea `120 × 28` em contrafluxo sobre `X = 43,8 → 25,0 mm`) resolvendo o degrau geométrico real `0,60 → 1,15 mm` na garganta (`X = 33,1 mm`) para **Água em Bancada (`100 g/s`)** e **Etanol 70% em Voo (`8,75 g/s`)**.
   - Auditoria de perda de carga $\Delta P$ percorrendo todo o circuito integrado: Câmara `Lstar_085` → 5 rasgos passantes de `6 mm` no novo Injector Plate → Bloco `15b_v7` modificado (5 canais `Ø 2,0 mm` + toro + 8 janelas arqueadas) → Orifícios Fuel (`4× Ø 0,95 mm`) + Film (`8× Ø 0,55 mm`).
3. **Acoplamento Térmico Conjugado SS 316L ([`plot_cfd_Lstar085_pdf.py`](../cfd/assembly_Lstar085/plot_cfd_Lstar085_pdf.py)):**
   - Combina o lado quente do CFD 1 ($h_g(x)$, $T_{aw}(x)$), a espessura real da parede quente B-Rep $t_{\text{hotwall}}(x)$ ($k_{316L} = 18{,}0\text{ W/(m}\cdot\text{K)}$) e o coeficiente convectivo frio $h_c(x)$ do CFD 2 (incluindo a penalidade 2D de estagnação na garganta).

---

## 2. Síntese Quantitativa dos Resultados

| Métrica CFD 2D / Térmica / Hidráulica | **SEM Filme (0%)** | **COM Filme (13,0%)** | Interpretação Física & Engenharia |
| :--- | :---: | :---: | :--- |
| **Pressão de Câmara $P_c$ / Empuxo 2D (SL)** | `15,54 bar` / `41,39 N` | **`15,52 bar` / `41,55 N`** | Comparação na mesma $P_c$; expansão livre sem separação |
| **Conservação Global de Massa ($\dot{m}_{\text{in}} \to \dot{m}_{\text{ex}}$)** | `25,48 → 25,26 g/s` (`0,85%`) | **`26,20 → 26,44 g/s` (`0,91%`)** | Balanço fechado `< 1%` em ambos os casos |
| **Mach na Saída (Eixo) / Garganta (Eixo→Pico)** | `M = 3,64` / `0,77→1,20` | **`M = 3,63` / `0,77→1,21`** | Linha sônica $M = 1{,}0$ curva 2D ($R_{\text{curv}}/R_t \approx 0{,}55$) |
| **Temp. Gás Junto à Parede na Garganta (`32 µm`)** | `1.192 K` | **`1.056 K`** (`−136 K`) | Resfriamento direto da subcamada térmica |
| **Fração Filme na Parede (Garganta / Saída)** | `0,0%` / `0,0%` | **`36,5%` / `32,2%`** | Filme de EtOH 70% permanece aderido até `X = 45,67 mm` |
| **Pico de Fluxo Térmico $q''_{\text{pico}}$ / Média Barril** | `6,86` / `1,88 MW/m²` | **`4,55` / `0,57 MW/m²`** | Redução de **`−33,7%`** no pico e **`−69,4%`** no barril |
| **Temp. Estacionária $T_{w,\text{hot}}$ (Bancada Água `100 g/s`)** | `1.038 K` *(parede fria `680 K`)* | **`854 K`** *(parede fria `581 K`)* | **100% seguro estacionário (`< 1.150 K`)** mesmo com o degrau |
| **Temp. Estacionária $T_{w,\text{hot}}$ (Voo EtOH `8,75 g/s`)** | **`1.779 K` (Fusão `> 1.640 K`!)** | **`1.465 K` (`< 1.640 K`)** | Evita fusão imediata sob $h_c$ laminar (`311 W/m²K`); queima curta |
| **Cisalhamento Máximo $\tau_{w,\max}$ / Resíduo $L_2$** | `4.114 Pa` / `5,82 × 10⁻⁴` | **`3.244 Pa` / `2,85 × 10⁻⁴`** | Pico em `X = 33,8 mm`; convergência monotônica profunda |
| **CFD 2 Velocidade Parede Quente (Garganta)** | — | **Água `−64,3%` \| EtOH `−57,8%`** | Água `2,75 → 0,98 m/s` · EtOH `0,30 → 0,13 m/s` |
| **$\Delta P$ Total Circuito 3 Peças (Câmara+Plate+Bloco+Furos)** | — | **Água `5,06 bar` \| EtOH `0,050 bar`** | Novo Plate passante soma só **`8,2 mbar`** (Água) / **`0,50 mbar`** (EtOH) |

---

## 3. Gráficos, Campos CFD 2D & Auditoria das 3 Peças

### Figura 1 — Campos CFD 2D (Mach, Temperatura Espelhada, Fração do Filme e Pressão + Malha)
![Campos CFD 2D](../docs/images/cfd_Lstar085_fig1_campos_2d.png)

### Figura 2 — Perfis Quantitativos, Curvatura Sônica na Garganta & Acoplamento Conjugado SS 316L
![Perfis Quantitativos e Acoplamento Conjugado](../docs/images/cfd_Lstar085_fig2_perfis_conjugado.png)

### Figura 3 — CFD 2 Viscoso 2D no Canal Regenerativo na Garganta & Auditoria Hidráulica ΔP nas 3 Peças
![Canal Regenerativo e Circuito Hidráulico](../docs/images/cfd_Lstar085_fig3_canal_regenerativo.png)
