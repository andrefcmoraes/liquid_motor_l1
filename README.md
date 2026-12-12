# `liquid_motor_l1` — Motor Foguete Bipropelente N₂O / Etanol 70% (`41 N`, `15,5 bar`)

Projeto completo de engenharia mecânica (CAD B-Rep paramétrico em OpenCASCADE / STEP AP214), manufatura aditiva metálica (SLM SS 316L), simulação **CFD 2D compressível + transporte de filme**, **CFD 2D viscoso incompressível no canal regenerativo**, **acoplamento térmico conjugado da parede de inox 316L** e **auditoria hidráulica completa** da montagem integrada de 3 peças:

1. **Câmara Regenerativa `Lstar_085`** (`X = -11,00` a `+45,67 mm`, `Ø 21,04 → Ø 5,26 → Ø 11,92 mm`, `ε = 5,13`, 5 canais regenerativos com salto geométrico `0,60 → 1,15 mm` na garganta).
2. **Injector Plate 7-Parafusos com Canais Regenerativos Passantes & Film Cooling (`13,7%`)** (`X = -17,00` a `-11,00 mm`, `25,4 g` em SS 316L, flange heptagonal `7× M3` e 5 rasgos passantes extraídos 1:1 dos *wires* B-Rep da câmara, `4× N₂O Ø 1,05 mm (+22°)`, `4× Fuel Ø 0,95 mm (-22°)` com impingimento em `z = +3,24 mm` e `8× Film Ø 0,55 mm (+14°)`).
3. **Bloco Manifold Superior `15b_v7` Modificado** (`X = -40,00` a `-17,00 mm`, `34,3 g`, deslocado faceado ao novo Injector Plate e com **8 janelas arqueadas `R = 6,90–9,10 mm`** abertas no piso do toro regenerativo para alimentar continuamente o plenum anular Fuel+Film com **`0,0000 mm³` de interferência** nos 3 pares de peças).

![Montagem Completa 3 Peças](docs/images/Montagem_7Bolt_Lstar085_InjetorFilme.png)

---

## 1. Resumo Executivo dos Resultados CFD 2D & Térmicos

| Parâmetro (Montagem Integrada `Lstar_085` + Plate 7-Parafusos + Bloco `15b_v7`) | SEM Filme (`0%`) | COM Filme (`13,0%`) | Ganho / Observação |
| :--- | :---: | :---: | :--- |
| **Pressão de Câmara $P_c$ / Empuxo 2D (Nível do Mar)** | `15,54 bar` / `41,39 N` | **`15,52 bar` / `41,55 N`** | Mesma $P_c$; expansão livre ($M_{\text{saída}} = 3{,}63$) |
| **Conservação Global de Massa (CFD 1, 45k iter.)** | `25,48 → 25,26 g/s` (`0,85%`) | **`26,20 → 26,44 g/s` (`0,91%`)** | Balanço `< 1%`; $L_2 = 2{,}85 \times 10^{-4}$ |
| **Pico de Fluxo Térmico $q''_{\text{pico}}$ / Média Barril** | `6,86` / `1,88 MW/m²` | **`4,55` / `0,57 MW/m²`** | **`−33,7%`** na garganta · **`−69,4%`** no barril |
| **Fração Mássica de Filme na Parede (Garganta / Saída)** | `0,0%` / `0,0%` | **`36,5%` / `32,2%`** | Filme aderido até `X = 45,67 mm` |
| **Parede Quente SS 316L — Bancada Água (`100 g/s`)** | `1.038 K` *(parede fria `680 K`)* | **`854 K`** *(parede fria `581 K`)* | **100% seguro estacionário (`< 1.150 K`)** |
| **Parede Quente SS 316L — Voo EtOH 70% (`8,75 g/s`)** | **`1.779 K` (Fusão `> 1.640 K`)** | **`1.465 K` (`< 1.640 K`)** | Viabiliza queimas curtas; ver [`LEARN.md`](LEARN.md) |
| **CFD 2 Velocidade na Parede Quente da Garganta** | — | **Água `−64,3%` \| EtOH `−57,8%`** | Efeito do salto `0,60 → 1,15 mm` em `X = 33,1 mm` |
| **Perda de Carga $\Delta P$ Total do Circuito (3 Peças)** | — | **Água `5,06 bar` \| EtOH `0,050 bar`** | Plate passante adiciona só `8,2 mbar` (Água) / `0,50 mbar` (EtOH) |

> **Relatórios completos:**
> - PDF A4 (2 páginas) — Montagem Integrada: [`reports/Analise_CFD_2D_Montagem_Lstar085_InjetorFilme.pdf`](reports/Analise_CFD_2D_Montagem_Lstar085_InjetorFilme.pdf)
> - Markdown Técnico — Montagem Integrada: [`reports/analise_cfd_2d_montagem_lstar085.md`](reports/analise_cfd_2d_montagem_lstar085.md)
> - PDF A4 (2 páginas) — Versão Anterior 6-Parafusos (Câmara Draco): [`reports/Analise_CFD_2D_Draco_Injetor_Filme.pdf`](reports/Analise_CFD_2D_Draco_Injetor_Filme.pdf)
> - Diário de Engenharia & Lições Aprendidas: [`LEARN.md`](LEARN.md)

---

## 2. Estrutura do Repositório

```text
liquid_motor_l1/
├── README.md                                  # Este guia + instruções passo a passo
├── LEARN.md                                   # Lições técnicas de CAD B-Rep, SLM, CFD 2D e Hidráulica
├── shapekernel/                               # Projeto C#/.NET completo (compila standalone com dotnet build!)
│   ├── PicoGK.Aero/                           # Wrapper Aero + QEM + Materiais L-PBF + Renderer
│   ├── ShapeKernel/                           # Biblioteca geométrica (inclui Propulsion/FilmCoolingInjectorPlate.cs)
│   └── ShapeKernel.FilmCoolingInjector/       # Executável voxel/SDF (Program.cs + .csproj)
├── inputs/                                    # Entradas originais (croquis D1_1/D1_2, STEPs originais, ref CFD)
│   ├── sketches/                              # D1_1.jpg (vista superior), D1_2.jpg (vista em corte)
│   ├── step/                                  # conjunto_motor_injetor_Lstar_085.step, motor_liquido_block_15b_v7.step
│   └── analise_cfd_2d_motor_referencia.md
├── cad/
│   ├── assembly_7bolt_Lstar085/               # PRINCIPAL — Montagem integrada 3 peças (.step, .stl, scripts CadQuery)
│   │   ├── build_7bolt_assembly.py            # Reconstrói os 3 sólidos B-Rep + verifica 0,0000 mm³ interferência
│   │   ├── render_7bolt_assembly.py           # Gera o painel estúdio de 4 vistas
│   │   ├── Montagem_Completa_Camara_InjetorFilme_Bloco15b.step
│   │   ├── InjectorPlate_7Bolt_Regen_FilmCooling.step
│   │   ├── ManifoldBlock_15b_v7_OpenedFuelFeed.step
│   │   └── stl/                               # Malhas STL de alta resolução (3 sólidos + 3 volumes de fluido)
│   └── injector_6bolt_draco/                  # Fase 1 — Injector Plate 6× M4 (STEP + Blueprint + Scripts)
├── cfd/
│   ├── assembly_Lstar085/                     # PRINCIPAL — CFD 1 + CFD 2 + Acoplamento SS 316L da montagem integrada
│   │   ├── extract_brep_contours.py           # Extrai brep_hot_contour.csv e brep_regen_channel.csv do STEP real
│   │   ├── cfd1_hotgas_Lstar085.cpp           # Solver C++ FVM 2D compressível + espécie filme (HLLC + MUSCL + RK2)
│   │   ├── cfd2_regen_circuit.cpp             # Solver C++ FVM 2D viscoso Chorin AC + auditoria ΔP 3 peças
│   │   ├── plot_cfd_Lstar085_pdf.py           # Gera acoplamento conjugado, 3 figuras PNG e PDF A4 de 2 páginas
│   │   └── results/                           # Todos os CSVs de campo/parede/convergência e JSONs de resumo
│   └── draco_6bolt/                           # CFD 2D da fase anterior (Câmara Draco 6-parafusos)
│       ├── cfd_2d_axisym.cpp                  # Solver C++ FVM 2D compressível da Câmara Draco
│       ├── plot_cfd_and_pdf.py
│       └── results/
├── reports/                                   # Relatórios PDF A4 e Markdown
└── docs/                                      # studio_render.py + renders 3D, blueprints 2D e figuras CFD
```

### Acesso Rápido aos Códigos-Fonte Principais
- **C++ CFD 2D (Montagem Integrada `Lstar_085`):** [`cfd/assembly_Lstar085/cfd1_hotgas_Lstar085.cpp`](cfd/assembly_Lstar085/cfd1_hotgas_Lstar085.cpp) (escoamento quente compressível + filme) e [`cfd/assembly_Lstar085/cfd2_regen_circuit.cpp`](cfd/assembly_Lstar085/cfd2_regen_circuit.cpp) (canal regenerativo viscoso 2D + circuito 3 peças)
- **C++ CFD 2D (Fase 1 — Câmara Draco):** [`cfd/draco_6bolt/cfd_2d_axisym.cpp`](cfd/draco_6bolt/cfd_2d_axisym.cpp)
- **C# ShapeKernel (Injetor Voxel/SDF + Biblioteca Completa):** [`shapekernel/ShapeKernel/Propulsion/FilmCoolingInjectorPlate.cs`](shapekernel/ShapeKernel/Propulsion/FilmCoolingInjectorPlate.cs) e [`shapekernel/ShapeKernel.FilmCoolingInjector/Program.cs`](shapekernel/ShapeKernel.FilmCoolingInjector/Program.cs)

---

## 3. Instruções Passo a Passo para Reproduzir Tudo

### Pré-requisitos (Ubuntu 22.04 / 24.04 ou Linux/WSL2)

```bash
# Compilador C++17 com OpenMP
sudo apt-get update && sudo apt-get install -y g++ python3 python3-pip

# Bibliotecas Python (CAD B-Rep OpenCASCADE + Pós-processamento CFD/PDF)
pip install cadquery numpy matplotlib pillow

# Opcional: .NET 9/10 SDK para compilar/executar o projeto C# ShapeKernel
dotnet build shapekernel/ShapeKernel.FilmCoolingInjector/ShapeKernel.FilmCoolingInjector.csproj
```

### Passo 1 — Reconstruir a Montagem B-Rep 3D (STEP AP214 + STLs)

Extrai automaticamente o flange heptagonal `7× M3` e os 5 rasgos regenerativos de `inputs/step/conjunto_motor_injetor_Lstar_085.step`, modela o Injector Plate, abre as 8 janelas arqueadas no Bloco `15b_v7`, valida `0,0000 mm³` de interferência nos 3 pares e exporta os arquivos `.step` e `.stl`:

```bash
python3 cad/assembly_7bolt_Lstar085/build_7bolt_assembly.py
```

### Passo 2 — Extrair os Contornos B-Rep Exatos para o CFD

Fatia `inputs/step/conjunto_motor_injetor_Lstar_085.step` no plano meridiano `0°` (centro de um canal regenerativo) e gera `brep_hot_contour.csv` e `brep_regen_channel.csv` dentro de `cfd/assembly_Lstar085/results/`:

```bash
python3 cfd/assembly_Lstar085/extract_brep_contours.py
```

### Passo 3 — Compilar e Executar os Dois Solvers CFD 2D em C++

```bash
cd cfd/assembly_Lstar085

# 1. CFD 2 — Canal regenerativo viscoso 2D na garganta + auditoria hidráulica 3 peças (~5 s)
g++ -O3 -march=native -std=c++17 cfd2_regen_circuit.cpp -o cfd2_regen_circuit
./cfd2_regen_circuit results

# 2. CFD 1 — Escoamento interno compressível + espécie filme (120×36, 45.000 iter., ~2-3 min em 2 cores)
g++ -O3 -march=native -fopenmp -std=c++17 cfd1_hotgas_Lstar085.cpp -o cfd1_hotgas_Lstar085
./cfd1_hotgas_Lstar085 results
```

### Passo 4 — Gerar o Acoplamento Térmico Conjugado, as 3 Figuras e o PDF A4

```bash
python3 cfd/assembly_Lstar085/plot_cfd_Lstar085_pdf.py
```

As 3 figuras são gravadas em `docs/images/` e o relatório de 2 páginas A4 em `reports/Analise_CFD_2D_Montagem_Lstar085_InjetorFilme.pdf`.

---

## 4. Galeria de Resultados CFD 2D

| Campos 2D (Mach, Temp., Filme, Pressão/Malha) | Perfis & Acoplamento Conjugado SS 316L | Canal Regenerativo 2D & Auditoria ΔP |
| :---: | :---: | :---: |
| ![Fig 1](docs/images/cfd_Lstar085_fig1_campos_2d.png) | ![Fig 2](docs/images/cfd_Lstar085_fig2_perfis_conjugado.png) | ![Fig 3](docs/images/cfd_Lstar085_fig3_canal_regenerativo.png) |

---

## 5. Recomendações Práticas de Fabricação (SLM SS 316L) & Bancada

1. **Impressão Metálica (L-PBF / SLM SS 316L):** Todos os furos (`Ø 1,05 mm` N₂O a `+22°`, `Ø 0,95 mm` Fuel a `-22°`, `Ø 0,55 mm` Film a `+14°`) e os 5 rasgos passantes (`0,60 mm`) têm inclinação `≤ 22°` em relação à vertical (`0,00%` de *overhang* `> 45°`), dispensando suportes internos e facilitando a despovoração com ar comprimido/ultrassom.
2. **Testes em Bancada (Água `100 g/s` no canal regenerativo):** Totalmente seguro em regime permanente com filme (`T_w,hot = 854 K`, $\Delta P_{\text{circuito}} = 5{,}06\text{ bar}$).
3. **Testes Quentes em Modo Voo (Etanol 70% `8,75 g/s`):**
   - **Rigidez hidráulica anti-*chugging*:** Os furos imprimíveis geram $\Delta P \approx 40\text{ mbar}$ (`< 1% Pc`) a `8,75 g/s`. Instalar uma placa/anel restritor removível a montante das 8 janelas do Bloco `15b_v7` (ou micro-usinar os furos após SLM) para atingir $\Delta P \ge 20\%\,P_c \approx 3\text{ bar}$.
   - **Duração de queima:** Com `13%` de filme, a parede estacionária em voo (`1.465 K`) fica abaixo da fusão (`1.640 K`), permitindo queimas curtas transientes (`~3–5 s`). Para operação contínua em voo, elevar o filme para `16–18%` ou corrigir o salto `0,60 → 1,15 mm` na garganta da câmara.
