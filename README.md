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

## 4. Novas Simulações Multifísicas 2D Unificada, 3D + Pluma e Validação para Publicação

### 4.1. Simulação CFD 2D Multifísica Unificada (Todos os Canais + Combustão Reativa + Film Cooling + Pluma)
- **Solver C++ unificado:** [`cfd/cfd_2d_unified_all/cfd2d_unified_motor.cpp`](cfd/cfd_2d_unified_all/cfd2d_unified_motor.cpp) · **Relatório:** [`reports/simulacao_2d_unificada_completa.md`](reports/simulacao_2d_unificada_completa.md)
- Acopla em um único pipeline: canais regenerativos completos em 2D (`X = +44,2 → −17,0 mm`), 3 anéis do injetor (`N₂O +22°`, `Fuel −22°`, `Filme +14°`), combustão reativa 4-espécies (`Pc = 16,62 bar`, `F = 45,67 N`, `T_chama = 2403 K`, `Q_comb = 76,4 kW`), condução conjugada 2D SS 316L (`Tw_máx = 641 K` Água / `1308 K` EtOH, aquecimento `+11,3 K` / `+74,4 K`) e pluma supersônica em `1 atm` com **4 diamantes de Mach**.

![Simulação 2D Multifísica Unificada — Todos os Canais, Combustão, Filme e Pluma](docs/images/cfd2d_unificado_fig1_sistema_completo.png)

![Diagnóstico Quantitativo 2D — Combustão, Conjugado 2D, Pluma e Canais](docs/images/cfd2d_unificado_fig2_perfis_combustao_canais_pluma.png)

### 4.2. Visualização 3D Completa (Câmara → Bocal → Pluma com 4 Diamantes de Mach) — Sem ParaView
- **Solver pluma compressível:** [`cfd/cfd_3d_full_plume/cfd_plume_hllc.cpp`](cfd/cfd_3d_full_plume/cfd_plume_hllc.cpp) · **Renderizador OpenGL VTK:** [`cfd/cfd_3d_full_plume/render_3d_full_motor_plume.py`](cfd/cfd_3d_full_plume/render_3d_full_motor_plume.py)
- **Abrir sem ParaView:**
  - **Inspetor 3D interativo offline no navegador (estilo ParaView):** [`docs/visualizador_3d_sem_paraview.html`](docs/visualizador_3d_sem_paraview.html)
  - **Modelo 3D colorido em arquivo único `.glb` (Windows 3D Viewer / PowerPoint / Blender):** [`cfd/cfd_3d_full_plume/results/cfd3d_motor_pluma_colorido.glb`](cfd/cfd_3d_full_plume/results/cfd3d_motor_pluma_colorido.glb)
  - **Animação 360° OpenGL:** [`docs/images/cfd3d_turntable_360_motor_pluma.gif`](docs/images/cfd3d_turntable_360_motor_pluma.gif)
  - **Volume 3D ParaView:** [`cfd/cfd_3d_full_plume/results/cfd3d_full_motor_and_plume.vtm`](cfd/cfd_3d_full_plume/results/cfd3d_full_motor_and_plume.vtm)

![Render 3D Hero — Motor em Corte 270° e Pluma com 4 Diamantes de Mach](docs/images/cfd3d_hero_motor_pluma_3d.png)

| Prancha 4 Vistas 3D + Meridiano | Animação 360° OpenGL VTK |
| :---: | :---: |
| ![Prancha 3D](docs/images/cfd3d_fig3_motor_completo_e_pluma.png) | ![Turntable 360](docs/images/cfd3d_turntable_360_motor_pluma.gif) |

### 4.3. CFD 3D do Injetor (Plenum Fase `0°` vs. `+22,5°` + 16 Jatos) & Validação para Publicação Científica
- **CFD 3D Plenum + Spray:** [`cfd/cfd_3d_injector/`](cfd/cfd_3d_injector/) — rotação de `+22,5°` reduz desbalanceamento do plenum alimentado pelo orifício real `Ø1,0 mm` do bloco `15b_v7` de `16,0%` para **`4,3%` (`std 1,5%`)**, com coalescência azimutal do filme de `95,0%`.
- **Guia de Publicação, GCI em 3 Malhas (Celik et al., 2008) & Validação (Bartz 1957 / Arnold–Suslov / Rupe 1956):** [`reports/guia_publicacao_e_figuras_artigo.md`](reports/guia_publicacao_e_figuras_artigo.md) e [`cfd/publication_validation/`](cfd/publication_validation/).

| GCI 3 Malhas + Bartz + Filme + y⁺ | Plenum 3D + Critério de Rupe (O-F-O SLM) | Mapa Térmico L1→L2 + Pareto + Transiente | Metodologia Multifísica AIAA/ASME |
| :---: | :---: | :---: | :---: |
| ![Pub Fig 1](docs/images/pub_fig1_gci_e_validacao_bartz.png) | ![Pub Fig 2](docs/images/pub_fig2_impingement_rupe_3d_streamlines.png) | ![Pub Fig 3](docs/images/pub_fig3_mapa_parametrico_termico_L1_L2.png) | ![Pub Fig 4](docs/images/pub_fig4_esquema_sistema_e_condicoes_contorno.png) |

---

## 5. Galeria CFD 2D Clássica (Fase 1) & Recomendações SLM

| Campos 2D (Mach, Temp., Filme, Pressão/Malha) | Perfis & Acoplamento Conjugado SS 316L | Canal Regenerativo 2D & Auditoria ΔP |
| :---: | :---: | :---: |
| ![Fig 1](docs/images/cfd_Lstar085_fig1_campos_2d.png) | ![Fig 2](docs/images/cfd_Lstar085_fig2_perfis_conjugado.png) | ![Fig 3](docs/images/cfd_Lstar085_fig3_canal_regenerativo.png) |

1. **Impressão Metálica (L-PBF / SLM SS 316L):** Todos os furos (`Ø 1,05 mm` N₂O a `+22°`, `Ø 0,95 mm` Fuel a `-22°`, `Ø 0,55 mm` Film a `+14°`, rotacionados `+22,5°`) e os 5 rasgos passantes (`0,60 mm`) têm inclinação `≤ 22°` (`0,00%` de *overhang* `> 45°`).
2. **Bloco Real `15b_v7` sem modificação:** Os orifícios `1× Ø 1,0 mm` Ox (`~41% Pc`) e `1× Ø 1,0 mm` Fuel em `0°` (`~11% Pc`) já presentes no bloco impresso atuam como restritores naturais anti-*chugging*, dispensando placa restritora adicional.
3. **Testes em Bancada (Água `100 g/s`) vs. Voo (EtOH 70% `8,75 g/s`):** Bancada com água é 100% segura em regime permanente (`641–854 K`); em voo com EtOH 70%, o L1 suporta queimas pulsadas curtas (`~2–5 s`), enquanto o **L2** (`17,5%` filme + eliminação do degrau `0,60 → 1,15 mm` na garganta + Triplet O-F-O SLM) opera continuamente abaixo de `1150 K`.

