# `LEARN.md` — Lições de Engenharia, CAD B-Rep, SLM e CFD 2D (`liquid_motor_l1`)

Este documento consolida todos os aprendizados técnicos, armadilhas numéricas e decisões de projeto descobertas durante o desenvolvimento completo do motor foguete líquido **N₂O / Etanol 70%** (`Lstar_085` + Injector Plate 7-Parafusos com Filme + Bloco Manifold `15b_v7`). O objetivo é evitar retrabalho em revisões futuras (`L2`, novas câmaras ou novos injetores) e servir como referência rápida de engenharia.

---

## 1. CAD Analítico B-Rep (OpenCASCADE / CadQuery) & Integração de Montagens

### 1.1 Nunca converta STL → STEP quando você tem geometria analítica
- **Armadilha:** Converter malhas trianguladas (`.stl` geradas por voxels/OpenVDB) para `.step` produz arquivos gigantes com dezenas de milhares de faces planas triangulares, impossíveis de editar ou cotar em CAD/CAM.
- **Solução adotada:** Construir a geometria diretamente em **B-Rep analítico NURBS/cilindros/planos** via CadQuery / OpenCASCADE (`build_7bolt_assembly.py` e `export_step.py`). O Injector Plate completo tem apenas **112 faces analíticas**, `697 KB`, `Valid = True`, `Solids = 1`, `Shells = 1`.

### 1.2 Extração 1:1 de perfis de mating direto do STEP do cliente
- **Problema:** A câmara `conjunto_motor_injetor_Lstar_085.step` possui um flange heptagonal escalopado (`7× M3` em BCD `Ø 30,0 mm`) e **5 rasgos regenerativos arqueados assimétricos** (`R = 11,721–12,321 mm`, com nervuras em `18°` e `90°`), que não eram um padrão angular trivial.
- **Lição:** Em vez de aproximar manualmente os ângulos, fatiar a face de acoplamento (`X = -11,00 mm`) com `BRepAlgoAPI_Section` / extração de *wires* no OpenCASCADE garante **casamento exato 1:1** entre os 5 canais passantes do Injector Plate e os canais da câmara, eliminando degraus hidráulicos e desalinhamentos.

### 1.3 Integração hidráulica com o Bloco Superior (`15b_v7`)
- **Descoberta crítica ao inspecionar o STEP `15b_v7`:** O bloco superior original tinha o piso do toro regenerativo fechado (`1,00 mm` de parede sólida) onde precisava alimentar o novo plenum anular Fuel+Film do Injector Plate.
- **Solução:** Deslocar o bloco `15b_v7` exatamente `6,00 mm` em `-X` (`X = -40,00 .. -17,00 mm`) para facear a entrada do Injector Plate e abrir **8 janelas arqueadas** (`R = 6,90..9,10 mm`, preservando 8 pontes estruturais sólidas) ligando o toro regenerativo ao plenum Fuel+Film — validado por booleano 3D com **`0,0000 mm³` de interferência** nos 3 pares (`Câmara×Plate`, `Plate×Bloco`, `Câmara×Bloco`).

---

## 2. Calibração de Orifícios, Filme Periférico & DfAM (SLM SS 316L)

### 2.1 Equilíbrio de áreas para `13,7%` de filme total sem perder imprimibilidade
- Para $\text{N}_2\text{O}$ / Etanol 70% operando em $O/F_{\text{núcleo}} = 3{,}20$, obter `~13,7%` da vazão **total** de propelente como filme periférico exige que o filme represente **`~40,1%` da área total do lado combustível** (pois $\dot{m}_{\text{comb+filme}} / \dot{m}_{\text{total}} \approx 34{,}3\%$).
- Configuração validada:
  - `4× N₂O Ø 1,05 mm` inclinados `+22°` ($A = 3{,}46\text{ mm}^2$)
  - `4× Fuel Ø 0,95 mm` inclinados `-22°` ($A = 2{,}84\text{ mm}^2$, ponto de impingimento `z = +3,24 mm`)
  - `8× Film Ø 0,55 mm` inclinados `+14°` ($A = 1{,}90\text{ mm}^2 \implies A_{\text{filme}} / (A_{\text{fuel}} + A_{\text{filme}}) = 40{,}14\% \implies \mathbf{13{,}77\%}$ da vazão total).
- **Regra DfAM para L-PBF / SLM SS 316L:** Manter todos os canais com inclinação `≤ 22°` em relação ao eixo de construção (`0,00%` de *overhang* `> 45°`) e diâmetro mínimo `≥ 0,55 mm` para evitar entupimento por sinterização de pó.

### 2.2 O dilema entre "furo imprimível em SLM" e "rigidez hidráulica ($\Delta P / P_c$) em motores pequenos"
- **Armadilha descoberta no CFD 2:** Em um motor de `41 N` (`m_total ≈ 26 g/s`), a vazão total do lado Etanol 70% (núcleo + filme) é apenas **`8,75 g/s`**. Nessa vazão baixa, os furos imprimíveis (`4× Ø 0,95 + 8× Ø 0,55 mm`, área somada `4,74 mm²`) produzem apenas **`40 mbar` (`0,26%` de $P_c$)** de perda de carga — excelente para o teste a frio com água `100 g/s` (`4,56 bar`), mas **muito baixo para estabilidade de combustão (*chugging*) em voo**, onde se busca $\Delta P \ge 20\%\,P_c \approx 3\text{ bar}$.
- **Solução prática:** Não reduzir o diâmetro dos furos na impressão SLM abaixo de `0,50 mm` (risco de entupimento). Em vez disso, inserir um **anel/placa orifício restritora usinada/trocável** na interface das 8 janelas do Bloco `15b_v7` ou fazer micro-usinagem/EDM pós-SLM.

---

## 3. Armadilhas Numéricas de CFD 2D Compressível (e as Correções Exatas)

Durante o desenvolvimento do solver FVM 2D axissimétrico em C++ (`HLLC + MUSCL van Leer + TVD RK2 + difusão radial implícita`), enfrentamos **6 armadilhas clássicas de CFD** — todas documentadas aqui para nunca mais se repetirem:

### 3.1 Sinal invertido no refinamento hiperbólico da malha radial
- **Bug encontrado:** A fórmula `1 - tanh(beta * (1 - s)) / tanh(beta)` agrupa as células no **eixo de simetria (`r = 0`)** em vez da parede (`r = R`)!
- **Correção exata:** Usar sempre:
  $$\eta(s) = \frac{\tanh(\beta \, s)}{\tanh(\beta)}, \qquad s \in [0, 1]$$
  Com $\beta = 1{,}65$ e `NR = 36`, a primeira célula junto à parede na garganta (`R_t = 2,632 mm`) fica em $\Delta r_{\text{parede}} \approx 32\,\mu\text{m}$, resolvendo diretamente a subcamada térmica.

### 3.2 Condição de corrida OpenMP nos fluxos de face `i`
- **Bug encontrado:** Paralelizar o loop das faces `i` sobre o índice axial `i` faz threads adjacentes escreverem simultaneamente em `Res[idx(i, j)]` e `Res[idx(i-1, j)]`.
- **Correção exata:** Paralelizar o loop de `iFace` sobre o índice **radial `j`** (`#pragma omp parallel for` em `j`, loop interno em `i`) e o loop de `jFace` sobre o índice **axial `i`** (`#pragma omp parallel for` em `i`, loop interno em `j`). Zero *data race*, zero *atomics*.

### 3.3 `NaN` na iteração 1 ao calcular `dt` antes de inicializar `W`
- **Bug encontrado:** Calcular `dtCell` com `W` não preenchido antes da primeira chamada a `computeInviscid(U)` gera `dt = 0` ou `NaN`.
- **Correção exata:** Invocar `computeInviscid(U, &inFlux)` uma vez antes do loop temporal.

### 3.4 Superaquecimento espúrio na saída por dissipação viscosa explícita desacoplada
- **Bug encontrado:** Adicionar um termo fonte explícito $\mu (\partial u / \partial r)^2$ fora da matriz implícita elevava a temperatura da parede supersônica para `> 3.600 K`.
- **Correção exata:** Conservar entalpia total exatamente dentro da etapa implícita radial convertendo a perda real de energia cinética da resolução tridiagonal de velocidade em calor:
  $$\Delta T_{\text{visc}} = \frac{\max\!\left(0,\; \frac{1}{2}(u^2 + v^2 - u_{\text{new}}^2 - v_{\text{new}}^2)\right)}{c_v}$$

### 3.5 Condição de contorno de entrada em câmaras de alta contração (`CR = 16:1`)
- **Bug encontrado:** Entrada por pressão total ($P_0$) fixa com *clamping* causava oscilações acústicas lentas (*sloshing*) e deriva na fração de filme.
- **Correção exata:** Entrada subsônica com **fluxo mássico prescrito por tubo de corrente** ($G_{\text{in}}(r)$ + extrapolação de pressão estática do interior), deixando a pressão de câmara $P_c$ se estabelecer naturalmente pelo estrangulamento sônico na garganta.

### 3.6 Tempo de residência do filme frio e desvio de massa por *operator splitting* (O maior aprendizado desta simulação!)
- **Sintoma observado:** Mesmo com o esquema FVM matematicamente conservativo (`sum(Res.rho) == m_in - m_ex` à precisão de máquina), a rodada inicial `com_filme` apresentava `m_in = 26,8 g/s` e `m_ex = 30,3 g/s` (`+13%` de excesso na saída) mesmo após 32.000 iterações!
- **Diagnóstico físico + numérico:**
  1. Inicializar o filme frio (`T = 510 K`, $\rho \approx 10\text{ kg/m}^3$, 5× mais denso que o núcleo quente!) com a mesma velocidade/Mach do núcleo (`u = M * a`) depositava **2,5× massa excessiva de filme** dentro do barril em $t = 0$.
  2. Uma fenda de entrada artificialmente larga (`eta >= 0,895`, `20%` da área) derrubava a velocidade do filme para `4,5 m/s`, levando `~100.000` iterações para drenar esse excesso!
  3. Usar `dtCell[i,j]` variável radialmente no passo invíscido enquanto `implicitRadialDiffusion` usava `dtCol[i]` criava um viés de *splitting* radial.
- **Correção definitiva (conservação `< 0,92%`!):**
  1. Inicializar toda a câmara subsônica com o **fluxo mássico exato** $G(i, j) = G_{\text{in}}(j)\cdot (R_{\text{in}} / R_w(i))^2$ desde a iteração `0`.
  2. Dimensionar a fenda periférica coerente com os furos reais `8× Ø 0,55 mm` (`eta >= 0,952`, espessura `~0,50 mm` na parede).
  3. Usar o **mesmo passo de tempo uniforme por coluna** `dtCol[i] = min_j(dt_ij)` tanto no RK2 invíscido quanto na difusão radial implícita.
  - **Resultado:** `SEM Filme`: `25,48 → 25,26 g/s` (**`Δ = 0,85%`**, $L_2 = 5{,}8 \times 10^{-4}$); `COM Filme`: `26,20 → 26,44 g/s` (**`Δ = 0,91%`**, $L_2 = 2{,}85 \times 10^{-4}$).

---

## 4. Fenômenos Físicos 2D & Lições Térmicas da Montagem `Lstar_085`

### 4.1 Curvatura da linha sônica na garganta ($R_{\text{curv}}/R_t \approx 0{,}55$)
- Modelos 1D assumem $M = 1{,}0$ plano na garganta. O CFD 2D mostra que, em `X = 33,28 mm`, o eixo central ainda está subsônico (**`M = 0,77`**) enquanto o escoamento próximo à parede já acelerou para **`M = 1,21`**, criando um gradiente centrífugo radial de pressão e deslocando o pico de cisalhamento $\tau_{w,\max}$ ligeiramente a jusante (`X = 33,8 mm`).

### 4.2 O salto `0,60 → 1,15 mm` no canal regenerativo da garganta é o principal gargalo térmico
- O CFD 2 viscoso (Chorin AC, `120 × 28`) confirma que o alargamento abrupto do canal exatamente na garganta (`X = 33,1 mm`) derruba a velocidade do fluido junto à parede quente em **`-64,3%`** em água (`2,75 → 0,98 m/s`) e **`-57,8%`** em EtOH 70% (`0,30 → 0,13 m/s`), colapsando o coeficiente convectivo frio $h_c$ exatamente onde o fluxo térmico quente $q''$ é máximo!
- **Para a próxima revisão da câmara (`L2`):** Manter a altura do canal regenerativo constante em `0,55–0,60 mm` (ou até estreitá-la ligeiramente na garganta!) para acelerar o refrigerante exatamente no pico térmico.

### 4.3 Diferença crítica entre Bancada (Água `100 g/s`) e Voo (Etanol 70% `8,75 g/s`)
- **Bancada com água (`100 g/s`, $h_{c,\text{garg}} = 10.319\text{ W/(m}^2\cdot\text{K)}$):** O filme de `13%` reduz o pico térmico em `-33,7%` e leva a temperatura estacionária da parede quente SS 316L de `1.038 K` para **`854 K`** (operação contínua com ampla margem estrutural `< 1.150 K`).
- **Voo com EtOH 70% (`8,75 g/s`, $h_{c,\text{garg}} = 311\text{ W/(m}^2\cdot\text{K)}$ — regime laminar!):**
  - **Sem filme:** `1.779 K` → **fusão imediata do SS 316L (`> 1.640 K`)**.
  - **Com filme `13%`:** **`1.465 K`** → evita fusão imediata e viabiliza queimas curtas transientes (`~3–5 s`), mas ainda excede o limite estrutural estacionário (`1.150 K`). Para voo estacionário contínuo com EtOH 70% nessa vazão, combinar **filme `16–18%`** + **remoção do degrau na garganta** (ou canal espiralado/estreitado para manter $Re > 3.500$ turbulento).

### 4.4 Verificação visual obrigatória de todos os artefatos
- **Lição de processo:** Sempre inspecionar visualmente todos os renders 3D, gráficos PNG e páginas do PDF renderizado antes de concluir. Nesta entrega, a inspeção visual pegou: (a) sobreposição de legenda com curvas nas Figuras 2 e 3, (b) corte de texto no título da Figura 1 e na borda de colunas da tabela da Página 1, e (c) uma imprecisão textual na Conclusão 1 sobre o regime estacionário em voo com EtOH 70% — todos corrigidos antes da publicação final.
