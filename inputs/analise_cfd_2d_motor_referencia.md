# Análise CFD 2D Axissimétrica — Câmara 316L + Injetor com Filme ($\text{N}_2\text{O}$ / Etanol 70%)

**Relatório em PDF (2 páginas A4 pronto para impressão/compartilhamento):** [Analise_CFD_2D_Motor_Injetor_Filme.pdf](file:///home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/f7d368c3-0610-414a-84b3-0886d1206b43/Analise_CFD_2D_Motor_Injetor_Filme.pdf) *(cópia em [Analise_CFD_2D_Motor_Injetor_Filme.pdf](file:///home/antigravity/Analise_CFD_2D_Motor_Injetor_Filme.pdf))*

---

## 1. Formulação do Solver CFD 2D

Foram executados **dois solvers de Volumes Finitos 2D escritos em C++ (`-O3`)** diretamente sobre o contorno B-rep exato extraído de [conjunto_motor_injetor_Lstar_085_-_Open_CASCADE_STEP_translator_7.8_3.1.step](file:///home/antigravity/upload/c182d0c2-8029-4d5d-9716-c2fac4fb1ed9/conjunto_motor_injetor_Lstar_085_-_Open_CASCADE_STEP_translator_7.8_3.1.step):

1. **CFD 1 — Escoamento Interno Compressível + Espécie do Filme (Câmara + Tubeira Rao, `X = -5,0` a `45,5 mm`):**
   - Equações de **Navier-Stokes 2D axissimétricas compressíveis** + transporte de espécie do filme ($\mathbf{U} = [\rho, \rho u, \rho v, \rho E, \rho Y_{\text{filme}}]^T$).
   - Fluxos invíscidos via **Riemann Solver HLLC** + reconstrução **MUSCL 2ª ordem** (limitador *van Leer*), integração **RK2 TVD** (`18.000 iterações`, *Local Time Stepping*).
   - Malha estruturada curvilínea *body-fitted* (`120 × 36 = 4.320` células) com refinamento hiperbólico junto à parede ($\Delta r_{\text{parede}} \approx 30\,\mu\text{m}$ na garganta) e modelo de turbulência *mixing-length* com amortecimento de *Van Driest* ($\text{Pr}_t = \text{Sc}_t = 0{,}85$).
   - Comparação direta entre **COM Filme (`13,7%`, injetor proposto)** e **SEM Filme (`0%`, baseline)** em $P_c \approx 15\text{ bar}$ ($\text{N}_2\text{O}$ + Etanol 70%).
2. **CFD 2 — Escoamento Viscoso 2D no Canal Regenerativo na Garganta (`X = 27,0` a `43,8 mm`):**
   - Equações de Navier-Stokes incompressíveis 2D (compressibilidade artificial de Chorin, malha curvilínea `120 × 28` entre a parede interna com canto vivo de 57° e a jaqueta externa) em contrafluxo (modo bancada água `100 g/s`).

---

## 2. Síntese Quantitativa dos Resultados CFD 2D

| Métrica CFD 2D Axissimétrica | **SEM Filme (0%)** | **COM Filme (13,7%)** | Interpretação Física |
| :--- | :---: | :---: | :--- |
| **Pressão de Câmara $P_c$ / Empuxo 2D (SL)** | `14,72 bar` / `37,4 N` | **`15,75 bar` / `41,2 N`** | Expansão supersônica livre sem separação na saída |
| **Mach na Saída (Eixo) / Linha Sônica** | `M = 2,84` | `M = 3,19` (eixo) | Linha sônica $M = 1,0$ **curva** ($R_{\text{curv}}/R_t = 0{,}60$) |
| **Temp. do Gás Junto à Parede na Garganta** | **`1.761 K`** | **`794 K`** | Redução de **`967 K`** na camada-limite térmica! |
| **Fração do Filme na Parede (Garganta / Saída)** | `0%` / `0%` | **`76,8%` / `70%`** | Barreira fria de EtOH 70% chega íntegra até a saída |
| **Pico de Fluxo Térmico 2D CFD ($q''_{\text{CFD}}$)** | **`5,39 MW/m²`** | **`2,90 MW/m²`** | Redução de **`-46%`** no pico e **`> -75%`** na câmara |
| **Cisalhamento Máximo na Parede ($\tau_{w,\max}$)** | — | **`~2.500 Pa`** (`X = 33,5 mm`) | Pico logo a jusante do ponto de estrangulamento |
| **CFD Canal Regenerativo (Canto Vivo 57°)** | — | `1,86 → 0,66 m/s` | **Queda de `-65%`** na velocidade junto à parede quente! |
| **Resíduo Final Relativo $L_2$ (18k iter.)** | `2,8 × 10⁻³` | `5,7 × 10⁻³` | Convergência monotônica estável |

---

## 3. Gráficos e Campos CFD 2D

````carousel
![Campos CFD 2D: Mach, Temperatura Espelhada (COM vs SEM filme), Fração do Filme e Pressão + Malha](/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/f7d368c3-0610-414a-84b3-0886d1206b43/cfd_fig1_campos_2d.png)
<!-- slide -->
![Perfis Quantitativos CFD 2D: Fluxo Térmico, Perfis Radiais na Garganta, Efeito Centrífugo 2D e Convergência](/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/f7d368c3-0610-414a-84b3-0886d1206b43/cfd_fig2_perfis_e_validacao.png)
<!-- slide -->
![CFD Viscoso 2D no Canal Regenerativo na Garganta (Canto Vivo 57°) e Manifold de Saída](/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/f7d368c3-0610-414a-84b3-0886d1206b43/cfd_fig3_canal_garganta.png)
````

---

## 4. Fenômenos 2D Capturados pelo CFD (invisíveis em modelos 1D)

1. **Curvatura da Linha Sônica e Gradiente Radial de Pressão na Garganta:** Por ter um raio de concordância bem fechado na garganta ($R_{\text{curv}} = 1{,}59\text{ mm}$, razão $R_{\text{curv}}/R_t = 0{,}60$), o escoamento acelera mais rápido junto à parede do que no eixo — em `X = 33,1 mm`, o Mach já é **`1,07` junto à parede** enquanto o eixo central ainda está subsônico em **`M = 0,77`** (Figura 2B), criando um forte gradiente centrífugo ($P_{\text{parede}} < P_{\text{eixo}}$, Figura 2C).
2. **Isolamento Térmico Efetivo pelo Filme Periférico:** Na comparação espelhada de temperatura (Figura 1, Painel 2), vê-se claramente o núcleo quente de `2.425 K` confinado ao centro enquanto a camada-limite fria de Etanol 70% (`794 K` junto à parede na garganta) acompanha toda a contração convergente e expansão supersônica sem descolar.
3. **Zona de Baixa Velocidade no Canto Vivo de 57° do Canal Regenerativo:** O CFD 2D do lado frio (Figura 3) confirma visualmente que o salto de altura `0,60 → 1,15 mm` na garganta derruba a velocidade junto à parede quente de `1,86 m/s` para **`0,66 m/s` (`-65%`)**, comprovando por que o resfriamento por filme no injetor é indispensável para proteger a peça já impressa.
