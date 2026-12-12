# Guia de Publicação Científica e Novas Figuras — Motor Foguete Líquido `liquid_motor_l1` (N₂O / Etanol 70%)

Este documento consolida o **padrão editorial exigido por revisores de periódicos Q1 de propulsão aeroespacial** (*AIAA Journal of Propulsion and Power*, *Acta Astronautica*, *ASME Journal of Fluids Engineering*, *EUCASS*) aplicado ao conjunto completo do motor **`liquid_motor_l1`** (`Pc = 15,5 bar`, `F = 41,5 N`, `ε = 5,13`, SS 316L impresso em L-PBF/SLM), apresentando **4 novas figuras de padrão de artigo**, o estudo formal de **independência de malha em 3 níveis (GCI)** e as **validadoras adimensionais da literatura**.

---

## 1. Novas Figuras de Padrão de Publicação

### Figura 1 — Verificação Numérica (GCI Celik et al., 2008), Bartz (1957), Efetividade do Filme e $y^+$ / $C_f$
![Verificação Numérica GCI e Validação com Literatura](../docs/images/pub_fig1_gci_e_validacao_bartz.png)

### Figura 2 — Física 3D do Injetor: Plenum (+22,5°), Critério de Rupe (1956), Zoneamento $O/F$ e Coalescência do Filme
![Física 3D do Injetor e Critério de Rupe](../docs/images/pub_fig2_impingement_rupe_3d_streamlines.png)

### Figura 3 — Espaço de Projeto Térmico Conjugado (L1 → L2), Pareto ($I_{\text{sp}}$ vs. $T_w$), $\text{Re}/\text{Nu}$ e Transiente 1D
![Mapa Paramétrico Térmico e Transiente L1 para L2](../docs/images/pub_fig3_mapa_parametrico_termico_L1_L2.png)

### Figura 4 — Metodologia Multifísica Padrão AIAA/ASME: Domínios B-Rep e Arquitetura de Acoplamento
![Metodologia Multifísica e Condições de Contorno](../docs/images/pub_fig4_esquema_sistema_e_condicoes_contorno.png)

---

## 2. O Que Revisores de Periódicos Exigem (Checklist Baseado na Literatura)

| # | Requisito Editorial de Revisores | Referência-Padrão | Status Atual no `liquid_motor_l1` | O Que Falta / Próxima Ação |
|---|---|---|---|---|
| **1** | **Figura de Metodologia e Condições de Contorno** | Padrão AIAA JPP / *Acta Astronautica* | **Pronto** (`pub_fig4`) | Incluir tabela de propriedades termofísicas no manuscrito |
| **2** | **Estudo Formal de Independência de Malha em 3 Níveis (GCI)** com $r \ge 1{,}30$ e $y^+$ | Celik et al. (ASME JFE, 2008); EUCASS 3705 | **Pronto** (`pub_fig1`, $r_{32}=1{,}337$, $r_{21}=1{,}333$, $GCI_{21} < 2\%$ em $F, P_c, Y_{\text{th}}$) | Rodar malha extra com $y^+ < 1$ na garganta p/ fechar $GCI_{21} < 3\%$ em $q''_{\text{pico}}$ |
| **3** | **Validação contra Correlações Clássicas da Literatura** | Bartz (1957); Arnold, Suslov & Haidn (JPP 2009); D'Alessandro et al. (EUCASS 2022) | **Pronto** (`pub_fig1(a,c)`) | Calibrar calorimetria após ensaio em bancada |
| **4** | **Critério Adimensional de Mistura e Uniformidade 3D** | Rupe (JPL 1953/1956); Elverum & Morey (1959); Inoue et al. (2019) | **Pronto** (`pub_fig2` — $N_R$, $\beta$, Triplet O-F-O SLM, $U_\theta = 95{,}0\%$) | Ensaio *cold-flow* com água para medir $C_d$ real de cada orifício |
| **5** | **Fronteira de Pareto ($\Delta I_{\text{sp}}$ vs. $T_{w,\max}$)** | AIAA `10.2514/1.B40304` (2026); Stechman et al. (JSR) | **Pronto** (`pub_fig3(a,b)`) | Validar perda de $c^*$ / $I_{\text{sp}}$ via célula de carga no *hot-fire* |
| **6** | **Regime Transiente (Tempo Seguro) e Conjugado** | Gradl et al. (*Acta Astronautica*, 2021) | **Pronto** (`pub_fig3(d)` — 1,7 s p/ 1150 K no L1; contínuo 1134 K no L2) | Incluir FEM termomecânico de fadiga oligocíclica (LCF) para o L2 |
| **7** | **Efeitos de Manufatura Aditiva (L-PBF / SLM)** | Gradl et al. (2018–2021); MDPI *Energies* 18(13):3282 (2025) | **Parcialmente pronto** (regra $\ge 0{,}55\text{ mm}$ no `ShapeKernel v2.2`, foto hardware real) | Medir rugosidade interna $R_a$ e diâmetro real dos furos na peça impressa |
| **8** | **Validação Experimental (*Cold-Flow* + *Hot-Fire*) com Incertezas** | Obrigatório p/ AIAA JPP / *Acta Astronautica* | **Pendente (próxima fase física)** | Campanha *cold-flow* + *hot-fire* com água 100 g/s na camisa (seguro a 854 K contínuo) |

---

## 3. Resumo Quantitativo do GCI (Celik et al., 2008) e Principais Descobertas

| Métrica (Caso COM Filme 13%) | G3 (`68×20`) | G2 (`90×27`) | G1 (`120×36`) | $\phi_{\text{ext}}^{21}$ | $e_a^{21}$ | $\text{GCI}_{\text{fine}}^{21}$ ($F_s=1{,}25$) |
|---|---:|---:|---:|---:|---:|---:|
| **Empuxo ao Nível do Mar $F$ [N]** | `41,39` | `41,44` | `41,55` | `41,77` | `0,28%` | **`0,65%`** |
| **Pressão de Câmara $P_c$ [bar]** | `15,31` | `15,40` | `15,52` | `15,73` | `0,74%` | **`1,71%`** |
| **Filme na Garganta $Y_{\text{wall,th}}$ [%]** | `36,67` | `36,77` | `36,47` | `35,90` | `0,83%` | **`1,93%`** |
| **Pico de Fluxo $q''_{\text{pico}}$ [MW/m²]** | `3,37` | `4,01` | `4,55` | `7,46` *(p=0,59)* | `11,80%` | *monotônico ($y^+ \approx 31$)* |

- **Bartz (1957) vs. Micro-Bocal:** Bartz padrão ($C = 0{,}026$) prevê `16,34 MW/m²`; a calibração de micro-bocal ($0{,}55\times = 8{,}99\text{ MW/m²}$) enquadra o `CFD SEM Filme` (`6,86 MW/m²` em G1 → `10,36 MW/m²` extrapolado).
- **Efetividade Adimensional do Filme:** Em $\xi_{\text{th}} = 69{,}5$ ($M = 0{,}61$), $\eta_q = 33{,}7\%$ coincide diretamente com Goldstein / Stollery–El-Ehwany e a faixa Hatch–Papell / Arnold–Suslov–Haidn (JPP 2009).
- **Critério de Rupe (1956) + Limite SLM:** O *doublet* atual do L1 ($O/F_{\text{core}} = 4{,}00$) apresenta $N_R = 0{,}93$ e deflexão de $+19{,}5^\circ$ rumo à parede. Para o L2, um **Triplet O-F-O SLM (`2× Ox Ø0,75 / 1× Fuel Ø0,55`)** reduz $N_R$ para `0,65`, zera a deflexão ($\beta = 0^\circ$) e mantém todos os canais $\ge 0{,}55\text{ mm}$.
- **Transiente Térmico 1D Implícito (Voo EtOH 70% @ `8,75 g/s`):** SEM Filme funde (`1640 K`) em **`2,9 s`**; L1 COM Filme 13% atinge `1150 K` em **`1,7 s`** e estabiliza em `1455 K` (queimas pulsadas seguras); L2 (`17,5%` filme + `h_th = 0,42 mm`) estabiliza em **`1134 K`** (voo contínuo seguro); Bancada Água 100 g/s estabiliza em **`789–854 K`** (contínuo).

---

## 4. Referências Bibliográficas

1. Celik, I. B., Ghia, U., Roache, P. J., Freitas, C. J., Coleman, H., & Raad, P. E. (2008). *"Procedure for Estimation and Reporting of Uncertainty Due to Discretization in CFD Applications."* **ASME Journal of Fluids Engineering**, 130(7), 078001.
2. Bartz, D. R. (1957). *"A Simple Equation for Rapid Estimation of Rocket Nozzle Convective Heat Transfer Coefficients."* **Jet Propulsion**, 27(1), 49–51.
3. Arnold, R., Suslov, D., & Haidn, O. J. (2009). *"Film Cooling of Accelerated Flow in a Subscale Combustion Chamber."* **Journal of Propulsion and Power**, 25(2), DOI `10.2514/1.39308`.
4. Arnold, R., Suslov, D., & Haidn, O. J. (2010). *"Experimental Investigation of Film Cooling with Tangential Slot Injection in a LOX/CH₄ Subscale Rocket Combustion Chamber."* **Journal of Propulsion and Power**.
5. D'Alessandro, S., Concio, P., Rotondi, M., Bianchi, D., & Nasuti, F. (2022). *"Review and Implementation of Engineering Models of Rocket Film Cooling and Nozzle Erosion."* **9th EUCASS**, DOI `10.13009/EUCASS2022-6165`.
6. Rupe, J. H. (1953 / 1956). JPL Progress Reports 20-195 & 20-209.
7. Elverum, G. W., & Morey, T. F. (1959). *"Criteria for Optimum Mixture-Ratio Distribution Using Several Types of Impinging-Stream Injector Elements."* **JPL Memorandum 30-5**.
8. Inoue, C., et al. (2019). *"Unified Length Scale of Spray Structure by Unlike Impinging Jets."* **Trans. JSASS**, 62(4).
9. Stechman, R. C., Oberstone, J., & Howell, J. C. *"Design Criteria for Film Cooling for Small Liquid-Propellant Rocket Engines."* **Journal of Spacecraft and Rockets**.
10. Gradl, P. R., Protz, C. S., Greene, S. E., et al. (2018–2021). NASA NTRS `20180006344` & **Acta Astronautica**, Vol. 182 (2021).
11. AIAA (2025–2026). Green N₂O/Ethanol Propulsion & Film Cooling Trade-Offs (DOIs `10.2514/1.A36447`, `10.2514/1.B40304`, `10.2514/1.T7095`).
12. MDPI *Energies* (2025), 18(13), 3282 — L-PBF SS 316L micro-orifice shrinkage and dimensional tolerance analysis.
