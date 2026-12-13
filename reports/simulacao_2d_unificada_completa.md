# Simulação CFD 2D Multifísica Unificada — Todos os Canais, Combustão Reativa, Film Cooling e Pluma Supersônica (`liquid_motor_l1`)

Esta simulação (`cfd/cfd_2d_unified_all/cfd2d_unified_motor.cpp`) acopla em um único solver 2D:
1. **Todos os canais em 2D** (canal regenerativo completo em contrafluxo `X = +44,2 → −17,0 mm` incluindo o degrau `0,60 → 1,15 mm` na garganta e slots pass-through na placa + 3 anéis de injeção `N₂O +22°`, `Fuel −22°`, `Film +14°`);
2. **Combustão reativa 2D (4 espécies)** com injeção separada de reagentes frios e liberação de calor finita (*Eddy-Dissipation / Arrhenius*);
3. **Film Cooling (`13,7%` EtOH 70%)** protegendo toda a parede quente até a saída do bocal;
4. **Condução conjugada 2D (radial + axial)** na parede sólida SS 316L para Bancada Água (`100 g/s`) e Voo EtOH (`8,75 g/s`);
5. **Pluma supersônica 2D acoplada (`X = 45,7 → 135 mm`, `1 atm`)** com **4 diamantes de Mach** e pós-queima na camada cisalhante.

![Panorama Completo 2D](../docs/images/cfd2d_unificado_fig1_sistema_completo.png)

![Diagnóstico Quantitativo 2D](../docs/images/cfd2d_unificado_fig2_perfis_combustao_canais_pluma.png)

## Resumo Quantitativo

| Domínio / Grandeza | Resultado Simulação 2D Unificada |
|---|---|
| **Combustão Reativa 2D** | `Pc = 16,62 bar` · `F = 45,67 N` · `T_chama = 2403 K` · `Q_comb = 76,4 kW` · `BurnEff = 76,2%` |
| **Regenerativo + Parede 2D (Água `100 g/s`)** | `Tw_máx = 641 K` · `T_cool = 300,0 → 311,3 K (+11,3 K)` · `h_c,th = 11.462 W/m²K` |
| **Regenerativo + Parede 2D (Voo EtOH `8,75 g/s`)** | `Tw_máx = 1308 K` · `T_cool = 305,0 → 379,4 K (+74,4 K)` · `h_c,th = 663 W/m²K` |
| **Pluma Supersônica 2D (`1 atm`)** | **4 Diamantes de Mach** (`57 / 79 / 101 / 121 mm`) · `M_máx = 3,47` · `T_pós-choque = 1461 K` |
