# Especificação Técnica para Implementação Web — Módulo Geomecânico 1D (Janela Operacional de Tampão / CSB)

**Versão do Contrato (`schema_version`):** `1.0.0`  
**Código de Referência (Python — Headless):** [`modules/geomecanica_ppfg/janela_tampao.py`](../modules/geomecanica_ppfg/janela_tampao.py)  
**Fundamentos Físicos:** [`docs/FUNDAMENTOS_FISICOS.md`](./FUNDAMENTOS_FISICOS.md)  
**Casos de Validação (Golden Tests):** [`tests/golden/`](../tests/golden/) e [`tests/test_janela_tampao_handoff.py`](../tests/test_janela_tampao_handoff.py)

---

## 1. Objetivo e Escopo da Entrega

Este documento especifica **todas as regras de negócio, equações determinísticas, constantes, tratamentos de borda e o contrato JSON de entrada/saída** necessários para o time de engenharia portar o módulo geomecânico de **geração da janela operacional para posicionamento de tampões (CSB)** para o software web (seja em TypeScript/Node, Java, C#, Go ou via API Python).

### Premissa Fundamental de Arquitetura: 3 Níveis Progressivos de Dados
O módulo foi projetado para **não depender de perfis digitais `.las` ou `.dlis`**. Ele opera em 3 níveis progressivos mantendo **exatamente o mesmo contrato de saída**:

| Nível (`data_tier_used`) | Dados necessários | Quando usar no software web |
| :--- | :--- | :--- |
| **`level_1_tabular`** | Trajetória (`MD/TVD` ou `MD/Inc/Azi`) + Tabela Geológica (`Top_MD`, `Base_MD`, litologia, selo, zona de fluxo) + Datum (`onshore`/`offshore`, `air_gap_m`, `water_depth_m`) | **Padrão imediato (v1)** quando o projeto possui apenas planilhas de poço e nenhum perfil digital. |
| **`level_2_pdf_hybrid`** | Nível 1 **+** pontos transcritos de relatórios/PDFs estáticos (`pore_pressure_points`, `integrity_tests` [`FIT`/`LOT`/`XLOT`] e/ou pressão de reservatório) | **Padrão recomendado (v1)** quando o engenheiro alimenta evidências de PDFs via formulário web. |
| **`level_3_digital_logs`** | Nível 1/2 **+** curvas digitais contínuas (`RHOB`, `DTC`/`RES`, `GR`) vindas de `.las`/`.dlis` | **Opcional / Fase futura** — ativa o pipeline completo de `NCT` + `Eaton` sem alterar o contrato de saída nem o frontend. |

---

## 2. Constantes Físicas Obrigatórias

Todas as implementações devem usar exatamente estas constantes para garantir aderência numérica aos *Golden Tests*:

| Constante | Valor exato | Unidade / Descrição |
| :--- | :--- | :--- |
| `PSI_PER_PPG_M` | `0.1704` | Fator hidrostático $\text{psi} / (\text{ppg} \cdot \text{m})$ |
| `PPG_PER_GCC` | `8.345404` | Conversão $\text{g/cm}^3 \to \text{ppg}$ |
| `FT_PER_M` | `3.28084` | Conversão $\text{m} \to \text{ft}$ |
| `DEFAULT_SEAWATER_GCC` | `1.025` | Densidade padrão de água do mar / formação offshore ($\text{g/cm}^3$) |
| `DEFAULT_FRESHWATER_GCC` | `1.000` | Densidade padrão de água de formação onshore ($\text{g/cm}^3$) |
| `DEFAULT_AMOCO_BASE_PPG` | `16.3` | Base da relação de compactação da Amoco ($\text{ppg}$) |
| `DEFAULT_AMOCO_SCALE_FT` | `3125.0` | Escala de profundidade da Amoco ($\text{ft}$) |
| `DEFAULT_AMOCO_EXPONENT` | `0.6` | Expoente da Amoco |
| `DEFAULT_POISSON_RATIO` | `0.33` | Poisson padrão quando não há correspondência litológica |
| `DEFAULT_ROCK_DENSITY_GCC` | `2.30` | Densidade padrão de rocha ($\text{g/cm}^3$) quando não há correspondência litológica |

### Tabelas Determinísticas por Família Litológica (busca case-insensitive por substring, nesta ordem de prioridade)

**Densidade típica de rocha (`g/cm³` — usada nos Níveis 1 e 2 sem curva `RHOB`):**

| Ordem | Tokens (substring em minúsculas) | Densidade (`g/cm³`) |
| :---: | :--- | :---: |
| 1 | `anid`, `and`, `anhyd` | `2.90` |
| 2 | `dolo` | `2.65` |
| 3 | `lime`, `carb`, `cal`, `clu`, `lst`, `calc` | `2.55` |
| 4 | `marl`, `mrg`, `mar`, `marga` | `2.40` |
| 5 | `shale`, `clay`, `flh`, `agt`, `mud`, `argil`, `folh` | `2.35` |
| 6 | `sand`, `arn`, `slt`, `silt`, `aren`, `slx`, `reserv` | `2.20` |
| 7 | `salt`, `halite`, `sal`, `evap` | `2.16` |
| — | *(fallback)* | `2.30` |

**Coeficiente de Poisson típico (`ν` — usado no modelo `litologia_poisson`):**

| Ordem | Tokens (substring em minúsculas) | Poisson (`ν`) | $K = \frac{\nu}{1-\nu}$ |
| :---: | :--- | :---: | :---: |
| 1 | `salt`, `halite`, `sal`, `evap`, `and`, `anid` | `0.40` | `0.6667` |
| 2 | `shale`, `clay`, `flh`, `agt`, `mud`, `argil`, `folh` | `0.35` | `0.5385` |
| 3 | `marl`, `mrg`, `mar`, `marga` | `0.33` | `0.4925` |
| 4 | `lime`, `dolo`, `carb`, `cal`, `clu`, `lst`, `calc` | `0.30` | `0.4286` |
| 5 | `sand`, `arn`, `slt`, `silt`, `aren`, `slx`, `reserv` | `0.25` | `0.3333` |
| — | *(fallback)* | `0.33` | `0.4925` |

> **Atenção na precedência:** para nomes compostos como `"Shale/Marls/Sand"`, o match segue estritamente a ordem da tabela acima (`marl` ganha de `shale` na tabela de densidade → `2.40 g/cm³`; `shale` ganha de `marl` na tabela de Poisson → `0.35`). Manter a ordem exata da lista garante reprodutibilidade 100% com o código de referência.

---

## 3. Contrato JSON de Entrada (`WellGeomechanicsRequest`)

```json
{
  "schema_version": "1.0.0",
  "mode": "auto",
  "well": {
    "well_name": "7-BAN-1-SPS",
    "environment": "offshore",
    "depth_reference": "RKB",
    "depth_axis": "MD",
    "air_gap_m": 25.0,
    "water_depth_m": 236.0,
    "fluid_density_gcc": 1.025
  },
  "trajectory": [
    { "md_m": 261.0, "tvd_m": 261.0, "inclination_deg": 0.0, "azimuth_deg": 0.0, "dls_deg_30m": 0.0 }
  ],
  "lithology": [
    {
      "top_md_m": 261.0,
      "base_md_m": 913.0,
      "lithology": "Mudstone/Shale",
      "is_seal": true,
      "is_flow_zone": false,
      "density_gcc_override": null,
      "poisson_override": null
    }
  ],
  "flow_zones": [],
  "pore_pressure_points": [
    { "depth_m": 1800.0, "depth_axis": "TVD", "value": 9.1, "unit": "ppg", "source": "Relatório MDT" }
  ],
  "integrity_tests": [
    {
      "well_id": "7-BAN-1-SPS",
      "test_id": "FIT-2013-03-27",
      "test_type": "FIT",
      "md_m": 686.0,
      "tvd_m": 685.99,
      "emw_ppg": 10.53,
      "source": "Relatório FIT"
    }
  ],
  "digital_logs": [],
  "geomechanics_params": {
    "grid_step_m": 2.0,
    "overburden_top_model": "amoco",
    "shallow_density_gcc": null,
    "fracture_model": "litologia_poisson",
    "poisson_ratio": 0.33,
    "stress_ratio_k": 0.50,
    "calibrate_k_from_lots": true
  },
  "plug_criteria": {
    "influx_density_ppg": 1.6,
    "reservoir_md_m": null,
    "reservoir_tvd_m": null,
    "reservoir_pp_ppg_override": null,
    "safety_margin_ppg": 0.5,
    "min_safety_factor": null,
    "min_window_thickness_md_m": 30.0,
    "max_gap_md_m": null,
    "require_above_reservoir": true,
    "require_above_all_flow_zones": false,
    "use_multi_zone_envelope": true,
    "apply_lithology_seal_filter": true,
    "apply_dls_filter": true,
    "max_dls_deg_30m": 3.0
  }
}
```

### Regras de Resolução Automática do Nível (`mode == "auto"`)
1. Se `digital_logs` não estiver vazio → `level_3_digital_logs`.
2. Caso contrário, se houver qualquer evidência de relatório (`pore_pressure_points` não vazio **ou** `integrity_tests` não vazio **ou** `plug_criteria.reservoir_pp_ppg_override != null` **ou** qualquer item em `flow_zones` com `pore_pressure_ppg_override != null`) → `level_2_pdf_hybrid`.
3. Caso contrário → `level_1_tabular`.

---

## 4. Algoritmo Determinístico Passo a Passo (Níveis 1 e 2)

Esta é a sequência exata que o backend web deve implementar para portar o código de referência:

### Passo 1 — Trajetória Direcional (MCM)
- Ordenar `trajectory` por `md_m` crescente e remover duplicatas de `md_m`.
- Se `tvd_m` ou `dls_deg_30m` estiverem ausentes em alguma estação, calcular pelo **Método da Mínima Curvatura (MCM)**:
  - $\Delta\text{MD}_k = \text{MD}_k - \text{MD}_{k-1}$
  - $\cos\beta_k = \cos I_{k-1}\cos I_k + \sin I_{k-1}\sin I_k \cos(A_k - A_{k-1})$, com $\beta_k = \arccos(\text{clip}(\cos\beta_k, -1, 1))$
  - $\text{DLS}_k = \text{deg}(\beta_k) \cdot \frac{30}{\Delta\text{MD}_k}$ (para $\Delta\text{MD}_k > 0$, senão `0`)
  - $RF_k = \frac{\tan(\beta_k / 2)}{\beta_k / 2}$ se $\beta_k \neq 0$, senão `1.0`
  - $\Delta\text{TVD}_k = \frac{\Delta\text{MD}_k}{2} (\cos I_{k-1} + \cos I_k) \cdot RF_k$

### Passo 2 — Construção da Malha Determinística em `MD`
- Determinar `md_min` e `md_max` a partir da união de `trajectory` e `lithology`.
- Gerar pontos regulares de `md_min` até `md_max` com passo `grid_step_m` (mínimo `0.25 m`, padrão `2.0 m`).
- **Unir explicitamente** os limites exatos `top_md_m` e `base_md_m` de todas as camadas em `lithology` e de `flow_zones`, arredondar a 4 casas decimais, ordenar e deduplicar.
- Projetar cada `MD` da malha para `TVD` e `DLS` por interpolação linear na trajetória (se não houver trajetória, assumir poço vertical: `TVD = MD` e `DLS = 0`).

### Passo 3 — Referenciais Verticais (`RKB`, `MSL`, `BML`, `GL`)
- Se `environment == "onshore"`, zerar `water_depth_m = 0` (com aviso se $> 0$).
- **Offshore (`depth_reference == "RKB"`):**
  - $\text{TVD}_{\text{RKB}} = \text{TVD}_{\text{input}}$
  - $\text{TVD}_{\text{MSL}} = \text{TVD}_{\text{RKB}} - \text{AirGap}$
  - $\text{TVD}_{\text{BML}} = \text{TVD}_{\text{MSL}} - \text{WaterDepth}$
  - $\text{TVD}_{\text{Fluido}} = \max(\text{TVD}_{\text{MSL}}, 0)$
- **Onshore (`depth_reference == "RKB"`):**
  - $\text{TVD}_{\text{BML}} = \text{TVD}_{\text{RKB}} - \text{AirGap}$
  - $\text{TVD}_{\text{Fluido}} = \max(\text{TVD}_{\text{BML}}, 0)$
- Profundidade para conversão `psi ↔ ppg` (`TVD_EMW`): $\text{TVD}_{\text{RKB}}$ quando `depth_reference == "RKB"` ou `air_gap_m > 0`; caso contrário $\text{TVD}_{\text{MSL}}$.

### Passo 4 — Mapeamento Litológico em `MD`
- Ordenar `lithology` por `(top_md_m, base_md_m)` crescente.
- Para cada camada, aplicar nos nós da malha com `top_md_m <= md <= base_md_m` (sobrescrita em ordem crescente → equivale a intervalos semi-abertos `[top, base)` nas fronteiras internas e fechado na última camada):
  - `lithology`, `is_seal`
  - `rho_gcc = density_gcc_override` ou `densidade_para_litologia(lithology)`
  - `nu = poisson_override` ou `poisson_para_litologia(lithology)`

### Passo 5 — Hidrostática e Sobrecarga (`OBG`)
- **Hidrostática:**
  - $\text{ppg}_w = \rho_w \cdot 8.345404$
  - $P_h(z) = 0.1704 \cdot \text{ppg}_w \cdot \text{TVD}_{\text{Fluido}}(z)$
  - $G_n(z) = \frac{P_h(z)}{0.1704 \cdot \text{TVD}_{\text{EMW}}(z)}$
- **Sobrecarga de água (apenas offshore):**
  - $S_{v,\text{água}}(z) = 0.1704 \cdot \text{ppg}_w \cdot \text{clip}(\text{TVD}_{\text{MSL}}(z), 0, \text{WaterDepth})$
- **Sobrecarga de rocha ($S_{v,\text{rocha}}$):**
  - Acima do primeiro ponto válido de densidade (`first_idx`):
    - Modelo **`amoco`**: $s_{\text{ft}} = \max(\text{TVD}_{\text{BML}}, 0) \cdot 3.28084$; $p_{\text{avg}} = 16.3 + (s_{\text{ft}} / 3125)^{0.6}$; $S_{v,\text{topo}} = 0.1704 \cdot p_{\text{avg}} \cdot \max(\text{TVD}_{\text{BML}}, 0)$.
    - Modelo **`constante_rasa`**: $S_{v,\text{topo}} = 0.1704 \cdot (\rho_{\text{topo}} \cdot 8.345404) \cdot \max(\text{TVD}_{\text{BML}}, 0)$, onde $\rho_{\text{topo}}$ é `shallow_density_gcc` ou mediana das 15 primeiras densidades válidas limitada em `[1.60, 2.25]`.
  - A partir de `first_idx`, **integração trapezoidal ponderada por $\Delta\text{TVD}_{\text{BML}}$**:
    $$\Delta S_{v,k} = 0.1704 \cdot \left(\frac{\rho_k + \rho_{k-1}}{2} \cdot 8.345404\right) \cdot \max(\text{TVD}_{\text{BML}, k} - \text{TVD}_{\text{BML}, k-1}, 0)$$
    $$S_{v,\text{rocha}}(z_k) = S_{v,\text{topo}}(z_{\text{first}}) + \sum_{j=\text{first}+1}^{k} \Delta S_{v,j}$$
- **Total:** $S_v = S_{v,\text{água}} + S_{v,\text{rocha}}$ e $G_{ov}(z) = \frac{S_v(z)}{0.1704 \cdot \text{TVD}_{\text{EMW}}(z)}$.

### Passo 6 — Pressão de Poros (`Grad_Poros`)
- **Nível 1:** $G_{pp}(z) = G_n(z)$ (hidrostático).
- **Nível 2 (`pore_pressure_points`):**
  1. Converter cada ponto para `(tvd_m, emw_ppg)` (`psi`: $\text{val} / (0.1704 \cdot \text{tvd})$; `g/cm3`: $\text{val} \cdot 8.345404$).
  2. Ordenar por `tvd_m`; em duplicatas de profundidade, manter o **maior** gradiente (conservador).
  3. Se o primeiro ponto estiver abaixo do topo válido da malha, ancorar o topo no gradiente hidrostático e interpolar linearmente por partes; abaixo do último ponto, manter patamar constante.
  4. Limitar superiormente: $G_{pp}(z) = \min(G_{pp}(z), G_{ov}(z))$ (registrando aviso se houver saturação).

### Passo 7 — Gradiente de Fratura (`Grad_Fratura`) e Regras de `FIT` vs. `LOT`
- **Calibração opcional por `LOT` / `XLOT` (NUNCA usar `FIT` para calibrar!):**
  - Se `calibrate_k_from_lots == true` e existirem ensaios do tipo `LOT`, `XLOT` ou `MEASURED_FRACTURE_GRADIENT` dentro do intervalo `[TVD_min, TVD_max]`:
    $$K_j = \text{clip}\left(\frac{\text{EMW}_{\text{LOT}, j} - G_{pp}(z_j)}{G_{ov}(z_j) - G_{pp}(z_j)},\ 0.15,\ 0.95\right)$$
  - Adotar $K_{\text{calibrado}} = \min_j K_j$ (conservador).
- **Cálculo do gradiente de fratura:**
  $$G_f(z) = G_{pp}(z) + K(z) \cdot \left(G_{ov}(z) - G_{pp}(z)\right)$$
  onde $K(z) = K_{\text{calibrado}}$ (se calibrado), ou `stress_ratio_k` (se `matthews_kelly_k`), ou $\frac{\nu(z)}{1 - \nu(z)}$ (se `litologia_poisson` ou `eaton_poisson`).
  - $P_f(z) = 0.1704 \cdot G_f(z) \cdot \text{TVD}_{\text{EMW}}(z)$.
- **Auditoria discreta (`fit_lot_audit`):**
  - Para cada ensaio em `integrity_tests` dentro do intervalo do poço, interpolar $G_f(z_{\text{ensaio}})$:
    - **`FIT`**: consistente se $G_f(z_{\text{FIT}}) \ge \text{EMW}_{\text{FIT}} - 0.05\ \text{ppg}$.
    - **`LOT`/`XLOT`**: consistente se $|G_f(z_{\text{LOT}}) - \text{EMW}_{\text{LOT}}| \le 0.35\ \text{ppg}$.

### Passo 8 — Envoltória Multi-Zona de `PIP`, Margem de Segurança e Teto Geomecânico
1. **Resolver zonas de fluxo** (prioridade: `flow_zones` explícito → `reservoir_tvd_m`/`reservoir_md_m` manual → todas as linhas com `is_flow_zone == true` em `lithology` → base do perfil com aviso).
2. Para cada zona $i$ (topo em $z_{\text{res}, i} = \text{TVD}_{\text{res}, i}$ e pressão $P_{\text{res}, i} = 0.1704 \cdot z_{\text{res}, i} \cdot G_{p,\text{res}, i}$):
   - Para todo $z \le z_{\text{res}, i}$ (migração ascendente — se `require_above_reservoir == true`, cotas com $z > z_{\text{res}, i}$ ficam `null`):
     $$\text{PIP}_{\text{psi}, i}(z) = P_{\text{res}, i} - 0.1704 \cdot \rho_{\text{fluido}} \cdot (z_{\text{res}, i} - z)$$
3. **Envoltória conservadora:**
   $$\text{PIP}_{\text{psi}}(z) = \max_{i:\, z \le z_{\text{res}, i}} \text{PIP}_{\text{psi}, i}(z), \qquad \text{Grad\_PIP}(z) = \frac{\text{PIP}_{\text{psi}}(z)}{0.1704 \cdot z}$$
   Registrar `limiting_flow_zone` (o `zone_id` que atingiu o máximo em $z$).
4. **Critério geomecânico por cota:**
   - $\text{Margem}_{\text{ppg}}(z) = G_f(z) - \text{Grad\_PIP}(z)$
   - $\text{Margem}_{\text{psi}}(z) = P_f(z) - \text{PIP}_{\text{psi}}(z)$
   - $\text{FS}(z) = \frac{P_f(z)}{\text{PIP}_{\text{psi}}(z)}$ (para $\text{PIP}_{\text{psi}} > 0$)
   - `geo_approved(z) == true` se e somente se:
     - `above_reservoir == true` (e `above_all_flow_zones == true` se `require_above_all_flow_zones == true`);
     - $\text{Margem}_{\text{ppg}}(z) \ge \text{safety\_margin\_ppg}$ (ou estritamente $> 0$ quando `safety_margin_ppg == 0`);
     - Se `min_safety_factor` for informado: $\text{FS}(z) \ge \text{min\_safety\_factor}$.
5. **Teto Geomecânico (`geomechanical_ceiling`):**
   - Encontrar o primeiro índice `idx` em ordem crescente de `MD` onde `geo_approved == true`.
   - Se `idx > 0` e o nó anterior `idx - 1` estiver acima do reservatório com $m_0 = \text{Margem}_{\text{ppg}}(idx-1) - \text{safety\_margin\_ppg} < 0 \le m_1$, interpolar linearmente a fração $f = \frac{-m_0}{m_1 - m_0}$ para obter `min_safe_md_m`, `min_safe_tvd_m` e `crossing_grad_ppg` exatos.

### Passo 9 — Extração de Janelas Contínuas (`approved_geo_windows`)
- Compor a flag de janela: `geo_approved` AND (se `apply_lithology_seal_filter`, `is_seal`) AND (se `apply_dls_filter`, `dls < max_dls_deg_30m`).
- Agrupar trechos consecutivos com flag `true` (quebrando também se $\Delta\text{MD} > \text{max\_gap\_md\_m}$ quando configurado).
- Manter somente blocos com $\text{base\_md} - \text{top\_md} \ge \text{min\_window\_thickness\_md\_m}$ (padrão `30.0 m`).

---

## 5. Contrato JSON de Saída (`GeomechanicsWindowResponse`)

| Campo raiz | Tipo | Descrição para o Frontend / Backend Web |
| :--- | :--- | :--- |
| `schema_version` | `string` | Versão do contrato (`"1.0.0"`). |
| `data_tier_used` | `enum` | `"level_1_tabular"`, `"level_2_pdf_hybrid"` ou `"level_3_digital_logs"`. |
| `well_metadata` | `object` | Eco validado dos metadados/datum usados no cálculo. |
| `parameters_used` | `object` | Todos os parâmetros efetivamente aplicados (incluindo `K` calibrado por LOT, se aplicável). |
| `geomechanical_ceiling` | `object` | `{ exists, min_safe_md_m, min_safe_tvd_m, crossing_grad_ppg, limiting_flow_zone, safety_margin_ppg }`. Desenhar como linha horizontal limite no gráfico. |
| `flow_zones_evaluated` | `array` | Cada zona de fluxo com `zone_id`, `top_md_m`, `top_tvd_m`, `reservoir_pp_ppg`, `reservoir_p_psi`. |
| `approved_geo_windows` | `array` | Intervalos `>= 30 m` com `top_md_m`, `base_md_m`, `thickness_md_m`, `top_tvd_m`, `base_tvd_m`, `min_margin_ppg`, `mean_margin_ppg`, `min_margin_psi`, `min_safety_factor`, `max_grad_pip_ppg`, `min_grad_frat_ppg`, `max_dls_deg_30m`, `all_seal_lithology`, `limiting_flow_zone`. |
| `fit_lot_audit` | `object` | `{ records: [...], all_consistent: boolean \| null }`. Exibir pontos discretos no gráfico (nunca interpolar FIT). |
| `summary` | `object` | KPIs prontos para cards (`sample_count`, medianas de `OBG`/`PP`/`FG`, quantidade e extensão total aprovada). |
| `profile` | `array` | Série ponto a ponto (`md_m`, `tvd_m`, `grad_hydro_ppg`, `grad_obg_ppg`, `grad_pp_ppg`, `grad_fg_ppg`, `grad_pip_ppg`, `margin_ppg`, `safety_factor`, `geo_approved`, `lithology`, `is_seal`, `dls_deg_30m`, `obg_source`, `pp_source`) pronta para plotagem no frontend web. |
| `warnings` | `string[]` | Alertas técnicos de domínio (ex.: `FG < FIT`, saturação de `Pp > OBG`, fallback de reservatório). |
| `provenance` | `object` | Rastreabilidade completa para auditoria técnica e relatórios de abandono. |

---

## 6. Validação Numérica do Port (Golden Tests)

Os arquivos em [`tests/golden/`](../tests/golden/) contêm entradas reais e saídas esperadas geradas pelo código de referência:

1. **`golden_1_sps_56_level1.json`** — Poço real offshore `1-SPS-56` rodando em **`level_1_tabular`** (3 zonas de fluxo; comprova envoltória multi-zona dominada pelo `Reservatorio 3` e rejeição de folhelhos abaixo dos reservatórios).
2. **`golden_7_ban_1_sps_level2.json`** — Poço real offshore `7-BAN-1-SPS` rodando em **`level_2_pdf_hybrid`** (2 zonas de fluxo + 2 ensaios reais de `FIT`; comprova auditoria `FG >= FIT` sem calibrar $K$ por FIT).
3. **`golden_synthetic_lot_level2.json`** — Caso híbrido com pontos de pressão de poros (PDF/MDT) + ensaio `LOT` real; comprova interpolação de `Pp`, calibração automática de $K$ por `LOT` e aplicação de margem de segurança.

**Tolerâncias recomendadas ao validar o port no software web:**
- Profundidades (`md_m`, `tvd_m`, `min_safe_tvd_m`): `± 0.05 m`
- Gradientes (`ppg`) e margens (`ppg`): `± 0.005 ppg`
- Pressões (`psi`): `± 1.0 psi`
- Contagem de janelas aprovadas, `data_tier_used`, `limiting_flow_zone` e `fit_lot_audit.all_consistent`: **exatos**.
