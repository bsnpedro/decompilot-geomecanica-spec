# Fundamentos Físicos e Metodológicos — Solução Determinística DECOMPilot

Este documento reúne as definições físicas, equações e premissas de engenharia que fundamentam o funcionamento da aplicação **Solução Determinística DECOMPilot**, conectando a teoria de **geomecânica 1D (PPFG)** e **integridade de poços / abandono permanente (P&A)** aos módulos implementados no repositório.

---

## 1. Propósito da Aplicação: Alocação de Barreiras (CSB)

No abandono permanente de poços de petróleo e gás (*Plug & Abandonment* — P&A, sob diretrizes como **ANP Resolução nº 46/2016** e **NORSOK D-010**), o objetivo central é impedir que fluidos de formações pressurizadas (hidrocarbonetos ou água com potencial de fluxo) migrem para a superfície, para o fundo do mar ou para outros intervalos permeáveis ao longo do tempo geológico.

Para isso, posicionam-se **Conjuntos Solidários de Barreiras (CSB)** — combinações de elementos como tampão de cimento interno, cimento no anular e rocha selante natural — em profundidades que atendam **simultaneamente** a quatro pilares determinísticos (avaliados pela Máquina de Estados em `core/motor_decisao.py`):

1. **Critério Geomecânico (`Grad_PIP < Grad_Fratura`)**: garante que, mesmo no pior cenário de migração de fluido até a base do tampão, a rocha encaixante suporta a pressão sem fraturar.
2. **Critério Litológico (`Filtro_Selo == True`)**: garante que o tampão está ancorado em frente a uma **rocha selante** (impermeável, como folhelho ou sal), evitando que o fluido contorne o tampão pelos poros da formação.
3. **Critério de Cimentação (`Qualidade ∈ {Excelente, Bom}`)**: garante integridade hidráulica no anular (avaliada via perfis acústicos CBL/VDL).
4. **Critério Direcional (`DLS < 3.0 °/30m`)**: limita a tortuosidade do poço no trecho de assentamento, favorecendo centralização, deslocamento adequado da pasta de cimento e estanqueidade.

Os pontos que passam nos quatro filtros simultaneamente são agrupados em trechos contínuos, aprovando apenas janelas com **espessura contínua mínima ≥ 30,0 m**.

---

## 2. Referenciais de Profundidade e Conversões

Um dos erros mais comuns em engenharia de poços é misturar eixos e referenciais de profundidade. A aplicação separa esses conceitos de forma explícita:

### 2.1. `MD` vs. `TVD`
- **`MD` (*Measured Depth* — Profundidade Medida)**: comprimento percorrido ao longo da trajetória real do poço.
  - **Onde se usa**: localização de camadas litológicas, intervalos de revestimento, avaliação de cimentação (CBL/VDL) e extensão física de tampões.
- **`TVD` (*True Vertical Depth* — Profundidade Vertical Verdadeira)**: distância estritamente vertical até o datum.
  - **Onde se usa**: **todos os cálculos de pressão hidrostática, sobrecarga, gradiente de poros, fratura e `PIP`**, pois a gravidade atua apenas na vertical.
- Em poços direcionais ou horizontais, `MD` **nunca** substitui `TVD` para converter pressões (`psi ↔ ppg`). A projeção `MD → TVD` é feita via trajetória direcional (`modules/trajetoria.py`).

### 2.2. `Datum` Vertical e Ambiente (Offshore vs. Onshore)
- **`RKB` / `MR` (Mesa Rotativa / *Rotary Kelly Bushing*)**: referência padrão de perfuração e da maioria dos perfis `.las`/`.dlis` (`LMF = MR`).
- **`MSL` / `NM` (Nível Médio do Mar)**: referência permanente em poços offshore; fica abaixo da mesa rotativa pela altura do **Air Gap** ($\text{TVD}_{\text{MSL}} = \text{TVD}_{\text{RKB}} - \text{AirGap}$).
- **`BML` (*Below Mudline*) / `GL` (*Ground Level*)**: profundidade abaixo do fundo do mar (offshore) ou abaixo da superfície do terreno (onshore):
  - **Offshore**: $\text{TVD}_{\text{BML}} = \text{TVD}_{\text{RKB}} - \text{AirGap} - \text{WaterDepth}$
  - **Onshore**: $\text{WaterDepth} = 0$ e $\text{TVD}_{\text{BML}} = \text{TVD}_{\text{RKB}} - (\text{EKB} - \text{EGL})$

### 2.3. Constantes de Conversão Padronizadas
No repositório (`modules/geomecanica_ppfg/constantes.py` e `modules/janela_empirica/conversoes.py`):
- **Fator hidrostático (sistema métrico × ppg)**: $0{,}1704\ \text{psi}/(\text{ppg}\cdot\text{m})$ (equivalente a $0{,}05195\ \text{psi}/(\text{ppg}\cdot\text{ft}) \times 3{,}28084\ \text{ft/m}$).
- **Densidade (`g/cm³ → ppg`)**: $1\ \text{g/cm}^3 = 8{,}3454\ \text{ppg}$.

---

## 3. Pressão Absoluta vs. Gradiente Local vs. Gradiente Equivalente (EMW)

| Grandeza | Unidade típica | Definição física | Exemplo (poço offshore: 1000 m água `8.55 ppg` + 1000 m rocha `20.0 ppg`) |
| :--- | :--- | :--- | :--- |
| **Pressão Absoluta ($P$)** | `psi`, `kPa`, `bar` | Força real por unidade de área na profundidade $z$. | Aos 2000 m: $P = 0{,}1704 \cdot (8{,}55 \cdot 1000 + 20{,}0 \cdot 1000) = 4865\ \text{psi}$ |
| **Gradiente Local ($\frac{dP}{dz}$)** | `psi/m`, `psi/ft`, `ppg` | Taxa de variação da pressão **naquela camada específica** (derivada local). Depende só do material no ponto $z$. | Na camada de rocha aos 2000 m: **`20.0 ppg`** (só a rocha ali). |
| **Gradiente Equivalente (`EMW`)** | `ppg` (*lb/gal*) | Peso de uma **coluna uniforme de fluido da superfície (`0 m`) até $z$** que produziria a mesma pressão $P(z)$: $\text{EMW} = \frac{P(z)}{0{,}1704 \cdot \text{TVD}}$ | Aos 2000 m: média acumulada água + rocha = **`14.28 ppg`**. |

**Por que os gráficos de geomecânica usam Gradiente Equivalente (`ppg`)?**  
Porque na operação de poço (perfuração, cimentação ou controle de poço), a coluna dentro do poço estende-se continuamente da superfície até o fundo. Colocar `Hidrostático`, `Poros`, `Fratura`, `Sobrecarga`, `PIP` e `FIT/LOT` todos em **EMW (`ppg`)** permite comparar diretamente todas as curvas na mesma escala.

> **Nota sobre o início das curvas**: a **pressão absoluta (`psi`)** parte de `0 psi` na superfície, mas o **gradiente equivalente (`ppg`)** já inicia próximo da densidade do fluido/rocha (nunca em `0 ppg` em profundidade positiva com fluido no poço).

---

## 4. Modelo Geomecânico 1D (PPFG / Eaton)

Implementado no pacote modular `modules/geomecanica_ppfg/`:

### 4.1. Pressão e Gradiente Hidrostático ($P_h$, $G_n$)
Representa a pressão de uma coluna contínua de água de formação comunicada até a superfície (condição de pressão de poros **normal**):

- **Offshore**: inclui a lâmina d'água desde o nível do mar ($\text{TVD}_{\text{MSL}}$):
  $$P_h = 0{,}1704 \cdot (\rho_w \cdot 8{,}3454) \cdot \max(\text{TVD}_{\text{MSL}}, 0)$$
- **Onshore**: inicia no nível do terreno ($\text{TVD}_{\text{BML}}$), com $\text{WaterDepth} = 0$:
  $$P_h = 0{,}1704 \cdot (\rho_w \cdot 8{,}3454) \cdot \max(\text{TVD}_{\text{BML}}, 0)$$
- **Gradiente equivalente (referido ao datum do poço)**:
  $$G_n = \frac{P_h}{0{,}1704 \cdot \text{TVD}_{\text{EMW}}}$$

### 4.2. Tensão Vertical / Sobrecarga ($S_v$, $G_{ov}$)
É o peso total de toda a coluna de água (se offshore) e sedimentos/rochas acima da profundidade $z$:

$$S_v(z) = S_{v,\text{água}} + S_{v,\text{acima do log}} + \int_{z_{\text{topo}}}^{z} 0{,}1704 \cdot \left(\rho_b(u) \cdot 8{,}3454\right)\,du$$

- No trecho com perfil de densidade (`RHOB`), a integração é feita de forma **trapezoidal ponderada por $\Delta\text{TVD}$** (`sobrecarga.py`).
- Acima do primeiro ponto válido de `RHOB`, o usuário escolhe entre:
  - **Densidade rasa constante** (recomendada para poços rasos onshore ou quando `RHOB` inicia próximo à superfície);
  - **Relação de Compactação da Amoco** ($p_{\text{avg}} = 16{,}3 + (S_{\text{ft}}/3125)^{0{,}6}$), útil para poços offshore profundos onde a perfilagem de densidade inicia centenas ou milhares de metros abaixo do fundo do mar.

### 4.3. Linha de Compactação Normal (NCT) e *Shale Picking*
Em sedimentação normal, conforme um **folhelho** é soterrado, a sobrecarga expulsa água dos poros, reduzindo a porosidade:
- O tempo de trânsito sônico (`DTC`) **diminui** com a profundidade;
- A resistividade elétrica (`RES` / `RT90` / `AT90`) **aumenta** com a profundidade (menos água salina nos poros).

Se a água **não consegue escapar** (soterramento rápido, selo eficiente), o fluido nos poros passa a carregar parte do peso da sobrecarga, gerando **sobrepressão** — e a porosidade permanece anomalamente alta (`DTC` mais alto ou `RES` mais baixo que a tendência normal).

Regras fundamentais implementadas em `nct.py`:
- ***Shale Picking* (filtro de folhelhos)**: a teoria da compactação mecânica do método de Eaton **só é válida em folhelhos**. Misturar arenitos, carbonatos ou evaporitos distorce a NCT (especialmente em resistividade, onde arenitos com água doce ou gás passam de milhares de `ohm.m`). O filtro usa `CURVE_LITO`, tabela geológica ou cutoff de Raios Gama (`GR`).
- **Estratégia padrão (Intervalo Normalmente Compactado)**: ajusta a NCT apenas em folhelhos do trecho normal e projeta para baixo, evitando que a sobrepressão "puxe" a tendência e mascare a própria anomalia (mantendo a *janela expansiva* como modo comparativo opcional).

### 4.4. Pressão de Poros ($P_p$, $G_{pp}$) — Método de Eaton
Relaciona o desvio entre a curva medida nos folhelhos e a NCT à tensão efetiva vertical:

- **Sônico (`DTC`, padrão $n = 3{,}0$)**:
  $$G_{pp} = G_{ov} - (G_{ov} - G_n) \left(\frac{\text{DTC}_n}{\text{DTC}}\right)^{n}$$
- **Resistividade (`RES` / `RT90` / `AT90`, padrão $n = 1{,}2$)**:
  $$G_{pp} = G_{ov} - (G_{ov} - G_n) \left(\frac{R_t}{R_{tn}}\right)^{n}$$
- **d-Exponent (`DEXP`, padrão $n = 1{,}2$)**:
  $$G_{pp} = G_{ov} - (G_{ov} - G_n) \left(\frac{\text{DEXP}}{\text{DEXP}_n}\right)^{n}$$

Quando a opção **"Avaliar Eaton somente em folhelhos"** está ativa (`eaton.py`), o cálculo é aplicado nos pontos de folhelho e interpolado suavemente através de camadas não-folhelho (arenitos/carbonatos), eliminando artefatos litológicos.

### 4.5. Gradiente de Fratura ($P_f$, $G_f$) e Auditoria com `FIT` / `LOT`
O limite superior de pressão que a formação suporta antes de abrir fraturas hidráulicas é modelado pela relação de tensões efetivas (`fratura.py`):

$$G_f = G_{pp} + K \cdot (G_{ov} - G_{pp})$$

onde $K$ pode ser definido por:
- **Eaton (Poisson global ou por litologia)**: $K = \frac{\nu}{1 - \nu}$ (ex.: $\nu = 0{,}33 \Rightarrow K \approx 0{,}49$; sal $\nu \approx 0{,}40 \Rightarrow$ maior resistência à fratura; arenito $\nu \approx 0{,}25 \Rightarrow$ fratura mais fácil);
- **Matthews & Kelly**: razão de tensão efetiva $K$ direta.

**Separação rigorosa entre `FIT` e `LOT`/`XLOT`** (`modules/janela_empirica/`):
- **`FIT` (*Formation Integrity Test*)**: pressuriza a sapata até um valor pré-determinado **sem fraturar a rocha**. Ele prova apenas um **limite inferior de integridade** — **não é o gradiente de fratura medido** e não deve ser interpolado como curva contínua de fratura. Na aplicação, os FITs aparecem como **pontos discretos de auditoria** (espera-se que $G_{f,\text{modelo}} \ge \text{EMW}_{\text{FIT}}$).
- **`LOT` / `XLOT` (*Leak-Off Test*)**: pressuriza até iniciar a abertura/propagação da fratura, fornecendo medição direta da tensão horizontal mínima ($S_{h,\min}$) / gradiente de fratura.

---

## 5. Pressão Interna Potencial (`PIP`) e o Posicionamento dos Tampões

### 5.1. O Mecanismo Físico
A **PIP** responde à pergunta central da integridade pós-abandono:

> *"Se o fluido mais leve do reservatório (tipicamente gás, ex.: `1.6 ppg`) migrar para cima e ficar retido logo abaixo da base do tampão na profundidade $z$, qual pressão ele aplicará contra o tampão e contra a rocha encaixante?"*

A equação é **generalista** (hidrostática pura da coluna de fluido no poço — **não depende da litologia**):

$$\text{PIP}_{\text{psi}}(z) = P_{p,\text{res}} - 0{,}1704 \cdot \rho_{\text{fluido}} \cdot (\text{TVD}_{\text{res}} - z)$$

Convertida para **gradiente equivalente (`ppg`)** na profundidade $z$:

$$\text{Grad\_PIP}(z) = \frac{\text{PIP}_{\text{psi}}(z)}{0{,}1704 \cdot z} = \rho_{\text{fluido}} + \frac{\text{TVD}_{\text{res}}}{z} \cdot \left(G_{p,\text{res}} - \rho_{\text{fluido}}\right)$$

### 5.2. Por que `PIP_psi` diminui ao subir, mas `Grad_PIP` (`ppg`) aumenta?

Considere um reservatório a $\text{TVD}_{\text{res}} = 2000\ \text{m}$ com $G_{p,\text{res}} = 10{,}0\ \text{ppg}$ ($P_{p,\text{res}} = 3408\ \text{psi}$) e gás de $\rho_{\text{gás}} = 1{,}6\ \text{ppg}$:

| Profundidade $z$ (TVD) | `PIP` absoluta (`psi`) | `Grad_PIP` (`ppg`) | Resistência típica da rocha (`12 ppg`) | Situação geomecânica |
| :--- | :--- | :--- | :--- | :--- |
| **2000 m** (reservatório) | **3408 psi** | **10,0 ppg** | 4090 psi (`12 ppg`) | Segura |
| **1000 m** (intermediário) | **3135 psi** *(caiu só 8%)* | **18,4 ppg** | 2045 psi (`12 ppg`) | **Fratura a rocha!** |
| **200 m** (raso) | **2917 psi** *(caiu só 14%)* | **85,6 ppg** | 409 psi (`12 ppg`) | **Fratura a rocha!** |

- Como o gás é muito leve, a **pressão absoluta em `psi` cai muito pouco** quando ele sobe; já a **resistência da rocha em `psi` cai proporcionalmente à profundidade $z$** (há muito menos sobrecarga segurando a formação no raso).
- Portanto, **`Grad_PIP(z)` não é uma propriedade intrínseca do gás**: é a **carga equivalente (`ppg`) que a formação na cota $z$ precisaria aguentar** se o gás do reservatório chegasse até ali.
- O ponto onde `Grad_PIP(z)` cruza `Grad_Fratura(z)` define o **teto geomecânico mais raso** onde um tampão pode ser assentado:
  - **Abaixo do cruzamento** (`Grad_PIP < Grad_Fratura`): **zona elegível** — a rocha ao redor do tampão aguenta a pressão sem fraturar.
  - **Acima do cruzamento** (`Grad_PIP ≥ Grad_Fratura`): **zona proibida** — raso demais; o gás fraturaria a formação ao redor do tampão (*bypass*).

### 5.3. Regras e Limitações da Equação da PIP
1. **Exige `TVD` e mesmo `datum`** (nunca `MD`).
2. **Válida para $z \le \text{TVD}_{\text{res}}$** (migração ascendente acima da fonte de pressão).
3. **Densidade constante ($\rho_{\text{fluido}}$)**: muito precisa para água/óleo; para gás real ($\rho_g = PM/ZRT$), adotar um valor baixo constante (ex.: `1.6 ppg`) é uma **simplificação conservadora** padrão em estudos determinísticos.
4. **Pressão de longo prazo**: em P&A, $P_{p,\text{res}}$ deve representar a **máxima pressão esperada pós-abandono** (incluindo eventual repressurização, não apenas a pressão depletada momentânea).
5. **Múltiplas zonas de fluxo**: cada reservatório gera sua própria curva de PIP; para um tampão acima de múltiplas zonas, vale o cenário mais restritivo (ou isolamento escalonado).
6. **Singularidade em $z \to 0$**: `Grad_PIP` tende a $+\infty$ perto da superfície — fisicamente coerente, pois formações muito rasas não suportam altas pressões vindas do fundo.

---

## 6. Trajetória 3D (`MCM` e `DLS`)

Em `modules/trajetoria.py`, os dados direcionais (`MD`, `Inclinação`, `Azimute`) são integrados pelo **Método da Mínima Curvatura (MCM)**, que aproxima cada trecho entre estações por um arco de circunferência suave:

- Calcula as coordenadas espaciais (`X_Easting_MCM`, `Y_Northing_MCM`, `TVD`) e o **DLS (*Dogleg Severity*)** em graus a cada 30 metros (`°/30m`).
- Trechos com **$\text{DLS} \ge 3{,}0\ ^\circ/30\text{m}$** são rejeitados pelo motor CSB por aumentarem o risco de excentricidade do revestimento, canalização de cimento e dificuldade operacional no assentamento do tampão.

---

## 7. Mapa Rápido: Conceito Físico → Código no Repositório

| Conceito Físico / Etapa | Arquivo no Projeto |
| :--- | :--- |
| Constantes físicas (`0.1704`, `8.3454`, Poisson/paleta) | `modules/geomecanica_ppfg/constantes.py` |
| Referencial vertical (`MD`/`TVD`, `RKB`/`MSL`/`BML`/`GL`), Hidrostática e Sobrecarga | `modules/geomecanica_ppfg/sobrecarga.py` |
| *Shale Picking* e Linha de Compactação Normal (NCT) | `modules/geomecanica_ppfg/nct.py` |
| Pressão de Poros (Eaton sônico, resistivo e d-exp) | `modules/geomecanica_ppfg/eaton.py` |
| Gradiente de Fratura e auditoria discreta contra FIT/LOT | `modules/geomecanica_ppfg/fratura.py` |
| Pressão Interna Potencial (`PIP`) | `modules/geomecanica_ppfg/pip.py` |
| Orquestrador 1D completo (PPFG) | `modules/geomecanica_ppfg/pipeline.py` |
| Núcleo rigoroso de Janela Empírica, Proveniência e Auditoria FIT | `modules/janela_empirica/` |
| Trajetória 3D (MCM, DLS e interpolação `MD → TVD`) | `modules/trajetoria.py` |
| Leitura de perfis `.las` (LAS 2.0) e `.dlis` + normalização + QC | `modules/las_reader.py`, `modules/dlis_*.py` |
| Filtro de selo litológico e zonas de fluxo | `modules/litologia.py` |
| Auditoria manual de cimentação (CBL/VDL) | `modules/cimentacao.py` |
| Motor Determinístico CSB (interseção dos 4 critérios e janelas ≥ 30 m) | `core/motor_decisao.py` |
