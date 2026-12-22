# Pacote de Handoff — Módulo Geomecânico 1D (Janela Operacional de Tampão / CSB)

**Versão do Contrato (`schema_version`):** `1.0.0`

Este pacote contém exclusivamente a especificação técnica, o código de referência *headless* (sem Streamlit, sem DLIS/LAS obrigatórios) e os *Golden Tests* para o time de engenharia portar o módulo geomecânico para o software web.

## Por onde começar
1. **`docs/ESPECIFICACAO_GEOMECANICA_WEB.md`** — especificação completa (3 níveis de dados, constantes, tabelas litológicas, algoritmo passo a passo, contrato JSON de entrada/saída e tolerâncias de validação).
2. **`docs/FUNDAMENTOS_FISICOS.md`** — explicação física detalhada (`MD` vs. `TVD`, `datum`, `EMW`, `FIT` vs. `LOT`, `PIP`).
3. **`modules/geomecanica_ppfg/janela_tampao.py`** — ponto único de entrada (`executar_geomecanica_janela_tampao(payload: dict) -> dict`).
4. **`tests/golden/*.json`** — 3 casos de validação numérica (incluindo os poços reais `1-SPS-56` e `7-BAN-1-SPS`).
5. **`core/motor_decisao.py`** *(opcional)* — interseção final dos 4 critérios de CSB (`Geomecânica` + `DLS < 3°/30m` + `Selo` + `Cimentação` em janelas `>= 30 m`).

## Validar o código de referência localmente (opcional)
```bash
pip install -r requirements.txt
pytest -v
```
