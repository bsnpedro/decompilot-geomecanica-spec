"""Testes de validação do motor geomecânico unificado em níveis e dos Golden Tests para handoff web."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from core.motor_decisao import executar_maquina_estados_csb
from modules.geomecanica_ppfg import (
    SCHEMA_VERSION,
    executar_geomecanica_janela_tampao,
)

GOLDEN_DIR = Path(__file__).resolve().parent / "golden"


@pytest.mark.parametrize(
    "golden_name",
    [
        "golden_1_sps_56_level1.json",
        "golden_7_ban_1_sps_level2.json",
        "golden_synthetic_lot_level2.json",
    ],
)
def test_golden_fixtures_match_reference_engine_exactly(golden_name):
    """Garante reprodutibilidade determinística exata e serialização JSON estrita (sem NaN/Inf)."""
    doc = json.loads((GOLDEN_DIR / golden_name).read_text(encoding="utf-8"))
    resp = executar_geomecanica_janela_tampao(doc["input"])

    # Serialização JSON estrita (compatível com qualquer parser JSON web)
    serialized = json.dumps(resp, allow_nan=False)
    assert isinstance(serialized, str) and len(serialized) > 100

    exp = doc["expected"]
    assert resp["schema_version"] == SCHEMA_VERSION == exp["schema_version"]
    assert resp["data_tier_used"] == exp["data_tier_used"]
    assert resp["well_metadata"] == exp["well_metadata"]
    assert resp["parameters_used"] == exp["parameters_used"]
    assert resp["geomechanical_ceiling"] == exp["geomechanical_ceiling"]
    assert resp["flow_zones_evaluated"] == exp["flow_zones_evaluated"]
    assert resp["approved_geo_windows"] == exp["approved_geo_windows"]
    assert resp["fit_lot_audit"] == exp["fit_lot_audit"]
    assert resp["summary"] == exp["summary"]
    assert resp["warnings"] == exp["warnings"]

    # Valida checkpoints do perfil
    prof = resp["profile"]
    idxs = sorted(set([0, len(prof) // 4, len(prof) // 2, (3 * len(prof)) // 4, len(prof) - 1]))
    assert [prof[i] for i in idxs] == exp["sample_profile_checkpoints"]


def test_never_approves_plug_below_flow_zones_on_real_wells():
    """
    Ambos os poços reais (1-SPS-56 e 7-BAN-1-SPS) possuem folhelhos espessos ABAIXO do
    reservatório mais profundo. O motor nunca pode aprovar tampão abaixo das zonas de fluxo.
    """
    for name, max_res_top_md in [
        ("golden_1_sps_56_level1.json", 2131.5),
        ("golden_7_ban_1_sps_level2.json", 2113.0),
    ]:
        doc = json.loads((GOLDEN_DIR / name).read_text(encoding="utf-8"))
        resp = executar_geomecanica_janela_tampao(doc["input"])

        for pt in resp["profile"]:
            if pt["md_m"] > max_res_top_md + 1e-3:
                assert pt["above_reservoir"] is False
                assert pt["geo_approved"] is False
                assert pt["grad_pip_ppg"] is None

        for win in resp["approved_geo_windows"]:
            assert win["base_md_m"] <= max_res_top_md


def test_safety_margin_deepens_geomechanical_ceiling_and_reduces_window():
    """Aumentar a margem de segurança (0.0 -> 1.0 ppg) deve aprofundar o teto geomecânico."""
    doc = json.loads((GOLDEN_DIR / "golden_1_sps_56_level1.json").read_text(encoding="utf-8"))
    p_zero = json.loads(json.dumps(doc["input"]))
    p_high = json.loads(json.dumps(doc["input"]))
    p_zero["plug_criteria"]["safety_margin_ppg"] = 0.0
    p_high["plug_criteria"]["safety_margin_ppg"] = 1.0

    r_zero = executar_geomecanica_janela_tampao(p_zero)
    r_high = executar_geomecanica_janela_tampao(p_high)

    assert r_high["geomechanical_ceiling"]["min_safe_tvd_m"] > r_zero["geomechanical_ceiling"]["min_safe_tvd_m"]
    assert r_high["summary"]["total_approved_md_m"] < r_zero["summary"]["total_approved_md_m"]
    assert r_high["approved_geo_windows"][0]["min_margin_ppg"] >= 1.0


def test_fit_never_calibrates_k_whereas_lot_calibrates_k():
    """Regra física: FIT só audita (não calibra K); LOT calibra K diretamente."""
    doc_fit = json.loads((GOLDEN_DIR / "golden_7_ban_1_sps_level2.json").read_text(encoding="utf-8"))
    r_fit = executar_geomecanica_janela_tampao(doc_fit["input"])
    assert r_fit["provenance"]["lot_calibration"]["applied"] is False
    assert r_fit["fit_lot_audit"]["all_consistent"] is True

    doc_lot = json.loads((GOLDEN_DIR / "golden_synthetic_lot_level2.json").read_text(encoding="utf-8"))
    r_lot = executar_geomecanica_janela_tampao(doc_lot["input"])
    assert r_lot["provenance"]["lot_calibration"]["applied"] is True
    assert r_lot["parameters_used"]["fracture_model"] == "lot_calibrated_k"
    lot_audit = [r for r in r_lot["fit_lot_audit"]["records"] if r["Tipo"] == "LOT"][0]
    assert abs(lot_audit["Delta (FG - Ensaio) (ppg)"]) < 0.05


def test_level_3_digital_logs_returns_same_web_contract_schema():
    """O Nível 3 (.las/.dlis) deve retornar exatamente as mesmas chaves de contrato dos Níveis 1 e 2."""
    depth = np.arange(500.0, 2000.0, 10.0)
    z_bml = depth - 225.0
    dtc = 55.5 + 110.0 * np.exp(-0.0005 * z_bml)
    rhob = np.clip(1.95 + 0.00025 * z_bml, 1.9, 2.6)
    gr = np.full_like(depth, 90.0)

    logs = [
        {"depth_m": float(d), "rhob_gcc": float(r), "dtc_us_ft": float(dt), "gr_api": float(g)}
        for d, r, dt, g in zip(depth, rhob, dtc, gr)
    ]
    payload = {
        "schema_version": SCHEMA_VERSION,
        "mode": "auto",
        "well": {
            "well_name": "TESTE-NIVEL-3",
            "environment": "offshore",
            "depth_reference": "RKB",
            "air_gap_m": 25.0,
            "water_depth_m": 200.0,
        },
        "digital_logs": logs,
        "plug_criteria": {
            "reservoir_tvd_m": 1900.0,
            "influx_density_ppg": 1.6,
            "safety_margin_ppg": 0.5,
            "min_window_thickness_md_m": 30.0,
        },
    }
    resp = executar_geomecanica_janela_tampao(payload)
    assert resp["data_tier_used"] == "level_3_digital_logs"
    assert resp["geomechanical_ceiling"]["exists"] is True
    assert len(resp["approved_geo_windows"]) >= 1
    assert json.dumps(resp, allow_nan=False)


def test_motor_decisao_respects_margin_above_reservoir_and_depth_gaps():
    """Verifica que o motor CSB respeita margem de segurança, Acima_Reservatorio e max_gap_md_m."""
    md = np.concatenate([np.arange(1000.0, 1025.0, 5.0), np.arange(1080.0, 1125.0, 5.0)])
    df_cont = pd.DataFrame(
        {
            "MD": md,
            "TVD": md,
            "Grad_PIP": np.full_like(md, 11.7),
            "Grad_Fratura": np.full_like(md, 12.0),  # margem = 0.3 ppg
            "DLS": np.full_like(md, 0.5),
            "Acima_Reservatorio": md <= 1115.0,
        }
    )
    df_lito = pd.DataFrame(
        {"Top_MD": [900.0], "Base_MD": [1200.0], "Filtro_Selo": [True], "Zona_Fluxo": [False], "Lithology_Type": ["Shale"]}
    )
    df_cim = pd.DataFrame({"Topo (m)": [900.0], "Base (m)": [1200.0], "Qualidade": ["Bom"]})

    # Com margem 0.5 ppg (> 0.3 ppg), nada deve ser aprovado
    z_strict = executar_maquina_estados_csb(df_cont, df_lito, df_cim, margem_seguranca_ppg=0.5)
    assert z_strict.empty

    # Com margem 0.2 ppg e max_gap_md_m=10.0, o bloco 1000-1020 (20 m) é descartado e o bloco 1080-1115 (35 m) é aprovado
    z_ok = executar_maquina_estados_csb(
        df_cont, df_lito, df_cim, margem_seguranca_ppg=0.2, exigir_acima_reservatorio=True, max_gap_md_m=10.0
    )
    assert len(z_ok) == 1
    assert z_ok.loc[0, "Topo MD (m)"] == pytest.approx(1080.0)
    assert z_ok.loc[0, "Base MD (m)"] == pytest.approx(1115.0)
    assert z_ok.loc[0, "Margem Geo Min (ppg)"] == pytest.approx(0.3)
