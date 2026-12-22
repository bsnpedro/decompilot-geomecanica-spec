"""Orquestrador principal do pipeline geomecânico 1D (PPFG / Eaton / PIP)."""

from typing import Any, Dict, Iterable, List, Optional

import numpy as np
import pandas as pd

from .eaton import calcular_pressao_poros_eaton
from .fratura import auditar_fratura_com_fits, calcular_gradiente_fratura
from .models import PPFGConfig, PPFGResult
from .nct import estimar_nct, mapear_litologia_por_md
from .pip import calcular_pip
from .sobrecarga import calcular_hidrostatica_e_sobrecarga, resolver_profundidades

DEPTH_COLUMN_ALIASES = ("DEPTH", "DEPT", "MD", "TVD", "PROFUNDIDADE")
RHOB_COLUMN_ALIASES = ("RHOB", "RHOZ", "DENS", "DEN", "ZDEN")


def _resolve_column(df: pd.DataFrame, aliases) -> Optional[str]:
    upper_map = {str(col).upper(): col for col in df.columns}
    for alias in aliases:
        if alias in upper_map:
            return upper_map[alias]
    return None


def executar_pipeline_ppfg(
    df_logs: pd.DataFrame,
    config: Optional[PPFGConfig] = None,
    df_trajetoria: Optional[pd.DataFrame] = None,
    df_litologia: Optional[pd.DataFrame] = None,
    fit_records: Optional[Iterable[Any]] = None,
) -> PPFGResult:
    """
    Executa o pipeline completo 1D de geomecânica:
      1. Alinhamento de profundidade (MD -> TVD + datum onshore/offshore)
      2. Hidrostática (incluindo lâmina d'água offshore) e Sobrecarga (Amoco/Raso + RHOB)
      3. Shale picking + Linha de Compactação Normal (DTC, RES/RT90/AT90 ou DEXP)
      4. Pressão de Poros (Eaton)
      5. Gradiente de Fratura (Eaton/Matthews-Kelly/Litologia) + Auditoria FIT/LOT
      6. Pressão Interna Potencial (PIP) e Filtro Geomecânico para o motor CSB
    """
    cfg = config or PPFGConfig()
    warnings: List[str] = []

    if df_logs is None or df_logs.empty:
        raise ValueError("DataFrame de perfis vazio; não é possível executar o pipeline PPFG.")

    depth_col = _resolve_column(df_logs, DEPTH_COLUMN_ALIASES)
    if depth_col is None:
        raise ValueError(
            f"Coluna de profundidade não encontrada. Esperada uma de {DEPTH_COLUMN_ALIASES}; "
            f"colunas disponíveis: {list(df_logs.columns)}"
        )

    df_work = df_logs.copy()
    df_work[depth_col] = pd.to_numeric(df_work[depth_col], errors="coerce")
    df_work = df_work.dropna(subset=[depth_col]).sort_values(depth_col).reset_index(drop=True)

    if df_work.empty:
        raise ValueError("Nenhuma profundidade numérica válida encontrada nos perfis.")

    # 1. Profundidades e referencial vertical
    df_depth, w_depth = resolver_profundidades(
        df_work[depth_col].to_numpy(dtype=float),
        cfg.datum,
        df_trajetoria=df_trajetoria,
    )
    warnings.extend(w_depth)

    # 2. Hidrostática e sobrecarga
    rhob_col = _resolve_column(df_work, RHOB_COLUMN_ALIASES)
    rhob_raw = (
        pd.to_numeric(df_work[rhob_col], errors="coerce").to_numpy(dtype=float)
        if rhob_col is not None
        else None
    )
    df_obg, w_obg, obg_meta = calcular_hidrostatica_e_sobrecarga(
        df_depth,
        rhob_raw,
        cfg.datum,
        cfg.overburden,
    )
    warnings.extend(w_obg)

    # 3. Litologia mapeada no eixo MD (usada para shale picking, fratura por litologia e visualização)
    md_arr = df_depth["MD"].to_numpy(dtype=float)
    if "CURVE_LITO" in df_work.columns and df_work["CURVE_LITO"].notna().any():
        lito_series = df_work["CURVE_LITO"].astype(str).to_numpy()
    else:
        lito_series = mapear_litologia_por_md(md_arr, df_litologia)

    # 4. NCT (usando TVD_BML quando > 0, pois compactação física ocorre abaixo do fundo do mar/terreno)
    z_compactacao = df_depth["TVD_BML"].to_numpy(dtype=float)
    if not np.any(z_compactacao > 0):
        z_compactacao = df_depth["TVD"].to_numpy(dtype=float)

    indicator_type, source_col, observed, nct_vals, shale_mask, nct_params, w_nct = estimar_nct(
        df_work,
        z_compactacao,
        md_arr,
        cfg.nct,
        df_litologia=df_litologia,
    )
    warnings.extend(w_nct)

    # 5. Pressão de poros (Eaton)
    tvd_emw = df_depth["TVD"].to_numpy(dtype=float)
    grad_obg = df_obg["Grad_Sobrecarga"].to_numpy(dtype=float)
    grad_hydro = df_obg["Grad_Hidrostatico"].to_numpy(dtype=float)

    if indicator_type is not None and np.isfinite(nct_vals).any():
        df_pp, w_pp = calcular_pressao_poros_eaton(
            tvd_emw,
            grad_obg,
            grad_hydro,
            observed,
            nct_vals,
            indicator_type,
            cfg.eaton,
            shale_mask=shale_mask if cfg.nct.use_shale_filter else None,
        )
        warnings.extend(w_pp)
    else:
        warnings.append(
            "NCT indisponível; usando gradiente hidrostático como estimativa de pressão de poros."
        )
        df_pp = pd.DataFrame(
            {
                "Eaton_Ratio": np.full(len(df_work), np.nan),
                "Grad_Poros_Bruto": grad_hydro.copy(),
                "Grad_Poros": grad_hydro.copy(),
                "Pp_psi": df_obg["P_Hidrostatica_psi"].to_numpy(dtype=float),
                "Fonte_PP": np.full(len(df_work), "HIDROSTATICO_FALLBACK", dtype=object),
            }
        )

    # 6. Gradiente de fratura
    has_lito = any(bool(str(v).strip()) and str(v).lower() != "nan" for v in lito_series)
    df_fg, w_fg = calcular_gradiente_fratura(
        tvd_emw,
        grad_obg,
        df_pp["Grad_Poros"].to_numpy(dtype=float),
        cfg.fracture,
        lithology_series=lito_series if has_lito else None,
    )
    warnings.extend(w_fg)

    # Monta DataFrame unificado
    df_out = pd.concat([df_depth, df_obg, df_pp, df_fg], axis=1)
    df_out["Indicador_Observado"] = observed
    df_out["Indicador_NCT"] = nct_vals
    df_out["Is_Shale"] = shale_mask
    if has_lito:
        df_out["Litologia"] = lito_series

    # Preserva curvas úteis de diagnóstico do log original (ex.: GR, CALI, DTC, RES)
    for col in ("GR", "CALI", "CALA", "DTC", "RES", "RT90", "AT90", "NPHI"):
        if col in df_work.columns and col not in df_out.columns:
            df_out[col] = pd.to_numeric(df_work[col], errors="coerce").to_numpy(dtype=float)

    # 7. PIP e Filtro Geomecânico (compatível com core/motor_decisao.py)
    df_pip, res_tvd, res_pp, origem_res, w_pip = calcular_pip(
        df_out,
        cfg.pip,
        df_litologia=df_litologia,
    )
    warnings.extend(w_pip)
    df_out = pd.concat([df_out, df_pip], axis=1)

    # 8. Auditoria discreta contra FIT/LOT (se fornecidos)
    fit_audits = auditar_fratura_com_fits(df_out, fit_records)

    provenance: Dict[str, Any] = {
        "well_name": cfg.datum.well_name or "Não informado",
        "environment": cfg.datum.environment.value,
        "depth_column_source": depth_col,
        "depth_axis_input": cfg.datum.depth_axis.value,
        "depth_reference": cfg.datum.depth_reference.value,
        "air_gap_m": cfg.datum.air_gap_m,
        "water_depth_m": cfg.datum.effective_water_depth_m,
        "rhob_column_source": rhob_col or "Ausente",
        "overburden": obg_meta,
        "nct": nct_params,
        "fracture_model": cfg.fracture.model.value,
        "pip_reservoir_tvd_m": round(res_tvd, 2),
        "pip_reservoir_source": origem_res,
        "pip_reservoir_pp_ppg": round(res_pp, 3),
        "pip_influx_density_ppg": cfg.pip.influx_density_ppg,
    }

    return PPFGResult(
        df=df_out,
        indicator_used=indicator_type,
        nct_params=nct_params,
        reservoir_tvd_used_m=res_tvd,
        reservoir_pp_used_ppg=res_pp,
        warnings=tuple(warnings),
        provenance=provenance,
        fit_audits=fit_audits,
    )
