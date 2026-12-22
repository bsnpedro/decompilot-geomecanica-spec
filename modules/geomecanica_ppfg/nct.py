"""Estimativa da Linha de Compactação Normal (NCT) com filtro de folhelhos."""

from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from .constantes import eh_folhelho
from .models import NCTConfig, NCTCurveModel, NCTIndicator, NCTStrategy

# Mapeamento flexível de colunas de entrada para cada indicador
SONIC_ALIASES = ("DTC", "DT", "DTCO", "AC")
RESISTIVITY_ALIASES = ("RES", "RT90", "AT90", "RT", "ILD", "LLD", "RDEEP", "AHT90", "M2R9")
GR_ALIASES = ("GR", "GRC", "GRCO", "GAMRAY", "EGR")


def _find_column(df: pd.DataFrame, candidates: Tuple[str, ...]) -> Optional[str]:
    upper_map = {str(col).upper(): col for col in df.columns}
    for alias in candidates:
        if alias in upper_map:
            col = upper_map[alias]
            if pd.to_numeric(df[col], errors="coerce").notna().any():
                return col
    return None


def mapear_litologia_por_md(
    md_array: np.ndarray,
    df_litologia: Optional[pd.DataFrame],
) -> np.ndarray:
    """Projeta a coluna Lithology_Type da tabela geológica (.xlsm) para o vetor MD."""
    n = len(md_array)
    lito = np.full(n, "", dtype=object)
    if df_litologia is None or df_litologia.empty:
        return lito
    if not {"Top_MD", "Base_MD", "Lithology_Type"}.issubset(df_litologia.columns):
        return lito

    for _, row in df_litologia.iterrows():
        top_md = float(row["Top_MD"])
        base_md = float(row["Base_MD"])
        mask = (md_array >= top_md) & (md_array <= base_md)
        lito[mask] = str(row["Lithology_Type"])
    return lito


def identificar_folhelhos(
    df: pd.DataFrame,
    md_array: np.ndarray,
    config: NCTConfig,
    df_litologia: Optional[pd.DataFrame] = None,
) -> Tuple[np.ndarray, str, List[str]]:
    """
    Identifica amostras de folhelho (shale picking) para o ajuste da NCT.
    Prioridade: CURVE_LITO no log -> tabela geológica -> cutoff de GR -> sem filtro.
    """
    warnings: List[str] = []
    n = len(df)

    if not config.use_shale_filter:
        return np.ones(n, dtype=bool), "DESATIVADO", warnings

    if "CURVE_LITO" in df.columns and df["CURVE_LITO"].notna().any():
        mask = df["CURVE_LITO"].apply(eh_folhelho).to_numpy(dtype=bool)
        if int(mask.sum()) >= config.min_points:
            return mask, "CURVE_LITO", warnings
        warnings.append(
            f"CURVE_LITO possui apenas {int(mask.sum())} pontos de folhelho; tentando fallback por GR."
        )

    if df_litologia is not None and not df_litologia.empty:
        lito_mapped = mapear_litologia_por_md(md_array, df_litologia)
        mask = np.array([eh_folhelho(val) for val in lito_mapped], dtype=bool)
        if int(mask.sum()) >= config.min_points:
            return mask, "TABELA_GEOLOGICA", warnings

    gr_col = _find_column(df, GR_ALIASES)
    if gr_col is not None:
        gr_vals = pd.to_numeric(df[gr_col], errors="coerce").to_numpy(dtype=float)
        mask = np.isfinite(gr_vals) & (gr_vals >= config.gr_shale_cutoff)
        if int(mask.sum()) >= config.min_points:
            return mask, f"GR >= {config.gr_shale_cutoff:.1f} API ({gr_col})", warnings
        warnings.append(
            f"Cutoff GR >= {config.gr_shale_cutoff:.1f} API selecionou apenas {int(mask.sum())} amostras; "
            "ajustando NCT sem filtro de folhelho."
        )
    else:
        warnings.append(
            "Sem coluna litológica nem GR disponível para shale picking; NCT ajustada em todas as amostras."
        )

    return np.ones(n, dtype=bool), "SEM_FILTRO_FALLBACK", warnings


def calcular_dexp(df: pd.DataFrame) -> Optional[np.ndarray]:
    """
    Calcula o d-exponent corrigido (DEXP) a partir de parâmetros de perfuração:
    ROP, RPM, PSB (WOB), BS e DENS (peso de lama).
    """
    required = ("ROP", "RPM", "PSB", "BS", "DENS")
    if not all(col in df.columns for col in required):
        return None

    rop = pd.to_numeric(df["ROP"], errors="coerce").to_numpy(dtype=float)
    rpm = pd.to_numeric(df["RPM"], errors="coerce").to_numpy(dtype=float)
    psb = pd.to_numeric(df["PSB"], errors="coerce").to_numpy(dtype=float)
    bs = pd.to_numeric(df["BS"], errors="coerce").to_numpy(dtype=float)
    dens = pd.to_numeric(df["DENS"], errors="coerce").to_numpy(dtype=float)

    with np.errstate(divide="ignore", invalid="ignore"):
        num = np.log10((3.28084 * rop) / (60.0 * rpm))
        den = np.log10((12.0 * psb) / (1000.0 * bs))
        dexp = (num / den) * (0.98 / (dens * 0.1198))

    dexp = np.where(np.isfinite(dexp) & (dexp > 0), dexp, np.nan)
    return dexp


def _fit_curve_closed_form(
    z_fit: np.ndarray,
    y_fit: np.ndarray,
    z_all: np.ndarray,
    indicator: str,
    curve_model: NCTCurveModel,
    dtc_matrix: float,
) -> Tuple[np.ndarray, Dict[str, float]]:
    """Ajuste fechado (np.polyfit) para NCT sem dependência de scipy."""
    pred = np.full_like(z_all, np.nan, dtype=float)
    valid_all = np.isfinite(z_all) & (z_all > 0)

    if indicator == "DTC":
        if curve_model is NCTCurveModel.EXPONENTIAL:
            # ln(DTC - DTC_ma) = b + a * z -> DTC_n = DTC_ma + exp(b + a * z)
            excess = y_fit - dtc_matrix
            ok = np.isfinite(z_fit) & np.isfinite(excess) & (excess > 0.5)
            if int(ok.sum()) < 2:
                return pred, {}
            slope, intercept = np.polyfit(z_fit[ok], np.log(excess[ok]), 1)
            pred[valid_all] = dtc_matrix + np.exp(np.clip(intercept + slope * z_all[valid_all], -20.0, 20.0))
            return pred, {"modelo": "exponencial", "slope": float(slope), "intercept": float(intercept), "dtc_matrix": dtc_matrix}
        else:
            ok = np.isfinite(z_fit) & (z_fit > 0) & np.isfinite(y_fit) & (y_fit > 0)
            if int(ok.sum()) < 2:
                return pred, {}
            a, b = np.polyfit(np.log10(z_fit[ok]), y_fit[ok], 1)
            pred[valid_all] = np.maximum(dtc_matrix, a * np.log10(z_all[valid_all]) + b)
            return pred, {"modelo": "log_profundidade", "A": float(a), "B": float(b)}

    if indicator == "RES":
        ok = np.isfinite(z_fit) & (z_fit > 0) & np.isfinite(y_fit) & (y_fit > 0)
        if int(ok.sum()) < 2:
            return pred, {}
        log_y = np.log10(y_fit[ok])
        if curve_model is NCTCurveModel.EXPONENTIAL:
            slope, intercept = np.polyfit(z_fit[ok], log_y, 1)
            pred[valid_all] = np.power(10.0, np.clip(intercept + slope * z_all[valid_all], -4.0, 6.0))
            return pred, {"modelo": "semilog_profundidade", "slope": float(slope), "intercept": float(intercept)}
        else:
            a, b = np.polyfit(np.log10(z_fit[ok]), log_y, 1)
            pred[valid_all] = np.power(10.0, np.clip(a * np.log10(z_all[valid_all]) + b, -4.0, 6.0))
            return pred, {"modelo": "log_log", "A": float(a), "B": float(b)}

    # DEXP: regressão linear simples contra profundidade
    ok = np.isfinite(z_fit) & np.isfinite(y_fit) & (y_fit > 0)
    if int(ok.sum()) < 2:
        return pred, {}
    slope, intercept = np.polyfit(z_fit[ok], y_fit[ok], 1)
    pred[valid_all] = np.maximum(1e-4, intercept + slope * z_all[valid_all])
    return pred, {"modelo": "linear", "slope": float(slope), "intercept": float(intercept)}


def estimar_nct(
    df_logs: pd.DataFrame,
    depth_z: np.ndarray,
    md_array: np.ndarray,
    config: NCTConfig,
    df_litologia: Optional[pd.DataFrame] = None,
) -> Tuple[Optional[str], Optional[str], np.ndarray, np.ndarray, np.ndarray, Dict[str, Any], List[str]]:
    """
    Seleciona o indicador físico (DTC, RES ou DEXP), aplica shale picking e estima a NCT.

    Retorna:
        indicator_type ("DTC" | "RES" | "DEXP" | None),
        source_column (nome da coluna usada),
        observed_values,
        nct_values,
        shale_mask,
        params_dict,
        warnings_list
    """
    warnings: List[str] = []
    n = len(df_logs)
    z = np.asarray(depth_z, dtype=float)

    # 1. Escolha do indicador físico
    indicator_type: Optional[str] = None
    source_col: Optional[str] = None
    observed = np.full(n, np.nan, dtype=float)

    sonic_col = _find_column(df_logs, SONIC_ALIASES)
    res_col = _find_column(df_logs, RESISTIVITY_ALIASES)
    dexp_vals = calcular_dexp(df_logs)

    if config.indicator is NCTIndicator.SONIC:
        if sonic_col:
            indicator_type, source_col = "DTC", sonic_col
            observed = pd.to_numeric(df_logs[sonic_col], errors="coerce").to_numpy(dtype=float)
        else:
            warnings.append("Indicador sônico (DTC) solicitado, mas nenhuma curva sônica foi encontrada.")
    elif config.indicator is NCTIndicator.RESISTIVITY:
        if res_col:
            indicator_type, source_col = "RES", res_col
            observed = pd.to_numeric(df_logs[res_col], errors="coerce").to_numpy(dtype=float)
        else:
            warnings.append("Indicador resistivo (RES/RT90/AT90) solicitado, mas nenhuma curva resistiva foi encontrada.")
    elif config.indicator is NCTIndicator.DEXP:
        if dexp_vals is not None and np.isfinite(dexp_vals).any():
            indicator_type, source_col = "DEXP", "DEXP"
            observed = dexp_vals
        else:
            warnings.append("Indicador DEXP solicitado, mas faltam colunas ROP/RPM/PSB/BS/DENS.")
    else:  # AUTO: DTC -> RES -> DEXP
        if sonic_col:
            indicator_type, source_col = "DTC", sonic_col
            observed = pd.to_numeric(df_logs[sonic_col], errors="coerce").to_numpy(dtype=float)
        elif res_col:
            indicator_type, source_col = "RES", res_col
            observed = pd.to_numeric(df_logs[res_col], errors="coerce").to_numpy(dtype=float)
        elif dexp_vals is not None and np.isfinite(dexp_vals).any():
            indicator_type, source_col = "DEXP", "DEXP"
            observed = dexp_vals
        else:
            warnings.append("Nenhum indicador de compactação (DTC, RES/RT90/AT90 ou DEXP) encontrado nos perfis.")

    shale_mask, shale_method, shale_warnings = identificar_folhelhos(df_logs, md_array, config, df_litologia)
    warnings.extend(shale_warnings)

    if indicator_type is None:
        return None, None, observed, np.full(n, np.nan), shale_mask, {"shale_method": shale_method}, warnings

    # Limpa valores não físicos
    observed = np.where(np.isfinite(observed) & (observed > 0), observed, np.nan)

    # 2. Máscara de ajuste da NCT
    base_fit_mask = np.isfinite(z) & (z > 0) & np.isfinite(observed) & shale_mask
    if config.normal_top_m is not None:
        base_fit_mask &= z >= float(config.normal_top_m)
    if config.normal_base_m is not None:
        base_fit_mask &= z <= float(config.normal_base_m)

    if int(base_fit_mask.sum()) < config.min_points:
        warnings.append(
            f"Amostras insuficientes ({int(base_fit_mask.sum())}) no intervalo/filtro configurado para NCT; "
            "ampliando para todas as amostras válidas do indicador."
        )
        base_fit_mask = np.isfinite(z) & (z > 0) & np.isfinite(observed)
        if int(base_fit_mask.sum()) < 2:
            warnings.append("Dados insuficientes (< 2 pontos) para ajustar a NCT.")
            return indicator_type, source_col, observed, np.full(n, np.nan), shale_mask, {"shale_method": shale_method}, warnings

    # 3. Estratégia de ajuste
    params: Dict[str, Any] = {
        "indicator": indicator_type,
        "source_column": source_col,
        "strategy": config.strategy.value,
        "curve_model": config.curve_model.value,
        "shale_method": shale_method,
        "fit_points": int(base_fit_mask.sum()),
    }

    if config.strategy is NCTStrategy.NORMAL_INTERVAL:
        nct_values, fit_coefs = _fit_curve_closed_form(
            z[base_fit_mask],
            observed[base_fit_mask],
            z,
            indicator_type,
            config.curve_model,
            config.dtc_matrix_us_ft,
        )
        params.update(fit_coefs)
    else:
        # Modo legado do notebook: janela expansiva a partir do topo dos pontos válidos
        nct_values = np.full(n, np.nan, dtype=float)
        z_valid = z[base_fit_mask]
        fixed_depth = float(np.nanmin(z_valid))
        max_depth = float(np.nanmax(z_valid))
        trend_size = max(1.0, float(config.trend_size_m))
        step_size = max(1.0, float(config.step_size_m))

        last_coefs: Dict[str, float] = {}
        last_pred_all: Optional[np.ndarray] = None

        end_depths = np.arange(fixed_depth + trend_size, max_depth + step_size, step_size)
        if end_depths.size == 0:
            end_depths = np.array([max_depth])

        for end_depth in end_depths:
            win_mask = base_fit_mask & (z >= fixed_depth) & (z <= end_depth)
            if int(win_mask.sum()) < max(3, config.min_points):
                continue
            pred_all, coefs = _fit_curve_closed_form(
                z[win_mask],
                observed[win_mask],
                z,
                indicator_type,
                config.curve_model,
                config.dtc_matrix_us_ft,
            )
            if not coefs:
                continue
            fill_mask = (z >= fixed_depth) & (z <= end_depth) & np.isnan(nct_values)
            nct_values[fill_mask] = pred_all[fill_mask]
            last_coefs = coefs
            last_pred_all = pred_all

        if last_pred_all is not None:
            remaining = np.isnan(nct_values)
            nct_values[remaining] = last_pred_all[remaining]
            params.update(last_coefs)
        else:
            # Fallback para ajuste global se janela inicial não teve pontos suficientes
            nct_values, fit_coefs = _fit_curve_closed_form(
                z[base_fit_mask],
                observed[base_fit_mask],
                z,
                indicator_type,
                config.curve_model,
                config.dtc_matrix_us_ft,
            )
            params.update(fit_coefs)

    return indicator_type, source_col, observed, nct_values, shale_mask, params, warnings
