"""Cálculo do gradiente de fratura, calibração por LOT/XLOT e auditoria discreta contra FIT/LOT."""

from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd

from .constantes import PSI_PER_PPG_M, poisson_para_litologia
from .models import FractureConfig, FractureModel

_LOT_TYPES = {"LOT", "XLOT", "MEASURED_FRACTURE_GRADIENT"}


def _extract_test_fields(rec: Any) -> Dict[str, Any]:
    """Normaliza um registro de ensaio FIT/LOT vindo de dataclass ou dicionário JSON."""
    if isinstance(rec, dict):
        test_type = str(rec.get("test_type", "FIT")).strip().upper()
        return {
            "well_id": str(rec.get("well_id", "")),
            "test_id": str(rec.get("test_id", "ENSAIO")),
            "test_type": test_type,
            "md_m": float(rec["md_m"]) if rec.get("md_m") is not None else float(rec["tvd_m"]),
            "tvd_m": float(rec["tvd_m"]) if rec.get("tvd_m") is not None else float(rec["md_m"]),
            "emw_ppg": float(rec.get("emw_reported_ppg", rec.get("emw_ppg"))),
        }
    test_type = str(getattr(rec.test_type, "value", rec.test_type)).strip().upper()
    return {
        "well_id": str(getattr(rec, "well_id", "")),
        "test_id": str(getattr(rec, "test_id", "ENSAIO")),
        "test_type": test_type,
        "md_m": float(getattr(rec, "md_m", getattr(rec, "tvd_m"))),
        "tvd_m": float(getattr(rec, "tvd_m")),
        "emw_ppg": float(getattr(rec, "emw_reported_ppg")),
    }


def calibrar_k_com_lots(
    tvd_emw: np.ndarray,
    grad_obg: np.ndarray,
    grad_pp: np.ndarray,
    integrity_tests: Optional[Iterable[Any]],
) -> Tuple[Optional[float], List[Dict[str, Any]], List[str]]:
    """
    Calibra a razão de tensão efetiva K exclusivamente a partir de ensaios destrutivos
    de medição direta de fratura (LOT / XLOT / MEASURED_FRACTURE_GRADIENT):

      K_i = (EMW_LOT,i - G_pp(z_i)) / (G_ov(z_i) - G_pp(z_i))

    Regra física rigorosa: ensaios FIT NUNCA são usados para calibrar K porque
    representam apenas um limite inferior sem abertura de fratura.
    """
    warnings: List[str] = []
    if not integrity_tests:
        return None, [], warnings

    tvd = np.asarray(tvd_emw, dtype=float)
    gov = np.asarray(grad_obg, dtype=float)
    gpp = np.asarray(grad_pp, dtype=float)
    valid = np.isfinite(tvd) & np.isfinite(gov) & np.isfinite(gpp) & (tvd > 0)
    if not np.any(valid):
        return None, [], warnings

    order = np.argsort(tvd[valid])
    tvd_v = tvd[valid][order]
    gov_v = gov[valid][order]
    gpp_v = gpp[valid][order]
    tvd_min, tvd_max = float(tvd_v[0]), float(tvd_v[-1])

    k_samples: List[float] = []
    calibration_details: List[Dict[str, Any]] = []

    for rec in integrity_tests:
        fields = _extract_test_fields(rec)
        if fields["test_type"] not in _LOT_TYPES:
            continue
        z = fields["tvd_m"]
        emw = fields["emw_ppg"]
        if not (tvd_min <= z <= tvd_max):
            warnings.append(
                f"Ensaio {fields['test_type']} {fields['test_id']} (TVD {z:.1f} m) fora do intervalo do perfil para calibração de K."
            )
            continue
        obg_z = float(np.interp(z, tvd_v, gov_v))
        pp_z = float(np.interp(z, tvd_v, gpp_v))
        denom = obg_z - pp_z
        if denom <= 0.1:
            continue
        k_raw = (emw - pp_z) / denom
        k_clamped = float(np.clip(k_raw, 0.15, 0.95))
        if abs(k_clamped - k_raw) > 1e-6:
            warnings.append(
                f"K calibrado no {fields['test_type']} {fields['test_id']} ({k_raw:.3f}) foi limitado à faixa física [0.15, 0.95]."
            )
        k_samples.append(k_clamped)
        calibration_details.append(
            {
                "test_id": fields["test_id"],
                "test_type": fields["test_type"],
                "tvd_m": round(z, 2),
                "emw_ppg": round(emw, 3),
                "obg_ppg": round(obg_z, 3),
                "pp_ppg": round(pp_z, 3),
                "k_inferred": round(k_clamped, 4),
            }
        )

    if not k_samples:
        return None, calibration_details, warnings

    # Conservador: usa o menor K inferido entre os LOTs disponíveis para não superestimar o gradiente de fratura
    k_calibrated = float(min(k_samples))
    return k_calibrated, calibration_details, warnings


def calcular_gradiente_fratura(
    tvd_emw: np.ndarray,
    grad_obg: np.ndarray,
    grad_pp: np.ndarray,
    config: FractureConfig,
    lithology_series: Optional[np.ndarray] = None,
) -> Tuple[pd.DataFrame, List[str]]:
    """
    Calcula o gradiente de fratura (ppg) e pressão de fratura (psi):
      - EATON_POISSON:     K = nu / (1 - nu)
      - MATTHEWS_KELLY_K:  K = stress_ratio_k
      - LITHOLOGY_POISSON: nu(z) por camada litológica -> K(z) = nu(z) / (1 - nu(z))

    Fórmula unificada: Gf = Gpp + K * (Gov - Gpp)
    """
    warnings: List[str] = []
    gov = np.asarray(grad_obg, dtype=float)
    gpp = np.asarray(grad_pp, dtype=float)
    tvd = np.asarray(tvd_emw, dtype=float)
    n = len(tvd)

    if config.model is FractureModel.MATTHEWS_KELLY_K:
        k_arr = np.full(n, float(config.stress_ratio_k), dtype=float)
        nu_arr = k_arr / (1.0 + k_arr)
    elif config.model is FractureModel.LITHOLOGY_POISSON and lithology_series is not None:
        nu_arr = np.array(
            [poisson_para_litologia(val, default=config.poisson_ratio) for val in lithology_series],
            dtype=float,
        )
        k_arr = nu_arr / (1.0 - nu_arr)
    else:
        if config.model is FractureModel.LITHOLOGY_POISSON:
            warnings.append(
                "Modelo de fratura por litologia solicitado sem coluna litológica; usando Poisson global."
            )
        nu_val = float(np.clip(config.poisson_ratio, 0.05, 0.49))
        nu_arr = np.full(n, nu_val, dtype=float)
        k_arr = nu_arr / (1.0 - nu_arr)

    grad_frat = gpp + k_arr * (gov - gpp)
    grad_frat = np.where(np.isfinite(grad_frat) & (grad_frat > 0), grad_frat, np.nan)
    pf_psi = np.where(np.isfinite(grad_frat) & (tvd > 0), grad_frat * PSI_PER_PPG_M * tvd, np.nan)
    sv_eff_psi = np.where(
        np.isfinite(gov) & np.isfinite(gpp) & (tvd > 0),
        (gov - gpp) * PSI_PER_PPG_M * tvd,
        np.nan,
    )

    df_out = pd.DataFrame(
        {
            "Poisson_Usado": nu_arr,
            "K_Tenso_Efetiva": k_arr,
            "Grad_Fratura": grad_frat,
            "Pf_psi": pf_psi,
            "Sigma_v_eff_psi": sv_eff_psi,
        }
    )
    return df_out, warnings


def auditar_fratura_com_fits(
    df_geo: pd.DataFrame,
    fit_records: Optional[Iterable[Any]],
) -> List[Dict[str, Any]]:
    """
    Compara pontos discretos de FIT/LOT/XLOT contra o perfil calculado de Grad_Fratura
    e Grad_Poros sem interpolar os ensaios como curva de fratura.
    """
    if not fit_records or df_geo is None or df_geo.empty:
        return []

    valid = df_geo[["TVD", "Grad_Fratura", "Grad_Poros"]].dropna(subset=["TVD"]).sort_values("TVD")
    if valid.empty:
        return []

    tvd_min = float(valid["TVD"].min())
    tvd_max = float(valid["TVD"].max())

    fg_valid = valid.dropna(subset=["Grad_Fratura"])
    pp_valid = valid.dropna(subset=["Grad_Poros"])

    audits: List[Dict[str, Any]] = []
    for rec in fit_records:
        fields = _extract_test_fields(rec)
        tvd_fit = fields["tvd_m"]
        emw_fit = fields["emw_ppg"]
        tipo = fields["test_type"]
        dentro_intervalo = tvd_min <= tvd_fit <= tvd_max

        fg_model = None
        pp_model = None
        delta_fg = None
        consistente = None
        status = "FORA_DO_INTERVALO_DO_LOG"

        if dentro_intervalo:
            if not fg_valid.empty:
                fg_model = float(np.interp(tvd_fit, fg_valid["TVD"].to_numpy(), fg_valid["Grad_Fratura"].to_numpy()))
                delta_fg = fg_model - emw_fit
                if tipo in _LOT_TYPES:
                    consistente = abs(delta_fg) <= 0.35
                    status = (
                        "CALIBRADO (|FG - LOT| <= 0.35 ppg)"
                        if consistente
                        else "DIVERGENTE (|FG - LOT| > 0.35 ppg — revisar K/OBG)"
                    )
                else:
                    consistente = fg_model >= emw_fit - 0.05
                    status = (
                        "CONSISTENTE (FG >= FIT)"
                        if consistente
                        else "ATENCAO (FG < FIT — revisar K/Poisson ou OBG)"
                    )
            if not pp_valid.empty:
                pp_model = float(np.interp(tvd_fit, pp_valid["TVD"].to_numpy(), pp_valid["Grad_Poros"].to_numpy()))

        audits.append(
            {
                "Poço": fields["well_id"],
                "Ensaio": fields["test_id"],
                "Tipo": tipo,
                "TVD (m)": round(tvd_fit, 2),
                "EMW Ensaio (ppg)": round(emw_fit, 3),
                "Grad_Fratura Modelo (ppg)": None if fg_model is None else round(fg_model, 3),
                "Grad_Poros Modelo (ppg)": None if pp_model is None else round(pp_model, 3),
                "Delta (FG - Ensaio) (ppg)": None if delta_fg is None else round(delta_fg, 3),
                "Consistente": consistente,
                "Status": status,
            }
        )
    return audits
