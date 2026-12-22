"""Estimativa de pressão de poros pelo método de Eaton (sônico, resistivo e d-exp)."""

from typing import List, Optional, Tuple

import numpy as np
import pandas as pd

from .constantes import PSI_PER_PPG_M
from .models import EatonConfig


def calcular_pressao_poros_eaton(
    tvd_emw: np.ndarray,
    grad_obg: np.ndarray,
    grad_hydro: np.ndarray,
    observed: np.ndarray,
    nct_values: np.ndarray,
    indicator_type: str,
    config: EatonConfig,
    shale_mask: Optional[np.ndarray] = None,
) -> Tuple[pd.DataFrame, List[str]]:
    """
    Aplica a equação de Eaton:
      - Sônico (DTC):      Gpp = Gov - (Gov - Gn) * (DTC_n / DTC) ** n_sonic
      - Resistivo (RES):   Gpp = Gov - (Gov - Gn) * (RT / RT_n) ** n_res
      - D-Exponent (DEXP): Gpp = Gov - (Gov - Gn) * (DEXP / DEXP_n) ** n_dexp

    Quando ``evaluate_only_in_shales=True`` e há máscara de folhelho válida,
    avalia Eaton nos folhelhos e interpola suavemente através de camadas não-folhelho
    (evitando artefatos de resistividade/velocidade em arenitos e carbonatos).
    """
    warnings: List[str] = []
    gov = np.asarray(grad_obg, dtype=float)
    gn = np.asarray(grad_hydro, dtype=float)
    obs = np.asarray(observed, dtype=float)
    nct = np.asarray(nct_values, dtype=float)
    tvd = np.asarray(tvd_emw, dtype=float)
    n = len(tvd)

    with np.errstate(divide="ignore", invalid="ignore"):
        if indicator_type == "DTC":
            ratio = np.where((obs > 0) & (nct > 0), nct / obs, np.nan)
            exponent = float(config.sonic_exponent)
        elif indicator_type == "RES":
            ratio = np.where((obs > 0) & (nct > 0), obs / nct, np.nan)
            exponent = float(config.resistivity_exponent)
        elif indicator_type == "DEXP":
            ratio = np.where((obs > 0) & (nct > 0), obs / nct, np.nan)
            exponent = float(config.dexp_exponent)
        else:
            raise ValueError(f"Indicador Eaton não suportado: {indicator_type!r}")

        grad_pp_bruto = gov - (gov - gn) * np.power(ratio, exponent)

    grad_pp = grad_pp_bruto.copy()
    pp_fonte = np.full(n, "EATON", dtype=object)

    # Restringe avaliação de Eaton aos folhelhos quando habilitado
    apply_shale_only = (
        config.evaluate_only_in_shales
        and shale_mask is not None
        and np.any(shale_mask)
        and not np.all(shale_mask)
    )
    if apply_shale_only:
        shale_bool = np.asarray(shale_mask, dtype=bool)
        grad_pp[~shale_bool] = np.nan
        pp_fonte[shale_bool] = "EATON_FOLHELHO"
        pp_fonte[~shale_bool] = "INTERPOLADO_NAO_FOLHELHO"

    # Limpeza e sanity checks físicos nos pontos avaliados
    negativos = np.isfinite(grad_pp) & (grad_pp <= 0)
    if np.any(negativos):
        warnings.append(
            f"Eaton ({indicator_type}): {int(negativos.sum())} amostras produziram Gpp <= 0 ppg e foram marcadas como NaN."
        )
        grad_pp[negativos] = np.nan

    if config.floor_to_hydrostatic:
        abaixo_hidro = np.isfinite(grad_pp) & np.isfinite(gn) & (grad_pp < gn)
        if np.any(abaixo_hidro):
            grad_pp[abaixo_hidro] = gn[abaixo_hidro]

    if config.clip_to_overburden:
        acima_obg = np.isfinite(grad_pp) & np.isfinite(gov) & (grad_pp > gov)
        if np.any(acima_obg):
            warnings.append(
                f"Eaton ({indicator_type}): {int(acima_obg.sum())} amostras excederam o gradiente de sobrecarga "
                "e foram limitadas ao OBG."
            )
            grad_pp[acima_obg] = gov[acima_obg]

    # Interpola através de camadas não-folhelho / lacunas internas mantendo limites do trecho válido
    if apply_shale_only:
        valid_idx = np.where(np.isfinite(grad_pp) & np.isfinite(tvd))[0]
        if valid_idx.size >= 2:
            first_i, last_i = int(valid_idx[0]), int(valid_idx[-1])
            inner = slice(first_i, last_i + 1)
            grad_pp[inner] = np.interp(tvd[inner], tvd[valid_idx], grad_pp[valid_idx])

    pp_psi = np.where(np.isfinite(grad_pp) & (tvd > 0), grad_pp * PSI_PER_PPG_M * tvd, np.nan)

    df_out = pd.DataFrame(
        {
            "Eaton_Ratio": ratio,
            "Grad_Poros_Bruto": grad_pp_bruto,
            "Grad_Poros": grad_pp,
            "Pp_psi": pp_psi,
            "Fonte_PP": pp_fonte,
        }
    )
    return df_out, warnings
