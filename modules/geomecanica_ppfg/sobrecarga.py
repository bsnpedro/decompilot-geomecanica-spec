"""Cálculo de referenciais verticais, pressão hidrostática e sobrecarga (OBG/Sv)."""

from typing import List, Optional, Tuple

import numpy as np
import pandas as pd

from modules.trajetoria import interpolar_dls_por_md, interpolar_tvd_por_md

from .constantes import FT_PER_M, PPG_PER_GCC, PSI_PER_PPG_M
from .models import (
    DepthAxisType,
    DepthReferenceType,
    OverburdenConfig,
    OverburdenTopModel,
    WellDatumConfig,
    WellEnvironment,
)


def resolver_profundidades(
    depth_raw: np.ndarray,
    datum: WellDatumConfig,
    df_trajetoria: Optional[pd.DataFrame] = None,
) -> Tuple[pd.DataFrame, List[str]]:
    """
    Converte a profundidade bruta do perfil para MD, TVD (no datum do poço),
    TVD_BML (abaixo do terreno/fundo do mar), TVD_EMW (para conversão psi<->ppg) e DLS.
    """
    warnings: List[str] = []
    depth = np.asarray(depth_raw, dtype=float)

    if datum.environment is WellEnvironment.ONSHORE and datum.water_depth_m > 0:
        warnings.append(
            f"Poço configurado como onshore; lâmina d'água informada ({datum.water_depth_m:.1f} m) foi zerada."
        )

    air_gap = max(0.0, float(datum.air_gap_m))
    water_depth = datum.effective_water_depth_m

    # 1. Resolve MD e TVD no referencial original do log
    if datum.depth_axis is DepthAxisType.MD:
        md_m = depth.copy()
        if df_trajetoria is not None and not df_trajetoria.empty:
            tvd_input = interpolar_tvd_por_md(df_trajetoria, md_m)
            dls = interpolar_dls_por_md(df_trajetoria, md_m)
        else:
            tvd_input = md_m.copy()
            dls = np.zeros_like(md_m, dtype=float)
            warnings.append(
                "Trajetória direcional não fornecida; assumindo poço vertical (TVD = MD, DLS = 0)."
            )
    else:
        tvd_input = depth.copy()
        md_m = depth.copy()
        dls = np.zeros_like(md_m, dtype=float)

    # 2. Alinha referencial vertical (RKB, MSL, BML, GL)
    if datum.environment is WellEnvironment.OFFSHORE:
        if datum.depth_reference is DepthReferenceType.RKB:
            tvd_rkb = tvd_input
            tvd_msl = tvd_rkb - air_gap
            tvd_bml = tvd_msl - water_depth
        elif datum.depth_reference is DepthReferenceType.MSL:
            tvd_msl = tvd_input
            tvd_rkb = tvd_msl + air_gap
            tvd_bml = tvd_msl - water_depth
        else:  # BML ou GL tratado como seafloor
            tvd_bml = tvd_input
            tvd_msl = tvd_bml + water_depth
            tvd_rkb = tvd_msl + air_gap
        tvd_fluid_col = np.maximum(tvd_msl, 0.0)
    else:
        if datum.depth_reference is DepthReferenceType.RKB:
            tvd_rkb = tvd_input
            tvd_bml = tvd_rkb - air_gap
        else:  # GL / BML / MSL tratado como superfície do terreno
            tvd_bml = tvd_input
            tvd_rkb = tvd_bml + air_gap
        tvd_msl = tvd_bml
        tvd_fluid_col = np.maximum(tvd_bml, 0.0)

    # Profundidade de referência para EMW (ppg): sempre RKB quando air_gap > 0 ou ref == RKB
    tvd_emw = tvd_rkb if datum.depth_reference is DepthReferenceType.RKB or air_gap > 0 else tvd_msl

    df_depth = pd.DataFrame(
        {
            "MD": md_m,
            "TVD": tvd_emw,
            "TVD_RKB": tvd_rkb,
            "TVD_MSL": tvd_msl,
            "TVD_BML": tvd_bml,
            "TVD_Fluido_m": tvd_fluid_col,
            "DLS": dls,
        }
    )
    return df_depth, warnings


def _padronizar_rhob_gcc(rhob_raw: np.ndarray) -> Tuple[np.ndarray, bool]:
    """Converte RHOB de kg/m³ para g/cm³ se a mediana for > 50."""
    rhob = np.asarray(rhob_raw, dtype=float).copy()
    valid = rhob[np.isfinite(rhob) & (rhob > 0)]
    converted = False
    if valid.size > 0 and float(np.nanmedian(valid)) > 50.0:
        rhob = rhob / 1000.0
        converted = True
    rhob = np.where((rhob > 0.5) & (rhob < 4.5), rhob, np.nan)
    return rhob, converted


def _pressao_rocha_acima_topo_psi(
    depth_bml_m: np.ndarray,
    config: OverburdenConfig,
    rho_topo_gcc: float,
) -> np.ndarray:
    """Estima a sobrecarga de rocha (psi) para sedimentos acima do topo do RHOB medido."""
    s_m = np.maximum(depth_bml_m, 0.0)
    if config.top_model is OverburdenTopModel.AMOCO:
        s_ft = s_m * FT_PER_M
        pavg_ppg = config.amoco_base_ppg + np.power(s_ft / config.amoco_scale_ft, config.amoco_exponent)
        return PSI_PER_PPG_M * pavg_ppg * s_m
    return PSI_PER_PPG_M * (rho_topo_gcc * PPG_PER_GCC) * s_m


def calcular_hidrostatica_e_sobrecarga(
    df_depth: pd.DataFrame,
    rhob_raw: Optional[np.ndarray],
    datum: WellDatumConfig,
    obg_config: OverburdenConfig,
) -> Tuple[pd.DataFrame, List[str], dict]:
    """
    Calcula pressão/gradiente hidrostático (incluindo lâmina d'água offshore) e
    tensão vertical de sobrecarga Sv / Grad_Sobrecarga (ppg).
    """
    warnings: List[str] = []
    meta: dict = {}

    tvd_emw = df_depth["TVD"].to_numpy(dtype=float)
    tvd_bml = df_depth["TVD_BML"].to_numpy(dtype=float)
    tvd_fluid = df_depth["TVD_Fluido_m"].to_numpy(dtype=float)
    n = len(df_depth)

    # 1. Hidrostática (corrigida: inclui lâmina d'água em poços offshore)
    rho_fluid_gcc = datum.effective_fluid_density_gcc
    ppg_fluid = rho_fluid_gcc * PPG_PER_GCC
    p_hydro_psi = PSI_PER_PPG_M * ppg_fluid * tvd_fluid

    with np.errstate(divide="ignore", invalid="ignore"):
        grad_hydro = np.where(tvd_emw > 0, p_hydro_psi / (PSI_PER_PPG_M * tvd_emw), np.nan)

    # 2. Coluna d'água para sobrecarga (apenas offshore)
    water_depth = datum.effective_water_depth_m
    tvd_msl = df_depth["TVD_MSL"].to_numpy(dtype=float)
    if datum.environment is WellEnvironment.OFFSHORE and water_depth > 0:
        agua_ate_ponto = np.clip(tvd_msl, 0.0, water_depth)
        sv_water_psi = PSI_PER_PPG_M * ppg_fluid * agua_ate_ponto
    else:
        sv_water_psi = np.zeros(n, dtype=float)

    # 3. Sobrecarga de rocha (acima do topo do log + integração trapezoidal de RHOB)
    fonte_obg = np.full(n, "ESTIMADO_RASO", dtype=object)

    if rhob_raw is None:
        warnings.append(
            "Curva RHOB ausente; sobrecarga calculada integralmente pelo modelo de compactação."
        )
        rho_topo_gcc = obg_config.shallow_density_gcc or 2.15
        sv_rock_psi = _pressao_rocha_acima_topo_psi(tvd_bml, obg_config, rho_topo_gcc)
        fonte_obg[:] = "AMOCO" if obg_config.top_model is OverburdenTopModel.AMOCO else "ESTIMADO_RASO"
        rhob_used = np.full(n, np.nan, dtype=float)
        meta["rhob_converted_from_kgm3"] = False
        meta["rho_topo_gcc"] = rho_topo_gcc
    else:
        rhob_gcc, converted = _padronizar_rhob_gcc(rhob_raw)
        meta["rhob_converted_from_kgm3"] = converted
        if converted:
            warnings.append("RHOB detectado em kg/m³ (mediana > 50) e convertido automaticamente para g/cm³.")

        valid_idx = np.where(np.isfinite(rhob_gcc) & (tvd_bml >= 0))[0]
        if valid_idx.size == 0:
            warnings.append(
                "RHOB sem amostras válidas abaixo da superfície; usando apenas modelo de sobrecarga."
            )
            rho_topo_gcc = obg_config.shallow_density_gcc or 2.15
            sv_rock_psi = _pressao_rocha_acima_topo_psi(tvd_bml, obg_config, rho_topo_gcc)
            fonte_obg[:] = "AMOCO" if obg_config.top_model is OverburdenTopModel.AMOCO else "ESTIMADO_RASO"
            rhob_used = rhob_gcc
            meta["rho_topo_gcc"] = rho_topo_gcc
        else:
            first_idx = int(valid_idx[0])
            last_idx = int(valid_idx[-1])

            # Densidade rasa representativa acima do primeiro ponto válido de RHOB
            if obg_config.shallow_density_gcc is not None and obg_config.shallow_density_gcc > 0:
                rho_topo_gcc = float(obg_config.shallow_density_gcc)
            else:
                amostra_topo = rhob_gcc[valid_idx[: min(15, valid_idx.size)]]
                rho_topo_gcc = float(np.clip(np.nanmedian(amostra_topo), 1.60, 2.25))

            meta["rho_topo_gcc"] = round(rho_topo_gcc, 4)
            meta["rhob_top_tvd_bml_m"] = round(float(tvd_bml[first_idx]), 2)
            meta["rhob_base_tvd_bml_m"] = round(float(tvd_bml[last_idx]), 2)

            # Interpola apenas buracos internos do RHOB entre first_idx e last_idx
            rhob_interp = rhob_gcc.copy()
            valid_x = tvd_bml[valid_idx]
            valid_y = rhob_gcc[valid_idx]
            if valid_idx.size > 1:
                inner_slice = slice(first_idx, last_idx + 1)
                rhob_interp[inner_slice] = np.interp(tvd_bml[inner_slice], valid_x, valid_y)
                if last_idx < n - 1:
                    rhob_interp[last_idx + 1 :] = valid_y[-1]
            else:
                rhob_interp[first_idx:] = valid_y[0]

            # 3a. Trecho acima do topo do RHOB (0 .. first_idx)
            sv_top_curve = _pressao_rocha_acima_topo_psi(tvd_bml, obg_config, rho_topo_gcc)
            sv_rock_psi = sv_top_curve.copy()
            top_label = "AMOCO" if obg_config.top_model is OverburdenTopModel.AMOCO else "ESTIMADO_RASO"
            fonte_obg[:first_idx] = top_label

            # 3b. Integração trapezoidal ponderada por ΔTVD_BML abaixo do topo do RHOB
            sv_offset = float(sv_top_curve[first_idx])
            z_sub = tvd_bml[first_idx:]
            rho_sub = rhob_interp[first_idx:]
            dz = np.diff(z_sub, prepend=z_sub[0])
            dz = np.maximum(dz, 0.0)
            rho_mid = 0.5 * (rho_sub + np.roll(rho_sub, 1))
            rho_mid[0] = rho_sub[0]
            d_sv = PSI_PER_PPG_M * (rho_mid * PPG_PER_GCC) * dz
            d_sv[0] = 0.0

            sv_rock_psi[first_idx:] = sv_offset + np.cumsum(d_sv)
            fonte_obg[first_idx : last_idx + 1] = "RHOB"
            if last_idx < n - 1:
                fonte_obg[last_idx + 1 :] = "RHOB_EXTRAPOLADO"
            rhob_used = rhob_interp

    sv_total_psi = sv_water_psi + sv_rock_psi
    with np.errstate(divide="ignore", invalid="ignore"):
        grad_obg = np.where(tvd_emw > 0, sv_total_psi / (PSI_PER_PPG_M * tvd_emw), np.nan)

    df_out = pd.DataFrame(
        {
            "RHOB_gcc": rhob_used,
            "P_Hidrostatica_psi": p_hydro_psi,
            "Sv_psi": sv_total_psi,
            "Grad_Hidrostatico": grad_hydro,
            "Grad_Sobrecarga": grad_obg,
            "Fonte_OBG": fonte_obg,
        }
    )
    meta["fluid_density_gcc"] = rho_fluid_gcc
    meta["fluid_gradient_ppg"] = round(ppg_fluid, 4)
    meta["top_model"] = obg_config.top_model.value
    return df_out, warnings, meta
