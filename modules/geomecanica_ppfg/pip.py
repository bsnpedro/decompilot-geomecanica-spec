"""Cálculo da Pressão Interna Potencial (PIP) com suporte a múltiplas zonas de fluxo e margem de segurança."""

from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd

from .constantes import PSI_PER_PPG_M
from .models import PIPConfig


def _interp_tvd_from_df(df_geo: pd.DataFrame, md_val: float) -> Tuple[float, bool]:
    """Projeta uma profundidade MD para TVD usando o DataFrame geomecânico."""
    if "MD" in df_geo.columns and "TVD" in df_geo.columns:
        valid = df_geo[["MD", "TVD"]].dropna().sort_values("MD")
        if not valid.empty:
            tvd_val = float(np.interp(md_val, valid["MD"].to_numpy(dtype=float), valid["TVD"].to_numpy(dtype=float)))
            return tvd_val, True
    return float(md_val), False


def _interp_pp_at_tvd(df_geo: pd.DataFrame, tvd_target: float) -> Tuple[float, Optional[str]]:
    """Interpola Grad_Poros (ou fallback hidrostático) na profundidade TVD informada."""
    valid_pp = df_geo[["TVD", "Grad_Poros"]].dropna().sort_values("TVD")
    if not valid_pp.empty:
        return (
            float(np.interp(tvd_target, valid_pp["TVD"].to_numpy(dtype=float), valid_pp["Grad_Poros"].to_numpy(dtype=float))),
            None,
        )
    if "Grad_Hidrostatico" in df_geo.columns:
        valid_hydro = df_geo[["TVD", "Grad_Hidrostatico"]].dropna().sort_values("TVD")
        if not valid_hydro.empty:
            pp_val = float(
                np.interp(tvd_target, valid_hydro["TVD"].to_numpy(dtype=float), valid_hydro["Grad_Hidrostatico"].to_numpy(dtype=float))
            )
            return pp_val, f"Grad_Poros indisponível em TVD {tvd_target:.1f} m; usando hidrostático ({pp_val:.2f} ppg)."
    return 8.6, f"Grad_Poros e hidrostático indisponíveis em TVD {tvd_target:.1f} m; usando fallback 8.60 ppg."


def detectar_profundidade_reservatorio(
    df_geo: pd.DataFrame,
    config: PIPConfig,
    df_litologia: Optional[pd.DataFrame] = None,
) -> Tuple[float, str, List[str]]:
    """
    Determina a profundidade TVD do topo do reservatório/zona de fluxo principal para o cálculo da PIP.
    Prioridade:
      1. reservoir_tvd_m explícito no PIPConfig
      2. reservoir_md_m projetado via TVD do DataFrame
      3. Topo da zona mais rasa com Zona_Fluxo == True em df_litologia
      4. Base (maior TVD) do perfil analisado (com aviso explícito)
    """
    warnings: List[str] = []

    if config.reservoir_tvd_m is not None and config.reservoir_tvd_m > 0:
        return float(config.reservoir_tvd_m), "TVD informada manualmente", warnings

    if config.reservoir_md_m is not None and config.reservoir_md_m > 0:
        tvd_res, converted = _interp_tvd_from_df(df_geo, float(config.reservoir_md_m))
        if converted:
            return tvd_res, f"MD {config.reservoir_md_m:.1f} m convertida para TVD", warnings
        return float(config.reservoir_md_m), "MD informada (assumida igual a TVD)", warnings

    if df_litologia is not None and not df_litologia.empty and "Zona_Fluxo" in df_litologia.columns:
        zonas_fluxo = df_litologia[df_litologia["Zona_Fluxo"] == True]
        if not zonas_fluxo.empty:
            top_md_fluxo = float(zonas_fluxo["Top_MD"].min())
            tvd_res, _ = _interp_tvd_from_df(df_geo, top_md_fluxo)
            return tvd_res, f"Topo da Zona_Fluxo na tabela geológica (MD {top_md_fluxo:.1f} m)", warnings

    tvd_max = float(np.nanmax(df_geo["TVD"].to_numpy(dtype=float)))
    warnings.append(
        f"Profundidade de reservatório/zona de fluxo não informada; usando a base do perfil (TVD {tvd_max:.1f} m) para cálculo da PIP."
    )
    return tvd_max, "Base do perfil (fallback automático)", warnings


def resolver_zonas_fluxo(
    df_geo: pd.DataFrame,
    config: PIPConfig,
    df_litologia: Optional[pd.DataFrame] = None,
    flow_zones: Optional[Iterable[Dict[str, Any]]] = None,
) -> Tuple[List[Dict[str, Any]], str, List[str]]:
    """
    Resolve todas as zonas de fluxo/reservatórios que geram curvas de PIP.

    Retorna:
      - lista de dicionários normalizados:
        {zone_id, top_md_m, top_tvd_m, reservoir_pp_ppg, reservoir_p_psi, source}
      - descrição da origem principal
      - lista de avisos técnicos
    """
    warnings: List[str] = []
    zonas_resolvidas: List[Dict[str, Any]] = []

    # 1. Zonas explícitas fornecidas pelo contrato/API
    if flow_zones:
        for idx, z in enumerate(flow_zones, start=1):
            zone_id = str(z.get("zone_id") or z.get("name") or f"Zona_Fluxo_{idx}")
            top_tvd = z.get("top_tvd_m")
            top_md = z.get("top_md_m")
            if top_tvd is not None and float(top_tvd) > 0:
                tvd_val = float(top_tvd)
                md_val = float(top_md) if top_md is not None else tvd_val
            elif top_md is not None and float(top_md) > 0:
                md_val = float(top_md)
                tvd_val, _ = _interp_tvd_from_df(df_geo, md_val)
            else:
                continue

            pp_override = z.get("pore_pressure_ppg_override")
            if pp_override is None:
                pp_override = config.reservoir_pp_ppg_override

            if pp_override is not None and float(pp_override) > 0:
                pp_val = float(pp_override)
                pp_source = "override_manual"
            else:
                pp_val, w_pp = _interp_pp_at_tvd(df_geo, tvd_val)
                pp_source = "perfil_grad_poros"
                if w_pp:
                    warnings.append(w_pp)

            zonas_resolvidas.append(
                {
                    "zone_id": zone_id,
                    "top_md_m": round(md_val, 3),
                    "top_tvd_m": round(tvd_val, 3),
                    "reservoir_pp_ppg": round(pp_val, 4),
                    "reservoir_p_psi": round(tvd_val * pp_val * PSI_PER_PPG_M, 2),
                    "pressure_source": pp_source,
                    "source": "flow_zones_explicito",
                }
            )
        if zonas_resolvidas:
            zonas_resolvidas.sort(key=lambda item: item["top_tvd_m"])
            origem = f"{len(zonas_resolvidas)} zona(s) de fluxo explícita(s)"
            return zonas_resolvidas, origem, warnings

    # 2. Override manual único em PIPConfig
    if (config.reservoir_tvd_m is not None and config.reservoir_tvd_m > 0) or (
        config.reservoir_md_m is not None and config.reservoir_md_m > 0
    ):
        res_tvd, origem_res, w_res = detectar_profundidade_reservatorio(df_geo, config, df_litologia=None)
        warnings.extend(w_res)
        md_val = float(config.reservoir_md_m) if config.reservoir_md_m is not None else res_tvd
        if config.reservoir_pp_ppg_override is not None and config.reservoir_pp_ppg_override > 0:
            pp_val = float(config.reservoir_pp_ppg_override)
            pp_source = "override_manual"
        else:
            pp_val, w_pp = _interp_pp_at_tvd(df_geo, res_tvd)
            pp_source = "perfil_grad_poros"
            if w_pp:
                warnings.append(w_pp)
        zonas_resolvidas.append(
            {
                "zone_id": "Reservatorio_Manual",
                "top_md_m": round(md_val, 3),
                "top_tvd_m": round(res_tvd, 3),
                "reservoir_pp_ppg": round(pp_val, 4),
                "reservoir_p_psi": round(res_tvd * pp_val * PSI_PER_PPG_M, 2),
                "pressure_source": pp_source,
                "source": origem_res,
            }
        )
        return zonas_resolvidas, origem_res, warnings

    # 3. Tabela geológica (todas as zonas com Zona_Fluxo == True)
    if df_litologia is not None and not df_litologia.empty and "Zona_Fluxo" in df_litologia.columns:
        zonas_fluxo = df_litologia[df_litologia["Zona_Fluxo"] == True].sort_values("Top_MD")
        if not zonas_fluxo.empty:
            if not config.use_multi_zone_envelope:
                zonas_fluxo = zonas_fluxo.iloc[[0]]
            for idx, (_, row) in enumerate(zonas_fluxo.iterrows(), start=1):
                top_md = float(row["Top_MD"])
                tvd_val, _ = _interp_tvd_from_df(df_geo, top_md)
                label = str(row.get("Lithology_Type") or f"Zona_Fluxo_{idx}").strip()
                if config.reservoir_pp_ppg_override is not None and config.reservoir_pp_ppg_override > 0:
                    pp_val = float(config.reservoir_pp_ppg_override)
                    pp_source = "override_manual"
                else:
                    pp_val, w_pp = _interp_pp_at_tvd(df_geo, tvd_val)
                    pp_source = "perfil_grad_poros"
                    if w_pp:
                        warnings.append(w_pp)
                zonas_resolvidas.append(
                    {
                        "zone_id": label,
                        "top_md_m": round(top_md, 3),
                        "top_tvd_m": round(tvd_val, 3),
                        "reservoir_pp_ppg": round(pp_val, 4),
                        "reservoir_p_psi": round(tvd_val * pp_val * PSI_PER_PPG_M, 2),
                        "pressure_source": pp_source,
                        "source": f"Tabela geológica (MD {top_md:.1f} m)",
                    }
                )
            zonas_resolvidas.sort(key=lambda item: item["top_tvd_m"])
            origem = (
                f"Envoltória de {len(zonas_resolvidas)} zona(s) de fluxo da tabela geológica "
                f"(topo mais raso MD {zonas_resolvidas[0]['top_md_m']:.1f} m)"
            )
            return zonas_resolvidas, origem, warnings

    # 4. Fallback automático para a base do perfil
    res_tvd, origem_res, w_res = detectar_profundidade_reservatorio(df_geo, config, df_litologia=None)
    warnings.extend(w_res)
    if config.reservoir_pp_ppg_override is not None and config.reservoir_pp_ppg_override > 0:
        pp_val = float(config.reservoir_pp_ppg_override)
        pp_source = "override_manual"
    else:
        pp_val, w_pp = _interp_pp_at_tvd(df_geo, res_tvd)
        pp_source = "perfil_grad_poros"
        if w_pp:
            warnings.append(w_pp)
    md_max = float(np.nanmax(df_geo["MD"].to_numpy(dtype=float))) if "MD" in df_geo.columns else res_tvd
    zonas_resolvidas.append(
        {
            "zone_id": "Base_Perfil_Fallback",
            "top_md_m": round(md_max, 3),
            "top_tvd_m": round(res_tvd, 3),
            "reservoir_pp_ppg": round(pp_val, 4),
            "reservoir_p_psi": round(res_tvd * pp_val * PSI_PER_PPG_M, 2),
            "pressure_source": pp_source,
            "source": origem_res,
        }
    )
    return zonas_resolvidas, origem_res, warnings


def calcular_pip_detalhado(
    df_geo: pd.DataFrame,
    config: PIPConfig,
    df_litologia: Optional[pd.DataFrame] = None,
    flow_zones: Optional[Iterable[Dict[str, Any]]] = None,
) -> Tuple[pd.DataFrame, List[Dict[str, Any]], str, List[str]]:
    """
    Calcula a envoltória de Pressão Interna Potencial (PIP) para uma ou mais zonas de fluxo,
    respeitando o domínio físico z <= TVD_res (migração ascendente) e aplicando margem de segurança.

    Para cada profundidade z:
      PIP_psi(z) = max_{i: z <= TVD_res,i} [ P_res,i - 0.1704 * rho_fluido * (TVD_res,i - z) ]
      Grad_PIP(z) = PIP_psi(z) / (0.1704 * z)
      Margem_Geomecanica_ppg(z) = Grad_Fratura(z) - Grad_PIP(z)
      Fator_Seguranca_Geo(z) = Pf_psi(z) / PIP_psi(z)
    """
    warnings: List[str] = []
    tvd = df_geo["TVD"].to_numpy(dtype=float)
    n = len(tvd)

    zonas, origem_res, w_zonas = resolver_zonas_fluxo(
        df_geo,
        config,
        df_litologia=df_litologia,
        flow_zones=flow_zones,
    )
    warnings.extend(w_zonas)

    influx_ppg = float(config.influx_density_ppg)
    pip_psi = np.full(n, np.nan, dtype=float)
    zona_critica = np.full(n, "", dtype=object)

    for z_info in zonas:
        res_tvd = float(z_info["top_tvd_m"])
        p_res_psi = float(z_info["reservoir_p_psi"])
        zone_id = str(z_info["zone_id"])

        pip_i = p_res_psi - ((res_tvd - tvd) * influx_ppg * PSI_PER_PPG_M)
        if config.require_above_reservoir:
            # Migração ascendente só atua em cotas acima ou no topo da zona de fluxo (tolerância numérica 1e-6 m)
            pip_i = np.where(tvd <= res_tvd + 1e-6, pip_i, np.nan)

        melhor = np.isfinite(pip_i) & (~np.isfinite(pip_psi) | (pip_i > pip_psi))
        pip_psi = np.where(melhor, pip_i, pip_psi)
        zona_critica = np.where(melhor, zone_id, zona_critica)

    with np.errstate(divide="ignore", invalid="ignore"):
        grad_pip = np.where((tvd > 0) & np.isfinite(pip_psi), pip_psi / (tvd * PSI_PER_PPG_M), np.nan)
    grad_pip = np.where((tvd <= 0) & np.isfinite(pip_psi), 0.0, grad_pip)

    grad_frat = df_geo["Grad_Fratura"].to_numpy(dtype=float)
    if "Pf_psi" in df_geo.columns:
        pf_psi = df_geo["Pf_psi"].to_numpy(dtype=float)
    else:
        pf_psi = np.where(np.isfinite(grad_frat) & (tvd > 0), grad_frat * PSI_PER_PPG_M * tvd, np.nan)

    margem_ppg = grad_frat - grad_pip
    margem_psi = pf_psi - pip_psi
    with np.errstate(divide="ignore", invalid="ignore"):
        fator_seguranca = np.where(
            np.isfinite(pf_psi) & np.isfinite(pip_psi) & (pip_psi > 0),
            pf_psi / pip_psi,
            np.nan,
        )

    max_res_tvd = max(float(z["top_tvd_m"]) for z in zonas)
    min_res_tvd = min(float(z["top_tvd_m"]) for z in zonas)
    acima_reservatorio = (tvd <= max_res_tvd + 1e-6) if config.require_above_reservoir else np.ones(n, dtype=bool)
    acima_todas_zonas = tvd <= min_res_tvd + 1e-6

    safety_margin = max(0.0, float(config.safety_margin_ppg))
    if safety_margin > 0.0:
        cond_margem = margem_ppg >= safety_margin
    else:
        cond_margem = grad_pip < grad_frat

    if config.min_safety_factor is not None and float(config.min_safety_factor) > 0:
        cond_sf = np.isfinite(fator_seguranca) & (fator_seguranca >= float(config.min_safety_factor))
    else:
        cond_sf = np.ones(n, dtype=bool)

    filtro_geo = (
        acima_reservatorio
        & np.isfinite(grad_pip)
        & np.isfinite(grad_frat)
        & cond_margem
        & cond_sf
    )

    df_out = pd.DataFrame(
        {
            "PIP_psi": pip_psi,
            "Grad_PIP": grad_pip,
            "Margem_Geomecanica_ppg": margem_ppg,
            "Margem_Geomecanica_psi": margem_psi,
            "Fator_Seguranca_Geo": fator_seguranca,
            "Acima_Reservatorio": acima_reservatorio,
            "Acima_Todas_Zonas_Fluxo": acima_todas_zonas,
            "Zona_Fluxo_Critica": zona_critica,
            "Filtro_Geomecanico": filtro_geo,
        }
    )
    return df_out, zonas, origem_res, warnings


def calcular_pip(
    df_geo: pd.DataFrame,
    config: PIPConfig,
    df_litologia: Optional[pd.DataFrame] = None,
    flow_zones: Optional[Iterable[Dict[str, Any]]] = None,
) -> Tuple[pd.DataFrame, float, float, str, List[str]]:
    """
    Wrapper compatível com a assinatura histórica do pipeline PPFG.
    Retorna (df_pip, res_tvd_principal, res_pp_principal, origem_res, warnings).
    """
    df_out, zonas, origem_res, warnings = calcular_pip_detalhado(
        df_geo,
        config,
        df_litologia=df_litologia,
        flow_zones=flow_zones,
    )
    zona_ref = max(zonas, key=lambda item: float(item["reservoir_p_psi"]))
    return (
        df_out,
        float(zona_ref["top_tvd_m"]),
        float(zona_ref["reservoir_pp_ppg"]),
        origem_res,
        warnings,
    )
