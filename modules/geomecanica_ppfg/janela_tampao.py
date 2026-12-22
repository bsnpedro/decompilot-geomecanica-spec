"""
Motor Geomecânico Unificado em Níveis de Dados para Janela Operacional de Tampão (CSB).

Projetado como código de referência 100% desacoplado de interface (headless, JSON -> JSON)
para portabilidade direta pelo time de implementação do software web.

Suporta 3 níveis progressivos de disponibilidade de dados com o mesmo contrato de saída:
  - level_1_tabular:       Trajetória + Tabela Geológica + Datum (sem LAS/DLIS)
  - level_2_pdf_hybrid:    Nível 1 + Evidências de PDFs estáticos (pontos de Pp, FIT/LOT, pressão de reservatório)
  - level_3_digital_logs:  Perfis digitais contínuos (.las / .dlis) via pipeline PPFG/Eaton
"""

from __future__ import annotations

import math
from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd

from .constantes import (
    DEFAULT_FRESHWATER_GCC,
    DEFAULT_POISSON_RATIO,
    DEFAULT_ROCK_DENSITY_GCC,
    DEFAULT_SEAWATER_GCC,
    PPG_PER_GCC,
    PSI_PER_PPG_M,
    densidade_para_litologia,
    poisson_para_litologia,
)
from .fratura import auditar_fratura_com_fits, calcular_gradiente_fratura, calibrar_k_com_lots
from .models import (
    DataTier,
    DepthAxisType,
    DepthReferenceType,
    EatonConfig,
    FractureConfig,
    FractureModel,
    NCTConfig,
    NCTCurveModel,
    NCTIndicator,
    NCTStrategy,
    OverburdenConfig,
    OverburdenTopModel,
    PIPConfig,
    PPFGConfig,
    PPFGResult,
    WellDatumConfig,
    WellEnvironment,
)
from .pip import calcular_pip_detalhado
from .pipeline import executar_pipeline_ppfg
from .sobrecarga import calcular_hidrostatica_e_sobrecarga, resolver_profundidades

SCHEMA_VERSION = "1.0.0"


def _round_or_none(val: Any, digits: int = 4) -> Optional[float]:
    if val is None:
        return None
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(f):
        return None
    return round(f, digits)


def _calcular_trajetoria_mcm_de_lista(trajectory_items: List[Dict[str, Any]]) -> pd.DataFrame:
    """
    Constrói DataFrame de trajetória (MD, TVD, DLS) a partir de lista JSON.
    Se tvd_m ou dls_deg_30m estiverem ausentes, calcula via Método da Mínima Curvatura (MCM).
    """
    if not trajectory_items:
        return pd.DataFrame(columns=["MD", "TVD", "Inclinacao", "Azimute", "DLS"])

    rows = []
    for item in trajectory_items:
        md = item.get("md_m", item.get("MD"))
        if md is None:
            continue
        rows.append(
            {
                "MD": float(md),
                "TVD": float(item["tvd_m"]) if item.get("tvd_m") is not None else np.nan,
                "Inclinacao": float(item.get("inclination_deg", item.get("Inclinacao", 0.0)) or 0.0),
                "Azimute": float(item.get("azimuth_deg", item.get("Azimute", 0.0)) or 0.0),
                "DLS": float(item["dls_deg_30m"]) if item.get("dls_deg_30m") is not None else np.nan,
            }
        )
    df = pd.DataFrame(rows)
    if df.empty:
        return pd.DataFrame(columns=["MD", "TVD", "Inclinacao", "Azimute", "DLS"])

    df = df.sort_values("MD").drop_duplicates(subset=["MD"]).reset_index(drop=True)

    # Calcula MCM quando TVD ou DLS não vierem prontos
    precisa_tvd = df["TVD"].isna().any()
    precisa_dls = df["DLS"].isna().any()
    if precisa_tvd or precisa_dls:
        inc_rad = np.radians(df["Inclinacao"].to_numpy(dtype=float))
        azm_rad = np.radians(df["Azimute"].to_numpy(dtype=float))
        md_arr = df["MD"].to_numpy(dtype=float)
        delta_md = np.diff(md_arr, prepend=md_arr[0])

        inc_prev = np.roll(inc_rad, 1)
        inc_prev[0] = inc_rad[0]
        azm_prev = np.roll(azm_rad, 1)
        azm_prev[0] = azm_rad[0]

        cos_beta = np.cos(inc_prev) * np.cos(inc_rad) + np.sin(inc_prev) * np.sin(inc_rad) * np.cos(azm_rad - azm_prev)
        beta = np.arccos(np.clip(cos_beta, -1.0, 1.0))

        with np.errstate(divide="ignore", invalid="ignore"):
            dls_calc = np.where(delta_md > 0, np.degrees(beta) * (30.0 / delta_md), 0.0)
            rf = np.where(beta != 0, np.tan(beta / 2.0) / (beta / 2.0), 1.0)

        delta_z = (delta_md / 2.0) * (np.cos(inc_prev) + np.cos(inc_rad)) * rf
        delta_z[0] = 0.0
        tvd_calc = md_arr[0] + np.cumsum(delta_z)

        if precisa_tvd:
            df["TVD"] = np.where(df["TVD"].notna(), df["TVD"], tvd_calc)
        if precisa_dls:
            df["DLS"] = np.where(df["DLS"].notna(), df["DLS"], dls_calc)

    return df


def _construir_df_litologia_de_lista(lithology_items: List[Dict[str, Any]]) -> pd.DataFrame:
    """Converte lista JSON de intervalos litológicos para o DataFrame padrão do projeto."""
    cols = [
        "Top_MD",
        "Base_MD",
        "Filtro_Selo",
        "Zona_Fluxo",
        "Lithology_Type",
        "Density_Override_gcc",
        "Poisson_Override",
    ]
    if not lithology_items:
        return pd.DataFrame(columns=cols)

    rows = []
    for item in lithology_items:
        top_md = item.get("top_md_m", item.get("Top_MD"))
        base_md = item.get("base_md_m", item.get("Base_MD"))
        if top_md is None or base_md is None:
            continue
        rows.append(
            {
                "Top_MD": float(top_md),
                "Base_MD": float(base_md),
                "Filtro_Selo": bool(item.get("is_seal", item.get("Filtro_Selo", False))),
                "Zona_Fluxo": bool(item.get("is_flow_zone", item.get("Zona_Fluxo", False))),
                "Lithology_Type": str(item.get("lithology", item.get("Lithology_Type", "Unknown"))).strip(),
                "Density_Override_gcc": (
                    float(item["density_gcc_override"]) if item.get("density_gcc_override") is not None else np.nan
                ),
                "Poisson_Override": (
                    float(item["poisson_override"]) if item.get("poisson_override") is not None else np.nan
                ),
            }
        )
    df = pd.DataFrame(rows, columns=cols)
    if not df.empty:
        df = df.sort_values(["Top_MD", "Base_MD"]).reset_index(drop=True)
    return df


def _construir_malha_md(
    df_traj: pd.DataFrame,
    df_lito: pd.DataFrame,
    flow_zones: List[Dict[str, Any]],
    grid_step_m: float,
) -> np.ndarray:
    """
    Constrói uma grade determinística e regular em MD para os Níveis 1 e 2,
    incluindo exatamente os limites das camadas litológicas e topos de zonas de fluxo
    para eliminar erro de discretização nos limites das janelas.
    """
    candidatos_min: List[float] = []
    candidatos_max: List[float] = []
    pontos_exatos: List[float] = []

    if df_traj is not None and not df_traj.empty:
        candidatos_min.append(float(df_traj["MD"].min()))
        candidatos_max.append(float(df_traj["MD"].max()))
    if df_lito is not None and not df_lito.empty:
        candidatos_min.append(float(df_lito["Top_MD"].min()))
        candidatos_max.append(float(df_lito["Base_MD"].max()))
        pontos_exatos.extend(df_lito["Top_MD"].to_numpy(dtype=float).tolist())
        pontos_exatos.extend(df_lito["Base_MD"].to_numpy(dtype=float).tolist())
    for z in flow_zones or []:
        if z.get("top_md_m") is not None:
            pontos_exatos.append(float(z["top_md_m"]))
        if z.get("base_md_m") is not None:
            pontos_exatos.append(float(z["base_md_m"]))

    if not candidatos_min or not candidatos_max:
        raise ValueError(
            "Informe ao menos a trajetória ('trajectory'), a tabela geológica ('lithology') ou perfis digitais ('digital_logs')."
        )

    md_min = min(candidatos_min)
    md_max = max(candidatos_max)
    step = max(0.25, float(grid_step_m))

    base_grid = np.arange(md_min, md_max, step, dtype=float)
    extras = np.array([md_min, md_max] + [p for p in pontos_exatos if md_min <= p <= md_max], dtype=float)
    merged = np.unique(np.round(np.concatenate([base_grid, extras]), 4))
    return merged


def _mapear_propriedades_litologicas(
    md_arr: np.ndarray,
    df_lito: pd.DataFrame,
    default_poisson: float,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Mapeia litologia, selo, densidade sintética (g/cm³) e Poisson ao longo do eixo MD.
    """
    n = len(md_arr)
    lith_names = np.full(n, "", dtype=object)
    is_seal = np.zeros(n, dtype=bool)
    rho_gcc = np.full(n, np.nan, dtype=float)
    poisson_arr = np.full(n, np.nan, dtype=float)

    if df_lito is None or df_lito.empty:
        return lith_names, is_seal, rho_gcc, poisson_arr

    # Aplica intervalos ordenados (intervalo posterior sobrescreve apenas se houver sobreposição exata no limite)
    for _, row in df_lito.iterrows():
        top = float(row["Top_MD"])
        base = float(row["Base_MD"])
        # Limite superior inclusivo, inferior inclusivo na última camada ou quando ainda não preenchido
        mask = (md_arr >= top) & (md_arr <= base)
        if not np.any(mask):
            continue
        name = str(row["Lithology_Type"]).strip()
        lith_names[mask] = name
        is_seal[mask] = bool(row["Filtro_Selo"])

        rho_ovr = row.get("Density_Override_gcc", np.nan)
        rho_val = float(rho_ovr) if pd.notna(rho_ovr) and float(rho_ovr) > 0 else densidade_para_litologia(name, default=DEFAULT_ROCK_DENSITY_GCC)
        rho_gcc[mask] = rho_val

        nu_ovr = row.get("Poisson_Override", np.nan)
        nu_val = float(nu_ovr) if pd.notna(nu_ovr) and 0.05 <= float(nu_ovr) <= 0.49 else poisson_para_litologia(name, default=default_poisson)
        poisson_arr[mask] = nu_val

    return lith_names, is_seal, rho_gcc, poisson_arr


def _construir_pressao_poros_de_pontos_pdf(
    df_depth: pd.DataFrame,
    grad_hydro: np.ndarray,
    grad_obg: np.ndarray,
    pore_pressure_points: List[Dict[str, Any]],
) -> Tuple[pd.DataFrame, List[str], List[Dict[str, Any]]]:
    """
    Constrói o perfil contínuo de pressão de poros a partir de hidrostática + pontos
    discretos lidos de PDFs/relatórios (MDT, RFT, peso de lama, kick).

    Regra determinística:
      - Converte todos os pontos para (TVD_m, emw_ppg).
      - Acima do ponto mais raso: âncora suave no gradiente hidrostático (se houver ponto acima da base).
      - Entre pontos: interpolação linear por partes em TVD.
      - Abaixo do ponto mais profundo: mantém o último gradiente medido (sem extrapolação descontrolada).
      - Limita superiormente a Grad_Sobrecarga (com aviso técnico se houver excesso).
    """
    warnings: List[str] = []
    tvd = df_depth["TVD"].to_numpy(dtype=float)
    md = df_depth["MD"].to_numpy(dtype=float)
    n = len(tvd)

    if not pore_pressure_points:
        pp_psi = np.where(np.isfinite(grad_hydro) & (tvd > 0), grad_hydro * PSI_PER_PPG_M * tvd, np.nan)
        return (
            pd.DataFrame(
                {
                    "Grad_Poros": grad_hydro.copy(),
                    "Pp_psi": pp_psi,
                    "Fonte_PP": np.full(n, "HIDROSTATICO", dtype=object),
                }
            ),
            warnings,
            [],
        )

    pontos_norm: List[Dict[str, Any]] = []
    for idx, pt in enumerate(pore_pressure_points, start=1):
        depth_raw = pt.get("depth_m")
        val_raw = pt.get("value")
        if depth_raw is None or val_raw is None:
            continue
        depth_val = float(depth_raw)
        val = float(val_raw)
        axis = str(pt.get("depth_axis", "TVD")).strip().upper()
        unit = str(pt.get("unit", "ppg")).strip().lower()

        if axis == "MD":
            tvd_pt = float(np.interp(depth_val, md, tvd))
        else:
            tvd_pt = depth_val

        if tvd_pt <= 0:
            warnings.append(f"Ponto de pressão de poros #{idx} ignorado por ter TVD <= 0 ({tvd_pt:.2f} m).")
            continue

        if unit == "psi":
            emw_ppg = val / (PSI_PER_PPG_M * tvd_pt)
        elif unit == "ppg":
            emw_ppg = val
        elif unit in {"g/cm3", "g/cc", "gcc", "sg"}:
            emw_ppg = val * PPG_PER_GCC
        else:
            warnings.append(f"Ponto de pressão de poros #{idx} ignorado por unidade não suportada ('{unit}').")
            continue

        pontos_norm.append(
            {
                "label": str(pt.get("label") or pt.get("source") or f"PP_{idx}"),
                "source": str(pt.get("source") or "PDF / Relatório"),
                "tvd_m": round(tvd_pt, 3),
                "emw_ppg": round(emw_ppg, 4),
            }
        )

    if not pontos_norm:
        pp_psi = np.where(np.isfinite(grad_hydro) & (tvd > 0), grad_hydro * PSI_PER_PPG_M * tvd, np.nan)
        return (
            pd.DataFrame(
                {
                    "Grad_Poros": grad_hydro.copy(),
                    "Pp_psi": pp_psi,
                    "Fonte_PP": np.full(n, "HIDROSTATICO", dtype=object),
                }
            ),
            warnings,
            [],
        )

    pontos_norm.sort(key=lambda item: item["tvd_m"])

    # Agrupa pontos com mesma TVD usando o valor mais conservador (maior pressão de poros)
    xs: List[float] = []
    ys: List[float] = []
    for pt in pontos_norm:
        if xs and abs(pt["tvd_m"] - xs[-1]) < 1e-4:
            ys[-1] = max(ys[-1], pt["emw_ppg"])
        else:
            xs.append(pt["tvd_m"])
            ys.append(pt["emw_ppg"])

    x_arr = np.array(xs, dtype=float)
    y_arr = np.array(ys, dtype=float)

    # Âncora superior: se o primeiro ponto for mais profundo que o topo válido da malha,
    # interpola suavemente do hidrostático no topo até o primeiro ponto informado
    valid_top = np.where(np.isfinite(grad_hydro) & (tvd > 0))[0]
    if valid_top.size > 0 and x_arr[0] > tvd[valid_top[0]] + 1.0:
        x_interp = np.concatenate([[tvd[valid_top[0]]], x_arr])
        y_interp = np.concatenate([[grad_hydro[valid_top[0]]], y_arr])
    else:
        x_interp = x_arr
        y_interp = y_arr

    grad_pp = np.interp(tvd, x_interp, y_interp)

    # Proteção física: pressão de poros não excede sobrecarga
    excesso = np.isfinite(grad_obg) & (grad_pp > grad_obg)
    if np.any(excesso):
        warnings.append(
            f"{int(np.sum(excesso))} cota(s) com pressão de poros acima da sobrecarga foram limitadas a Grad_Sobrecarga."
        )
        grad_pp = np.where(excesso, grad_obg, grad_pp)

    fonte_pp = np.where(
        tvd < x_arr[0],
        "TRANSICAO_HIDROSTATICO_PDF",
        np.where(tvd <= x_arr[-1], "PONTOS_PDF_INTERPOLADOS", "PONTOS_PDF_PATAMAR"),
    )
    pp_psi = np.where(np.isfinite(grad_pp) & (tvd > 0), grad_pp * PSI_PER_PPG_M * tvd, np.nan)

    return (
        pd.DataFrame(
            {
                "Grad_Poros": grad_pp,
                "Pp_psi": pp_psi,
                "Fonte_PP": fonte_pp,
            }
        ),
        warnings,
        pontos_norm,
    )


def detectar_teto_geomecanico(df: pd.DataFrame, safety_margin_ppg: float = 0.0) -> Dict[str, Any]:
    """
    Identifica o teto geomecânico mais raso onde a formação passa a suportar a PIP
    com a margem de segurança exigida (Grad_Fratura - Grad_PIP >= safety_margin_ppg).

    Usa interpolação linear entre os dois nós adjacentes de transição para maior precisão.
    """
    empty_res = {
        "exists": False,
        "min_safe_md_m": None,
        "min_safe_tvd_m": None,
        "crossing_grad_ppg": None,
        "limiting_flow_zone": None,
        "safety_margin_ppg": round(float(safety_margin_ppg), 4),
    }
    if df is None or df.empty or "Filtro_Geomecanico" not in df.columns:
        return empty_res

    df_s = df.sort_values("MD").reset_index(drop=True)
    approved_idx = np.where(df_s["Filtro_Geomecanico"].astype(bool).to_numpy())[0]
    if approved_idx.size == 0:
        return empty_res

    idx = int(approved_idx[0])
    md_now = float(df_s.loc[idx, "MD"])
    tvd_now = float(df_s.loc[idx, "TVD"])
    fg_now = float(df_s.loc[idx, "Grad_Fratura"])
    zona = str(df_s.loc[idx, "Zona_Fluxo_Critica"]) if "Zona_Fluxo_Critica" in df_s.columns else ""

    # Se há ponto anterior imediatamente acima com margem < safety_margin, interpola o cruzamento exato
    if idx > 0 and bool(df_s.loc[idx - 1, "Acima_Reservatorio"]):
        m0 = float(df_s.loc[idx - 1, "Margem_Geomecanica_ppg"]) - float(safety_margin_ppg)
        m1 = float(df_s.loc[idx, "Margem_Geomecanica_ppg"]) - float(safety_margin_ppg)
        if math.isfinite(m0) and math.isfinite(m1) and m0 < 0.0 <= m1 and (m1 - m0) > 1e-12:
            frac = -m0 / (m1 - m0)
            md_prev = float(df_s.loc[idx - 1, "MD"])
            tvd_prev = float(df_s.loc[idx - 1, "TVD"])
            fg_prev = float(df_s.loc[idx - 1, "Grad_Fratura"])
            md_now = md_prev + frac * (md_now - md_prev)
            tvd_now = tvd_prev + frac * (tvd_now - tvd_prev)
            fg_now = fg_prev + frac * (fg_now - fg_prev)

    return {
        "exists": True,
        "min_safe_md_m": round(md_now, 2),
        "min_safe_tvd_m": round(tvd_now, 2),
        "crossing_grad_ppg": round(fg_now, 3),
        "limiting_flow_zone": zona or None,
        "safety_margin_ppg": round(float(safety_margin_ppg), 4),
    }


def extrair_janelas_continuas(
    df: pd.DataFrame,
    flag_col: str = "Filtro_Geomecanico",
    min_thickness_md_m: float = 30.0,
    max_gap_md_m: Optional[float] = None,
) -> List[Dict[str, Any]]:
    """
    Agrupa trechos contínuos aprovados em MD com extensão >= min_thickness_md_m,
    calculando métricas geomecânicas de segurança por janela.
    """
    if df is None or df.empty or flag_col not in df.columns:
        return []

    work = df.sort_values("MD").reset_index(drop=True)
    approved = work[flag_col].astype(bool).to_numpy()
    md_arr = work["MD"].to_numpy(dtype=float)

    # Identifica quebras de bloco por mudança de flag ou por gap de profundidade maior que max_gap_md_m
    new_block = np.zeros(len(work), dtype=bool)
    new_block[0] = True
    new_block[1:] = approved[1:] != approved[:-1]
    if max_gap_md_m is not None and float(max_gap_md_m) > 0:
        gaps = np.diff(md_arr, prepend=md_arr[0]) > float(max_gap_md_m)
        new_block = new_block | gaps

    work["_block_id"] = np.cumsum(new_block)
    valid = work[work[flag_col].astype(bool)]

    janelas: List[Dict[str, Any]] = []
    for _, grp in valid.groupby("_block_id"):
        top_md = float(grp["MD"].min())
        base_md = float(grp["MD"].max())
        thick_md = base_md - top_md
        if thick_md + 1e-9 < float(min_thickness_md_m):
            continue

        top_tvd = float(grp["TVD"].min())
        base_tvd = float(grp["TVD"].max())
        thick_tvd = base_tvd - top_tvd

        margens_ppg = grp["Margem_Geomecanica_ppg"].dropna() if "Margem_Geomecanica_ppg" in grp.columns else pd.Series(dtype=float)
        margens_psi = grp["Margem_Geomecanica_psi"].dropna() if "Margem_Geomecanica_psi" in grp.columns else pd.Series(dtype=float)
        sfs = grp["Fator_Seguranca_Geo"].dropna() if "Fator_Seguranca_Geo" in grp.columns else pd.Series(dtype=float)
        pip_vals = grp["Grad_PIP"].dropna() if "Grad_PIP" in grp.columns else pd.Series(dtype=float)
        fg_vals = grp["Grad_Fratura"].dropna() if "Grad_Fratura" in grp.columns else pd.Series(dtype=float)
        dls_vals = grp["DLS"].dropna() if "DLS" in grp.columns else pd.Series(dtype=float)

        limiting_zone = None
        if "Zona_Fluxo_Critica" in grp.columns and not margens_ppg.empty:
            idx_min = margens_ppg.idxmin()
            limiting_zone = str(grp.loc[idx_min, "Zona_Fluxo_Critica"]) or None

        all_seal = None
        if "Filtro_Selo" in grp.columns:
            all_seal = bool(grp["Filtro_Selo"].astype(bool).all())

        janelas.append(
            {
                "top_md_m": round(top_md, 2),
                "base_md_m": round(base_md, 2),
                "thickness_md_m": round(thick_md, 2),
                "top_tvd_m": round(top_tvd, 2),
                "base_tvd_m": round(base_tvd, 2),
                "thickness_tvd_m": round(thick_tvd, 2),
                "min_margin_ppg": _round_or_none(margens_ppg.min(), 3) if not margens_ppg.empty else None,
                "mean_margin_ppg": _round_or_none(margens_ppg.mean(), 3) if not margens_ppg.empty else None,
                "min_margin_psi": _round_or_none(margens_psi.min(), 1) if not margens_psi.empty else None,
                "min_safety_factor": _round_or_none(sfs.min(), 3) if not sfs.empty else None,
                "max_grad_pip_ppg": _round_or_none(pip_vals.max(), 3) if not pip_vals.empty else None,
                "min_grad_frat_ppg": _round_or_none(fg_vals.min(), 3) if not fg_vals.empty else None,
                "max_dls_deg_30m": _round_or_none(dls_vals.max(), 3) if not dls_vals.empty else None,
                "all_seal_lithology": all_seal,
                "limiting_flow_zone": limiting_zone,
            }
        )
    return janelas


def _detectar_nivel_dados(payload: Dict[str, Any]) -> DataTier:
    """Resolve qual nível de dados deve ser executado ('auto' ou explícito)."""
    mode_raw = str(payload.get("mode", "auto")).strip().lower()
    if mode_raw in {DataTier.LEVEL_1_TABULAR.value, "tabular", "nivel_1", "level_1"}:
        return DataTier.LEVEL_1_TABULAR
    if mode_raw in {DataTier.LEVEL_2_PDF_HYBRID.value, "hibrido", "pdf", "nivel_2", "level_2"}:
        return DataTier.LEVEL_2_PDF_HYBRID
    if mode_raw in {DataTier.LEVEL_3_DIGITAL_LOGS.value, "ppfg", "logs", "nivel_3", "level_3"}:
        return DataTier.LEVEL_3_DIGITAL_LOGS

    # Modo automático: escolhe o maior nível suportado pelos dados fornecidos
    if payload.get("digital_logs"):
        return DataTier.LEVEL_3_DIGITAL_LOGS

    plug = payload.get("plug_criteria") or {}
    has_flow_pp_override = any(
        z.get("pore_pressure_ppg_override") is not None for z in (payload.get("flow_zones") or [])
    )
    if (
        payload.get("pore_pressure_points")
        or payload.get("integrity_tests")
        or plug.get("reservoir_pp_ppg_override") is not None
        or has_flow_pp_override
    ):
        return DataTier.LEVEL_2_PDF_HYBRID

    return DataTier.LEVEL_1_TABULAR


def _serializar_perfil(df: pd.DataFrame) -> List[Dict[str, Any]]:
    """Converte o DataFrame geomecânico em lista de registros JSON puros (sem NaN/NumPy)."""
    records: List[Dict[str, Any]] = []
    for _, row in df.iterrows():
        records.append(
            {
                "md_m": _round_or_none(row.get("MD"), 3),
                "tvd_m": _round_or_none(row.get("TVD"), 3),
                "tvd_bml_m": _round_or_none(row.get("TVD_BML"), 3),
                "dls_deg_30m": _round_or_none(row.get("DLS"), 3),
                "lithology": str(row.get("Litologia")) if pd.notna(row.get("Litologia")) and str(row.get("Litologia")).strip() else None,
                "is_seal": bool(row["Filtro_Selo"]) if "Filtro_Selo" in df.columns and pd.notna(row.get("Filtro_Selo")) else None,
                "rhob_gcc": _round_or_none(row.get("RHOB_gcc"), 4),
                "grad_hydro_ppg": _round_or_none(row.get("Grad_Hidrostatico"), 4),
                "grad_obg_ppg": _round_or_none(row.get("Grad_Sobrecarga"), 4),
                "grad_pp_ppg": _round_or_none(row.get("Grad_Poros"), 4),
                "grad_fg_ppg": _round_or_none(row.get("Grad_Fratura"), 4),
                "grad_pip_ppg": _round_or_none(row.get("Grad_PIP"), 4),
                "margin_ppg": _round_or_none(row.get("Margem_Geomecanica_ppg"), 4),
                "margin_psi": _round_or_none(row.get("Margem_Geomecanica_psi"), 2),
                "safety_factor": _round_or_none(row.get("Fator_Seguranca_Geo"), 4),
                "above_reservoir": bool(row.get("Acima_Reservatorio", False)),
                "limiting_flow_zone": str(row.get("Zona_Fluxo_Critica")) if str(row.get("Zona_Fluxo_Critica", "")).strip() else None,
                "geo_approved": bool(row.get("Filtro_Geomecanico", False)),
                "obg_source": str(row.get("Fonte_OBG", "")),
                "pp_source": str(row.get("Fonte_PP", "")),
            }
        )
    return records


def executar_geomecanica_janela_tampao(
    payload: Dict[str, Any],
    incluir_dataframe: bool = False,
) -> Dict[str, Any]:
    """
    Ponto de entrada canônico (JSON -> JSON) do módulo geomecânico para janela de tampão.

    Aceita dados do Nível 1 (Trajetória + Litologia + Datum), Nível 2 (+ pontos de PDF / FIT / LOT)
    ou Nível 3 (+ perfis digitais .las/.dlis) e retorna o contrato completo para o software web.

    Se `incluir_dataframe=True`, inclui a chave auxiliar interna `_ppfg_result` (objeto PPFGResult)
    para reutilização direta na interface Streamlit local (não deve ser serializada no JSON web).
    """
    if not isinstance(payload, dict):
        raise ValueError("Payload de entrada deve ser um dicionário (objeto JSON).")

    tier = _detectar_nivel_dados(payload)
    warnings: List[str] = []

    # 1. Metadados e datum do poço
    well = payload.get("well") or {}
    env = WellEnvironment(str(well.get("environment", "offshore")).strip().lower())
    depth_ref = DepthReferenceType(str(well.get("depth_reference", "RKB")).strip().upper())
    depth_axis = DepthAxisType(str(well.get("depth_axis", "MD")).strip().upper())
    default_fluid = DEFAULT_FRESHWATER_GCC if env is WellEnvironment.ONSHORE else DEFAULT_SEAWATER_GCC
    fluid_gcc = well.get("fluid_density_gcc")
    datum = WellDatumConfig(
        environment=env,
        depth_axis=depth_axis,
        depth_reference=depth_ref,
        air_gap_m=float(well.get("air_gap_m", 0.0 if env is WellEnvironment.ONSHORE else 25.0)),
        water_depth_m=float(well.get("water_depth_m", 0.0)),
        fluid_density_gcc=float(fluid_gcc) if fluid_gcc is not None else default_fluid,
        well_name=str(well.get("well_name", "Poço sem identificação")),
    )

    # 2. Parâmetros geomecânicos e critérios da janela de tampão
    gparams = payload.get("geomechanics_params") or {}
    plug = payload.get("plug_criteria") or {}

    top_model_default = "constante_rasa" if env is WellEnvironment.ONSHORE else "amoco"
    obg_cfg = OverburdenConfig(
        top_model=OverburdenTopModel(str(gparams.get("overburden_top_model", top_model_default))),
        shallow_density_gcc=(
            float(gparams["shallow_density_gcc"]) if gparams.get("shallow_density_gcc") is not None else None
        ),
    )

    frat_model_str = str(gparams.get("fracture_model", "litologia_poisson"))
    frat_cfg = FractureConfig(
        model=FractureModel(frat_model_str),
        poisson_ratio=float(gparams.get("poisson_ratio", DEFAULT_POISSON_RATIO)),
        stress_ratio_k=float(gparams.get("stress_ratio_k", 0.50)),
    )

    pip_cfg = PIPConfig(
        reservoir_tvd_m=float(plug["reservoir_tvd_m"]) if plug.get("reservoir_tvd_m") is not None else None,
        reservoir_md_m=float(plug["reservoir_md_m"]) if plug.get("reservoir_md_m") is not None else None,
        influx_density_ppg=float(plug.get("influx_density_ppg", 1.6)),
        reservoir_pp_ppg_override=(
            float(plug["reservoir_pp_ppg_override"]) if plug.get("reservoir_pp_ppg_override") is not None else None
        ),
        safety_margin_ppg=float(plug.get("safety_margin_ppg", 0.5)),
        min_safety_factor=(
            float(plug["min_safety_factor"]) if plug.get("min_safety_factor") is not None else None
        ),
        require_above_reservoir=bool(plug.get("require_above_reservoir", True)),
        use_multi_zone_envelope=bool(plug.get("use_multi_zone_envelope", True)),
    )

    min_thickness_md = float(plug.get("min_window_thickness_md_m", 30.0))
    max_gap_md = float(plug["max_gap_md_m"]) if plug.get("max_gap_md_m") is not None else None
    apply_seal_filter = bool(plug.get("apply_lithology_seal_filter", False))
    apply_dls_filter = bool(plug.get("apply_dls_filter", False))
    max_dls = float(plug.get("max_dls_deg_30m", 3.0))
    calibrate_k_from_lots = bool(gparams.get("calibrate_k_from_lots", True))

    df_traj = _calcular_trajetoria_mcm_de_lista(payload.get("trajectory") or [])
    df_lito = _construir_df_litologia_de_lista(payload.get("lithology") or [])
    flow_zones_input = payload.get("flow_zones") or []
    integrity_tests = payload.get("integrity_tests") or []
    pp_points_input = payload.get("pore_pressure_points") or []

    lot_calibration_meta: Dict[str, Any] = {"applied": False, "k_calibrated": None, "details": []}
    obg_meta: Dict[str, Any] = {}
    nct_params: Dict[str, Any] = {}
    indicator_used: Optional[str] = None
    pp_points_used: List[Dict[str, Any]] = []

    # 3. Execução conforme o nível de dados
    if tier is DataTier.LEVEL_3_DIGITAL_LOGS:
        logs_raw = payload.get("digital_logs") or []
        if not logs_raw:
            raise ValueError("Modo 'level_3_digital_logs' exige dados na chave 'digital_logs'.")
        df_logs = pd.DataFrame(logs_raw)
        rename_map = {}
        for col in df_logs.columns:
            low = str(col).lower()
            if low in {"depth_m", "md_m", "depth"}:
                rename_map[col] = "DEPTH"
            elif low in {"rhob_gcc", "rhob"}:
                rename_map[col] = "RHOB"
            elif low in {"dtc_us_ft", "dtc"}:
                rename_map[col] = "DTC"
            elif low in {"res_ohmm", "res", "rt90", "at90"}:
                rename_map[col] = "RES"
            elif low in {"gr_api", "gr"}:
                rename_map[col] = "GR"
            elif low in {"cali_in", "cali"}:
                rename_map[col] = "CALI"
        df_logs = df_logs.rename(columns=rename_map)

        ppfg_cfg = PPFGConfig(
            datum=datum,
            overburden=obg_cfg,
            nct=NCTConfig(
                indicator=NCTIndicator(str(gparams.get("nct_indicator", "auto"))),
                strategy=NCTStrategy(str(gparams.get("nct_strategy", "intervalo_normal"))),
                curve_model=NCTCurveModel(str(gparams.get("nct_curve_model", "exponencial"))),
                use_shale_filter=bool(gparams.get("use_shale_filter", True)),
                gr_shale_cutoff=float(gparams.get("gr_shale_cutoff", 75.0)),
                normal_top_m=float(gparams["nct_normal_top_m"]) if gparams.get("nct_normal_top_m") is not None else None,
                normal_base_m=float(gparams["nct_normal_base_m"]) if gparams.get("nct_normal_base_m") is not None else None,
            ),
            eaton=EatonConfig(
                sonic_exponent=float(gparams.get("eaton_sonic_exponent", 3.0)),
                resistivity_exponent=float(gparams.get("eaton_resistivity_exponent", 1.2)),
                evaluate_only_in_shales=bool(gparams.get("evaluate_only_in_shales", True)),
                floor_to_hydrostatic=bool(gparams.get("floor_to_hydrostatic", False)),
            ),
            fracture=frat_cfg,
            pip=pip_cfg,
        )
        base_res = executar_pipeline_ppfg(
            df_logs=df_logs,
            config=ppfg_cfg,
            df_trajetoria=df_traj if not df_traj.empty else None,
            df_litologia=df_lito if not df_lito.empty else None,
            fit_records=None,
        )
        df_work = base_res.df.copy()
        warnings.extend(base_res.warnings)
        indicator_used = base_res.indicator_used
        nct_params = dict(base_res.nct_params)
        obg_meta = dict(base_res.provenance.get("overburden", {}))

        # Adiciona Filtro_Selo quando tabela litológica estiver presente
        if not df_lito.empty:
            _, is_seal_arr, _, _ = _mapear_propriedades_litologicas(
                df_work["MD"].to_numpy(dtype=float),
                df_lito,
                default_poisson=frat_cfg.poisson_ratio,
            )
            df_work["Filtro_Selo"] = is_seal_arr

        # Calibração opcional de K por LOT/XLOT (nunca FIT)
        if calibrate_k_from_lots and integrity_tests:
            k_cal, cal_details, w_cal = calibrar_k_com_lots(
                df_work["TVD"].to_numpy(dtype=float),
                df_work["Grad_Sobrecarga"].to_numpy(dtype=float),
                df_work["Grad_Poros"].to_numpy(dtype=float),
                integrity_tests,
            )
            warnings.extend(w_cal)
            if k_cal is not None:
                lot_calibration_meta = {"applied": True, "k_calibrated": round(k_cal, 4), "details": cal_details}
                frat_cfg_cal = FractureConfig(model=FractureModel.MATTHEWS_KELLY_K, stress_ratio_k=k_cal)
                df_fg_cal, w_fg_cal = calcular_gradiente_fratura(
                    df_work["TVD"].to_numpy(dtype=float),
                    df_work["Grad_Sobrecarga"].to_numpy(dtype=float),
                    df_work["Grad_Poros"].to_numpy(dtype=float),
                    frat_cfg_cal,
                )
                warnings.extend(w_fg_cal)
                for col in df_fg_cal.columns:
                    df_work[col] = df_fg_cal[col].to_numpy()

        # Recalcula PIP detalhado com zonas explícitas / envoltória / margem
        pip_cols_old = [
            "PIP_psi",
            "Grad_PIP",
            "Margem_Geomecanica_ppg",
            "Margem_Geomecanica_psi",
            "Fator_Seguranca_Geo",
            "Acima_Reservatorio",
            "Acima_Todas_Zonas_Fluxo",
            "Zona_Fluxo_Critica",
            "Filtro_Geomecanico",
        ]
        df_work = df_work.drop(columns=[c for c in pip_cols_old if c in df_work.columns])
        df_pip, flow_zones_eval, origem_res, w_pip = calcular_pip_detalhado(
            df_work,
            pip_cfg,
            df_litologia=df_lito if not df_lito.empty else None,
            flow_zones=flow_zones_input if flow_zones_input else None,
        )
        warnings.extend(w_pip)
        df_out = pd.concat([df_work.reset_index(drop=True), df_pip.reset_index(drop=True)], axis=1)

    else:
        # Nível 1 (tabular) ou Nível 2 (híbrido PDF): sem perfis digitais LAS/DLIS
        grid_step_m = float(gparams.get("grid_step_m", 2.0))
        md_grid = _construir_malha_md(df_traj, df_lito, flow_zones_input, grid_step_m=grid_step_m)

        df_depth, w_depth = resolver_profundidades(
            md_grid,
            datum,
            df_trajetoria=df_traj if not df_traj.empty else None,
        )
        warnings.extend(w_depth)

        lith_names, is_seal_arr, rho_lito_gcc, nu_lito_arr = _mapear_propriedades_litologicas(
            df_depth["MD"].to_numpy(dtype=float),
            df_lito,
            default_poisson=frat_cfg.poisson_ratio,
        )
        has_lito = bool(np.any(lith_names != ""))

        # Sobrecarga física integrando lâmina d'água + densidade por litologia (ou Amoco/raso se sem litologia)
        rhob_input = rho_lito_gcc if (has_lito and np.isfinite(rho_lito_gcc).any()) else None
        df_obg, w_obg, obg_meta = calcular_hidrostatica_e_sobrecarga(
            df_depth,
            rhob_input,
            datum,
            obg_cfg,
        )
        warnings.extend(w_obg)
        if rhob_input is not None:
            df_obg["Fonte_OBG"] = np.where(
                df_obg["Fonte_OBG"].isin(["RHOB", "RHOB_EXTRAPOLADO"]),
                "LITOLOGIA_DENSIDADE",
                df_obg["Fonte_OBG"],
            )
            obg_meta["density_source"] = "tabela_litologica"
        else:
            obg_meta["density_source"] = obg_cfg.top_model.value

        # Pressão de poros: hidrostática (Nível 1) ou pontos de PDF (Nível 2)
        df_pp, w_pp, pp_points_used = _construir_pressao_poros_de_pontos_pdf(
            df_depth,
            df_obg["Grad_Hidrostatico"].to_numpy(dtype=float),
            df_obg["Grad_Sobrecarga"].to_numpy(dtype=float),
            pp_points_input if tier is DataTier.LEVEL_2_PDF_HYBRID else [],
        )
        warnings.extend(w_pp)

        # Calibração de K via LOT/XLOT (nunca FIT) no Nível 2
        tvd_emw = df_depth["TVD"].to_numpy(dtype=float)
        grad_obg = df_obg["Grad_Sobrecarga"].to_numpy(dtype=float)
        grad_pp = df_pp["Grad_Poros"].to_numpy(dtype=float)

        frat_cfg_eff = frat_cfg
        if tier is DataTier.LEVEL_2_PDF_HYBRID and calibrate_k_from_lots and integrity_tests:
            k_cal, cal_details, w_cal = calibrar_k_com_lots(tvd_emw, grad_obg, grad_pp, integrity_tests)
            warnings.extend(w_cal)
            if k_cal is not None:
                lot_calibration_meta = {"applied": True, "k_calibrated": round(k_cal, 4), "details": cal_details}
                frat_cfg_eff = FractureConfig(model=FractureModel.MATTHEWS_KELLY_K, stress_ratio_k=k_cal)

        # Gradiente de fratura (respeitando Poisson override por camada quando modo litológico e sem LOT)
        if (
            frat_cfg_eff.model is FractureModel.LITHOLOGY_POISSON
            and has_lito
            and np.isfinite(nu_lito_arr).any()
        ):
            nu_eff = np.where(np.isfinite(nu_lito_arr), nu_lito_arr, frat_cfg_eff.poisson_ratio)
            k_arr = nu_eff / (1.0 - nu_eff)
            grad_frat = grad_pp + k_arr * (grad_obg - grad_pp)
            grad_frat = np.where(np.isfinite(grad_frat) & (grad_frat > 0), grad_frat, np.nan)
            pf_psi = np.where(np.isfinite(grad_frat) & (tvd_emw > 0), grad_frat * PSI_PER_PPG_M * tvd_emw, np.nan)
            sv_eff_psi = np.where(
                np.isfinite(grad_obg) & np.isfinite(grad_pp) & (tvd_emw > 0),
                (grad_obg - grad_pp) * PSI_PER_PPG_M * tvd_emw,
                np.nan,
            )
            df_fg = pd.DataFrame(
                {
                    "Poisson_Usado": nu_eff,
                    "K_Tenso_Efetiva": k_arr,
                    "Grad_Fratura": grad_frat,
                    "Pf_psi": pf_psi,
                    "Sigma_v_eff_psi": sv_eff_psi,
                }
            )
        else:
            df_fg, w_fg = calcular_gradiente_fratura(
                tvd_emw,
                grad_obg,
                grad_pp,
                frat_cfg_eff,
                lithology_series=lith_names if has_lito else None,
            )
            warnings.extend(w_fg)

        df_mid = pd.concat([df_depth, df_obg, df_pp, df_fg], axis=1)
        if has_lito:
            df_mid["Litologia"] = lith_names
            df_mid["Filtro_Selo"] = is_seal_arr
        df_mid["Is_Shale"] = np.zeros(len(df_mid), dtype=bool)

        df_pip, flow_zones_eval, origem_res, w_pip = calcular_pip_detalhado(
            df_mid,
            pip_cfg,
            df_litologia=df_lito if not df_lito.empty else None,
            flow_zones=flow_zones_input if flow_zones_input else None,
        )
        warnings.extend(w_pip)
        df_out = pd.concat([df_mid.reset_index(drop=True), df_pip.reset_index(drop=True)], axis=1)

    # 4. Critério opcional de janela combinada (geomecânica + selo + DLS) e detecção do teto geomecânico
    require_above_all = bool(plug.get("require_above_all_flow_zones", False))
    geo_flag = df_out["Filtro_Geomecanico"].astype(bool).copy()
    if require_above_all and "Acima_Todas_Zonas_Fluxo" in df_out.columns:
        geo_flag = geo_flag & df_out["Acima_Todas_Zonas_Fluxo"].astype(bool)
    df_out["Filtro_Geomecanico"] = geo_flag

    window_flag = geo_flag.copy()
    if apply_seal_filter and "Filtro_Selo" in df_out.columns:
        window_flag = window_flag & df_out["Filtro_Selo"].astype(bool)
    if apply_dls_filter and "DLS" in df_out.columns:
        window_flag = window_flag & df_out["DLS"].notna() & (df_out["DLS"] < max_dls)
    df_out["_Filtro_Janela_Ativo"] = window_flag

    ceiling = detectar_teto_geomecanico(df_out, safety_margin_ppg=pip_cfg.safety_margin_ppg)
    approved_windows = extrair_janelas_continuas(
        df_out,
        flag_col="_Filtro_Janela_Ativo",
        min_thickness_md_m=min_thickness_md,
        max_gap_md_m=max_gap_md,
    )

    # 5. Auditoria discreta contra ensaios FIT/LOT
    fit_audits = auditar_fratura_com_fits(df_out, integrity_tests)
    fit_checks = [a["Consistente"] for a in fit_audits if a.get("Consistente") is not None]
    all_fits_consistent = all(fit_checks) if fit_checks else None
    if all_fits_consistent is False:
        warnings.append(
            "Um ou mais ensaios FIT/LOT apresentaram divergência contra o Grad_Fratura modelado; revise K/Poisson ou OBG."
        )

    zona_ref = max(flow_zones_eval, key=lambda item: float(item["reservoir_p_psi"])) if flow_zones_eval else None

    provenance: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "data_tier_used": tier.value,
        "well_name": datum.well_name,
        "environment": datum.environment.value,
        "depth_reference": datum.depth_reference.value,
        "air_gap_m": datum.air_gap_m,
        "water_depth_m": datum.effective_water_depth_m,
        "fluid_density_gcc": datum.effective_fluid_density_gcc,
        "overburden": obg_meta,
        "pore_pressure_points_count": len(pp_points_used),
        "pore_pressure_points": pp_points_used,
        "fracture_model": "lot_calibrated_k" if lot_calibration_meta["applied"] else frat_cfg.model.value,
        "lot_calibration": lot_calibration_meta,
        "nct": nct_params,
        "pip_source": origem_res,
        "pip_influx_density_ppg": pip_cfg.influx_density_ppg,
        "safety_margin_ppg": pip_cfg.safety_margin_ppg,
        "min_safety_factor": pip_cfg.min_safety_factor,
        "require_above_reservoir": pip_cfg.require_above_reservoir,
        "require_above_all_flow_zones": require_above_all,
    }

    response: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "data_tier_used": tier.value,
        "well_metadata": {
            "well_name": datum.well_name,
            "environment": datum.environment.value,
            "depth_reference": datum.depth_reference.value,
            "air_gap_m": datum.air_gap_m,
            "water_depth_m": datum.effective_water_depth_m,
            "fluid_density_gcc": datum.effective_fluid_density_gcc,
        },
        "parameters_used": {
            "overburden_top_model": obg_cfg.top_model.value,
            "fracture_model": provenance["fracture_model"],
            "poisson_ratio": frat_cfg.poisson_ratio,
            "stress_ratio_k": lot_calibration_meta["k_calibrated"] if lot_calibration_meta["applied"] else frat_cfg.stress_ratio_k,
            "influx_density_ppg": pip_cfg.influx_density_ppg,
            "safety_margin_ppg": pip_cfg.safety_margin_ppg,
            "min_safety_factor": pip_cfg.min_safety_factor,
            "min_window_thickness_md_m": min_thickness_md,
            "require_above_reservoir": pip_cfg.require_above_reservoir,
            "require_above_all_flow_zones": require_above_all,
            "apply_lithology_seal_filter": apply_seal_filter,
            "apply_dls_filter": apply_dls_filter,
            "max_dls_deg_30m": max_dls,
        },
        "geomechanical_ceiling": ceiling,
        "flow_zones_evaluated": flow_zones_eval,
        "approved_geo_windows": approved_windows,
        "fit_lot_audit": {
            "records": fit_audits,
            "all_consistent": all_fits_consistent,
        },
        "summary": {
            "sample_count": int(len(df_out)),
            "md_min_m": _round_or_none(df_out["MD"].min(), 2),
            "md_max_m": _round_or_none(df_out["MD"].max(), 2),
            "tvd_min_m": _round_or_none(df_out["TVD"].min(), 2),
            "tvd_max_m": _round_or_none(df_out["TVD"].max(), 2),
            "obg_median_ppg": _round_or_none(np.nanmedian(df_out["Grad_Sobrecarga"]), 3),
            "pp_median_ppg": _round_or_none(np.nanmedian(df_out["Grad_Poros"]), 3),
            "fg_median_ppg": _round_or_none(np.nanmedian(df_out["Grad_Fratura"]), 3),
            "approved_windows_count": len(approved_windows),
            "total_approved_md_m": round(sum(w["thickness_md_m"] for w in approved_windows), 2),
        },
        "profile": _serializar_perfil(df_out),
        "warnings": warnings,
        "provenance": provenance,
    }

    if incluir_dataframe:
        df_clean = df_out.drop(columns=["_Filtro_Janela_Ativo"], errors="ignore")
        response["_ppfg_result"] = PPFGResult(
            df=df_clean,
            indicator_used=indicator_used,
            nct_params=nct_params,
            reservoir_tvd_used_m=float(zona_ref["top_tvd_m"]) if zona_ref else None,
            reservoir_pp_used_ppg=float(zona_ref["reservoir_pp_ppg"]) if zona_ref else None,
            warnings=tuple(warnings),
            provenance=provenance,
            fit_audits=fit_audits,
        )

    return response


def construir_payload_de_dataframes(
    well_name: str,
    environment: str = "offshore",
    depth_reference: str = "RKB",
    air_gap_m: float = 25.0,
    water_depth_m: float = 235.0,
    fluid_density_gcc: Optional[float] = None,
    df_trajetoria: Optional[pd.DataFrame] = None,
    df_litologia: Optional[pd.DataFrame] = None,
    pore_pressure_points: Optional[List[Dict[str, Any]]] = None,
    integrity_tests: Optional[Iterable[Any]] = None,
    df_logs: Optional[pd.DataFrame] = None,
    geomechanics_params: Optional[Dict[str, Any]] = None,
    plug_criteria: Optional[Dict[str, Any]] = None,
    mode: str = "auto",
) -> Dict[str, Any]:
    """
    Adaptador utilitário que converte os DataFrames locais do projeto (trajetória, litologia,
    ensaios FIT/LOT e perfis opcionais) no payload JSON canônico da especificação web.
    """
    trajectory_list: List[Dict[str, Any]] = []
    if df_trajetoria is not None and not df_trajetoria.empty:
        for _, row in df_trajetoria.sort_values("MD").iterrows():
            trajectory_list.append(
                {
                    "md_m": float(row["MD"]),
                    "tvd_m": float(row["TVD"]) if "TVD" in df_trajetoria.columns and pd.notna(row["TVD"]) else None,
                    "inclination_deg": float(row["Inclinacao"]) if "Inclinacao" in df_trajetoria.columns and pd.notna(row["Inclinacao"]) else 0.0,
                    "azimuth_deg": float(row["Azimute"]) if "Azimute" in df_trajetoria.columns and pd.notna(row["Azimute"]) else 0.0,
                    "dls_deg_30m": float(row["DLS"]) if "DLS" in df_trajetoria.columns and pd.notna(row["DLS"]) else None,
                }
            )

    lithology_list: List[Dict[str, Any]] = []
    if df_litologia is not None and not df_litologia.empty:
        for _, row in df_litologia.iterrows():
            lithology_list.append(
                {
                    "top_md_m": float(row["Top_MD"]),
                    "base_md_m": float(row["Base_MD"]),
                    "lithology": str(row.get("Lithology_Type", "Unknown")),
                    "is_seal": bool(row.get("Filtro_Selo", False)),
                    "is_flow_zone": bool(row.get("Zona_Fluxo", False)),
                }
            )

    tests_list: List[Dict[str, Any]] = []
    if integrity_tests:
        for rec in integrity_tests:
            if isinstance(rec, dict):
                tests_list.append(dict(rec))
            else:
                tests_list.append(
                    {
                        "well_id": str(getattr(rec, "well_id", well_name)),
                        "test_id": str(getattr(rec, "test_id", "ENSAIO")),
                        "test_type": str(getattr(rec.test_type, "value", rec.test_type)),
                        "md_m": float(getattr(rec, "md_m", getattr(rec, "tvd_m"))),
                        "tvd_m": float(getattr(rec, "tvd_m")),
                        "emw_ppg": float(getattr(rec, "emw_reported_ppg")),
                        "source": str(getattr(rec, "source_document", "Relatório FIT/LOT")),
                    }
                )

    logs_list: List[Dict[str, Any]] = []
    if df_logs is not None and not df_logs.empty:
        keep_cols = [c for c in ["DEPTH", "RHOB", "DTC", "RES", "RT90", "AT90", "GR", "CALI"] if c in df_logs.columns]
        if keep_cols:
            sub = df_logs[keep_cols].replace({np.nan: None})
            logs_list = sub.to_dict(orient="records")

    payload: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "mode": mode,
        "well": {
            "well_name": well_name,
            "environment": environment,
            "depth_reference": depth_reference,
            "air_gap_m": float(air_gap_m),
            "water_depth_m": float(water_depth_m),
            "fluid_density_gcc": fluid_density_gcc,
        },
        "trajectory": trajectory_list,
        "lithology": lithology_list,
        "pore_pressure_points": list(pore_pressure_points or []),
        "integrity_tests": tests_list,
        "digital_logs": logs_list,
        "geomechanics_params": dict(geomechanics_params or {}),
        "plug_criteria": dict(plug_criteria or {}),
    }
    return payload
