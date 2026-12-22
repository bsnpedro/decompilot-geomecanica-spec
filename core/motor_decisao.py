from typing import Optional

import numpy as np
import pandas as pd


def avaliar_litologia_selo(z_md, df_litologia):
    """
    Retorna True se a profundidade medida (MD) estiver contida entre Top_MD e Base_MD
    de um intervalo classificado como selo (Filtro_Selo == True).
    """
    if df_litologia is None or df_litologia.empty or pd.isna(z_md):
        return False

    mascara = (
        (z_md >= df_litologia["Top_MD"])
        & (z_md <= df_litologia["Base_MD"])
        & (df_litologia["Filtro_Selo"] == True)
    )
    return bool(mascara.any())


def avaliar_qualidade_cimento(z_md, df_cimento):
    """
    Retorna True se a profundidade medida (MD) estiver entre 'Topo (m)' e 'Base (m)'
    e a 'Qualidade' for 'Excelente' ou 'Bom'.
    """
    if df_cimento is None or df_cimento.empty or pd.isna(z_md):
        return False

    mascara = (
        (z_md >= df_cimento["Topo (m)"])
        & (z_md <= df_cimento["Base (m)"])
        & (df_cimento["Qualidade"].isin(["Excelente", "Bom"]))
    )
    return bool(mascara.any())


def executar_maquina_estados_csb(
    df_continuo,
    df_litologia,
    df_cimento,
    espessura_minima_m: float = 30.0,
    margem_seguranca_ppg: float = 0.0,
    exigir_acima_reservatorio: bool = True,
    max_gap_md_m: Optional[float] = None,
):
    """
    Orquestrador FSM unificado para alocação de CSB.

    Avalia simultaneamente:
    - Geomecânica: (Grad_Fratura - Grad_PIP) >= margem_seguranca_ppg (ou Grad_PIP < Grad_Fratura se margem == 0)
      e Acima_Reservatorio == True (quando presente e exigir_acima_reservatorio=True)
    - Trajetória: DLS < 3.0 °/30m
    - Litologia: Filtro_Selo == True (avaliado em MD)
    - Cimentação: Qualidade em {'Excelente', 'Bom'} (avaliado em MD)

    Agrupa trechos contínuos aprovados com extensão medida (MD) >= espessura_minima_m.
    """
    colunas_saida = [
        "Topo MD (m)",
        "Base MD (m)",
        "Espessura MD (m)",
        "Topo TVD (m)",
        "Base TVD (m)",
        "Espessura TVD (m)",
        "Margem Geo Min (ppg)",
        "FS Geo Min",
    ]
    if df_continuo is None or df_continuo.empty:
        return pd.DataFrame(columns=colunas_saida)

    df_filtrado = df_continuo.copy()
    has_md = "MD" in df_filtrado.columns and df_filtrado["MD"].notna().any()
    has_tvd = "TVD" in df_filtrado.columns and df_filtrado["TVD"].notna().any()

    eixo_md = "MD" if has_md else "TVD"
    eixo_tvd = "TVD" if has_tvd else "MD"

    df_filtrado = df_filtrado.sort_values(eixo_md).reset_index(drop=True)

    # 1. Avaliações contínuas com proteção contra NaN
    grad_pip = pd.to_numeric(df_filtrado["Grad_PIP"], errors="coerce")
    grad_frat = pd.to_numeric(df_filtrado["Grad_Fratura"], errors="coerce")
    if "DLS" in df_filtrado.columns:
        dls = pd.to_numeric(df_filtrado["DLS"], errors="coerce")
    else:
        dls = pd.Series(0.0, index=df_filtrado.index)

    margem_geo = grad_frat - grad_pip
    with np.errstate(divide="ignore", invalid="ignore"):
        fs_geo = pd.Series(
            np.where(grad_pip > 0, grad_frat / grad_pip, np.nan),
            index=df_filtrado.index,
        )

    margem_req = max(0.0, float(margem_seguranca_ppg))
    if margem_req > 0.0:
        cond_geo = grad_pip.notna() & grad_frat.notna() & (margem_geo >= margem_req)
    else:
        cond_geo = grad_pip.notna() & grad_frat.notna() & (grad_pip < grad_frat)

    if exigir_acima_reservatorio and "Acima_Reservatorio" in df_filtrado.columns:
        cond_geo = cond_geo & df_filtrado["Acima_Reservatorio"].astype(bool)

    cond_dls = dls.notna() & (dls < 3.0)

    # 2. Avaliações de intervalo em MD (litologia e perfil de cimentação são indexados em MD)
    prof_md = pd.to_numeric(df_filtrado[eixo_md], errors="coerce")
    cond_lito = prof_md.apply(lambda z: avaliar_litologia_selo(z, df_litologia))
    cond_cimento = prof_md.apply(lambda z: avaliar_qualidade_cimento(z, df_cimento))

    # 3. Interseção booleana (AND)
    df_filtrado["Margem_Geo_ppg"] = margem_geo
    df_filtrado["FS_Geo"] = fs_geo
    df_filtrado["FSM_Aprovado"] = cond_geo & cond_dls & cond_lito & cond_cimento

    # 4. Agrupamento de trechos contínuos (quebrando também em gaps grandes se max_gap_md_m informado)
    mudanca = df_filtrado["FSM_Aprovado"] != df_filtrado["FSM_Aprovado"].shift()
    if max_gap_md_m is not None and float(max_gap_md_m) > 0:
        gaps = prof_md.diff().fillna(0.0) > float(max_gap_md_m)
        mudanca = mudanca | gaps
    df_filtrado["Bloco_ID"] = mudanca.cumsum()

    blocos_validos = df_filtrado[df_filtrado["FSM_Aprovado"]]
    resultados = []

    for _, grupo in blocos_validos.groupby("Bloco_ID"):
        topo_md = float(grupo[eixo_md].min())
        base_md = float(grupo[eixo_md].max())
        espessura_md = base_md - topo_md

        topo_tvd = float(grupo[eixo_tvd].min())
        base_tvd = float(grupo[eixo_tvd].max())
        espessura_tvd = base_tvd - topo_tvd

        # 5. Filtro normativo de extensão contínua (>= 30.0 metros)
        if espessura_md >= espessura_minima_m:
            m_min = grupo["Margem_Geo_ppg"].min()
            fs_min = grupo["FS_Geo"].min()
            resultados.append(
                {
                    "Topo MD (m)": round(topo_md, 2),
                    "Base MD (m)": round(base_md, 2),
                    "Espessura MD (m)": round(espessura_md, 2),
                    "Topo TVD (m)": round(topo_tvd, 2),
                    "Base TVD (m)": round(base_tvd, 2),
                    "Espessura TVD (m)": round(espessura_tvd, 2),
                    "Margem Geo Min (ppg)": round(float(m_min), 3) if pd.notna(m_min) else None,
                    "FS Geo Min": round(float(fs_min), 3) if pd.notna(fs_min) else None,
                }
            )

    return pd.DataFrame(resultados, columns=colunas_saida)
