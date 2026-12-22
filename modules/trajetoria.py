from pathlib import Path
from typing import Union

import numpy as np
import pandas as pd


def _carregar_tabela_trajetoria(caminho_arquivo: Union[str, Path]) -> pd.DataFrame:
    """Lê arquivos direcionais em CSV ou Excel (.xlsx/.xlsm/.xls)."""
    path = Path(caminho_arquivo)
    ext = path.suffix.lower()

    if ext in {".xlsx", ".xlsm", ".xls"}:
        df_raw = pd.read_excel(path, engine="openpyxl", header=None)
        header_row = 0
        for idx, row in df_raw.iterrows():
            texto = " ".join(str(val).lower() for val in row.tolist())
            if "md" in texto and ("inclina" in texto or "inc" in texto or "tvd" in texto):
                header_row = idx
                break
        df = pd.read_excel(path, engine="openpyxl", header=header_row)
    else:
        try:
            df = pd.read_csv(path, sep=None, engine="python", skiprows=1)
        except Exception:
            df = pd.read_csv(path, sep=None, engine="python")
        df.columns = df.columns.astype(str).str.strip()
        if not any("md" in col.lower() for col in df.columns):
            df = pd.read_csv(path, sep=None, engine="python")

    df.columns = df.columns.astype(str).str.strip()
    # Remove colunas totalmente vazias ou "Unnamed" sem dados relevantes
    df = df.dropna(axis=1, how="all")
    return df


def _converter_coluna_numerica(serie: pd.Series) -> pd.Series:
    """Converte strings numéricas (formato BR com vírgula ou EN com ponto) para float."""
    if pd.api.types.is_numeric_dtype(serie):
        return pd.to_numeric(serie, errors="coerce")

    texto = serie.astype(str).str.strip()
    tem_virgula = texto.str.contains(",", regex=False)
    # Quando há vírgula decimal (ex.: "1.234,56" ou "259,00"), remove pontos de milhar e troca ',' por '.'
    normalizado = texto.where(
        ~tem_virgula,
        texto.str.replace(".", "", regex=False).str.replace(",", ".", regex=False),
    )
    return pd.to_numeric(normalizado, errors="coerce")


def processar_trajetoria(caminho_arquivo: Union[str, Path]) -> pd.DataFrame:
    """
    Carrega os dados direcionais (CSV ou Excel) e calcula a trajetória espacial
    usando o Método da Mínima Curvatura (MCM) e o DLS (°/30m).
    """
    df = _carregar_tabela_trajetoria(caminho_arquivo)

    mapa_colunas = {}
    for col in df.columns:
        col_lower = col.lower()
        if "md" in col_lower and "MD" not in mapa_colunas.values():
            mapa_colunas[col] = "MD"
        elif ("inclina" in col_lower or "inc" in col_lower) and "Inclinacao" not in mapa_colunas.values():
            mapa_colunas[col] = "Inclinacao"
        elif ("azimut" in col_lower or "azi" in col_lower) and "Azimute" not in mapa_colunas.values():
            mapa_colunas[col] = "Azimute"
        elif "tvd" in col_lower and "TVD" not in mapa_colunas.values():
            mapa_colunas[col] = "TVD"
        elif "afastamento" in col_lower and "Afastamento" not in mapa_colunas.values():
            mapa_colunas[col] = "Afastamento"

    df = df.rename(columns=mapa_colunas)

    if "MD" not in df.columns:
        raise ValueError(
            f"As colunas direcionais não foram identificadas no arquivo. Colunas lidas: {list(df.columns)}"
        )

    colunas_calculo = ["MD", "Inclinacao", "Azimute", "TVD", "Afastamento"]
    for col in colunas_calculo:
        if col in df.columns:
            df[col] = _converter_coluna_numerica(df[col])

    df = df.dropna(subset=["MD"]).sort_values("MD").reset_index(drop=True)

    if "Inclinacao" not in df.columns:
        df["Inclinacao"] = 0.0
    if "Azimute" not in df.columns:
        df["Azimute"] = 0.0

    # Método da Mínima Curvatura (MCM)
    inc_rad = np.radians(df["Inclinacao"].fillna(0.0))
    azm_rad = np.radians(df["Azimute"].fillna(0.0))
    delta_md = df["MD"].diff().fillna(0.0)

    cos_beta = (
        (np.cos(inc_rad.shift(1)) * np.cos(inc_rad))
        + (np.sin(inc_rad.shift(1)) * np.sin(inc_rad) * np.cos(azm_rad - azm_rad.shift(1)))
    )
    beta = np.arccos(np.clip(cos_beta.fillna(1.0), -1.0, 1.0))

    with np.errstate(divide="ignore", invalid="ignore"):
        df["DLS"] = np.where(delta_md > 0, np.degrees(beta) * (30.0 / delta_md), 0.0)

    rf = np.where(beta != 0, np.tan(beta / 2.0) / (beta / 2.0), 1.0)
    delta_y_mcm = (
        (delta_md / 2.0)
        * (np.sin(inc_rad.shift(1).fillna(0.0)) * np.cos(azm_rad.shift(1).fillna(0.0)) + np.sin(inc_rad) * np.cos(azm_rad))
        * rf
    )
    delta_x_mcm = (
        (delta_md / 2.0)
        * (np.sin(inc_rad.shift(1).fillna(0.0)) * np.sin(azm_rad.shift(1).fillna(0.0)) + np.sin(inc_rad) * np.sin(azm_rad))
        * rf
    )
    delta_z_mcm = (
        (delta_md / 2.0)
        * (np.cos(inc_rad.shift(1).fillna(0.0)) + np.cos(inc_rad))
        * rf
    )

    df["X_Easting_MCM"] = delta_x_mcm.cumsum()
    df["Y_Northing_MCM"] = delta_y_mcm.cumsum()

    if "TVD" not in df.columns or df["TVD"].isna().all():
        tvd_inicial = float(df["MD"].iloc[0]) if not df.empty else 0.0
        df["TVD"] = tvd_inicial + delta_z_mcm.cumsum()

    if "Afastamento" in df.columns and df["Afastamento"].notna().any():
        df["Deslocamento_Horizontal"] = df["Afastamento"]
    else:
        df["Deslocamento_Horizontal"] = np.sqrt(df["X_Easting_MCM"] ** 2 + df["Y_Northing_MCM"] ** 2)

    return df


def interpolar_tvd_por_md(df_traj: pd.DataFrame, md_values) -> np.ndarray:
    """
    Projeta profundidades MD para TVD usando a trajetória direcional.
    Extrapolação acima da 1ª estação usa cos(inc_0); abaixo da última usa cos(inc_n).
    """
    md_arr = np.asarray(md_values, dtype=float)
    valid = df_traj[["MD", "TVD"]].dropna().sort_values("MD").drop_duplicates(subset=["MD"])
    if valid.empty:
        return md_arr.copy()

    md_ref = valid["MD"].to_numpy(dtype=float)
    tvd_ref = valid["TVD"].to_numpy(dtype=float)
    tvd_interp = np.interp(md_arr, md_ref, tvd_ref)

    inc_series = df_traj.loc[valid.index, "Inclinacao"] if "Inclinacao" in df_traj.columns else pd.Series(0.0, index=valid.index)
    cos_top = float(np.cos(np.radians(inc_series.iloc[0]))) if pd.notna(inc_series.iloc[0]) else 1.0
    cos_bot = float(np.cos(np.radians(inc_series.iloc[-1]))) if pd.notna(inc_series.iloc[-1]) else 1.0

    acima = md_arr < md_ref[0]
    abaixo = md_arr > md_ref[-1]
    if np.any(acima):
        tvd_interp[acima] = np.maximum(0.0, tvd_ref[0] - (md_ref[0] - md_arr[acima]) * cos_top)
    if np.any(abaixo):
        tvd_interp[abaixo] = tvd_ref[-1] + (md_arr[abaixo] - md_ref[-1]) * cos_bot

    return tvd_interp


def interpolar_dls_por_md(df_traj: pd.DataFrame, md_values) -> np.ndarray:
    """Interpola DLS (°/30m) ao longo de profundidades MD."""
    md_arr = np.asarray(md_values, dtype=float)
    if df_traj is None or df_traj.empty or "MD" not in df_traj.columns or "DLS" not in df_traj.columns:
        return np.zeros_like(md_arr, dtype=float)

    valid = df_traj[["MD", "DLS"]].dropna().sort_values("MD").drop_duplicates(subset=["MD"])
    if valid.empty:
        return np.zeros_like(md_arr, dtype=float)

    return np.interp(md_arr, valid["MD"].to_numpy(dtype=float), valid["DLS"].to_numpy(dtype=float))
