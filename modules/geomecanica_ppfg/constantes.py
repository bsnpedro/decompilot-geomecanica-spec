"""Constantes físicas e tabelas de referência do pipeline geomecânico PPFG."""

# Conversão padrão do repositório (consistente com modules/janela_empirica/conversoes.py)
PSI_PER_PPG_M = 0.1704
PPG_PER_GCC = 8.345404
FT_PER_M = 3.28084

# Densidades padrão de fluidos (g/cm³)
DEFAULT_SEAWATER_GCC = 1.025
DEFAULT_FRESHWATER_GCC = 1.000

# Coeficientes empíricos da relação de compactação da Amoco (Golfo do México)
DEFAULT_AMOCO_BASE_PPG = 16.3
DEFAULT_AMOCO_SCALE_FT = 3125.0
DEFAULT_AMOCO_EXPONENT = 0.6

# Coeficiente de Poisson conservador por família litológica (quando modo por litologia está ativo)
DEFAULT_POISSON_RATIO = 0.33
LITHOLOGY_POISSON_RULES = (
    (("salt", "halite", "sal", "evap", "and", "anid"), 0.40),
    (("shale", "clay", "flh", "agt", "mud", "argil", "folh"), 0.35),
    (("marl", "mrg", "mar", "marga"), 0.33),
    (("lime", "dolo", "carb", "cal", "clu", "lst", "calc"), 0.30),
    (("sand", "arn", "slt", "silt", "aren", "slx", "reserv"), 0.25),
)

# Densidade média típica de matriz/formação (g/cm³) por família litológica
# Usada no Nível 1/2 (sem perfil digital RHOB) para integração física de sobrecarga (OBG)
DEFAULT_ROCK_DENSITY_GCC = 2.30
LITHOLOGY_DENSITY_RULES_GCC = (
    (("anid", "and", "anhyd"), 2.90),
    (("dolo",), 2.65),
    (("lime", "carb", "cal", "clu", "lst", "calc"), 2.55),
    (("marl", "mrg", "mar", "marga"), 2.40),
    (("shale", "clay", "flh", "agt", "mud", "argil", "folh"), 2.35),
    (("sand", "arn", "slt", "silt", "aren", "slx", "reserv"), 2.20),
    (("salt", "halite", "sal", "evap"), 2.16),
)

# Códigos de folhelho para shale picking automático
SHALE_TOKENS = ("flh", "agt", "mud", "shale", "clay", "folhelho", "argilito", "mudstone")

# Paleta de litologias (compatível com códigos ANP/Petrobras do notebook e descrições em inglês)
LITHOLOGY_PALETTE = {
    "ARN": {"label": "Arenito (ARN)", "color": "#F4D03F"},
    "CAL": {"label": "Calcário (CAL)", "color": "#76D7C4"},
    "FLH": {"label": "Folhelho (FLH)", "color": "#2E7D32"},
    "AGT": {"label": "Argilito (AGT)", "color": "#82E0AA"},
    "CLU": {"label": "Calcilutito (CLU)", "color": "#85929E"},
    "SLT": {"label": "Siltito (SLT)", "color": "#8D6E63"},
    "AND": {"label": "Anidrita (AND)", "color": "#8E44AD"},
    "SLX": {"label": "Silexito (SLX)", "color": "#48C9B0"},
    "MUD": {"label": "Mudstone (MUD)", "color": "#00ACC1"},
    "DIA": {"label": "Diabásio (DIA)", "color": "#E67E22"},
    "MSD": {"label": "Metassedimento (MSD)", "color": "#922B21"},
    "MAR": {"label": "Marga (MAR)", "color": "#EC407A"},
    "MRG": {"label": "Marga (MRG)", "color": "#5C6BC0"},
    "LST": {"label": "Limestone (LST)", "color": "#40E0D0"},
    "SHALE": {"label": "Folhelho", "color": "#2E7D32"},
    "SANDSTONE": {"label": "Arenito", "color": "#F4D03F"},
    "LIMESTONE": {"label": "Calcário", "color": "#76D7C4"},
    "MARL": {"label": "Marga", "color": "#5C6BC0"},
    "SALT": {"label": "Sal/Halita", "color": "#CE93D8"},
    "RESERVATORIO": {"label": "Reservatório", "color": "#E74C3C"},
}


def poisson_para_litologia(lithology_name: str, default: float = DEFAULT_POISSON_RATIO) -> float:
    """Retorna coeficiente de Poisson típico para um nome ou código de litologia."""
    texto = str(lithology_name or "").strip().lower()
    if not texto or texto == "nan":
        return default
    for tokens, nu in LITHOLOGY_POISSON_RULES:
        if any(token in texto for token in tokens):
            return nu
    return default


def densidade_para_litologia(lithology_name: str, default: float = DEFAULT_ROCK_DENSITY_GCC) -> float:
    """Retorna densidade média típica (g/cm³) para um nome ou código litológico (modo sem RHOB)."""
    texto = str(lithology_name or "").strip().lower()
    if not texto or texto == "nan":
        return default
    for tokens, rho in LITHOLOGY_DENSITY_RULES_GCC:
        if any(token in texto for token in tokens):
            return rho
    return default


def eh_folhelho(lithology_name: str) -> bool:
    """Indica se o rótulo litológico representa um folhelho/argilito apto à NCT."""
    texto = str(lithology_name or "").strip().lower()
    if not texto or texto == "nan":
        return False
    return any(token in texto for token in SHALE_TOKENS)


def cor_para_litologia(lithology_name: str) -> str:
    """Resolve cor consistente para o track de litologia."""
    raw = str(lithology_name or "").strip()
    upper = raw.upper()
    if upper in LITHOLOGY_PALETTE:
        return LITHOLOGY_PALETTE[upper]["color"]
    lower = raw.lower()
    if "reservat" in lower:
        return LITHOLOGY_PALETTE["RESERVATORIO"]["color"]
    if any(t in lower for t in ("shale", "folh", "clay", "argil", "mud")):
        return LITHOLOGY_PALETTE["FLH"]["color"]
    if any(t in lower for t in ("sand", "aren", "silt")):
        return LITHOLOGY_PALETTE["ARN"]["color"]
    if any(t in lower for t in ("lime", "calc", "dolo", "carb")):
        return LITHOLOGY_PALETTE["CAL"]["color"]
    if any(t in lower for t in ("marl", "marga")):
        return LITHOLOGY_PALETTE["MRG"]["color"]
    if any(t in lower for t in ("salt", "halit", "anid")):
        return LITHOLOGY_PALETTE["SALT"]["color"]
    return "#BDC3C7"
