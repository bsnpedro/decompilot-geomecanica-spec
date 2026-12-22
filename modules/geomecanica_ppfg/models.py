"""Modelos de configuração e saída do pipeline geomecânico 1D (PPFG/Eaton)."""

from dataclasses import dataclass, field
from enum import Enum
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd

from .constantes import (
    DEFAULT_AMOCO_BASE_PPG,
    DEFAULT_AMOCO_EXPONENT,
    DEFAULT_AMOCO_SCALE_FT,
    DEFAULT_FRESHWATER_GCC,
    DEFAULT_POISSON_RATIO,
    DEFAULT_SEAWATER_GCC,
)


class WellEnvironment(str, Enum):
    OFFSHORE = "offshore"
    ONSHORE = "onshore"


class DepthAxisType(str, Enum):
    MD = "MD"
    TVD = "TVD"


class DepthReferenceType(str, Enum):
    RKB = "RKB"
    MSL = "MSL"
    BML = "BML"
    GL = "GL"


class OverburdenTopModel(str, Enum):
    SHALLOW_CONSTANT = "constante_rasa"
    AMOCO = "amoco"


class NCTIndicator(str, Enum):
    AUTO = "auto"
    SONIC = "DTC"
    RESISTIVITY = "RES"
    DEXP = "DEXP"


class NCTStrategy(str, Enum):
    NORMAL_INTERVAL = "intervalo_normal"
    EXPANDING_WINDOW = "janela_expansiva"


class NCTCurveModel(str, Enum):
    EXPONENTIAL = "exponencial"
    LOG_DEPTH = "log_profundidade"


class FractureModel(str, Enum):
    EATON_POISSON = "eaton_poisson"
    MATTHEWS_KELLY_K = "matthews_kelly_k"
    LITHOLOGY_POISSON = "litologia_poisson"


class DataTier(str, Enum):
    """Nível de disponibilidade de dados usado pelo motor geomecânico unificado."""

    LEVEL_1_TABULAR = "level_1_tabular"
    LEVEL_2_PDF_HYBRID = "level_2_pdf_hybrid"
    LEVEL_3_DIGITAL_LOGS = "level_3_digital_logs"


@dataclass(frozen=True)
class WellDatumConfig:
    """Referencial geométrico e ambiente do poço."""

    environment: WellEnvironment = WellEnvironment.OFFSHORE
    depth_axis: DepthAxisType = DepthAxisType.MD
    depth_reference: DepthReferenceType = DepthReferenceType.RKB
    air_gap_m: float = 25.0
    water_depth_m: float = 0.0
    fluid_density_gcc: Optional[float] = None
    well_name: str = ""

    @property
    def effective_water_depth_m(self) -> float:
        if self.environment is WellEnvironment.ONSHORE:
            return 0.0
        return max(0.0, float(self.water_depth_m))

    @property
    def effective_fluid_density_gcc(self) -> float:
        if self.fluid_density_gcc is not None and self.fluid_density_gcc > 0:
            return float(self.fluid_density_gcc)
        if self.environment is WellEnvironment.ONSHORE:
            return DEFAULT_FRESHWATER_GCC
        return DEFAULT_SEAWATER_GCC

    @property
    def datum_label(self) -> str:
        ref = self.depth_reference.value
        env = "Offshore" if self.environment is WellEnvironment.OFFSHORE else "Onshore"
        return f"{ref} ({env})"


@dataclass(frozen=True)
class OverburdenConfig:
    """Parâmetros de integração do gradiente de sobrecarga (OBG / Sv)."""

    top_model: OverburdenTopModel = OverburdenTopModel.SHALLOW_CONSTANT
    shallow_density_gcc: Optional[float] = None
    amoco_base_ppg: float = DEFAULT_AMOCO_BASE_PPG
    amoco_scale_ft: float = DEFAULT_AMOCO_SCALE_FT
    amoco_exponent: float = DEFAULT_AMOCO_EXPONENT


@dataclass(frozen=True)
class NCTConfig:
    """Parâmetros da Linha de Compactação Normal (NCT)."""

    indicator: NCTIndicator = NCTIndicator.AUTO
    strategy: NCTStrategy = NCTStrategy.NORMAL_INTERVAL
    curve_model: NCTCurveModel = NCTCurveModel.EXPONENTIAL
    use_shale_filter: bool = True
    gr_shale_cutoff: float = 75.0
    normal_top_m: Optional[float] = None
    normal_base_m: Optional[float] = None
    trend_size_m: float = 100.0
    step_size_m: float = 100.0
    dtc_matrix_us_ft: float = 55.5
    min_points: int = 5


@dataclass(frozen=True)
class EatonConfig:
    """Expoentes e regras físicas da equação de Eaton."""

    sonic_exponent: float = 3.0
    resistivity_exponent: float = 1.2
    dexp_exponent: float = 1.2
    clip_to_overburden: bool = True
    evaluate_only_in_shales: bool = True
    floor_to_hydrostatic: bool = False


@dataclass(frozen=True)
class FractureConfig:
    """Parâmetros do modelo de gradiente de fratura / tensão horizontal mínima."""

    model: FractureModel = FractureModel.EATON_POISSON
    poisson_ratio: float = DEFAULT_POISSON_RATIO
    stress_ratio_k: float = 0.50


@dataclass(frozen=True)
class PIPConfig:
    """Parâmetros para cálculo da Pressão Interna Potencial (PIP) e critério de janela."""

    reservoir_tvd_m: Optional[float] = None
    reservoir_md_m: Optional[float] = None
    influx_density_ppg: float = 1.6
    reservoir_pp_ppg_override: Optional[float] = None
    safety_margin_ppg: float = 0.0
    min_safety_factor: Optional[float] = None
    require_above_reservoir: bool = True
    use_multi_zone_envelope: bool = True


@dataclass(frozen=True)
class PPFGConfig:
    """Configuração completa do pipeline geomecânico 1D."""

    datum: WellDatumConfig = field(default_factory=WellDatumConfig)
    overburden: OverburdenConfig = field(default_factory=OverburdenConfig)
    nct: NCTConfig = field(default_factory=NCTConfig)
    eaton: EatonConfig = field(default_factory=EatonConfig)
    fracture: FractureConfig = field(default_factory=FractureConfig)
    pip: PIPConfig = field(default_factory=PIPConfig)


@dataclass
class PPFGResult:
    """Resultado completo e auditável do pipeline geomecânico 1D."""

    df: pd.DataFrame
    indicator_used: Optional[str]
    nct_params: Dict[str, Any] = field(default_factory=dict)
    reservoir_tvd_used_m: Optional[float] = None
    reservoir_pp_used_ppg: Optional[float] = None
    warnings: Tuple[str, ...] = ()
    provenance: Dict[str, Any] = field(default_factory=dict)
    fit_audits: List[Dict[str, Any]] = field(default_factory=list)
