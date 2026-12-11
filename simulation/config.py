"""Validated Phase 3A configuration and stable reproducibility identifiers."""
from dataclasses import asdict, dataclass, field
import hashlib
import json
import math

from .fid import Grid


@dataclass(frozen=True)
class Noise:
    sigma: float = 0.0  # complex RMS; each quadrature has sigma/sqrt(2)
    rho: float = 0.0  # stationary AR(1) across time within a transient


@dataclass(frozen=True)
class Artifact:
    frequency_hz: float = 0.0
    drift_hz_per_shot: float = 0.0
    walk_step_hz: float = 0.0
    freq_jump_shot: int = 0
    freq_jump_hz: float = 0.0
    phase_rad: float = 0.0
    phase_jump_shot: int = 0
    phase_jump_rad: float = 0.0
    log_gain_sd: float = 0.0
    outlier_count: int = 0
    outlier_rms: float = 0.0
    water_amplitude: float = 0.0
    lipid_amplitude: float = 0.0
    periodic_amplitude: float = 0.0
    periodic_shots: int = 16
    periodic_edit: str = "both"
    mm_amplitude_scale: float = 1.0
    mm_broadening_hz: float = 0.0
    linewidth_extra_hz: float = 0.0


@dataclass(frozen=True)
class Config:
    grid: Grid = field(default_factory=Grid)
    transients: int = 128
    seed: int = 0
    split: str = "development"
    noise: Noise = field(default_factory=Noise)
    artifact: Artifact = field(default_factory=Artifact)

    def __post_init__(self):
        a, n, g = self.artifact, self.noise, self.grid
        if (type(self.transients) is not int or self.transients < 2 or self.transients % 2
                or type(self.seed) is not int or self.seed < 0 or not self.split):
            raise ValueError("Use an even transient count, a nonnegative integer seed and a split name.")
        if type(g.points) is not int or g.points < 4 or any(not math.isfinite(v) for v in asdict(g).values()):
            raise ValueError("The sampling grid must be finite and contain at least four points.")
        if g.dwell_s <= 0 or g.hz_per_ppm <= 0 or g.te_ms <= 0:
            raise ValueError("Dwell, transmitter frequency and TE must be positive.")
        if not math.isfinite(n.sigma) or n.sigma < 0 or not 0 <= n.rho < 1:
            raise ValueError("Noise sigma must be nonnegative and 0 <= rho < 1.")
        if any(not math.isfinite(v) for v in asdict(a).values() if not isinstance(v,str)):
            raise ValueError("Artifact parameters must be finite.")
        for val in (a.walk_step_hz, a.log_gain_sd, a.outlier_rms, a.water_amplitude, a.lipid_amplitude,
                    a.periodic_amplitude, a.mm_amplitude_scale, a.mm_broadening_hz, a.linewidth_extra_hz):
            if val < 0:
                raise ValueError("Artifact magnitudes, linewidths and scales must be nonnegative.")
        for val in (a.freq_jump_shot, a.phase_jump_shot, a.outlier_count):
            if type(val) is not int or not 0 <= val <= self.transients:
                raise ValueError("Jump indices and outlier count must lie in the acquisition.")
        if type(a.periodic_shots) is not int or a.periodic_shots < 2 or a.periodic_edit not in {"both", "OFF", "ON"}:
            raise ValueError("A periodic artifact requires a period >=2 and an explicit edit scope.")

    @property
    def sha256(self):
        return hashlib.sha256(json.dumps(asdict(self),sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()
