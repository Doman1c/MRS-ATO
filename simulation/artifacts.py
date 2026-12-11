"""Independent, traceable additive and multiplicative perturbations."""
import numpy as np

from .fid import peak
from .noise import complex_noise


def perturbations(config, states, rngs):
    a, grid = config.artifact, config.grid
    walk_rng, gain_rng, outlier_rng = rngs
    order = np.arange(config.transients)
    walk = np.r_[0.0, np.cumsum(walk_rng.normal(0, a.walk_step_hz, config.transients-1))]
    frequency = a.frequency_hz + a.drift_hz_per_shot*order + walk + a.freq_jump_hz*(order>=a.freq_jump_shot)
    phase = a.phase_rad + a.phase_jump_rad*(order>=a.phase_jump_shot)
    gain = np.exp(gain_rng.normal(-a.log_gain_sd**2/2,a.log_gain_sd,config.transients))
    selected = outlier_rng.choice(order,a.outlier_count,replace=False)
    periodic = a.periodic_amplitude*np.cos(2*np.pi*order/a.periodic_shots)
    if a.periodic_edit != "both":
        periodic *= states==a.periodic_edit
    water = a.water_amplitude*peak(grid,4.68,9)
    lip = peak(grid,1.30,35) + 0.55*peak(grid,0.92,27)
    additive = water+(a.lipid_amplitude+periodic[:,None])*lip
    if selected.size:
        additive[selected] += complex_noise(outlier_rng, (selected.size,grid.points),a.outlier_rms)
    labels = tuple(tuple(name for name, active in (("frequency",frequency[k]!=0), ("phase",phase[k]!=0),
        ("gain",gain[k]!=1), ("sporadic",k in selected), ("residual_water",a.water_amplitude!=0),
        ("lipid",a.lipid_amplitude!=0), ("periodic_lipid",periodic[k]!=0),
        ("mm_mismatch",a.mm_amplitude_scale!=1 or a.mm_broadening_hz!=0),
        ("linewidth_mismatch",a.linewidth_extra_hz!=0)) if active) for k in order)
    return frequency,phase,gain,additive,labels,periodic
