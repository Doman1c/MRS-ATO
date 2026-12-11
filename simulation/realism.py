"""Phase 3B synthetic realism and paired ground truth."""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.signal import lfilter

from .acquisition import immutable
from .fid import band_projection, peak, spectrum
from .noise import complex_noise


def periodic_trace(shots, period, amplitude, offset=0, drift=0, edit_factors=(1,1)):
    order=np.arange(shots)
    return amplitude*np.cos(2*np.pi*(order+offset)/period)*(1+drift*order/max(1,shots-1))*np.asarray(edit_factors)[order%2]


def covariance_noise(rng, shape, sigma, rho_time=0., rho_shot=0.):
    """Separable stationary AR(1) with distinct time and acquired-shot axes."""
    if not 0<=rho_time<1 or not 0<=rho_shot<1:
        raise ValueError("Both correlations must be between zero and one.")
    noise=complex_noise(rng,shape,sigma,rho_time)
    if rho_shot:
        noise[1:] *= np.sqrt(1-rho_shot**2)
        noise=lfilter([1.], [1.,-rho_shot],noise,axis=0)
    return noise


def surrogate_mm(basis, mode):
    grid=basis.grid
    gaba=basis.design("DIFF")[-2]
    if mode=="matched":
        return basis.design("DIFF")[-1]
    if mode=="asymmetric":
        peaks=((3.02,16,1.),(2.93,23,.33))
    elif mode=="multiband":
        peaks=((3.02,15,1.),(2.89,22,.24),(2.05,18,-.45),(.94,20,.50))
    else:
        raise ValueError(f"Unknown MM surrogate {mode}.")
    signal=sum(weight*peak(grid,ppm,width,gaussian=True) for ppm,width,weight in peaks)
    real=band_projection(signal,gaba,grid)
    imag=band_projection(1j*signal,gaba,grid)
    return signal*complex(real,imag)/(real**2+imag**2)


@dataclass(frozen=True)
class Observation:
    """Data boundary for deployable registration and future weighting."""
    fids: np.ndarray
    edit: np.ndarray
    pair_index: np.ndarray
    grid: object


@dataclass(frozen=True)
class Truth:
    coefficients: MappingProxyType
    clean_fids: np.ndarray
    gaba_mm_fids: np.ndarray
    frequency_hz: np.ndarray
    phase_rad: np.ndarray
    efficiency: np.ndarray
    gain: np.ndarray
    noise: np.ndarray
    periodic: np.ndarray
    outliers: np.ndarray
    linewidth_extra_hz: float
    generator_condition: float
    generator_gaba_mm_cosine: float


def design_diagnostics(components):
    """L2-normalized complex column conditioning and absolute target cosine."""
    normalized=components/np.linalg.norm(components,axis=1)[:,None]
    return float(np.linalg.cond(normalized.T)),float(abs(np.vdot(normalized[-2],normalized[-1])))


def generate(basis,ranges,scenario,seed,shots,coefficients=None):
    """Generate one realization and a separate evaluation-only truth object."""
    if shots<2 or shots%2:
        raise ValueError("Edited acquisitions require complete pairs at generation.")
    coef_rng, motion_rng, artifact_rng, noise_rng=[np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(4)]
    g=basis.grid
    c={n:float(coef_rng.uniform(*ranges[n])) for n in basis.names} if coefficients is None else dict(coefficients)
    if set(c)!=set(basis.names) or any(not np.isfinite(v) or v<0 for v in c.values()):
        raise ValueError("Use a finite nonnegative coefficient for each basis component.")
    c["MM30"]*=scenario.get("mm_scale",1.)
    extra=float(coef_rng.uniform(*scenario.get("linewidth",[0,0])))
    data=basis.fid.copy()
    data[1,-1]=surrogate_mm(basis,scenario.get("mm_shape","matched"))
    data*=np.exp(-np.pi*extra*g.time)
    difference=data[1]-data[0]
    band=(g.ppm>=2.8)&(g.ppm<=3.2)
    condition,cosine=design_diagnostics(spectrum(difference)[:,band])
    amplitudes=np.array([c[n] for n in basis.names])
    off=amplitudes@data[0]; diff=amplitudes@difference
    off_target=amplitudes[-2:]@data[0,-2:]; diff_target=amplitudes[-2:]@difference[-2:]
    order=np.arange(shots); edit=order%2; u=order/(shots-1)
    efficiency=np.ones(shots)
    efficiency[1::2]=np.clip(1+scenario.get("editing_sd",0.)*motion_rng.standard_normal(shots//2),.35,1.65)
    modulation=edit*efficiency
    clean=off+modulation[:,None]*diff
    targeted=off_target+modulation[:,None]*diff_target
    frequency=scenario.get("smooth_hz",0.)*np.sin(2*np.pi*u)+scenario.get("ramp_hz",0.)*u+scenario.get("jump_hz",0.)*(u>=.63)
    phase=scenario.get("phase_sd",0.)*motion_rng.standard_normal(shots)+scenario.get("phase_jump",0.)*(u>=.54)
    sd=scenario.get("gain_sd",0.)
    gain=np.exp(sd*motion_rng.standard_normal(shots)-sd**2/2)
    factor=np.asarray(scenario.get("edit_factors",[1.,1.]))[edit]
    trace=periodic_trace(shots,scenario.get("period_shots",16),scenario.get("period_amplitude",0.),
                         scenario.get("period_offset",0),scenario.get("period_drift",0.),scenario.get("edit_factors",[1.,1.]))
    lipid=peak(g,1.3,38)+.48*peak(g,.94,29)
    artifacts=(scenario.get("lipid",0.)*factor+trace)[:,None]*lipid
    artifacts+=scenario.get("water",0.)*(1+.35*np.cos(2*np.pi*u))[:,None]*peak(g,4.68,9)
    artifacts+=scenario.get("baseline",0.)*factor[:,None]*(peak(g,2.1,170)+.5j*peak(g,3.3,115))
    outlier=np.zeros(shots,dtype=bool)
    indices=artifact_rng.choice(shots,scenario.get("outliers",0),replace=False)
    outlier[indices]=True
    artifacts[indices]+=complex_noise(artifact_rng,(len(indices),g.points),scenario.get("outlier_rms",0.))
    noise=covariance_noise(noise_rng,clean.shape,scenario.get("sigma",0.),scenario.get("rho_time",0.),scenario.get("rho_shot",0.))
    observed=gain[:,None]*np.exp(1j*(2*np.pi*frequency[:,None]*g.time+phase[:,None]))*clean+artifacts+noise
    return (Observation(*(immutable(x) for x in (observed,edit,order//2)),g),
            Truth(MappingProxyType(c),*(immutable(x) for x in (clean,targeted,frequency,phase,efficiency,gain,noise,trace,outlier)),
                  extra,condition,cosine))
