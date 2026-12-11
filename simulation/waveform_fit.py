"""A transparent fitted-waveform endpoint independent of proprietary LCModel output."""
from dataclasses import dataclass

import numpy as np
from scipy.optimize import nnls

from .fid import band_projection, spectrum
from .realism import design_diagnostics


@dataclass(frozen=True)
class FitResult:
    coefficients: np.ndarray
    target_waveform: np.ndarray
    projection: float
    approx_projection: float
    freq_hz: float
    phase_rad: float
    linewidth_hz: float
    residual_l2: float


class WaveformFit:
    """Evaluate a fixed shift/width grid; fit common phase and nonnegative coefficients."""

    def __init__(self,basis):
        self.basis=basis
        self.grid=basis.grid
        self.components=basis.design("DIFF")
        self.n=min(self.grid.points,512)
        self.candidates=[]
        for width in (0.,2.,4.,7.,10.):
            for hz in (-5.,0.,5.):
                wave=(self.components*np.exp((-np.pi*width+2j*np.pi*hz)*self.grid.time)).T
                short=wave[:self.n]
                self.candidates.append((width,hz,wave,short,np.linalg.pinv(short),np.r_[short.real,short.imag]))
        region=(self.grid.ppm>=2.8)&(self.grid.ppm<=3.2)
        self.condition,self.cosine=design_diagnostics(spectrum(self.components)[:,region])

    def fit(self,fid):
        y=fid[:self.n]
        result=None
        best=np.inf
        for width,hz,wave,short,pinv,mat in self.candidates:
            complex_coeff=pinv@y
            phi=np.angle(np.sum(complex_coeff*np.linalg.norm(short,axis=0)))
            phased=y*np.exp(-1j*phi)
            coeff,residual=nnls(mat,np.r_[phased.real,phased.imag])
            if residual<best:
                best=residual
                target=(wave[:,-2:]@coeff[-2:])*np.exp(1j*phi)
                result=FitResult(coeff,target,band_projection(target,self.components[-2],self.grid),
                                 float(coeff[-2:].sum()),hz,float(phi),width,float(best/np.linalg.norm(y)) if np.any(y) else 0.)
        return result
