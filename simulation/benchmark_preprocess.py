"""Registration baselines and the Phase 4 weighting boundary."""
from dataclasses import dataclass
from typing import Protocol

import numpy as np

from .realism import Observation


@dataclass(frozen=True)
class AlignedTransients:
    observed: Observation
    data_quality: dict
    metadata: dict


@dataclass(frozen=True)
class WeightSpec:
    values: np.ndarray
    unit: str
    diagnostics: dict


class WeightingRule(Protocol):
    def __call__(self, data: AlignedTransients) -> WeightSpec: ...


def kish(weights):
    return float(weights.sum()**2/np.dot(weights,weights))


def weighted_average(data, spec):
    obs=data.observed
    values=np.asarray(spec.values,float)
    if spec.unit=="pair":
        pairs,index=np.unique(obs.pair_index,return_inverse=True)
        if values.shape!=(len(pairs),):
            raise ValueError("Pair weights follow ascending pair ID.")
        weights=values[index]
    elif spec.unit=="transient" and values.shape==obs.edit.shape:
        weights=values
    else:
        raise ValueError("Weight count or unit does not match the observation.")
    if not np.all(np.isfinite(weights)) or np.any(weights<0):
        raise ValueError("Weights must be finite and nonnegative.")
    means=[]; sizes=[]
    for state in (0,1):
        mask=obs.edit==state
        selected=weights[mask]
        if selected.sum()<=0:
            raise ValueError("Both edits require positive total weight.")
        means.append(np.average(obs.fids[mask],axis=0,weights=selected))
        sizes.append(kish(selected))
    return {"weights":weights,"off":means[0],"on":means[1],"diff":means[1]-means[0],
            "kish_off":sizes[0],"kish_on":sizes[1],"diagnostics":spec.diagnostics}


def correction(data,hz,phase):
    g=data.grid
    aligned=data.fids*np.exp(-1j*(2*np.pi*hz[:,None]*g.time+phase[:,None]))
    return Observation(aligned,data.edit,data.pair_index,g)


def estimate_registration(data):
    """Observed-data-only per-state complex template matching, coarse FFT + refinement."""
    hz=np.zeros(len(data.edit))
    phi=np.zeros(len(data.edit))
    width=min(data.grid.points,384)
    t=data.grid.time[:width]
    for state in (0,1):
        selected=data.edit==state
        values=data.fids[selected,:width].copy()
        # Data-only relative reference: average with first-point phase anchoring.
        reference=np.mean(values*np.exp(-1j*np.angle(values[:,0]))[:,None],axis=0)
        products=values*reference.conj()
        nfft=4096
        freq=np.fft.fftfreq(nfft,data.grid.dwell_s)
        valid=np.argsort(freq[np.abs(freq)<=30])
        candidates=freq[np.abs(freq)<=30][valid]
        mags=np.abs(np.fft.fft(products,n=nfft,axis=-1)[:,np.abs(freq)<=30][:,valid])
        idx=np.argmax(mags,axis=1)
        left=np.maximum(idx-1,0); right=np.minimum(idx+1,len(candidates)-1)
        y0=mags[np.arange(len(mags)),left]; y1=mags[np.arange(len(mags)),idx]; y2=mags[np.arange(len(mags)),right]
        denom=2*(y0-2*y1+y2)
        interior=(idx>0)&(idx<len(candidates)-1)&(denom!=0)
        fine=np.divide(y0-y2,denom,where=interior,out=np.zeros(len(idx)))
        shift=candidates[idx]+np.clip(fine,-.5,.5)*(candidates[1]-candidates[0])
        corrected=products*np.exp(-2j*np.pi*shift[:,None]*t)
        hz[selected]=shift
        phi[selected]=np.angle(corrected.sum(axis=1))
    return hz,phi


def equal_weights(data):
    return WeightSpec(np.ones(len(data.observed.edit)),"transient",{"rule":"equal"})


def diagnostic_weights(data,common):
    """A fixed stress diagnostic, without selecting or tuning a weighting rule."""
    obs=data.observed
    # Distance of early-time shot magnitudes to the median of the same edit.
    magnitude=np.linalg.norm(obs.fids[:,:128],axis=1)
    quality=np.ones(len(obs.edit))
    for state in (0,1):
        mask=obs.edit==state
        median=np.median(magnitude[mask])
        if not median:
            continue
        rel=np.abs(magnitude[mask]/median-1)
        quality[mask]=1/(1+rel)
    if common:
        pairs=np.unique(obs.pair_index)
        v=np.array([np.min(quality[obs.pair_index==k]) for k in pairs])
        return WeightSpec(v,"pair",{"rule":"diagnostic_shared"})
    return WeightSpec(quality,"transient",{"rule":"diagnostic_separate"})


def cancellation(values,edit,pair,weights,block_size):
    values=np.asarray(values)
    if block_size<1 or len(values)!=len(edit) or len(weights)!=len(edit) or len(pair)!=len(edit):
        raise ValueError("Periodic workflow requires matching shot and pair axes and a positive block size.")
    weights=np.asarray(weights,float)
    totals=np.asarray([np.sum(weights[edit==state]) for state in (0,1)])
    if not np.all(np.isfinite(weights)) or np.any(weights<0) or np.any(totals<=0):
        raise ValueError("Periodic averaging requires finite, nonnegative weights with both edits represented.")
    active=np.asarray(weights)>0
    complete=0; absent=0; block_residuals=[]
    for p in np.unique(pair):
        use=active&(pair==p)
        complete+=int(np.any(use&(edit==0)) and np.any(use&(edit==1)))
        absent+=int(not np.any(use))
    norm=weights/totals[edit]
    signed=values*norm*np.where(edit==1,1,-1)
    for block in np.unique(pair//block_size):
        block_residuals.append(float(signed[pair//block_size==block].sum()))
    return {"diff_residual":float(signed.sum()),"complete_pairs":complete,
            "incomplete_pairs":int(len(np.unique(pair))-complete-absent),"absent_pairs":absent,"blocks":len(block_residuals),
            "max_abs_block_residual":max(map(abs,block_residuals)),"block_residuals":block_residuals}
