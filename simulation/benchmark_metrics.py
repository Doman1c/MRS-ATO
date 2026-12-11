"""Estimands and finite-sample summaries for the Phase 3B benchmark."""
import numpy as np

from .fid import spectrum


def peak_snr(spec,ppm,edit):
    """Pinned Osprey op_get_Multispectra_SNR for a scalar OFF/DIFF spectrum."""
    low,high={"OFF":(2.9,3.1),"DIFF":(2.8,3.2)}[edit]
    peak=np.abs(spec[(ppm>low)&(ppm<high)])
    freq=(ppm>-2)&(ppm<0)
    samples=spec[freq]
    if not len(peak) or len(samples)<3 or np.count_nonzero(peak==np.max(peak))!=1:
        return 0.
    detrended=samples-np.polyval(np.polyfit(ppm[freq],samples,2),ppm[freq])
    noise=np.std(detrended.real,ddof=1)
    signal=peak.max()-samples.real.mean()
    if noise==0:
        return float(np.sign(signal)*np.inf) if signal!=0 else 0.
    result=signal/noise
    return 0. if np.isnan(result) else float(result)


def osprey_ppm(grid):
    """Use the fixed source's water reference and half-bin labels."""
    hz=np.fft.fftshift(np.fft.fftfreq(grid.points,grid.dwell_s))
    return (hz+0.5/(grid.points*grid.dwell_s))/grid.hz_per_ppm+4.68


def spectrum_at_water(fid,grid):
    shift=(4.68-grid.reference_ppm)*grid.hz_per_ppm
    return spectrum(fid*np.exp(-2j*np.pi*shift*grid.time))


def sample_errors(estimates, truths):
    e=np.asarray(estimates,float)
    t=np.asarray(truths,float)
    valid=np.isfinite(e)&np.isfinite(t)
    diff=e[valid]-t[valid]
    if not diff.size:
        return {"n":0,"bias":None,"variance_population":None,"variance_sample":None,"rmse":None,
                "nrmse_rms_truth":None,"identity_error":None}
    bias=float(diff.mean())
    variance=float(diff.var())
    mse=float(np.mean(diff**2))
    scale=float(np.sqrt(np.mean(t[valid]**2)))
    return {"n":len(diff),"bias":bias,"variance_population":variance,
            "variance_sample":float(diff.var(ddof=1)) if len(diff)>1 else None,
            "rmse":float(np.sqrt(mse)),"nrmse_rms_truth":float(np.sqrt(mse)/scale) if scale else None,
            "identity_error":abs(mse-bias**2-variance)}


def errors(value,truth):
    delta=value-truth
    return {"signed_error":float(delta),"absolute_error":float(abs(delta)),
            "relative_error":float(delta/abs(truth)) if truth!=0 else None}


def ratio(n,d):
    return float(n/d) if d!=0 else None


def registration_rmse(hz,phi,truth_hz,truth_phi,edit):
    """Relative error within each edit state. B3 has an arbitrary reference."""
    df=hz-truth_hz
    dphase=phi-truth_phi
    for state in (0,1):
        mask=edit==state
        df[mask]-=np.mean(df[mask])
        dphase[mask]-=np.angle(np.mean(np.exp(1j*dphase[mask])))
    return float(np.sqrt(np.mean(df**2))),float(np.sqrt(np.mean(np.angle(np.exp(1j*dphase))**2)))
