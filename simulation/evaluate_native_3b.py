"""Audit native Osprey transport and run the frozen LCModel development subset."""
import argparse
import csv
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.io import loadmat

from .basis import osprey_basis
from .benchmark_3b import write_csv
from .benchmark_metrics import errors, peak_snr, registration_rmse
from .benchmark_preprocess import cancellation, kish
from .fid import Grid
from .lcmodel import fit, write_basis
from .metrics import spectral_fidelity
from .waveform_fit import WaveformFit


def read_rows(path):
    with path.open(newline="",encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def run_lcmodel(config,development,output,basis_path,wrapper,scale_file):
    spec=json.loads(config.read_bytes())
    scale=json.loads(scale_file.read_bytes())
    basis=osprey_basis(basis_path,Grid(**spec["grid"]))
    output.mkdir(parents=True,exist_ok=False)
    basis_path=output/"sim_DIFF.BASIS"
    write_basis(basis_path,basis,"DIFF")
    rows=[]
    for case in read_rows(development/"lcmodel_cases.csv"):
        pack=np.load(development/"inputs"/(case["id"]+".npz"))
        for method in spec["lcmodel_subset_methods"]:
            result=fit(output/"fits"/(case["id"]+"_"+method),pack[method],basis_path,basis.grid,"DIFF",wrapper)
            for name in ("GABA","MM30","GABA+MM30","Glu+Gln","NAA+NAAG"):
                native,sd=result.rows.get(name,(None,None))
                factor=scale["calibration_factors_development_only"].get(name)
                converted=native*factor if scale["fixed_conversion_admitted"] and factor is not None and native is not None else None
                estimand=dict(zip(basis.names,pack["truth_coeff"])).get(name)
                for_issue=("missing" if native is None else "zero_amplitude" if native==0 else "rounded_zero_pctSD" if sd==0
                           else "999_sentinel" if sd==999 else "not_comparable_native_scale" if converted is None else "eligible")
                rows.append(case|dict(method=method,target=name,generator_coefficient=estimand,native_amplitude=native,native_pct_sd=sd,
                     converted_coefficient=converted,absolute_sd_basis=(abs(converted)*sd/100 if for_issue=="eligible" else None),
                     uncertainty_status=for_issue,native_snr=result.snr,native_fwhm_ppm=result.fwhm_ppm,
                     native_residual_l2=result.relative_residual,status=result.status,seconds=result.seconds,error=result.reason))
            print(case["id"],method,result.status,flush=True)
    write_csv(output/"lcmodel_native_estimates.csv",rows)


def evaluate_b0(config,development,array_dir,output,basis_path):
    spec=json.loads(config.read_bytes())
    grid=Grid(**spec["grid"])
    b=osprey_basis(basis_path,grid)
    model=WaveformFit(b)
    cases={r["id"]:r for r in read_rows(development/"native_cases.csv")}
    statuses=json.loads((array_dir/"native_results.json").read_bytes())
    if isinstance(statuses,dict):
        statuses=[statuses]
    assert set(cases)=={r["id"] for r in statuses}
    audit=[]
    coefficients=[]
    for item in statuses:
        key=item["id"]
        case=cases[key]|{"method":"B0"}
        row=case|item; row.pop("file",None)
        if item["status"]!="success":
            audit.append(row)
            continue
        m=loadmat(array_dir/key/"bridge.mat",simplify_cells=True)
        pack=np.load(development/"inputs"/(key+".npz"))
        n=int(case["na"])
        observed=pack["observed_prefix"]
        expected=observed[np.array([[0,1],[n-2,n-1]])][:,:,:12].transpose(2,0,1)
        from_water=np.exp(2j*np.pi*(4.68-grid.reference_ppm)*grid.hz_per_ppm*grid.time)
        adc=spectral_fidelity(m["input_fids"]*from_water[:12,None,None],expected)
        off,diff=(m["fids"][:,i]*from_water for i in (0,2))
        snr_off, snr_diff=(peak_snr(m["specs"][:,i],m["ppm"],edit) for i,edit in ((0,"OFF"),(2,"DIFF")))
        snr_delta=max(abs(snr_off-m["snr"][0]),abs(snr_diff-m["snr"][2]))
        region=(m["ppm"]>=1.85)&(m["ppm"]<=4.05)
        expected_diff=(m["specs"][:,1]-m["specs"][:,0])[region]
        actual_diff=m["specs"][region,2]
        cosine=np.vdot(expected_diff,actual_diff).real/(np.linalg.norm(expected_diff)*np.linalg.norm(actual_diff))
        naa=m["specs"][(m["ppm"]>=1.94)&(m["ppm"]<=2.08),2].real
        naa_negative=abs(np.min(naa))>abs(np.max(naa))
        technical_ok=adc is not None and adc<1e-10 and snr_delta<1e-8 and item["ppm_error"]<1e-9 and cosine>=.98 and naa_negative
        native_w=m["weights"].ravel()
        edit=np.tile([0,1],n//2)
        pair=np.repeat(np.arange(n//2),2)
        if (native_w.shape!=edit.shape or not np.all(np.isfinite(native_w)) or np.any(native_w<0)
                or np.any(m["weights"].sum(axis=0)<=0)):
            audit.append(row|{"status":"technical_invalid","error":"Invalid native weight vector.",
                              "transport_relative_l2":adc,"peak_snr_port_abs_error":snr_delta,"technical_valid":False})
            continue
        if not item["mapping_ok"]:
            # Explicitly keep native output and flag classification disagreement.
            technical_ok=False
        cancel=cancellation(pack["periodic"],edit,pair,native_w,block_size=8)
        common=np.repeat(np.min(m["weights"],axis=1),2)
        cancel_common=cancellation(pack["periodic"],edit,pair,common,block_size=8)
        df,dp=registration_rmse(-m["estimated_hz"].ravel(),-np.deg2rad(m["estimated_phase_deg"].ravel()),
                                pack["frequency_truth"],pack["phase_truth"],edit)
        row|=dict(transport_relative_l2=adc,peak_snr_port_abs_error=snr_delta,technical_valid=technical_ok,
                 native_diff_cosine_metabolite_band=cosine,native_naa_negative=naa_negative,
                 osprey_off_peak_snr=snr_off,osprey_diff_peak_snr=snr_diff,osprey_off_fwhm_hz=m["linewidth"][0],
                 osprey_diff_fwhm_hz=m["linewidth"][2],diff_spectral_relative_l2=spectral_fidelity(diff,pack["ideal_diff"]),
                 kish_off=kish(native_w[::2]),kish_on=kish(native_w[1::2]),frequency_centered_rmse_hz=df,
                 phase_centered_rmse_rad=dp,native_weight_periodic_residual=cancel["diff_residual"],
                 shared_pair_periodic_residual=cancel_common["diff_residual"])
        if technical_ok:
            start=perf_counter()
            try:
                f=model.fit(diff)
                row["fit_seconds"]=perf_counter()-start
                for name,estimate,truth in (("GABA",f.coefficients[-2],pack["truth_coeff"][-2]),
                        ("MM30",f.coefficients[-1],pack["truth_coeff"][-1]),
                        ("fitted_waveform_projection",f.projection,pack["truth_projection"].item()),
                        ("coefficient_projection_approximation",f.approx_projection,pack["truth_projection"].item())):
                    coefficients.append(case|{"target":name,"truth":float(truth),"estimate":estimate,**errors(estimate,truth)})
            except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
                row["status"]="fit_failure"
                row["error"]=str(exc)
        else:
            row["status"]="technical_invalid"
        audit.append(row)
    write_csv(output/"osprey_synthetic_validation.csv",audit)
    if coefficients:
        write_csv(output/"osprey_ground_truth_estimates.csv",coefficients)
    print(f"{sum(r['status']=='success' for r in audit)}/{len(audit)} native windows passed paired validation.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("lcmodel","osprey"))
    for key in ("config","development","out","basis","native-results","wrapper","scale"):
        p.add_argument("--"+key,type=Path,required=key in {"config","development","out","basis"})
    a=p.parse_args()
    if a.mode=="lcmodel":
        run_lcmodel(a.config,a.development,a.out,a.basis,a.wrapper,a.scale)
    else:
        evaluate_b0(a.config,a.development,a.native_results,a.out,a.basis)
