"""Initial, bounded Phase 3A experiment with actual persisted fit and truth rows."""
import argparse
import csv
from dataclasses import asdict, replace
import hashlib
import json
from pathlib import Path
import statistics

import numpy as np

from .acquisition import acquire
from .basis import analytical_basis, osprey_basis
from .config import Artifact, Config, Noise
from .fid import Grid, spectrum
from .lcmodel import fit, write_basis
from .metrics import aggregate, errors, native_absolute_sd, offset_errors, spectral_fidelity

CAL_LABELS = {"OFF":("NAA+NAAG","Cr+PCr","Glu+Gln"), "DIFF":("GABA","MM30","NAA+NAAG","Glu+Gln")}
VALIDATE_LABELS = {"OFF":("NAA+NAAG","Cr+PCr","Glu+Gln"), "DIFF":("GABA","MM30","GABA_model_projection")}
COMBINATIONS = {"Cr+PCr":("Cr","PCr"),"NAA+NAAG":("NAA","NAAG"),"Glu+Gln":("Glu","Gln")}


def write_csv(path, records):
    if not records:
        return
    keys = list(dict.fromkeys(k for row in records for k in row))
    with path.open("x",newline="",encoding="utf-8") as stream:
        writer = csv.DictWriter(stream,fieldnames=keys)
        writer.writeheader()
        writer.writerows(records)


def write_json(path, data):
    with path.open("x",encoding="utf-8") as stream:
        json.dump(data,stream,indent=2,allow_nan=False)
        stream.write("\n")


def physical_checks(acq, basis):
    report = {}
    for edit in ("OFF","DIFF"):
        model = basis.design(edit).T
        present = np.linalg.norm(model,axis=0)>0
        fid = acq.mean_fid(edit,acq.config.transients)
        best, *_ = np.linalg.lstsq(model[:,present],fid,rcond=None)
        fixed = np.array([acq.coefficients[n] for n in basis.names])[present]
        report[edit] = {"rank":int(np.linalg.matrix_rank(model[:,present])),"components":int(present.sum()),
                        "relative_fid_residual":spectral_fidelity(model[:,present] @ best,fid),
                        "max_abs_coefficient_error":float(np.max(abs(best-fixed)))}
        assert report[edit]["max_abs_coefficient_error"]<1e-7
    return report


def rms(x):
    return float(np.sqrt(np.mean(abs(x)**2)))


def scaling_study(basis,spec,cfg,coeff):
    rows=[]
    for seed in spec["scaling_seeds"]:
        a=acquire(basis,coeff,replace(cfg,seed=seed,split="scaling_independent",noise=Noise(spec["noise_sigma"])))
        for na in spec["scaling_na"]:
            for edit,clean in (("OFF",a.ideal_edit_fids[0]),("DIFF",a.ideal_edit_fids[1]-a.ideal_edit_fids[0])):
                error = rms(a.mean_fid(edit,na)-clean)
                rows.append(dict(seed=seed,na=na,edit=edit,config_sha256=a.config.sha256,noise_rms=error,signal_rms=rms(clean),
                                 theoretical_noise_rms=spec["noise_sigma"]*np.sqrt((2 if edit=="OFF" else 4)/na),snr_rms=rms(clean)/error))
    beta={}
    for edit in ("OFF","DIFF"):
        by_na=[statistics.mean(r["snr_rms"] for r in rows if r["edit"]==edit and r["na"]==n) for n in spec["scaling_na"]]
        beta[edit]=float(np.polyfit(np.log(spec["scaling_na"]),np.log(by_na),1)[0])
        assert abs(beta[edit]-.5)<.04, beta
    return rows,beta


def artifact_study(basis,cfg,coeff,period):
    scenarios = {"frequency_only":(Noise(),Artifact(frequency_hz=6.25)),"phase_only":(Noise(),Artifact(phase_rad=.6)),
        "lipid_only":(Noise(),Artifact(lipid_amplitude=.003)),"periodic_only":(Noise(),Artifact(periodic_amplitude=.004,periodic_shots=period,periodic_edit="OFF")),
        "correlated_only":(Noise(.00045,.65),Artifact()),"combined_smoke":(Noise(.00045,.55),Artifact(drift_hz_per_shot=.06,walk_step_hz=.15,
          freq_jump_shot=cfg.transients//2,freq_jump_hz=-5,phase_jump_shot=cfg.transients//2,phase_jump_rad=1.2,log_gain_sd=.06,
          outlier_count=4,outlier_rms=.006,water_amplitude=.004,lipid_amplitude=.002,periodic_amplitude=.001,periodic_shots=period))}
    rows=[]
    shot_rows=[]
    signals={}
    for name,(noise,artifact) in scenarios.items():
        a=acquire(basis,coeff,replace(cfg,noise=noise,artifact=artifact))
        for k in a.acquisition_order:
            shot_rows.append(dict(scenario=name,seed=a.config.seed,config_sha256=a.config.sha256,shot=k,edit=a.edit_states[k],
                                  frequency_hz=a.frequency_hz[k],phase_rad=a.phase_rad[k],gain=a.gain[k],
                                  periodic_amplitude=a.periodic_amplitude[k],artifact_labels="|".join(a.artifact_labels[k])))
        off=a.mean_fid("OFF",cfg.transients)
        signals[name] = off
        item=dict(scenario=name,seed=cfg.seed,config_sha256=a.config.sha256,frequency_span_hz=np.ptp(a.frequency_hz),
                  phase_span_rad=np.ptp(a.phase_rad),off_relative_spectral_l2=spectral_fidelity(spectrum(off),spectrum(a.ideal_edit_fids[0])),
                  frequency_error_hz=None,circular_phase_error_rad=None,detected_period_shots=None)
        if name in {"frequency_only","phase_only"}:
            mask=(abs(a.ideal_edit_fids[0])>1e-10) & (a.time_s<.04)
            phase=np.unwrap(np.angle(off[mask]/a.ideal_edit_fids[0,mask]))
            slope, intercept=np.polyfit(a.time_s[mask],phase,1)
            df,dp=offset_errors(slope/(2*np.pi),a.frequency_hz[0],intercept,a.phase_rad[0])
            item.update(frequency_error_hz=float(df),circular_phase_error_rad=float(dp))
            assert abs(df)<1e-9 and abs(dp)<1e-9
        if name=="periodic_only":
            x=(a.fids[::2,0]-a.ideal_edit_fids[0,0]).real
            k=int(np.argmax(abs(np.fft.rfft(x))[1:])+1)
            item["detected_period_shots"]=cfg.transients/k
            assert item["detected_period_shots"]==period
        rows.append(item)
    return rows,shot_rows,signals


def native_truth(acq):
    data=dict(acq.coefficients)
    for name, parts in COMBINATIONS.items():
        data[name]=sum(data[k] for k in parts)
    return data | {"GABA_model_projection":acq.gaba_model_projection}


def run_fit_pair(out, name, basis_files, basis, cfg, coeff, na, wrapper, edits=("OFF","DIFF")):
    a=acquire(basis,coeff,cfg)
    runs=[]
    for edit in edits:
        key=f"{name}_n{na}_{edit}"
        run=fit(out/"lcmodel"/key,a.mean_fid(edit,na),basis_files[edit],cfg.grid,edit,wrapper)
        runs.append((key,name,na,edit,a,run))
        print(key,run.status,f"{run.seconds:.3f}s",run.reason,flush=True)
    return runs


def calibrate(runs):
    scales={}
    for edit,labels in CAL_LABELS.items():
        by_target={key:[] for key in labels}
        for _,name,_,spec,a,fit_result in runs:
            if spec!=edit:
                continue
            truth=native_truth(a)
            for key in labels:
                if key in fit_result.rows and fit_result.rows[key][0]>0:
                    by_target[key].append(fit_result.rows[key][0]/truth[key])
        ratios=[v for values in by_target.values() for v in values]
        if len(ratios)<len(labels)*2:
            raise RuntimeError(f"Calibration for {edit} lacks the two prespecified mixtures.")
        scale=statistics.median(ratios)
        targeted = ("GABA","MM30") if edit=="DIFF" else ()
        factors={key:1/statistics.median(by_target[key]) for key in targeted}
        scales[edit]={"native_per_basis_coefficient":scale,"native_to_basis_factor":1/scale,
                      "target_native_to_basis":factors,"calibration_ratios_by_target":by_target}
    return scales


def extract(runs, scales):
    fit_rows=[]
    estimate_rows=[]
    for key,name,na,edit,a,result in runs:
        truth=native_truth(a)
        fit_row=dict(fit_id=key,scenario=name,split=a.config.split,seed=a.config.seed,na=na,edit=edit,
                       relative_residual=result.relative_residual,runtime_seconds=result.seconds,native_snr=result.snr,
                       native_fwhm_ppm=result.fwhm_ppm,native_data_shift_ppm=result.shift_ppm,fit_status=result.status,failure_reason=result.reason,
                       config_sha256=a.config.sha256,basis_mode=a.basis_metadata["mode"],noise_sigma=a.config.noise.sigma,
                       noise_rho=a.config.noise.rho,sampling_points=a.config.grid.points)
        fit_rows.append(fit_row)
        labels=[*a.coefficients.keys(),*COMBINATIONS.keys()]
        if edit=="OFF":
            labels.remove("MM30")  # no OFF template by design
        else:
            labels+= ["GABA+MM30","GABA_model_projection"]
        nominal=scales[edit]["native_to_basis_factor"]
        per_target=scales[edit]["target_native_to_basis"]
        for target in labels:
            factor=per_target.get(target,nominal)
            native,pct=result.rows.get(target,(None,None))
            expected=truth.get(target)
            estimate=native*factor if native is not None and expected is not None else None
            absolute_sd=native_absolute_sd(native,pct)
            status="missing" if native is None else "zero" if native==0 else "reported"
            if target=="GABA_model_projection" and all(k in result.rows for k in ("GABA","MM30")):
                estimate=sum(per_target[k]*result.rows[k][0] for k in ("GABA","MM30"))
                status="derived_projection"
            measurement=errors(estimate,expected) if expected is not None else errors(None,0.)
            estimate_rows.append(fit_row | dict(target=target,truth_basis=expected,native_amplitude=native,native_pct_sd=pct,
                                  estimate_status=status,native_absolute_sd=absolute_sd,
                                  absolute_sd_basis=absolute_sd*factor if absolute_sd is not None and expected is not None else None,
                                  estimate_basis=estimate,**measurement))
    return estimate_rows,fit_rows


def lc_study(out,spec,basis,cfg,coeff,wrapper):
    basis_files={edit:out/f"synthetic_{edit}.BASIS" for edit in ("OFF","DIFF")}
    for edit,file in basis_files.items():
        write_basis(file,basis,edit)
    opts=[(.9,1.0,.70,1.15),(1.2,.82,1.3,.82)]
    adapted=lambda s: coeff | {"GABA":coeff["GABA"]*s[0],"MM30":coeff["MM30"]*s[1],"NAA":coeff["NAA"]*s[2],"Cr":coeff["Cr"]*s[3]}
    cal_cfg=replace(cfg,split="scale_calibration",noise=Noise(spec["calibration_sigma"]))
    calibration=[]
    for factor,seed in zip(opts,spec["calibration_seeds"],strict=True):
        calibration.extend(run_fit_pair(out,f"cal_{seed}",basis_files,basis,replace(cal_cfg,seed=seed),adapted(factor),cfg.transients,wrapper))
    scales=calibrate(calibration)
    write_json(out/"scale_calibration.json",scales)
    validation=run_fit_pair(out,"scale_validation",basis_files,basis,replace(cal_cfg,split="scale_validation",seed=spec["calibration_validation_seed"]),
                            adapted((.96,1.08,.91,1.06)),cfg.transients,wrapper)
    rows,_=extract(validation,scales)
    verdict={r["edit"]+"/"+r["target"]:r["relative_error"] for r in rows if r["target"] in VALIDATE_LABELS[r["edit"]]}
    tolerance=spec["calibration_absolute_relative_tolerance"]
    scale_pass=all(v is not None and abs(v)<=tolerance for v in verdict.values())
    write_json(out/"scale_validation.json",{"passed":scale_pass,"absolute_relative_tolerance":tolerance,"errors":verdict})
    initial=run_fit_pair(out,"noiseless",basis_files,basis,cfg,coeff,cfg.transients,wrapper)
    runs=calibration+validation+initial
    if scale_pass:
        for seed in spec["independent_test_seeds"]:
            held=replace(cfg,seed=seed,split="independent_test",noise=Noise(spec["noise_sigma"]))
            for na in spec["lcmodel_na"]:
                runs.extend(run_fit_pair(out,f"matched_{seed}",basis_files,basis,held,coeff,na,wrapper))
        for name,changes in (("mismatch_reference",Artifact()),
                             ("mm_amplitude",Artifact(mm_amplitude_scale=1.55)),
                             ("mm_shape",Artifact(mm_broadening_hz=18)),
                             ("extra_linewidth",Artifact(linewidth_extra_hz=1.5))):
            mismatch=replace(cfg,seed=cfg.seed+1000,split="mismatch_smoke",artifact=changes,noise=Noise(spec["noise_sigma"]))
            runs.extend(run_fit_pair(out,name,basis_files,basis,mismatch,coeff,cfg.transients,wrapper,edits=("DIFF",)))
    estimate,fit_rows=extract(runs,scales)
    parameters=[dict(fit_id=key,configuration=asdict(acq.config),basis=dict(acq.basis_metadata),
                     ground_truth=dict(acq.coefficients),gaba_model_projection=acq.gaba_model_projection)
                for key,_,_,_,acq,_ in runs]
    write_json(out/"fit_provenance.json",parameters)
    write_csv(out/"truth_and_fits.csv",estimate)
    write_csv(out/"runtime_benchmark.csv",fit_rows)
    aggregates=[]
    for na in spec["lcmodel_na"]:
        for edit in ("OFF","DIFF"):
            for target in VALIDATE_LABELS[edit]:
                selected=[r for r in estimate if r["split"]=="independent_test" and r["na"]==na and r["edit"]==edit and r["target"]==target]
                if selected:
                    sd=[r["absolute_sd_basis"] for r in selected if r["absolute_sd_basis"] is not None]
                    aggregates.append(dict(na=na,edit=edit,target=target,attempted=len(selected),truth=selected[0]["truth_basis"],
                       native_sd_available=len(sd),mean_model_sd_basis=statistics.mean(sd) if sd else None,
                       **aggregate([r["estimate_basis"] for r in selected],selected[0]["truth_basis"])))
    write_csv(out/"descriptive_fit_errors.csv",aggregates)
    matched=[r for r in fit_rows if r["split"]=="independent_test"]
    successful=[r["runtime_seconds"] for r in matched if r["fit_status"]=="success"]
    runtime=None
    if successful:
        median=statistics.median(successful)
        runtime=dict(independent_attempts=len(matched),independent_fails=len(matched)-len(successful),median_s=median,
                     min_s=min(successful),max_s=max(successful),example_fits=1000*8*2,
                     serial_hours_for_example=1000*8*2*median/3600)
    write_json(out/"runtime_summary.json",runtime)
    return estimate,fit_rows,scale_pass,runtime


def main(config_file, out, basis_file=None, wrapper=None):
    from .plot import figures
    with config_file.open(encoding="utf-8") as stream:
        spec=json.load(stream)
    used_seeds=[spec["development_seed"],*spec["calibration_seeds"],spec["calibration_validation_seed"],
                *spec["scaling_seeds"],*spec["independent_test_seeds"],spec["development_seed"]+1000]
    if len(set(used_seeds))!=len(used_seeds) or len(spec["independent_test_seeds"])>8:
        raise ValueError("Initial experiment needs unique cross-split seeds and at most eight LCModel repeats.")
    cfg=Config(Grid(**spec["grid"]),spec["transients"],spec["development_seed"])
    basis=osprey_basis(basis_file,cfg.grid) if basis_file else analytical_basis(cfg.grid)
    coeff=spec["coefficients"]
    out.mkdir(parents=True,exist_ok=False)
    clean=acquire(basis,coeff,cfg)
    basics=physical_checks(clean,basis)
    scaling,beta=scaling_study(basis,spec,cfg,coeff)
    artifact,shots,signals=artifact_study(basis,cfg,coeff,spec["candidate_period_shots"])
    write_csv(out/"snr_scaling.csv",scaling)
    write_csv(out/"artifact_checks.csv",artifact)
    write_csv(out/"artifact_transient_truth.csv",shots)
    write_json(out/"run_config.json",spec)
    estimate,runtimes,passed,budget=lc_study(out,spec,basis,cfg,coeff,wrapper) if wrapper else ([],[],None,None)
    figures(out,clean,scaling,shots,signals,estimate,runtimes)
    summary={"basis":dict(basis.metadata),"config_sha256":hashlib.sha256(config_file.read_bytes()).hexdigest(),
             "clean_sha256":cfg.sha256,"clean_fit":basics,"scaling_beta":beta,"noise_free_truth_projection":clean.gaba_model_projection,
             "lcmodel_attempted":len(runtimes),"lcmodel_success":sum(x["fit_status"]=="success" for x in runtimes),
             "scale_validation_passed":passed,"runtime":budget}
    write_json(out/"experiment_summary.json",summary)
    print(json.dumps(summary,indent=2))
    return passed is not False


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--basis",type=Path)
    p.add_argument("--lcmodel-wrapper",type=Path)
    args=p.parse_args()
    raise SystemExit(0 if main(args.config,args.out,args.basis,args.lcmodel_wrapper) else 2)
