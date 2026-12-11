"""Run the bounded development suite. The CLI never accepts held-out seeds."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from .basis import analytical_basis, osprey_basis
from .benchmark_metrics import errors, osprey_ppm, peak_snr, ratio, registration_rmse, sample_errors, spectrum_at_water
from .benchmark_preprocess import AlignedTransients, WeightSpec, cancellation, correction, diagnostic_weights
from .benchmark_preprocess import equal_weights, estimate_registration, weighted_average
from .fid import Grid, band_projection, peak
from .metrics import spectral_fidelity
from .realism import Observation, generate, periodic_trace
from .waveform_fit import WaveformFit


def write_csv(path,records):
    with path.open("x",newline="",encoding="utf-8") as stream:
        fields=list(dict.fromkeys(k for row in records for k in row))
        writer=csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)


def prefix(obs,na):
    return Observation(obs.fids[:na],obs.edit[:na],obs.pair_index[:na],obs.grid)


def edit_average(values):
    return values[1::2].mean(axis=0)-values[::2].mean(axis=0)


def rms(values):
    return float(np.sqrt(np.mean(abs(values)**2)))


def averaging(data):
    view=AlignedTransients(data,{},{"stage":"averaging"})
    return weighted_average(view,equal_weights(view))


def run_case(observation,truth,model,na,header,retain):
    data=prefix(observation,na)
    grid=data.grid
    pp=osprey_ppm(grid)
    clean=edit_average(truth.clean_fids[:na])
    clean_off=truth.clean_fids[:na:2].mean(axis=0)
    actual_target=edit_average(truth.gaba_mm_fids[:na])
    base_waveform=model.components[-2]
    projection=band_projection(actual_target,base_waveform,grid)
    coefficient_result=[]
    model_rows=[]
    cache={}
    for method in ("B1","B2","B3"):
        start=perf_counter()
        if method=="B1":
            hz=np.zeros(na); phi=np.zeros(na)
        elif method=="B2":
            hz=truth.frequency_hz[:na]; phi=truth.phase_rad[:na]
        else:
            hz,phi=estimate_registration(data)
        aligned=correction(data,hz,phi)
        reduced=averaging(aligned)
        preprocess=perf_counter()-start
        noise=truth.noise[:na]*np.exp(-1j*(2*np.pi*hz[:,None]*grid.time+phi[:,None]))
        df,dp=registration_rmse(hz,phi,truth.frequency_hz[:na],truth.phase_rad[:na],data.edit)
        key=header|{"na":na,"method":method}
        status="success"; reason=""
        fit_start=perf_counter()
        try:
            found=model.fit(reduced["diff"])
            fit_seconds=perf_counter()-fit_start
            for target,observed,expected in (("GABA",found.coefficients[-2],truth.coefficients["GABA"]),
                    ("MM30",found.coefficients[-1],truth.coefficients["MM30"]),
                    ("fitted_waveform_projection",found.projection,projection),
                    ("coefficient_projection_approximation",found.approx_projection,projection)):
                coefficient_result.append(key|{"target":target,"truth":expected,"estimate":observed,**errors(observed,expected)})
            fit_values={"fit_shift_hz":found.freq_hz,"fit_phase_rad":found.phase_rad,
                        "fit_extra_linewidth_hz":found.linewidth_hz,"fit_residual_l2":found.residual_l2,
                        "target_waveform_l2":spectral_fidelity(found.target_waveform,actual_target)}
        except (ValueError,np.linalg.LinAlgError,RuntimeError) as exc:
            status="fit_failure"; reason=str(exc); fit_values={}
            fit_seconds=perf_counter()-fit_start
            for target,expected in (("GABA",truth.coefficients["GABA"]),("MM30",truth.coefficients["MM30"]),
                 ("fitted_waveform_projection",projection),("coefficient_projection_approximation",projection)):
                coefficient_result.append(key|{"target":target,"truth":expected,"estimate":None})
        model_rows.append(key|{"status":status,"failure_reason":reason,"preprocess_seconds":preprocess,"fit_seconds":fit_seconds,
             "osprey_off_peak_snr":peak_snr(spectrum_at_water(reduced["off"],grid),pp,"OFF"),
             "osprey_diff_peak_snr":peak_snr(spectrum_at_water(reduced["diff"],grid),pp,"DIFF"),
             "oracle_off_rms_snr":ratio(rms(clean_off),rms(noise[::2].mean(axis=0))),
             "oracle_diff_rms_snr":ratio(rms(clean),rms(edit_average(noise))),
             "diff_spectral_relative_l2":spectral_fidelity(reduced["diff"],clean),"frequency_centered_rmse_hz":df,
             "phase_centered_rmse_rad":dp,"kish_off":reduced["kish_off"],"kish_on":reduced["kish_on"],
             "generator_condition_gaba_band":truth.generator_condition,"generator_gaba_mm_cosine":truth.generator_gaba_mm_cosine,
             "fit_condition_gaba_band":model.condition,"fit_gaba_mm_cosine":model.cosine,
             "extra_linewidth_hz_truth":truth.linewidth_extra_hz,"truth_target_projection":projection,**fit_values})
        if retain:
            cache[method]=reduced["diff"]
    truth_pack={"ideal_diff":clean,"ideal_off":clean_off,"target_waveform":actual_target,"truth_projection":projection,
                "truth_coeff":np.array([truth.coefficients[name] for name in model.basis.names]),"frequency_truth":truth.frequency_hz[:na],
                "phase_truth":truth.phase_rad[:na],"periodic":truth.periodic[:na],"observed_prefix":data.fids,
                "noise_raw":truth.noise[:na],**cache}
    return model_rows,coefficient_result,truth_pack


def periodic_extension(observation):
    na=len(observation.edit)
    edit=observation.edit
    pair=observation.pair_index
    common=periodic_trace(na,16,.003)
    rows=[]
    for name,x in (("complete",common),("alternate_offset",periodic_trace(na,16,.003,offset=5)),
                   ("partial_cycle",common),("edit_specific",periodic_trace(na,16,.003,offset=3,edit_factors=(1.,0.))),
                   ("amplitude_drift",periodic_trace(na,16,.003,drift=.75)),
                   ("missing_one",common),("weight_diagnostics",common)):
        g=observation.grid
        lipid=peak(g,1.3,38)+.48*peak(g,.94,29)
        contaminated=Observation(observation.fids+x[:,None]*lipid, edit, pair,g)
        view=AlignedTransients(contaminated,{},{"representation":"coil_combined"})
        separate=diagnostic_weights(view,False)
        paired=diagnostic_weights(view,True)
        weights={"equal":np.ones(na)}
        if name in ("weight_diagnostics","amplitude_drift","edit_specific"):
            weights|={"separate":separate.values,"shared_pair":paired.values[pair]}
        if name=="partial_cycle":
            weights["equal"][na-10:]=0
        if name=="missing_one":
            weights["equal"][2]=0
        for label,w in weights.items():
            item=cancellation(x,edit,pair,w,block_size=8)
            values=item.pop("block_residuals")
            rows.append({"scenario":name,"weights":label,**item,"block_residuals":json.dumps(values,separators=(",",":"))})
    assert abs(rows[0]["diff_residual"])<1e-14 and abs(rows[1]["diff_residual"])<1e-14
    return rows


def make_summary(records):
    groups=sorted({(r["scenario"],r["na"],r["method"],r["target"]) for r in records})
    out=[]
    for scenario,na,method,target in groups:
        chunk=[r for r in records if (r["scenario"],r["na"],r["method"],r["target"])==(scenario,na,method,target)]
        data=sample_errors([r["estimate"] for r in chunk],[r["truth"] for r in chunk])
        out.append({"scenario":scenario,"na":na,"method":method,"target":target,"attempted":len(chunk),**data})
    return out


def main(config_file,out,basis_file,write_native,smoke):
    spec=json.loads(config_file.read_bytes())
    assert spec["version"]=="3b-development-v1" and 85000<spec["development_seed_start"]<90000
    assert 1<=spec["repetitions"]<=20
    grid=Grid(**spec["grid"])
    basis=osprey_basis(basis_file,grid) if basis_file else analytical_basis(grid)
    model=WaveformFit(basis)
    out.mkdir(parents=True,exist_ok=False)
    (out/"development_config.json").write_bytes(config_file.read_bytes())
    inputs=out/"inputs"; inputs.mkdir()
    all_rows=[]; all_coeffs=[]; native=[]; fit_subset=[]
    repeats=2 if smoke else spec["repetitions"]
    start=perf_counter()
    for j,scenario in enumerate(spec["scenarios"]):
        for i in range(repeats):
            seed=spec["development_seed_start"]+100*j+i
            full=max(spec["na"])
            obs,truth=generate(basis,spec["coefficient_ranges"],scenario,seed,full)
            if j==4 and i==0:
                write_csv(out/"periodic_diagnostics.csv",periodic_extension(obs))
            for na in spec["na"]:
                packet=f"s{j}_r{i:02d}_n{na:03d}"
                header={"scenario":scenario["name"],"level":scenario["level"],"seed":seed,"repeat":i,
                        "basis_mode":basis.metadata["mode"],"id":packet}
                native_case=write_native and i in spec["b0_subset_indices"] and na in spec["b0_subset_na"]
                lc_case=bool(basis_file) and i in spec["lcmodel_subset_indices"] and na in spec["lcmodel_subset_na"]
                batch,coefficients,provenance=run_case(obs,truth,model,na,header,native_case or lc_case)
                all_rows.extend(batch)
                all_coeffs.extend(coefficients)
                if native_case or lc_case:
                    np.savez_compressed(inputs/f"{packet}.npz",**provenance)
                if native_case:
                    from .native_input import write_synthetic_nifti
                    path=inputs/f"{packet}.nii"
                    write_synthetic_nifti(path,obs,na)
                    native.append(header|{"na":na,"file":str(path.resolve())})
                if lc_case:
                    fit_subset.append(header|{"na":na})
        print(scenario["name"],repeats,"complete",flush=True)
    for name,data in (("development_benchmark",all_rows),("ground_truth_estimates",all_coeffs),("benchmark_aggregate",make_summary(all_coeffs)),
                      ("native_cases",native),("lcmodel_cases",fit_subset)):
        if data:
            write_csv(out/(name+".csv"),data)
    metrics={"scope":"development_only","config_sha256":hashlib.sha256(config_file.read_bytes()).hexdigest(),
             "basis":dict(basis.metadata),"observations":len(all_rows),"estimates":len(all_coeffs),"repeats":repeats,
             "seconds":perf_counter()-start,"native_windows_scheduled":len(native),"lcmodel_windows_scheduled":len(fit_subset),
             "fit_condition_gaba_band":model.condition,"fit_gaba_mm_cosine":model.cosine}
    (out/"run.json").write_text(json.dumps(metrics,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(metrics,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--basis",type=Path)
    p.add_argument("--native-inputs",action="store_true")
    p.add_argument("--smoke",action="store_true")
    a=p.parse_args()
    main(a.config,a.out,a.basis,a.native_inputs,a.smoke)
