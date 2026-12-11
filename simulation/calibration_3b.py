"""LCModel calibration-only stress design with fail-closed scale admission."""
import argparse
import csv
import json
from pathlib import Path
from statistics import median

from .basis import osprey_basis
from .benchmark_metrics import errors
from .fid import Grid
from .lcmodel import fit, write_basis
from .realism import generate


def design(train_start,validate_start):
    # Predeclared tuples are (name, GABA, MM30, amplitude, broadening Hz, sigma, NA, isolated).
    train=[
        ("gaba_only",1.5,0,1,0,.000025,128,True),
        ("mm_only",0,.55,1,0,.000025,128,True),
        ("mixture_low_mm",1.5,.22,1,0,.000030,128,False),
        ("mixture_high_mm",1.5,.66,1,0,.000030,128,False),
        ("mixture_mid",1.25,.41,1,0,.000030,128,False),
    ]
    validation=[
        ("matched",1.65,.46,1,0,.000028,128,False),
        ("gain_low",1.35,.47,.45,0,.000025,128,False),
        ("gain_high",1.35,.47,2.4,0,.000025,128,False),
        ("linewidth",1.55,.53,1,6,.000028,128,False),
        ("low_na_noise",1.3,.37,1,3,.0011,32,False),
        ("medium_na_noise",1.6,.4,1,4,.0008,64,False),
        ("zero_gaba",0,.5,1,2,.000075,128,False),
        ("near_zero_gaba",.04,.5,1,2,.00007,128,False),
        ("zero_mm",1.47,0,1,2,.000075,128,False),
        ("near_zero_mm",1.47,.025,1,2,.00007,128,False),
        ("isolated_gaba",1.62,0,1,1,.000045,64,True),
        ("isolated_mm",0,.57,1,1,.000045,64,True),
    ]
    for name,start,cases in (("calibration",train_start,train),("scale_validation",validate_start,validation)):
        for i,case in enumerate(cases):
            yield name,start+i,case


def write_table(path,rows):
    with path.open("x",newline="",encoding="utf-8") as out:
        w=csv.DictWriter(out,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader()
        w.writerows(rows)


def run(config,basis_path,wrapper,output):
    spec=json.loads(config.read_bytes())
    grid=Grid(**spec["grid"])
    b=osprey_basis(basis_path,grid)
    output.mkdir(parents=True,exist_ok=False)
    basis_file=output/"DIFF.BASIS"
    write_basis(basis_file,b,"DIFF")
    nominal={k:sum(v)/2 for k,v in spec["coefficient_ranges"].items()}
    raw=[]
    for split,seed,case in design(spec["calibration_seed_start"],spec["calibration_validation_seed_start"]):
        name,gaba,mm,gain,linewidth,sigma,na,isolated=case
        coeff=(dict.fromkeys(b.names,0.) if isolated else nominal)|{"GABA":gaba,"MM30":mm}
        obs,truth=generate(b,spec["coefficient_ranges"],{"sigma":0.,"linewidth":[linewidth,linewidth]},seed,na,coeff)
        # Noise is added after the gain, with an independently spawned stream.
        from numpy.random import SeedSequence,default_rng
        from .noise import complex_noise
        noise=complex_noise(default_rng(SeedSequence(seed).spawn(5)[4]),obs.fids.shape,sigma)
        fids=obs.fids*gain+noise
        avg=fids[1::2].mean(axis=0)-fids[::2].mean(axis=0)
        result=fit(output/"fits"/name,avg,basis_file,grid,"DIFF",wrapper)
        for target,t in (("GABA",gaba),("MM30",mm),("GABA+MM30",None)):
            native,sd=result.rows.get(target,(None,None))
            raw.append(dict(split=split,seed=seed,case=name,target=target,isolated=isolated,fit_status=result.status,
                            runtime_s=result.seconds,failure_reason=result.reason,snr_native=result.snr,fwhm_native_ppm=result.fwhm_ppm,
                            global_gain=gain,linewidth_extra_hz=linewidth,noise_sigma=sigma,na=na,generator_coefficient=t,
                            signal_scaled_coefficient=t*gain if t is not None else None,native_amplitude=native,native_pct_sd=sd))
        print(split,name,result.status,flush=True)
    factors={}
    for target in ("GABA","MM30"):
        ratios=[r["signal_scaled_coefficient"]/r["native_amplitude"] for r in raw if r["target"]==target
                and r["split"]=="calibration" and not r["isolated"] and r["native_amplitude"] and r["signal_scaled_coefficient"]]
        factors[target]=median(ratios) if len(ratios)==3 else None
    for r in raw:
        f=factors.get(r["target"])
        n=r["native_amplitude"]; truth=r["signal_scaled_coefficient"]
        estimate=n*f if f is not None and n is not None and truth is not None else None
        r["candidate_scaled_coefficient"]=estimate
        r.update(errors(estimate,truth) if estimate is not None else dict(signed_error=None,absolute_error=None,relative_error=None))
        r["gain_normalized_error"]=r["signed_error"]/r["global_gain"] if r["signed_error"] is not None else None
        r["validation_eligible"]=r["split"]=="scale_validation" and r["target"] in factors and truth is not None and truth>=.1
        r["passes_stability_check"]=(r["relative_error"] is not None and abs(r["relative_error"])<=spec["scale_tolerance"]) if r["validation_eligible"] else None
    checks=[r for r in raw if r["validation_eligible"]]
    passes=bool(checks) and all(r["passes_stability_check"] for r in checks)
    write_table(output/"scale_cases.csv",raw)
    decision={"fixed_conversion_admitted":passes,"validation_checks":len(checks),"checks_passed":sum(r["passes_stability_check"] for r in checks),
              "calibration_factors_development_only":factors,"tolerance":spec["scale_tolerance"],
              "basis_context":"physical metabolite templates with analytical MM30; gain applied to signal before noise"}
    (output/"scale_decision.json").write_text(json.dumps(decision,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(decision,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("config","basis","wrapper","out"):
        p.add_argument("--"+arg,type=Path,required=True)
    a=p.parse_args()
    run(a.config,a.basis,a.wrapper,a.out)
