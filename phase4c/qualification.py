"""Exercise the unchanged reference on qualified S01 data before allowing fitting."""
import argparse
import csv
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from phase4a.registration import aligned_registration, complex_median
from simulation.fid import spectrum

from .adapter import observe_band, read_scan
from .inventory import load


def write_rows(path, rows):
    fields=list(dict.fromkeys(key for row in rows for key in row))
    with path.open("x",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def prepare_qualification(jobs, inputs, algorithm, protocol):
    results, traces=[],[]
    hashes={}
    for case in jobs:
        row={key:case[key] for key in ("subject","window","na","offset")}
        try:
            scan=read_scan(case,inputs/case["subject"]/case["window"],hashes)
            start=perf_counter()
            aligned=aligned_registration(scan.observed,algorithm["registration"])
            signal=observe_band(scan,aligned,algorithm["registration"]["band_ppm"])
            signal_ok=min(signal[k] for k in ("off_band_peak_over_background","on_band_peak_over_background"))>=protocol["band_signal_to_background_minimum"]
            diag=aligned.diagnostics
            row.update(scan.audit | signal | diag)
            row["registration_seconds"]=perf_counter()-start
            row["reference_assessment"]="qualified" if signal_ok and diag["reference_usable"] else "reference_unusable"
            row["status"]="observed"
            row["fallback"]="would_use_shared_equal" if not diag["reference_usable"] else "none"
            traces.append((case["window"],scan.ppm,*(spectrum(complex_median(aligned.observed.fids[s::2])) for s in (0,1))))
        except (ValueError,OSError,AssertionError,KeyError,RuntimeError) as failure:
            row.update(status="adapter_failure",reference_assessment="not_evaluable",error=str(failure))
        results.append(row)
    full=next(r for r in results if r["subject"]=="S01" and r["na"]==320 and r["offset"]==0)
    return results,traces,{"status":"reference_qualified" if full["reference_assessment"]=="qualified" else "reference_gate_closed",
                           "full_window":full,"reference_settings_unchanged":True}


def plot_traces(traces, band, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes=plt.subplots(len(traces),2,figsize=(9,3.1*len(traces)),squeeze=False,layout="constrained")
    for (name,ppm,off,on),pair in zip(traces,axes):
        for ax,limits in zip(pair,((4.9,.6),(4.27,3.73))):
            ax.plot(ppm,np.abs(off),label="OFF median",color="#1b607b",lw=1.1)
            ax.plot(ppm,np.abs(on),label="ON median",color="#b4502e",lw=1.1)
            ax.axvspan(*band,color="#9bb8bc",alpha=.3,label="Frozen reference band")
            ax.set(title= name.replace("_"," "),xlim=limits,xlabel="Chemical shift (ppm)",ylabel="Magnitude (native a.u.)")
            ax.grid(alpha=.18)
    axes[0,0].legend(frameon=False,fontsize=8)
    fig.savefig(out,dpi=300)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("manifest","inputs","settings","protocol","out"):
        p.add_argument("--"+key,required=True,type=Path)
    a=p.parse_args()
    settings,protocol=load(a.settings),load(a.protocol)
    rows,traces,gate=prepare_qualification(load(a.manifest),a.inputs,settings,protocol)
    a.out.mkdir(parents=True,exist_ok=False)
    write_rows(a.out/"reference_qualification.csv",rows)
    (a.out/"reference_gate.json").write_text(json.dumps(gate,indent=2)+"\n",encoding="utf-8")
    if traces:
        plot_traces(traces,settings["registration"]["band_ppm"],a.out/"reference_qualification.png")
    print(gate["status"])
