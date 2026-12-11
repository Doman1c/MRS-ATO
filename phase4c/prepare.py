"""Create native-scale shared-registration averages for the local fit backend."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.io import savemat

from .adapter import METHODS, align_and_average, observe_band, read_scan
from .inventory import load
from .qualification import write_rows


def prepare(cases, inputs, settings, gate, out):
    if gate["status"] != "reference_qualified" or gate["full_window"]["subject"] != "S01":
        raise ValueError("The measured S01 full reference-band gate must pass before fitting.")
    out.mkdir(parents=True,exist_ok=False)
    hashes={}
    for case in cases:
        src=inputs/case["subject"]/case["window"]
        folder=out/case["subject"]/case["window"]
        folder.mkdir(parents=True)
        try:
            scan=read_scan(case,src,hashes)
            aligned,methods,seconds,quality_seconds=align_and_average(scan,settings)
            ref=observe_band(scan,aligned,settings["registration"]["band_ppm"])
            fids=np.stack([np.stack([methods[k]["off"],methods[k]["on"]],axis=-1) for k in METHODS],axis=-1)
            savemat(folder/"averages.mat",dict(fids=fids,water=scan.matched_water,ppm=scan.ppm,time=scan.observed.grid.time,
                                                dwell_s=scan.observed.grid.dwell_s,tx_hz=scan.transmitter_hz,
                                                center_ppm=scan.native_carrier_ppm,hz_per_ppm=scan.observed.grid.hz_per_ppm))
            pair_ids=aligned.observed.pair_index[::2]
            counters=scan.acquisition_index[aligned.input_indices].reshape(-1,2)
            weight_rows=[]
            for m in METHODS:
                weights=methods[m]["weights"]
                for id,counter,w in zip(pair_ids,counters,weights,strict=True):
                    weight_rows.append(dict(method=m,pair_id=int(id),off_original_scan=int(counter[0]),on_original_scan=int(counter[1]),pair_weight=float(w)))
            write_rows(folder/"pair_weights.csv",weight_rows)
            result={"status":"prepared","observed":scan.audit,"registration":aligned.diagnostics|ref,
                    "registration_seconds":seconds,"quality_seconds":quality_seconds,
                    "methods":{m:methods[m]["diagnostics"]|{"weight_and_average_seconds":methods[m]["weight_and_average_seconds"]} for m in METHODS}}
        except (ValueError,OSError,RuntimeError,KeyError,AssertionError) as error:
            result={"status":"adapter_failure","error":str(error)}
        (folder/"prepared.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
        print(case["subject"],case["window"],result["status"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("manifest","inputs","settings","gate","out"):
        p.add_argument("--"+key,required=True,type=Path)
    a=p.parse_args()
    prepare(load(a.manifest),a.inputs,load(a.settings),load(a.gate),a.out)
