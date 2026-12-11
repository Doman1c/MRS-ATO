"""Summarize real paired-window consistency and preserve incomplete records."""
import argparse
from collections import Counter
import json
from pathlib import Path
from statistics import median

from .adapter import METHODS
from .inventory import LEVELS, load
from .qualification import write_rows


def optional(path):
    return load(path) if path.is_file() else {}


def signed_percent(value, reference):
    return 100*(value-reference)/abs(reference) if value is not None and reference else None


def fit_fields(off, diff):
    fields={}
    for name,spec,key in (("gaba",diff,"GABAplus"),("glx",diff,"Glx"),("tcr",off,"tCr"),("tnaa",off,"tNAA")):
        target=spec.get(key,{})
        fields[name+"_native_estimate"]=target.get("estimate")
        fields[name+"_native_pct_sd"]=target.get("native_pct_sd")
        fields[name+"_status"]=target.get("status")
    for s,spec in (("off",off),("diff",diff)):
        fields.update({s+"_fit_status":spec.get("status"),s+"_lcmodel_snr":spec.get("snr"),
                       s+"_lcmodel_fwhm_ppm":spec.get("fwhm_ppm"),s+"_fit_residual_l2":spec.get("normalized_residual"),
                       s+"_fit_seconds":spec.get("seconds"),s+"_raw_relative_l2":spec.get("raw_serialization_relative_l2"),
                       s+"_fit_error":spec.get("error")})
    return fields


def smoke_gate(path):
    checks=[]
    for n in (320,32):
        item=optional(path/"S01"/f"prefix_{n:03d}"/"fit_outcome.json")
        methods=item.get("methods",[])
        if not methods:
            checks.append({"na":n,"passes":False,"state":item.get("status","not_run"),"error":item.get("error")})
        for m in methods:
            parsed=fit_fields(m["lcmodel_OFF"],m["lcmodel_DIFF"])
            quality=("metric_error" not in m and (n!=320 or (m["naa_negative_dominant"] and 2.99<=m["off_cr_peak_ppm"]<=3.08)))
            admitted=m["status"]=="success" and quality and all(parsed.get(k+"_native_estimate") is not None for k in ("gaba","glx"))
            checks.append({"na":n,"method":m["method"],"passes":admitted,"state":m["status"],
                           "metric_error":m.get("metric_error"),"off_raw_relative_l2":parsed.get("off_raw_relative_l2"),
                           "diff_raw_relative_l2":parsed.get("diff_raw_relative_l2"),"naa_negative_dominant":m["naa_negative_dominant"],
                           "off_cr_peak_ppm":m["off_cr_peak_ppm"],"off_fit_error":parsed["off_fit_error"],"diff_fit_error":parsed["diff_fit_error"]})
    return {"passes":len(checks)==6 and all(row["passes"] for row in checks),"checks":checks}


def worker_row(case, averaged, fits):
    key={k:case[k] for k in ("subject","window","na","offset")}
    prepare=optional(averaged/"prepared.json")
    fitted=optional(fits/"fit_outcome.json")
    methods={m["method"]:m for m in fitted.get("methods",[])}
    rows=[]
    for method in METHODS:
        data=methods.get(method,{})
        details=fitted.get("error") or prepare.get("error")
        shared=prepare.get("registration",{})
        weight=prepare.get("methods",{}).get(method,{})
        status=data.get("status",fitted.get("status",prepare.get("status","not_run")))
        row=key|{"method":method,"status":status,"execution_error":details,"weight_status":weight.get("weight_status"),
                 "fallback_reason":weight.get("fallback_reason"),"pair_count":weight.get("pair_count"),
                 "kish_pair_ess":weight.get("kish_pair_ess"),"max_pair_weight":weight.get("max_weight"),
                 "registration_seconds_shared":prepare.get("registration_seconds"),"quality_seconds_shared":prepare.get("quality_seconds"),
                 "weight_and_average_seconds":weight.get("weight_and_average_seconds"),
                 "load_seconds_shared":prepare.get("observed",{}).get("load_seconds"),"postprocess_seconds_shared":fitted.get("postprocess_seconds"),
                 "fit_and_metrics_seconds":data.get("method_seconds"),"common_phase_rad":fitted.get("common_phase_rad"),
                 "common_frequency_shift_hz":fitted.get("common_frequency_shift_hz"),"matched_water_ecc_norm":fitted.get("water_ecc_reference_fid_norm")}
        row.update(shared)
        for field in ("off_snr","diff_snr","off_fwhm_hz","diff_fwhm_hz","off_cr_peak_ppm","naa_negative_dominant",
                      "off_fid_norm","diff_fid_norm","off_spectral_norm_over_archived_b0","diff_spectral_norm_over_archived_b0","metric_error"):
            row[field]=data.get(field)
        row.update(fit_fields(data.get("lcmodel_OFF",{}),data.get("lcmodel_DIFF",{})))
        rows.append(row)
    legacy=load(Path(case["previous_result"]))
    b0=key|{"method":"B0-archived","status":legacy["status"],"off_snr":legacy["osprey_off_snr"],"diff_snr":legacy["osprey_diff_snr"],
            "off_fwhm_hz":legacy["osprey_off_fwhm"],"diff_fwhm_hz":legacy["osprey_diff_fwhm"],"off_cr_peak_ppm":legacy["off_cr_peak_ppm"],
            "naa_negative_dominant":legacy["diff_naa_negative"],"runtime_historical_seconds":legacy.get("total_seconds")}
    rows.append(b0|fit_fields(legacy["lcmodel_OFF"]|{"status":"success"},legacy["lcmodel_DIFF"]|{"status":"success"}))
    return rows


def compare(rows):
    indexed={(r["subject"],r["method"],r["window"]):r for r in rows}
    people=sorted({r["subject"] for r in rows})
    halves=[]
    comparisons=[]
    for row in rows:
        full=indexed.get((row["subject"],row["method"],"prefix_320"),{})
        for key in ("gaba_native_estimate","glx_native_estimate","off_snr","diff_snr"):
            row[key+"_vs_own_full_pct"]=signed_percent(row.get(key),full.get(key))
    for subject in people:
        for method in (*METHODS,"B0-archived"):
            a=indexed.get((subject,method,"half_first")); b=indexed.get((subject,method,"half_last"))
            if a is None or b is None:
                continue
            record=dict(subject=subject,method=method,first_status=a["status"],last_status=b["status"])
            for key in ("gaba_native_estimate","glx_native_estimate","off_snr","diff_snr","gaba_native_pct_sd","glx_native_pct_sd"):
                x,y=a.get(key),b.get(key)
                record.update({key+"_first":x,key+"_last":y,key+"_change_pct":signed_percent(y,x)})
            halves.append(record)
        for key in ("gaba_native_estimate_vs_own_full_pct","glx_native_estimate_vs_own_full_pct"):
            for n in LEVELS[:-1]:
                for m in ("B3-new","A1"):
                    a=indexed.get((subject,"A3",f"prefix_{n:03d}"),{}).get(key)
                    b=indexed.get((subject,m,f"prefix_{n:03d}"),{}).get(key)
                    comparisons.append(dict(subject=subject,na=n,target=key,method="A3",comparator=m,method_signed_pct=a,
                                            comparator_signed_pct=b,delta_absolute_pct=(abs(a)-abs(b) if a is not None and b is not None else None)))
    return halves,comparisons


def overview(rows,halves,comparisons):
    notes={}
    for m in (*METHODS,"B0-archived"):
        group=[r for r in rows if r["method"]==m]
        errors=Counter(r["status"] for r in group)
        fallbacks=Counter(r["fallback_reason"] for r in group if r.get("fallback_reason"))
        notes[m]={"attempts":len(group),"status_counts":dict(errors),"fallbacks":dict(fallbacks),
                  "off_or_diff_missing_fit_count":sum(r["off_fit_status"] is None or r["diff_fit_status"] is None for r in group),
                  "high_gaba_sd_count":sum(r["gaba_native_pct_sd"] is not None and 20<r["gaba_native_pct_sd"]<999 for r in group),
                  "low_reference_windows":sum(r.get("reference_usable") is False for r in group),
                  "naa_direction_flags":sum(r.get("naa_negative_dominant") is False for r in group),
                  "qc_metric_failures":sum(bool(r.get("metric_error")) for r in group),
                  "median_full_off_snr":med(x["off_snr"] for x in group if x["na"]==320 and x.get("off_snr") is not None),
                  "median_full_diff_snr":med(x["diff_snr"] for x in group if x["na"]==320 and x.get("diff_snr") is not None),
                  "median_full_off_fwhm_hz":med(x["off_fwhm_hz"] for x in group if x["na"]==320 and x.get("off_fwhm_hz") is not None),
                  "median_full_diff_fwhm_hz":med(x["diff_fwhm_hz"] for x in group if x["na"]==320 and x.get("diff_fwhm_hz") is not None),
                  "median_full_glx_pct_sd":med(x["glx_native_pct_sd"] for x in group if x["na"]==320 and x["glx_native_pct_sd"] is not None),
                  "median_full_gaba_pct_sd":med(x["gaba_native_pct_sd"] for x in group if x["na"]==320 and x["gaba_native_pct_sd"] is not None),
                  "median_method_seconds":med(x["fit_and_metrics_seconds"] for x in group if x.get("fit_and_metrics_seconds") is not None),
                  "median_registration_seconds_shared":med(x["registration_seconds_shared"] for x in group if x.get("registration_seconds_shared") is not None),
                  "median_postprocess_seconds_shared":med(x["postprocess_seconds_shared"] for x in group if x.get("postprocess_seconds_shared") is not None),
                  "maximum_raw_serialization_error":max((r[f"{mode}_raw_relative_l2"] for r in group for mode in ("off","diff") if r[f"{mode}_raw_relative_l2"] is not None),default=None),
                  "gaba_half_absolute_change_median_pct":med(abs(x["gaba_native_estimate_change_pct"]) for x in halves if x["method"]==m and x["gaba_native_estimate_change_pct"] is not None),
                  "gaba_prefix256_absolute_deviation_median_pct":med(abs(x["gaba_native_estimate_vs_own_full_pct"]) for x in group if x["window"]=="prefix_256" and x["gaba_native_estimate_vs_own_full_pct"] is not None)}
    by_comparison=[]
    for level in LEVELS[:-1]:
        for control in ("B3-new","A1"):
            matches=[r for r in comparisons if r["na"]==level and r["comparator"]==control and r["target"].startswith("gaba")]
            values=[r["delta_absolute_pct"] for r in matches if r["delta_absolute_pct"] is not None]
            by_comparison.append({"NA":level,"control":control,"paired_subjects":len(values),"a3_lower":sum(x<-1e-12 for x in values),
                                  "control_lower":sum(x>1e-12 for x in values),"delta_absolute_deviation_median_percentage_points":med(values)})
    return {"subjects":len({r["subject"] for r in rows}),"windows":sum(r["method"]=="B3-new" for r in rows),
            "methods":notes,"a3_paired_gaba_consistency":by_comparison}


def med(values):
    data=list(values)
    return median(data) if data else None


def main(cases, smoke_avg, smoke_fits, cohort_avg, cohort_fits, out):
    out.mkdir(parents=True,exist_ok=False)
    rows=[]
    for case in cases:
        subset=Path(case["subject"])/case["window"]
        smoke=case["subject"]=="S01" and case["na"] in (32,320)
        rows.extend(worker_row(case,(smoke_avg if smoke else cohort_avg)/subset,(smoke_fits if smoke else cohort_fits)/subset))
    halves,paired=compare(rows)
    for name,table in (("real_data_benchmark.csv",rows),("paired_half_scan.csv",halves),("paired_method_consistency.csv",paired)):
        write_rows(out/name,table)
    report=overview(rows,halves,paired)
    (out/"summary.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    counts=[]
    for method,group in report["methods"].items():
        counts.append({"method":method,"attempts":group["attempts"],"successes":group["status_counts"].get("success",0),
                       "failures":group["attempts"]-group["status_counts"].get("success",0),"fallbacks":sum(group["fallbacks"].values()),
                       "low_reference_windows":group["low_reference_windows"],"naa_direction_flags":group["naa_direction_flags"],
                       "native_metric_failures":group["qc_metric_failures"],"high_gaba_sd_count":group["high_gaba_sd_count"]})
    write_rows(out/"failure_fallback_summary.csv",counts)
    failures=[{k:r.get(k) for k in ("subject","window","na","method","status","fallback_reason","execution_error","off_fit_error","diff_fit_error","metric_error","naa_negative_dominant")}
              for r in rows if r["status"]!="success" or r.get("fallback_reason") or r.get("metric_error") or r.get("naa_negative_dominant") is False]
    if failures:
        write_rows(out/"failures_and_fallbacks.csv",failures)
    print(f"Summarized {report['windows']} windows and {len(rows)} rows including archived B0.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("manifest","smoke-avg","smoke-fits","cohort-avg","cohort-fits","out"):
        p.add_argument("--"+key,required=True,type=Path)
    a=p.parse_args()
    main(load(a.manifest),a.smoke_avg,a.smoke_fits,a.cohort_avg,a.cohort_fits,a.out)
