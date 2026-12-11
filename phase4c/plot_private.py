"""Draw subject-paired figures locally from recorded real-data metrics."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


COLORS={"B3-new":"#44576a","A1":"#166b86","A3":"#b54c27","B0-archived":"#82778b"}


def read(path):
    with path.open(newline="",encoding="utf-8") as f:
        return list(csv.DictReader(f))


def plot(source,out):
    out.mkdir(parents=True,exist_ok=False)
    rows=read(source/"real_data_benchmark.csv")
    people=sorted({r["subject"] for r in rows})
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"font.size":10})
    fig, axes=plt.subplots(1,2,figsize=(10,4.3),layout="constrained",sharey=True)
    for ax,control in zip(axes,("B3-new","A1")):
        for i,n in enumerate((32,64,128,256)):
            field="gaba_native_estimate_vs_own_full_pct"
            data={}
            for subject in people:
                sample={r["method"]:r[field] for r in rows if r["subject"]==subject and r["window"]==f"prefix_{n:03d}"}
                if sample.get("A3") and sample.get(control):
                    data[subject]=abs(float(sample["A3"]))-abs(float(sample[control]))
            xs=np.linspace(-.17,.17,len(people))
            for j,subject in enumerate(people):
                if subject in data:
                    ax.scatter(i+xs[j],data[subject],color=plt.cm.tab10(j),label=subject if i==0 else None,zorder=3)
            if data:
                ax.scatter(i,np.median(list(data.values())),color="black",marker="_",s=100,zorder=4)
        ax.set(title=f"A3 vs {control}",xlabel="NA (transients)")
        ax.set_xticks(range(4),(32,64,128,256))
        ax.axhline(0,lw=.8,color="0.3")
        ax.grid(alpha=.2)
    axes[0].set_ylabel("Change in absolute deviation from own full fit\n(A3 − comparator, percentage points)")
    axes[0].legend(frameon=False,fontsize=8,ncol=2)
    fig.suptitle("Paired GABA+MM30 consistency for retrospective prefixes")
    fig.savefig(out/"01_paired_prefix_consistency.png",dpi=300)
    plt.close(fig)

    halves=read(source/"paired_half_scan.csv")
    fig,axes=plt.subplots(1,2,figsize=(10,4.2),layout="constrained")
    for ax,field,label in zip(axes,("gaba_native_estimate","diff_snr"),("GABA+MM30 native estimate (a.u.)","DIFF SNR")):
        for p,subject in enumerate(people):
            for j,(m,color) in enumerate(COLORS.items()):
                row=next((r for r in halves if r["subject"]==subject and r["method"]==m),None)
                if row and row[field+"_first"] and row[field+"_last"]:
                    vals=[float(row[field+"_first"]),float(row[field+"_last"])]
                    ax.plot([p-.22+j*.035,p+.14+j*.035],vals,marker="o",ms=3,lw=1,color=color,label=m if p==0 else None)
        ax.set_xticks(range(len(people)),people)
        ax.set(xlabel="Subject",ylabel=label)
        ax.grid(alpha=.18)
    axes[0].legend(frameon=False,ncol=2,fontsize=8)
    fig.suptitle("Paired NA 160 halves · first to last")
    fig.savefig(out/"02_paired_half_scans.png",dpi=300)
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    args=parser.parse_args()
    plot(args.source,args.out)
