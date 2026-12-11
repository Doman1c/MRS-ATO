"""Static scientific figures for the initial Phase 3A results."""
from collections import defaultdict
import statistics

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from .fid import spectrum


def figures(out,clean,scaling,shots,signals,estimates,runtimes):
    target=out/"figures"
    target.mkdir()
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,"font.size":10,
                         "axes.grid":True,"grid.alpha":.18,"savefig.dpi":240})
    blue,red,green="#175c84","#ad4e26","#3c7769"

    def save(fig,name):
        fig.savefig(target/(name+".png"),bbox_inches="tight")
        plt.close(fig)

    fig,ax=plt.subplots(2,1,figsize=(8,6),sharex=True,layout="constrained")
    for i,edit in enumerate(("OFF","ON")):
        ax[0].plot(clean.ppm,spectrum(clean.ideal_edit_fids[i]).real,label=edit,color=(blue,red)[i])
    ax[1].plot(clean.ppm,spectrum(clean.mean_fid("DIFF",clean.config.transients)).real,color=green)
    ax[0].legend(frameon=False); ax[0].set_title("Noise-free edit states")
    ax[1].set_title("Difference (ON − OFF)"); ax[1].set_xlabel("Chemical shift (ppm)")
    for a in ax:
        a.set_xlim(4.5,.5); a.set_ylabel("Real spectrum (a.u.)")
    save(fig,"01_clean_edit_spectra")

    fig,ax=plt.subplots(1,2,figsize=(9,3.6),layout="constrained")
    for panel,edit,color in zip(ax,("OFF","DIFF"),(blue,red)):
        rows=[r for r in scaling if r["edit"]==edit]
        by_na=defaultdict(list)
        for r in rows:
            by_na[r["na"]].append(r["snr_rms"])
        n=np.array(list(by_na)); y=np.array([statistics.mean(v) for v in by_na.values()]); spread=[statistics.stdev(v) for v in by_na.values()]
        panel.errorbar(n,y,yerr=spread,marker="o",color=color,label="Mean ± empirical SD")
        panel.plot(n,y[-1]*np.sqrt(n/n[-1]),"--",color="#535e65",label="Square-root reference")
        panel.set(xscale="log",yscale="log",xlabel="Transients (NA)",ylabel="Signal RMS / noise RMS",title=edit)
        panel.set_xticks(n,labels=list(map(str,n))); panel.legend(frameon=False,fontsize=8)
    save(fig,"02_white_noise_scaling")

    fig,ax=plt.subplots(1,3,figsize=(12,3.6),layout="constrained")
    subset=[r for r in shots if r["scenario"]=="combined_smoke"]
    ax[0].plot([r["shot"] for r in subset],[r["frequency_hz"] for r in subset],color=blue)
    twin=ax[0].twinx(); twin.plot([r["shot"] for r in subset],[r["phase_rad"] for r in subset],color=red,linestyle="--")
    twin.set_ylabel("Phase (rad)",color=red); ax[0].set(xlabel="Transient",ylabel="Frequency (Hz)",title="Combined perturbation truth")
    subset=[r for r in shots if r["scenario"]=="periodic_only" and r["edit"]=="OFF"]
    ax[1].plot([r["shot"] for r in subset],[r["periodic_amplitude"] for r in subset],color=green)
    ax[1].set(xlabel="Transient",ylabel="Lipid injection (a.u.)",title="OFF-only periodic control")
    anchor=clean.ideal_edit_fids[0]
    for name,color in (("lipid_only",blue),("periodic_only",red)):
        x=spectrum(signals[name]-anchor)
        ax[2].plot(clean.ppm,x.real,label=name.replace("_"," "),color=color)
    ax[2].set(xlim=(2.0,.5),xlabel="Chemical shift (ppm)",ylabel="OFF average change (a.u.)",title="Lipid-band contamination")
    ax[2].legend(frameon=False,fontsize=8)
    save(fig,"03_controlled_artifacts")

    if runtimes:
        fig,ax=plt.subplots(1,2,figsize=(10,3.9),layout="constrained")
        matched=[r for r in estimates if r["target"] in {"GABA","MM30","GABA_model_projection"} and r["edit"]=="DIFF"
                 and r["split"]=="independent_test" and r["relative_error"] is not None]
        for i,target_label in enumerate(("GABA","MM30","GABA_model_projection")):
            label=target_label.replace("GABA_model_projection","GABA+ projection")
            rows=[r for r in matched if r["target"]==target_label]
            ax[0].scatter([r["na"]+(i-1)*3 for r in rows],[100*r["relative_error"] for r in rows],s=26,
                          label=label,color=(blue,red,green)[i],alpha=.75)
        ax[0].axhline(0,color="#49545b",linewidth=.8); ax[0].set(xlabel="Transients (NA)",ylabel="Signed relative error (%)",title="Independent matched fits")
        if matched:
            ticks=sorted({r["na"] for r in matched})
            ax[0].set_xticks(ticks,labels=list(map(str,ticks)))
        ax[0].legend(frameon=False,fontsize=8)
        selected=[r for r in estimates if r["split"]=="mismatch_smoke" and r["target"] in ("GABA","MM30","GABA_model_projection")]
        if selected:
            scenarios=list(dict.fromkeys(r["scenario"] for r in selected))
            for i,label in enumerate(("GABA","MM30","GABA_model_projection")):
                rows=[r for r in selected if r["target"]==label and r["relative_error"] is not None]
                ax[1].bar([scenarios.index(r["scenario"])+(i-1)*.25 for r in rows],[100*r["relative_error"] for r in rows],
                          width=.24,color=(blue,red,green)[i])
            names={"mismatch_reference":"Matched\ncontrol","mm_amplitude":"MM30\namplitude",
                   "mm_shape":"MM30\nlinewidth","extra_linewidth":"Global\nlinewidth"}
            ax[1].set_xticks(range(len(scenarios)),labels=[names[s] for s in scenarios])
            ax[1].axhline(0,color="#49545b",linewidth=.8)
        ax[1].set(ylabel="Signed relative error (%)",title="Controlled MM mismatch (smoke tests)")
        save(fig,"04_lcmodel_truth_errors")
