"""Inspect the actual frozen basis in shared arbitrary-amplitude units."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from simulation.basis import osprey_basis
from simulation.benchmark_3b import write_csv
from simulation.fid import Grid, spectrum
from simulation.realism import generate

from .reference import band_taper, match_band


BANDS = {"Cr 3.9": (3.78, 4.04), "Cr 3.0": (2.90, 3.12), "NAA 2.0": (1.88, 2.15),
         "Glu/Gln 2.4": (2.25, 2.55), "Cho 3.2 region": (3.15, 3.32), "Upper NAA/Cr": (3.88, 4.15)}


def stats(basis, fids, name, label, band):
    grid = basis.grid
    mask, taper = band_taper(grid, band)
    specs = spectrum(fids)[:, mask] * taper
    off, on = specs
    magnitude = np.linalg.norm(off)
    complex_cosine = np.vdot(off, on) / (magnitude * np.linalg.norm(on))
    hz, phase, _ = match_band(*fids, grid, band, 6)
    mod = np.exp(1j * (2 * np.pi * 2.7 * grid.time + .31))
    ghz, gphase, _ = match_band(*np.array([fids[0], fids[1] * mod]), grid, band, 6)
    components = spectrum(basis.fid)[:, :, mask] * taper
    return {"source": name, "band": label, "ppm_lo": band[0], "ppm_hi": band[1],
            "off_peak_abs": float(np.abs(off).max()), "off_band_l2": float(magnitude),
            "relative_edit_contrast": float(np.linalg.norm(on - off) / magnitude),
            "complex_cosine_magnitude": float(abs(complex_cosine)), "complex_cosine_phase_rad": float(np.angle(complex_cosine)),
            "apparent_relative_hz": hz, "apparent_relative_phase_rad": phase,
            "shift_response_error_hz": abs(ghz - hz - 2.7), "phase_response_error_rad": abs(gphase - phase - .31),
            "gaba_mm_edit_l2_over_off": float(np.linalg.norm(components[1, -2:] - components[0, -2:]) / magnitude)}


def main(source, config, out):
    spec = json.loads(config.read_bytes())
    grid = Grid(**spec["grid"])
    basis = osprey_basis(source, grid)
    c = [sum(spec["coefficient_ranges"][name]) / 2 for name in basis.names]
    composites = {"midpoint_matched": np.array(c) @ basis.fid}
    for j in (0, 6, 7):
        scenario = spec["scenarios"][j]
        for k in (0, 1):
            _, truth = generate(basis, spec["coefficient_ranges"], scenario, 86000 + 100 * j + k, 320)
            composites[f"{scenario['name']}_r{k}"] = np.stack([truth.clean_fids[edit::2].mean(axis=0) for edit in (0, 1)])
    checks = [stats(basis, fids, name, label, band) for name, fids in composites.items() for label, band in BANDS.items()]
    out.mkdir(exist_ok=False, parents=True)
    write_csv(out / "reference_band_metrics.csv", checks)
    fids = composites["midpoint_matched"]
    axis = grid.ppm
    clean = spectrum(np.r_[fids, [fids[1] - fids[0]]])
    real = spectrum(basis.fid)
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

    def draw(ax, curves, labels, limits, part=np.real):
        for y, label, color in zip(curves, labels, ('#1e5278', '#b64c2c', '#3f7561')):
            ax.plot(axis, part(y), lw=1, label=label, color=color)
        ax.set(xlim=limits, xlabel="Chemical shift (ppm)", ylabel="Amplitude (a.u.)")
        ax.axhline(0, lw=.5, color="0.75")

    def save(fig, name):
        fig.savefig(out / (name + ".png"), dpi=300, bbox_inches="tight")
        plt.close(fig)

    fig, axs = plt.subplots(2, 1, figsize=(8.6, 6.4), layout="constrained")
    for ax, part, title in zip(axs, (np.real, np.imag), ("Real spectrum", "Imaginary spectrum")):
        draw(ax, clean, ("OFF", "ON", "DIFF (ON−OFF)"), (5.0, .3), part)
        ax.set_title(title)
        ax.legend(frameon=False, ncol=3)
    save(fig, "01_clean_on_off_overlay")
    fig, axs = plt.subplots(4, 2, figsize=(10, 11), sharex=True, sharey=True, layout="constrained")
    for i, ax in enumerate(axs.flat):
        draw(ax, real[:, i], ("OFF", "ON"), (5.0, .3))
        ax.set_title(basis.names[i])
    axs[0, 0].legend(frameon=False)
    save(fig, "02_individual_metabolites")
    for name, limits, labels in (("03_cr_zoom", (4.17, 2.86), ("Cr 3.9", "Cr 3.0", "Cho 3.2 region")),
                                  ("04_naa_zoom", (2.55, 1.85), ("NAA 2.0", "Glu/Gln 2.4"))):
        fig, ax = plt.subplots(figsize=(8, 3.7), layout="constrained")
        draw(ax, clean, ("OFF", "ON", "DIFF (ON−OFF)"), limits)
        for label in labels:
            lo, hi = BANDS[label]
            ax.axvspan(lo, hi, color="#a8bcc9", alpha=.25)
            ax.text((lo + hi) / 2, .97, label, transform=ax.get_xaxis_transform(), ha="center", va="top")
        ax.legend(frameon=False, loc="lower left")
        save(fig, name)
    fig, axs = plt.subplots(2, 3, figsize=(11, 6), layout="constrained", sharey=True)
    for ax, (label, (lo, hi)) in zip(axs.flat, BANDS.items()):
        draw(ax, clean, ("OFF", "ON", "DIFF (ON−OFF)"), (hi, lo), np.abs)
        ax.set_title(label)
    axs[0, 0].legend(frameon=False)
    save(fig, "05_candidate_bands")
    for row in checks[:len(BANDS)]:
        print(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("basis", "config", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    main(args.basis, args.config, args.out)
