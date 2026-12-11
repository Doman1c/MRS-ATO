"""A two-case B0 review using one archived case and one verified Cho augmentation."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat

from simulation.basis import OSPREY_SHA256
from simulation.benchmark_3b import edit_average, write_csv
from simulation.fid import Grid, lcmodel_fid, spectrum
from simulation.metrics import spectral_fidelity
from simulation.native_input import write_synthetic_nifti
from simulation.realism import Observation


CASE = "s0_r00_n032"


def packed_input(root):
    dev = root / "results/phase3b/development"
    grid = Grid(**json.loads((dev / "development_config.json").read_bytes())["grid"])
    with np.load(dev / "inputs" / f"{CASE}.npz") as data:
        return grid, data["observed_prefix"], data["ideal_off"], data["ideal_diff"]


def cholines(source, grid):
    if hashlib.sha256(source.read_bytes()).hexdigest() != OSPREY_SHA256:
        raise ValueError("Cho fixture requires the verified local TE68 basis.")
    mat = loadmat(source, simplify_cells=True)["BASIS"]
    names = list(mat["name"])
    fids = mat["fids"][:grid.points, [names.index("GPC"), names.index("PCh")], :]
    np.testing.assert_allclose(fids[:, :, 1] - fids[:, :, 0], fids[:, :, 2], atol=1e-16)
    # Fixed exploratory coefficients on the same source scale as the other metabolites.
    return fids[:, :, :2].sum(axis=1).T * .65


def prepare(root, work, basis):
    grid, observed, _, _ = packed_input(root)
    cho = cholines(basis, grid)
    edit = np.arange(len(observed)) % 2
    path = work / "verified_cho.nii"
    write_synthetic_nifti(path, Observation(observed + cho[edit], edit, np.arange(len(edit)) // 2, grid), len(edit))
    write_csv(work / "native_cases.csv", [{"id": "verified_cho", "na": len(edit), "file": str(path.resolve())}])


def measure(grid, signal, ideal_off, ideal_diff, folder, name):
    truth = np.stack([ideal_off, ideal_diff])
    out = loadmat(folder / "bridge.mat", simplify_cells=True)
    outcome = json.loads((folder / "native_outcome.json").read_bytes())
    expected_adc = signal[np.array([[0, 1], [len(signal) - 2, len(signal) - 1]])][:, :, :12].transpose(2, 0, 1)
    # The carrier is shifted on transport; loaded Osprey FIDs reverse the NIfTI conjugation.
    undo_water = np.exp(2j * np.pi * (4.68 - grid.reference_ppm) * grid.hz_per_ppm * grid.time)
    import_check = out["input_fids"] * undo_water[:12, None, None]
    wrong_nifti_sign = lcmodel_fid(expected_adc.transpose(1, 2, 0), Grid(points=12)).transpose(2, 0, 1)
    native = out["fids"][:, [0, 2]].T * undo_water
    direct = np.stack([signal[::2].mean(axis=0), edit_average(signal)])
    region = (out["ppm"] > 1.94) & (out["ppm"] < 2.08)
    nnaa = out["specs"][region, 2].real
    step = 1 / (grid.points * grid.dwell_s * grid.hz_per_ppm)
    return dict(case=name, status=outcome["status"], edit_mapping_ok=outcome["mapping_ok"],
                loader_adc_relative_l2=spectral_fidelity(import_check, expected_adc),
                wrong_conjugation_adc_relative_l2=spectral_fidelity(out["input_fids"], wrong_nifti_sign),
                processed_complex_fft_relative_l2=spectral_fidelity(spectrum(out["fids"].T).ravel(), out["specs"].T.ravel()),
                ppm_step_error_abs=float(abs(np.median(np.diff(out["ppm"])) - step)),
                native_naa_negative_dominant=bool(abs(np.min(nnaa)) > abs(np.max(nnaa))),
                native_diff_l2_vs_native_on_minus_off=outcome["diff_relative_l2"],
                direct_off_l2_vs_clean=spectral_fidelity(direct[0], truth[0]),
                direct_diff_l2_vs_clean=spectral_fidelity(direct[1], truth[1]),
                native_off_l2_vs_clean=spectral_fidelity(native[0], truth[0]),
                native_diff_l2_vs_clean=spectral_fidelity(native[1], truth[1]),
                native_off_norm_over_clean=float(np.linalg.norm(native[0]) / np.linalg.norm(truth[0])),
                native_diff_norm_over_clean=float(np.linalg.norm(native[1]) / np.linalg.norm(truth[1])))


def evaluate(root, work, basis):
    grid, observed, off, diff = packed_input(root)
    cho = cholines(basis, grid)
    rows = [measure(grid, observed, off, diff, root / "results/phase3b/native" / CASE, "archived_no_cho")]
    if (work / "native/verified_cho/bridge.mat").is_file():
        rows.append(measure(grid, observed + cho[np.arange(len(observed)) % 2], off + cho[0], diff + cho[1] - cho[0],
                            work / "native/verified_cho", "verified_gpc_pch"))
    write_csv(work / "b0_compatibility.csv", rows)
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=("prepare", "evaluate"))
    for name in ("root", "work", "basis"):
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    {"prepare": prepare, "evaluate": evaluate}[a.mode](a.root, a.work, a.basis)
