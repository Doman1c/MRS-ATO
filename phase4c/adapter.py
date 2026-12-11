"""Read unaveraged Siemens OspreyLoad measurements into the frozen observation API."""
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.io import loadmat

from phase4a.registration import aligned_registration, complex_median
from phase4a.weighting import choose_weights, pair_average, quality_scores
from simulation.fid import Grid, spectrum
from simulation.realism import Observation

from .inventory import load, sha


METHODS = ("B3-new", "A1", "A3")


@dataclass(frozen=True)
class RealScan:
    observed: Observation
    acquisition_index: np.ndarray
    transmitter_hz: float
    native_carrier_ppm: float
    ppm: np.ndarray
    matched_water: np.ndarray
    audit: dict


def from_native(payload, selection, metadata):
    """Check the native axes and preserve original scan and pair indexes."""
    n = selection["selected_acquired_transients"]
    fids = np.asarray(payload["fids"])
    if metadata["status"] != "unregistered_coil_combined" or metadata["registration"] or metadata["averaging"]:
        raise ValueError("The adapter requires OspreyLoad, before registration or averaging.")
    if fids.shape != (4096, n//2, 2) or not np.iscomplexobj(fids) or not np.isfinite(fids).all():
        raise ValueError("Unexpected native complex Siemens layout.")
    scan_index = np.asarray(selection["original_scan_counter"])
    edit_echo = np.asarray(selection["original_eco_zero_based"])
    pairs = np.asarray(selection["original_set_zero_based"])
    offset = selection["offset_records"]
    if (n % 2 or offset % 2 or not np.array_equal(scan_index, np.arange(offset+1, offset+n+1))
            or not np.array_equal(edit_echo, np.tile([0, 1], n//2))
            or not np.array_equal(pairs, np.repeat(np.arange(offset//2, (offset+n)//2), 2))):
        raise ValueError("Native acquisition index, echo or retained pair layout disagrees with the selection.")
    dwell = float(payload["dwell_s"])
    tx = float(payload["tx_hz"])
    fida = float(payload["fida_hz_per_ppm"])
    carrier = float(payload["center_ppm"])
    if dwell != .00025 or not 110e6 <= tx <= 132e6 or not 110 <= fida <= 132 or carrier != 4.7:
        raise ValueError("Unqualified Siemens timing or carrier convention.")
    grid = Grid(points=fids.shape[0], dwell_s=dwell, hz_per_ppm=fida,
                reference_ppm=carrier+0.5/(fids.shape[0]*dwell*fida), te_ms=68.)
    native_ppm = np.asarray(payload["ppm"])
    if native_ppm.shape != (grid.points,) or not np.allclose(grid.ppm, native_ppm, atol=1e-10, rtol=0):
        raise ValueError("Siemens FID-A ppm labels differ from the exported grid.")
    t = np.asarray(payload["time"])
    if not np.allclose(grid.time,t,atol=1e-12,rtol=0):
        raise ValueError("Native time axis differs from the validated dwell time.")
    inspected = fids[:,[0,-1],:].transpose(1,2,0)
    native_spec = np.asarray(payload["spectra_probe"]).transpose(1,2,0)
    normalization = np.linalg.norm(native_spec)
    fft_error = np.linalg.norm(spectrum(inspected)-native_spec)/normalization if normalization else np.inf
    if fft_error > 2e-6:
        raise ValueError("FFT, complex conjugation or amplitude differs at the load boundary.")
    water = np.asarray(payload["water_fids"])
    if water.shape[0] != grid.points or not np.iscomplexobj(water) or not np.isfinite(water).all() or not np.linalg.norm(water):
        raise ValueError("No usable subject-matched coil-combined water reference.")
    # Native columns are Eco0 and Eco1 in validated scanner order. OFF uses Eco1.
    obs = np.ascontiguousarray(fids.transpose(1,2,0).reshape(n,grid.points))
    edit = 1-edit_echo
    for array in (obs,edit,pairs,scan_index):
        array.setflags(write=False)
    diag = {"fft_relative_l2":float(fft_error),"ppm_max_error":float(np.max(np.abs(grid.ppm-native_ppm))),
            "dtype":str(fids.dtype),"shape":list(fids.shape),"dwell_seconds":dwell,"transmitter_hz":tx,
            "fida_hz_per_ppm":fida,"tx_minus_fida_hz_per_ppm":tx/1e6-fida,"native_center_ppm":carrier,"amplitude_scale":1.,
            "water_sha256":metadata.get("sha256_water"),"water_shape":list(water.shape),
            "water_coil_reference":metadata.get("coil_source", "matched reference provided to OspreyLoad")}
    return RealScan(Observation(obs,edit,pairs,grid),scan_index,tx,carrier,native_ppm,water,diag)


def read_scan(case, window, verified_hashes):
    from scripts.verify_candidate_twix_payloads import verify

    outcome=load(window/"input_outcome.json")
    if outcome["status"] != "unregistered_coil_combined":
        raise ValueError(outcome.get("error", "Osprey export failed."))
    selection_path=Path(case["selection"])
    selection=load(selection_path)
    for source, expected in ((Path(selection["source"]),selection["source_sha256"]),
                             (Path(selection["destination"]),selection["output_sha256"]),
                             (Path(case["water"]),case["water_sha256"])):
        if source not in verified_hashes:
            verified_hashes[source]=sha(source)
        if verified_hashes[source] != expected:
            raise ValueError("Previously qualified source, selected TWIX or matched water SHA-256 differs.")
    if outcome["sha256_slice"] != selection["output_sha256"] or outcome["sha256_water"] != case["water_sha256"]:
        raise ValueError("Export provenance differs from the historical raw inputs.")
    proof=verify(selection_path)
    if not proof["exact_adc_bytes_except_rebased_set"] or proof["adc_records_verified"] != case["na"]:
        raise ValueError("Independent ADC bytes did not match the original selection.")
    scan=from_native(loadmat(window/"input.mat",simplify_cells=True),selection,outcome)
    scan.audit.update(adc_verified=proof["adc_records_verified"],load_seconds=outcome["seconds"])
    return scan


def align_and_average(scan, settings):
    start=perf_counter()
    aligned=aligned_registration(scan.observed,settings["registration"])
    registration_seconds=perf_counter()-start
    obs=aligned.observed
    # Registration returns every complete pair in canonical OFF, ON order.
    clock=perf_counter()
    quality=quality_scores(obs,settings["weighting"]["residual_points"])
    quality_seconds=perf_counter()-clock
    methods={}
    for method in METHODS:
        tick=perf_counter()
        weights=choose_weights(method,obs.pair_index[::2],quality,aligned.diagnostics["reference_usable"],settings["weighting"])
        off,on,diff=pair_average(obs,weights.weights)
        methods[method]={"off":off,"on":on,"diff":diff,"weights":weights.weights,"diagnostics":weights.diagnostics,
                         "weight_and_average_seconds":perf_counter()-tick}
    return aligned,methods,registration_seconds,quality_seconds


def observe_band(scan, aligned, limits):
    lo,hi=limits
    band=(scan.ppm>=lo)&(scan.ppm<=hi)
    background=(scan.ppm>-2)&(scan.ppm<0)
    spec=np.stack([spectrum(complex_median(aligned.observed.fids[edit::2])) for edit in (0,1)])
    peaks=np.max(np.abs(spec[:,band]),axis=1)
    background_rms=np.sqrt(np.mean(np.abs(spec[:,background])**2,axis=1))
    ratio=peaks/np.maximum(background_rms,np.finfo(float).tiny)
    ref=spec[:,band]
    return {"off_band_peak":float(peaks[0]),"on_band_peak":float(peaks[1]),"off_band_peak_over_background":float(ratio[0]),
            "on_band_peak_over_background":float(ratio[1]),"band_on_off_relative_l2":float(np.linalg.norm(ref[1]-ref[0])/np.linalg.norm(ref[0]))}
