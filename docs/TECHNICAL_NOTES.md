# Technical notes and validation plan

[English](TECHNICAL_NOTES.md) | [简体中文](TECHNICAL_NOTES.zh-CN.md) | [Home](../README.md)

## The question behind the project

A shorter MRS scan generally has lower SNR. What is less obvious is how much that changes a fitted metabolite estimate. In edited MRS, imperfect alignment, subtraction artifacts and overlapping macromolecule signals can also matter. I want to separate these effects rather than assume that an improvement in peak SNR automatically means better quantification.

## What already works locally

The first stage uses one Siemens Big GABA MEGA-PRESS recording (TE 68 ms, TR 2 s), with an independently acquired water reference. The local workflow reads the TWIX metadata, checks editing order, copies selected ADC records without changing the original input, and runs each window through a fresh Osprey preprocessing job.

The original native Osprey pipeline is retained as baseline B0. The main acquisition-length experiment uses native RobSpecReg preprocessing and a fixed LCModel fitting model. The OFF spectrum provides tCr and tNAA; the DIFF spectrum provides model-defined GABA+ (GABA+MM30) and edited Glx. The LCModel native combined %SD values are retained; uncertainties for ratios are not inferred by adding component CRLBs.

The local pilot completed eight acquisition lengths and equal-length shifted windows. Engineering checks include full-file replay, ADC payload integrity, edit balance, independent processing, chemical-shift referencing and difference-spectrum direction. Full replay tests reproducibility, not reduced-window correctness by itself.

The physical WIP529 RF/receiver phase table is still unavailable. The candidate block of 32 acquired transients is conditional on the joint period dividing 32 and advancing continuously. This assumption is not a physical verification. The current authorization covers the original single-subject exploratory pilot only.

## Phase 2: cross-subject validation

The goal is to see which pilot observations recur across subjects, not to tune a method until it looks better.

- Start with the Siemens S1_MP cohort and TE68 data. Audit each subject's paired metabolite/water files, sequence/header, edit order, available transient count, basis compatibility and candidate-window checks. Document exclusions before looking at outcome metrics.
- Keep S01 as the development reference. Use two additional eligible subjects to validate the batch runner; freeze the processing and analysis rules before examining the remaining eligible subjects. Record deviations and keep any re-tuned work separate from the held-out analysis.
- Apply the same Osprey commit, LCModel version, fitting model, basis and control definitions to compatible acquisitions. Process each prefix independently, before metabolite-dependent coil combination/registration; the fixed water calibration is shared only within a subject. Use the same eight planned NA levels when supported by actual data.
- Compare full acquisition, prefixes and two non-overlapping half windows. For other NA values, use non-overlapping blocks when there are enough; overlapping windows are sensitivity checks, not independent scans. No strict phase-cycle claim is made without direct evidence.
- Export a tidy local results table keyed by subject, window and run ID. Preserve failed fits, zero estimates, high uncertainty and missing metrics as distinct states. Do not silently discard inconvenient data.

### Questions and metrics

| Question | Measurement |
| --- | --- |
| How does SNR scale? | Subject-level log-space slope, anchored square-root reference, OFF and DIFF kept separate |
| Does GABA+ remain consistent? | Signed and absolute relative difference from each subject's full fit |
| Are short windows reliable? | Model-reported %SD, fitting residual, linewidth, failure and QC status |
| Is timing important? | Within-subject paired half-window differences, frequency/phase and weight diagnostics |
| Can the result generalize? | Subject-level distributions and uncertainty; subjects, not windows, are the unit of inference |

This is a cross-subject benchmark, not yet machine-learning k-fold cross-validation. If an adaptive weighting model is trained later, development/validation/test splits must be made by subject (and by site if testing cross-site generalization). No transient-level split across the same subject for held-out performance. With a small cohort, report descriptive paired effects, transparent sample counts and uncertainty rather than overstate significance.

Use same-subject normalized comparisons; raw native LCModel amplitudes are not absolute concentrations or necessarily on a common between-subject scale. Nominal metabolite time is NA times TR, not total scanner time. Native relative %SD is model-dependent and rounded; it is not empirical test-retest variation or a guarantee of accuracy.

## Algorithm work after the benchmark

I plan to compare equal averaging, hard rejection, native robust weighting and a soft/shrinkage weighting variant. To isolate the averaging effect, the experimental branches should start from identical aligned, unaveraged transients within each window. Keep native RobSpecReg as a strong end-to-end baseline and check that the extracted branch reproduces its intended averaging operation.

Independent simulations with known GABA and macromolecule contributions will vary noise, frequency/phase offsets and contamination. Evaluation will include bias, variance, RMSE, spectral fidelity, uncertainty and failure rate. Weight parameters must be selected on development simulations and evaluated on independent test simulations. An improvement is not assumed; a null result or a failure boundary is useful.

## Reproducibility and public release

The local implementation pins Osprey 2.9.6 development commit `f8ab1e33d9daca3043c66d243a6f670f2478dd9a`, MATLAB R2025b and LCModel 6.3-1R. It records basis/control hashes, source file integrity, selection indices, runtime and software versions. Native and experimental results live in separate run directories.

Before publishing code, review paths, logs, dependencies, third-party licenses and data permissions. Add setup instructions and synthetic fixtures; run tests from a clean checkout. The current public repository is documentation-only, so these are descriptions of local work and planned release criteria, not commands guaranteed to run here.

## Further reading

- [Big GABA](https://doi.org/10.1016/j.neuroimage.2017.07.021)
- [Osprey methods](https://doi.org/10.1016/j.jneumeth.2020.108827)
- [Robust spectral registration](https://doi.org/10.1002/nbm.4368)
- [LCModel](https://doi.org/10.1002/nbm.698)
- [Limitations of relative CRLB filtering](https://doi.org/10.1002/mrm.25568)
- [Temporal subsampling (2025)](https://doi.org/10.1002/nbm.70097)
- [Quality-aware transient weighting (2026)](https://doi.org/10.1002/mrm.70398)

Existing work already studies temporal subsampling and quality weighting. The aim here is careful implementation, reproducibility and understanding when these methods help, not a claim of a novel or superior algorithm.
