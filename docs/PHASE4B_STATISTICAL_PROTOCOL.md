# Phase 4B independent validation protocol

A3 is the fixed candidate. B3-new is the common-reference equal-weight baseline. A1 is the shared-pair MSE-inspired strong baseline. A4 and PCARA are historical ablations. Use the frozen generator, verified basis, waveform fitter and Phase 4A settings. One unchanged `run_window` call evaluates all five methods per prefix. The only simulation realizations are the 800 named by the parent lock, with NA 32, 64, 128 and 320. Raw simulated FIDs stay separate from evaluation-only truth.

## Primary analysis

For each scenario and NA, compute NRMSE as `sqrt(mean((estimate−truth)^2)) / sqrt(mean(truth^2))` using the fitted complex waveform projection and its frozen clean target. Compare A3 against B3-new and A1, then A4 against A3 and PCARA against A4. For each contrast, both NRMSEs use the same paired-success realization subset. Report method minus comparator and both failed counts. Valid fallbacks remain in the primary analysis. Nonfinite or missing fits stay in the attempted denominator and are never imputed. The per-realization relative error is signed error divided by absolute nonzero truth.

## Uncertainty and engineering screens

The bootstrap uses seed `418724`, 10,000 draws and two-sided 95% linear percentile intervals. Derive a separate NumPy PCG64 stream for each zero-based scenario index using `SeedSequence([418724, scenario_index])`. Each replicate draws 100 acquisition realizations with replacement within the scenario. Use that single vector of realization counts for every method and all four NA values. Recompute the common-success NRMSE denominator inside each replicate and record unusable draws. These are unadjusted descriptive intervals for multiple cells. No p values, simultaneous confidence, or population inference are assigned.

The clean engineering screen uses `max(0.005, 0.05 × B3-new NRMSE)` and records any excess A3 failures. A decrease of at least 0.001 with no excess technical or fit failures is a material point-estimate improvement. Report the analogous comparator wins and summarize the historical three-of-four-NA consistency screen descriptively. Neither engineering screen is a clinical criterion or a statistical decision rule. The selected method remains A3 regardless of the result.

## Secondary measurements

Report signed residual bias, empirical sample and population variance, absolute and relative errors, spectral relative L2, within-state and inter-state frequency and phase errors, Kish pair ESS, fallback and failure counts and runtime. Report the pooled injected median frequency and phase as an evaluation-only proxy for common input gauge. This proxy does not re-reference any spectrum. The separation between common gauge, model mismatch and weight effects is diagnostic and cannot establish a causal contribution to total error.

Physical RF phase-cycle status remains `UNVERIFIED`. Osprey B0 remains `B0_SYNTHETIC_LIMITED` and is outside this comparison. No new calibration, Osprey investigation, method selection, or weight optimization is authorized in this run.
