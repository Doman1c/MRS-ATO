# MRS-ATO

[English](README.md) | [简体中文](README.zh-CN.md)

**Magnetic Resonance Spectroscopy Acquisition-Time Optimization**

How much MRS data do we really need to obtain a reliable metabolite estimate?

MRS-ATO is a personal research and engineering project that grew out of a graduate MRS course. I am using it to explore the trade-off between acquisition time, spectral quality and metabolite quantification, starting with GABA-edited MEGA-PRESS data.

The goal is not to replace Osprey or LCModel, but to understand their behavior when less data are available and to test whether different signal averaging strategies can help under challenging conditions.

## What I am working on

- Reading and subsampling Siemens TWIX data before coil combination and spectral registration.
- Reprocessing each acquisition window independently with Osprey and fitting spectra with LCModel.
- Comparing SNR, linewidth, model-reported uncertainty and agreement with the full acquisition.
- Studying why similar SNR can still lead to different metabolite estimates.
- Building a reproducible test framework for future robust weighting methods.

## How it works

```text
Raw MRS data
  -> Edit-balanced retrospective subsampling
  -> Osprey preprocessing and spectral registration
  -> LCModel spectral fitting
  -> Python analysis and validation
```

MATLAB handles the spectroscopy workflow; Python handles the analysis and figures. A full-acquisition fit is a comparison reference, not known ground truth.

## Current status

| Stage | Status |
| --- | --- |
| Environment, TWIX loading and native Osprey baseline | Completed locally |
| Single-subject acquisition-length pilot | Completed locally, exploratory |
| Cross-subject validation | Next |
| Simulations with known ground truth | Planned |
| Robust averaging and algorithm comparisons | Planned |
| Interactive visualization | Optional, later |

The pilot suggests that higher SNR alone does not guarantee consistent GABA+ estimates. The next step is to check whether this observation holds in other subjects, before changing the signal processing algorithm.

Physical RF phase-cycle boundaries have not been directly verified. The current retrospective subsampling protocol is conditional, not a validated prospective scanning protocol.

## Documentation

- [Technical notes and validation plan (English)](docs/TECHNICAL_NOTES.md)
- [技术说明与验证计划（中文）](docs/TECHNICAL_NOTES.zh-CN.md)

This repository currently starts with documentation. The processing scripts are being reviewed locally before publication; there is no runnable release here yet.

## Data and dependencies

The local pilot uses Big GABA research data, MATLAB R2025b, Osprey 2.9.6 (pinned development commit) and LCModel 6.3-1R under Linux/WSL, with Python for analysis. These are separate third-party tools with their own terms of use.

Raw human MRS data, derived TWIX files, real subject-level outputs and third-party binaries are not included. Public examples will use synthetic data unless redistribution permission is confirmed.

## References

- [Big GABA (Mikkelsen et al., 2017)](https://doi.org/10.1016/j.neuroimage.2017.07.021)
- [Osprey](https://github.com/schorschinho/osprey)
- [Robust spectral registration](https://doi.org/10.1002/nbm.4368)
- [Temporal subsampling of GABA-edited MRS (2025)](https://doi.org/10.1002/nbm.70097)
- [Quality-aware deep learning weighting (2026)](https://doi.org/10.1002/mrm.70398)

Research and learning only; not a clinical decision tool.
