# Dependency and source review

The portable source and analytical fixtures come from the reviewed MRS-ATO candidate. The release adds project documentation, a plotting script and rendered analytical figures. Nothing from the runtime or wheel cache is distributed.

| Scope | Dependency and upstream terms |
| --- | --- |
| Portable checks | NumPy 2.2.6 and SciPy 1.15.3 use BSD-3-Clause for the primary projects. Their wheels list separate notices for bundled components. [NumPy](https://pypi.org/project/numpy/2.2.6/) · [SciPy](https://pypi.org/project/scipy/1.15.3/) |
| Analytical figures | Matplotlib 3.10.3 uses the Matplotlib license, derived from the Python Software Foundation license. [Matplotlib licensing](https://matplotlib.org/stable/project/license.html) |
| Dependency closure | The exact 12 Windows wheels, versions, SHA-256 digests, license metadata and notice locations are in the wheel inventory. Consult the wheel notices for component-specific terms. [Wheel inventory](DEPENDENCY_PROVENANCE.csv) |
| Optional native workflow | NiBabel 5.3.2 is an optional dependency with an MIT main license and upstream component notices. The portable run does not exercise the optional native workflow. [NiBabel](https://pypi.org/project/nibabel/5.3.2/) |
| Local MRS tools | The project MATLAB scripts call a separate Osprey installation, with FID-A routines from upstream. Osprey carries an MIT license and upstream FID-A carries BSD-3-Clause terms. [Osprey](https://github.com/schorschinho/osprey) · [FID-A notice](https://github.com/CIC-methods/FID-A/blob/master/LICENSE.txt) |
| Local execution and fitting | MATLAB and LCModel are obtained separately under their providers' terms. The package contains the project fit bridge and a configuration template. [MATLAB terms](https://www.mathworks.com/company/aboutus/policies_statements.html) · [LCModel distribution](https://www.lcmodel.com/lcmodel.shtml) |

Software licenses cover their respective code. Human acquisitions, separately supplied spectroscopy basis files, fit controls and derived human data remain local. This archive contains project wrappers and references to these tools. The repository owner approved the [MIT License](../LICENSE) for the project source and its accompanying documentation, copyright © 2026 Gaoyi Tong. Separate upstream terms continue to apply to external dependencies and materials.
