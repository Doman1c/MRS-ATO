# Final release review

## Scope

The v1.0.0 release starts from the externally reviewed Phase 5 source archive. The publication changes are the MIT license, four documentation updates, and regenerated manifests. It keeps B3-new, A1 and the frozen candidate A3, with A4 and PCARA retained as historical ablations. The archive contains the project code, tests, configuration templates, bilingual documentation and three analytical figures. Human acquisitions and derived files, subject-level results, vendor materials and private records stay local. [Public file list](PUBLIC_FILES.txt) · [SHA-256 for release contents](PUBLIC_MANIFEST.sha256)

## Checks completed

- Verified the Phase 4C archive SHA-256 and each of its 65 payload hashes. The release packer checks explicit membership, retained source bytes, privacy patterns, local Markdown links, ZIP integrity and each release digest. The digest list covers every archive member except itself.
- On Windows x64 with CPython 3.12.14, verified the hash-locked installation and `pip check`. Passed 25 simulation, 11 Phase 4A, 3 Phase 4B and 4 Phase 4C tests. The analytical smoke completed 40 records with zero failures and used zero independent seeds. [Commands and versions](docs/REPRODUCIBILITY.md)
- GitHub `main` held four bilingual documentation files at pre-publication review. The release was prepared from that revision in an isolated checkout using the explicit public file list. [Reviewed main commit](https://github.com/Doman1c/MRS-ATO/commit/8cfe1db14724477c03036ea61bb0706a9b76621a)

## Limits and license

The portable suite and analytical demo can be rerun from this archive. Full historical benchmarks require separate local materials. The research supports a sparse-corruption improvement over equal averaging in simulation and successful retrospective workflow transfer. It provides no evidence of a consistent advantage over A1 or native Osprey, clinical accuracy gains, or uniformly shorter scans. [Technical notes](docs/TECHNICAL_NOTES.md)

The repository owner approved the [MIT License](LICENSE) for the project source and its accompanying documentation, copyright © 2026 Gaoyi Tong. External dependencies and research materials retain their separate terms. [Dependency review](docs/DEPENDENCIES.md)
