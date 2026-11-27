# Regularized Volterra identification of Wiener–Hammerstein systems

Code accompanying **On Kernel Design for Regularized Volterra Series Identification of Wiener-Hammerstein Systems**, Yu Xu, Biqiang Mu and Tianshi Chen. Published in **Automatica**, vol. 179, article 112457, 2025. [Published paper](https://doi.org/10.1016/j.automatica.2025.112457). Preparation reference: [arXiv:2505.20747v1](https://arxiv.org/abs/2505.20747v1), 27 May 2025. The attached v1 is the release target; later development experiments are not assumed to belong to that version.

## Experiments

| Folder | Paper | Methods and settings | Main source |
| --- | --- | --- | --- |
| `simulations/D1` | Fig. 3 | DC2 vs DCWH; M=2, n=80, N=400, 80 repetitions, 20 dB | WHtype_LTI |
| `simulations/D2` | Figs. 4–5, Table 2 | SED-MPK, DC-bd, DC-decay, DC-ob; M=2/3, n=80, N=400; 200 systems per configuration | No_identifiability_gmle |
| `simulations/D3` | Fig. 6, Table 3 | RVS, SEMIP+ARD, PEM+HOCV; M=9, n=100, N=500, 40 repetitions | pgwiener |
| `simulations/D4` | Fig. 7 | SP/SMSP and Cholesky implementations; M=3, n=50, 50 systems; N=1000:1000:8000 | RankStructures |

This is a curated source release, not a claim of independently reproduced paper figures. Original implementations are retained byte-for-byte and source hashes are recorded. Paper-setting driver copies are provided for D1/D2. Read each experiment README before running. The full Monte Carlo experiments have not been executed during preparation: MATLAB startup failed with MathWorks service error 5201.

## Getting started

1. Use this directory as the GitHub repository root.
2. Download the separate archives listed in [data/README.md](data/README.md), then extract them **at this repository root**. Archive paths begin with `simulations/` and restore each branch's data/results directories.
3. Start MATLAB in the implementation directory for the experiment and run its driver. Do not use `addpath(genpath(repository_root))`: several branches intentionally contain different functions with identical names.
4. Keep original saved results separate from new runs or back them up before running historical drivers; they save to relative `Results` paths.

Requirements vary by method: MATLAB, Optimization Toolbox (`fmincon`), Global Optimization Toolbox where `createOptimProblem` is used, System Identification Toolbox (`idinput`, `nlhw`, `idPolynomial1D`), Control System Toolbox, and Parallel Computing Toolbox for `parfor`. Statistics/Signal Processing functions may also be used. No minimum MATLAB release is asserted. The preparation machine has R2025a but numerical execution was unavailable.

## Layout and scope

- `simulations/D1`–`D4`: experiment-specific implementations and instructions.
- `docs/source_manifest.csv`: original source paths, release paths and SHA-256 hashes.
- `docs/dataset_manifest.csv`: every packaged MAT file, extraction path, size and SHA-256.
- `docs/VALIDATION.md`: checks performed and remaining reproducibility gaps.
- `data/`: download instructions; large binaries are excluded from Git.
- `src/` and `legacy_drivers/`: earlier GeneralVersion preparation, retained for provenance only. They are not the selected paper implementations.

Excluded from the selected experiment folders: water-tank, Silverbox and separate Wiener–Hammerstein benchmark work, editor backups, exploratory test scripts and platform-specific compiled binaries. D1 includes archived variants because the exact Fig. 3 multisine realization is not uniquely established. Saved historical results are retained as reference data, not independently verified outputs.

## Citation and licensing

If you use this code in your work, please cite the following Automatica paper:

> Yu Xu, Biqiang Mu, and Tianshi Chen, "On kernel design for regularized Volterra series identification of Wiener-Hammerstein systems," Automatica, vol. 179, article 112457, 2025. https://doi.org/10.1016/j.automatica.2025.112457

```bibtex
@article{Xu2025VolterraWH,
  author  = {Xu, Yu and Mu, Biqiang and Chen, Tianshi},
  title   = {On kernel design for regularized {Volterra} series identification of {Wiener-Hammerstein} systems},
  journal = {Automatica},
  volume  = {179},
  pages   = {112457},
  year    = {2025},
  doi     = {10.1016/j.automatica.2025.112457}
}
```

GitHub's "Cite this repository" feature uses [CITATION.cff](CITATION.cff) to provide this preferred paper citation.

The authors' original code is released under the [MIT License](LICENSE). The citation request is an academic courtesy, not an additional condition of the MIT License. Third-party components retain their own notices and applicable license terms; see [THIRD_PARTY.md](THIRD_PARTY.md).
