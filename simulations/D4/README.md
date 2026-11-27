# D4 — Efficient EB evaluation (Fig. 7)

Source: `WienerSystemVersion/RankStructures`.

- `sp`: separability implementation; `demo_avtime` and `demo_accuracy`.
- `smsp`: semiseparability implementation; `demo_avtime` and `demo_accuracy`; pure MATLAB EGRSS is included.
- `reg_n`, `reg_Nfull`: Cholesky comparison implementations.
- `result`: historical plotting helpers requiring loaded result arrays.

Run each branch from its own directory. Use M=3, n=50, 50 systems, N=1000:1000:8000. The paper's 625 EB evaluations correspond to 5^4 grid candidates. The current SP/SMSP tuning files select cdiv=10 and lamdiv=10 (10,000 candidates), with the five-point efficiency setting commented out. For Fig. 7 select five points in each dimension and report `time_ini` (grid evaluation), not the entire optimizer duration. Accuracy experiments use separate settings; do not silently change their grid. Existing drivers are preserved, not relabeled as verified reproductions. Saved timing and prediction results are in the D4 archive.
