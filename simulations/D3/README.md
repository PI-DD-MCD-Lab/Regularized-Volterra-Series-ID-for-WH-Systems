# D3 — Wiener system comparison (Fig. 6, Table 3)

Source: `pgwienertar/pgwiener`. Run from `implementation`:

- `compare_vs`: RVS, kernel SI2od_dc-bd, order 9, memory 100.
- `compare_gp`: SEMIP+ARD, 20,000 MCMC iterations, 10,000 burn-in.
- `compare_nlwh_hocv`: PEM+HOCV, polynomial order 9.

There are 40 repetitions. N=250 in the drivers denotes a half training set: u/y and uv/yv each contain 250 values; the RVS estimator concatenates them for 500 samples. ut contains 500 test samples. RVS loads `databank/final_delay`; comparison scripts load root `databank`. Their consistency is not inferred solely from names and must be checked before a new quantitative comparison. `Results/6dsys` holds saved method results. Preserve these before rerunning scripts. Third-party GPML and particle-MCMC source is retained with attribution; platform binaries are excluded.
