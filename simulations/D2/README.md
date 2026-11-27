# D2 — Kernel comparison (Figs. 4–5, Table 2)

Source: `WienerHammersteinVersion/No_identifiability_gmle`. Core functions remain unchanged. Eight `run_paper_*.m` copies under `implementation` set M and the archived dataset path for configuration A (10 dB, M=2/3) and B (1/5/10 dB, M=2/3). Run each from `implementation` after extracting D2 data. Each writes to a separate Results subfolder.

A data: `Databank/exp3_1/M{2,3}n80N400L30SNR10dB_Gaussianinput`. B data: `Databank/exp3_2_L2r30/M{2,3}N400n80snr{1,5,10}_L1_15dd_L2_30`. Each contains 200 datasets. The current generator implements B and assumes third-order variance ratios, so use archived data for A and M=2 rather than blindly regenerating it.

Kernel aliases: DC_mpoly = SED-MPK; DC_wh_bd = DC-bd; DC_wh_dc = DC-decay; DC_wh_oba = DC-ob. N=400, n=80, 200 repetitions. Driver copies are statically checked only; full numerical reproduction remains pending.
