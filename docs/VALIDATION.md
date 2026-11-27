# Validation and limitations

Reference: supplied arXiv:2505.20747v1, Section 5, Figures 3¨C7 and Tables 2¨C3.

Performed: source/driver inspection against the paper; source SHA-256 provenance; MAT-file metadata inspection with SciPy (one representative per data folder); archive entry paths and hashes; paper-setting driver generation. Representative metadata is in mat_metadata.json; paths refer to the original development tree.

Not performed: full Monte Carlo reruns or independent reproduction of reported fits/timings. MATLAB R2025a startup could not contact MathWorks services (5201). Exact D1 variant and D3 root/final_delay alignment remain to be established. Historical plot scripts may require loading arrays manually. D4 efficiency grid must be set to 5 rather than the current accuracy grid of 10.

Only original copied files appear in source_manifest.csv; run_paper_*.m are explicit adaptations documented by each experiment README. No algorithmic core was modified. All original input files remain intact. The previous RVS_wh preparation was backed up outside the release, under preparation/prior_RVS_wh.

Additional completed checks: all 289 manifested source copies match SHA-256; all four archives pass ZIP CRC; all 80 selected D1 and 1600 selected D2 MAT datasets load with expected shape/SNR (dataset_checks.json).
