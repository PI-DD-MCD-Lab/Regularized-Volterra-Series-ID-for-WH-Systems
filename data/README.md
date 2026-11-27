# Datasets and historical results

Extract each ZIP at the repository root. Archives contain `simulations/...` paths. Data files are intentionally excluded from Git. Google Drive links currently require the owner account; public reader access has not been enabled.

| Experiment | Archive | Bytes | Download |
| --- | --- | ---: | --- |
| D1 | D1_data_and_results.zip | 97859247 | [Google Drive](https://drive.google.com/file/d/1esQjobB3U8wH45uOE3jdxuTaABZifnhP/view) |
| D2 | D2_data_and_results.zip | 300915349 | Pending upload approval |
| D3 | D3_data_and_results.zip | 4626585 | [Google Drive](https://drive.google.com/file/d/11HziGGe9LpzNy72BxWDPR1iEvLicwZvF/view) |
| D4 | D4_data_and_results.zip | 376814623 | Pending upload approval |

## Integrity and contents

See `archives.json` for ZIP SHA-256 checksums and `../docs/dataset_manifest.csv` for per-file checksums and extraction paths. All four local ZIPs passed CRC checks. Archives include saved historical results as well as inputs, and some retained D1 variants. They are not all independent Monte Carlo datasets.

MAT structures: D1/D2 use `datainfo` with `data` (input/output columns), `ytrue`, `snr` (linear power ratio), noise and linear-system metadata. D2 also has `PolyCoefficients`; configuration B has `HmVar`. D3 uses `data.u/y`, `uv/yv` (250 each), and `ut/yt` (500 test samples), plus system/reference quantities. D4 includes input generators `Pi` and `Rho` in the relevant datasets. Representative field lists are in `../docs/mat_metadata.json`.

To publish dataset access, set each uploaded file in Google Drive to Share → General access → Anyone with the link → Viewer. The connector used for preparation does not expose public-link sharing.
