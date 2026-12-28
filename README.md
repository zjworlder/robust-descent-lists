# Robust common descent under bounded observation error

Code, input data, timings and numerical certificates for *Minimum Direction Lists for Robust Common Descent under Bounded Observation Error*.

A controller selects one stored direction after receiving a noisy difference between two gains. The checks compare feasible lists with lower bounds from incompatible reports. The 82 uncertainty boxes are known separately. At error 0.0165 the largest of their separate minima is nine, attained by box 820085.

## Reproduce the results

Use a fresh checkout of this branch and CPython 3.12 with assertions enabled. The first command needs only the standard library. Run from the directory containing `run_all.py`.

```sh
git clone --single-branch --branch common-descent-data-v1 https://github.com/zjworlder/robust-descent-lists.git
cd robust-descent-lists
python -I -B -X utf8 run_all.py
```

For independent optimization checks and plots, install the tested dependencies in a separate environment, then run the following commands from the same directory.

```sh
python -m pip install -r requirements.txt
python -I -B -X utf8 run_all.py --independent
python -I -B -X utf8 run_all.py --plots
```

Each run must exit with status zero and print `PASS`. The scripts use temporary copies and compare reference results. Allow several minutes. Leave `work/boxes/previous.zip` compressed and preserve all file bytes. The plotting command writes Fig1.png through Fig8.png in a new `regenerated_figures` directory. Run it in a clean directory each time. Font availability can affect image rendering. Reference plots were generated on Windows with Arial and DejaVu Sans.

## Results and data

| Article location | Inputs and verification |
| --- | --- |
| Sections 2 and 3 | `work/prefix.py` checks 20,250 finite interval problems. `correlated.csv` contains 162 runs of 54 normalized cases. `correlated.py` uses exact fractions and `independent_check.py` uses HiGHS. |
| Section 3.4 | `reference/asymmetric.csv` gives all 48 asymmetric pairs. `asymmetric.py` checks 144 optima and 192 ordered pairs. The last two columns require the common regret tolerance and the indicated strict gain threshold. |
| Section 4 | `work/boxes/previous.zip` contains the original synthetic estimates, policy flags and support checks. The input file `base/sealed_predictions.jsonl` holds the derivative estimates. Negate the two rows at entry error 0.030 for the selected records. The observation error is separate. |
| Tables 1–4 | `work/boxes/` contains the supporting calculations, ten-radius certificates and triangular controls. `witnesses.py` reconstructs the nine obstructions in Table 2. `reference/key_inputs.json` gives the two binding matrices. |
| Tables 3, 5 and 6 | `work/measured/bench.csv` contains 1,148 initial solves (repeat 0) and 75 repeats. Times are in nanoseconds. `sample.csv` in the same directory records the finite comparisons. The checks regenerate decisions and certificate digests. Elapsed times depend on hardware. |
| Section 5 | `work/geometry/sections.csv` contains 242 stations. `work/geometry/wing_certificates.json` supplies the exact ratios. Model 0 fixes the total multiplier and model 1 permits independent multipliers. These tests use geometric volume increments only. |
| Tables 7–11 | `reference/contacts.json`, `passage.csv`, `limits.csv` and `marginal.csv` record contacts, capacities, switches and marginal bounds. Two errors above the critical limits give infinite counts. `printed_ratios.py` repeats the checks with `reference/printed_ratios.json`. |
| Corollary 2 | `adjacent.py` compares the 36 increments from budget K to K+1 with the original diagnostic in `reference/adjacent.csv`. The certified decisions use the brackets in `reference/limits.csv`. |

The primary numerical scripts and data retain their original relative paths. The driver selects the eight figures used in the integrated article and includes the later projection, witness, precision and budget checks. The auxiliary identifiers T9_local and T12 denote local box counts and global calibration counts in the archived checks. Use the table numbers above for the article.

## Provenance and integrity

See [the station-data notice](NOTICE.md) and the [upstream geometry license](work/geometry/AGILE_license.md). The root `SHA256SUMS.txt` lists all tracked files except itself. The driver verifies those hashes before using the inputs. No flow solver or external data service is required.
