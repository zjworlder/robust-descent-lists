# Robust descent lists

Python implementation for *Minimum direction lists for common descent under bounded observation error*.

The programs compute minimum list lengths for a given error bound and invert the calculation for a fixed budget. They check feasible covers and lower bounds with exact rational arithmetic and outward enclosures.

## Try a threshold search

Use CPython 3.12 from the repository root. The following example needs only the standard library and runs without the article data.

```sh
cd work
python -B -X utf8 -c "from fractions import Fraction; from search import find; bounds, counts = find(5, Fraction(1, 2), None); print(bounds, counts)"
cd ..
```

The two rational endpoints bracket the threshold for five steps. The counters give the number of feasibility tests and recurrence steps. The final argument disables the initial estimate.

## Reproduce the article

This repository distributes source code only. **Online Resource 2** (`ESM_2.zip`) accompanying the manuscript supplies the matching source snapshot, inputs, archived observations, reference outputs and checksums. The full verification driver requires that bundle.

1. Extract the bundle into a new directory. Preserve its structure and leave `work/boxes/previous.zip` compressed.
2. In the extracted directory, run the commands below with assertions enabled. For a source comparison, the Python files in this revision have the same relative paths and bytes as the corresponding files in the bundle.
3. Check for a zero exit code and a final `PASS`. The verification uses temporary copies. Timing comparisons use archived measurements.

```sh
python -I -B -X utf8 run_all.py
python -I -B -X utf8 run_all.py --plots
```

The first command uses the standard library. The optional second command requires Matplotlib, NumPy and Pillow (tested with 3.11.0, 2.4.6 and 12.2.0 respectively). It writes figures to a new `regenerated_figures` directory.

## Source guide

- `work/boxes/` constructs and verifies covers for bounded uncertainty sets.
- `work/contact/` checks passage estimates and phase corrections.
- `work/search.py`, `work/decision.py` and `work/reuse.py` implement budget inversion and repeated searches.
- `work/geometry/` evaluates the allocation example from a supplied station table.
- `run_all.py` coordinates verification and optional figure generation.

Online Resource 1, Section S6.4, gives the scope of the reproducibility checks.
