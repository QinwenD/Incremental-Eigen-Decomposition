# Adaptive rank selection for ILRED-FAST

The working rank counts how many eigenpairs we keep when a vertex arrives.
We set a **2% relative Frobenius error tolerance** and choose the smallest rank
that passes a cumulative error test. The test includes earlier truncations.
It can require more pairs than a fresh SVD of the whole matrix.

- [Three slides](ILRED_Beamer.pdf) compare working rank, time and error.
- [Three lemmas](ILRED_Math.pdf) derive the rule, prove its bound and walk through a counterexample to local truncation.
- [Two-cell notebook](ILRED_cost.ipynb) reproduces the charts from archived measurements.
- [Summary CSV](data_summary.csv) includes timings with and without initialization.

## How to read the comparison

Each run adds 20 vertices, increasing the matrix order from 180 to 200.
Speedup equals the median time at fixed rank 100 divided by the median
adaptive time. Both include the final basis reconstruction. Neither includes
initialization, data generation or the separate error audit.

| Test | Mean adaptive rank | Fixed time (ms) | Adaptive time (ms) | Speedup | Fixed final error | Adaptive final error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| RBF | 46.0 | 35.0 | 15.2 | 2.30× | 0.007% | 1.76% |
| Digits | 71.4 | 36.3 | 25.8 | 1.41× | 0.90% | 1.77% |
| Exp | 83.6 | 35.1 | 32.0 | 1.10× | 0.25% | 1.72% |
| Deng | 175.1 | 43.7 | 139.9 | 0.31× | 12.61% | 1.72% |

The cumulative rule met the tolerance on all 400 updates, with a maximum
observed error of 1.983%. These are 20 streams of 20 dependent updates.
On RBF, including initialization reduced the speedup to 2.06×. On Deng,
the dense eigensolve followed by truncation was faster than adaptive
updating (98.2 vs 139.9 ms). A fixed rank calibrated on a separate stream
for each family ran faster in all four tests, excluding calibration time.
The calibrated rule has no per-update error guarantee on new inputs.

This is a Python experiment based on [Deng et al. (2024)](https://doi.org/10.1109/TSP.2024.3438676).
Their graph experiments request 100 output pairs and allow the working rank to grow.
Our fixed baseline keeps exactly 100 pairs after every update. The results compare
our Python variants. Times depend on the machine, working rank and frequency of explicit
basis reconstruction. Reconstruction error alone does not measure clustering accuracy.

## Run locally

Use Python 3.12 and run these commands from this directory. The figures
and PDFs are already included. The tests recompute both main trajectories.

~~~sh
python -m pip install -r requirements.txt
python -m unittest -v test_adaptive
python make_figures.py
~~~

Open the notebook from this directory to use the same local modules.
To time a new run without changing the archived results, use

~~~sh
python benchmark.py
python make_figures.py --runs data/new_runs.json.gz --out new_results
~~~

The new directory contains its own figures and summary. The LaTeX prose uses
the original hardware timings. To compile the supplied PDFs, run pdfLaTeX
twice for each of ILRED_Beamer.tex and ILRED_Math.tex.

## Experiment details

- RBF uses a Gaussian kernel with gamma 0.1 on four generated clusters in three dimensions. Digits uses the same kernel on scikit-learn handwritten digits with pixels divided by 16.
- Exp has a random orthogonal eigenbasis and eigenvalues exp(-0.06 j) for j from 0 to 199. Deng uses the symmetric positive semidefinite generator in Section V-A at a smaller size.
- We used seeds 0 through 4, five shuffled timing repetitions per stream after warmup and a single BLAS thread. We take the median over repeats, then the median over streams. Final errors are medians over streams. The mean rank uses all 100 insertions in each family. Ratios use unrounded times.
- The archived measurements used NumPy 2.3.5, OpenBLAS 0.3.30 and an Intel Xeon Platinum 8573C. The archive also contains tolerance sweeps and additional RBF sizes.
- In benchmark.py, pairs sorts signed eigenvalues by magnitude. small_step constructs the reduced problem. choose implements the local and cumulative tests. rotate applies the factorized update with a fallback for rectangular or ill-conditioned factors.
- The cumulative rule charges any discarded residual to its error bound. If no rank passes the test, the implementation raises ArithmeticError. To preserve feasibility, retain the exact incoming column and allow all available pairs.
- The CSV methods are fixed (rank 100), budget (cumulative), local (current model only), full (fresh dense solve followed by truncation), paper (threshold growth with 100 output pairs), and tuned (a fixed rank selected on seed 17 from 10, 20, ..., 180).
