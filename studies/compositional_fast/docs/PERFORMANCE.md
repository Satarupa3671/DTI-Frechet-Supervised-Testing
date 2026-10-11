# Runtime diagnosis and benchmark scope — 9 October 2026

The six supplied logs concern the v1 sensitivity package, job 44914740, with
40 workers, 1000 repetitions per cell, and the full numerical reference budgets.

| Object | Recorded start | Recorded finish / stop | Saved paired tasks |
|---|---|---|---:|
| Wasserstein | 6 October, 03:29 EDT | 6 October, 06:06 EDT; completed | 110000 / 110000 |
| Log-Cholesky SPD | 6 October, 06:06 EDT | 6 October, 07:01 EDT; completed | 110000 / 110000 |
| Compositions | 6 October, 07:01 EDT | 9 October, 03:01 EDT; 68-hour time limit | 91800 / 110000 |

The standard-error logs contain normal progress messages; their extension
`.err` does not mean every line is an error. The compositional log ends with an
explicit SLURM time-limit cancellation. No out-of-memory or statistical-task
failure is recorded in these logs. Checkpoint contents and file integrity cannot
be verified from the logs alone.

The spherical radial fit estimates a separate training target in each group on
a deterministic grid. The unchanged sizes are:

| Evaluation m per group | Independent training N per group | Target grid points |
|---:|---:|---:|
| 50 | 523 | 80 |
| 100 | 1585 | 174 |
| 200 | 4805 | 378 |
| 300 | 9192 | 595 |
| 400 | 14565 | 821 |

At each grid point, the signed-weight optimizer checks multiple initializations
and repeatedly evaluates intrinsic losses and logarithmic-map directions. This
cost grows with both N and the number of grid points; replacing 40 workers with
more threads inside each worker does not remove it and can oversubscribe CPUs.
The v2 native implementation accelerates those numerical loops without reducing
the independent training sizes or target grid. Persistent workers and per-task
checkpointing address scheduling overhead and recoverability separately.

The 200-repetition default is exactly one fifth of v1's task count. It changes
Monte Carlo precision, not the test statistic. Null and alternative cells,
including difficult or unfavorable comparisons, are retained. The complete
Wasserstein and SPD v1 results need not be replaced by smaller new studies.

Local comparator microbenchmarks (median of repeated calls, 999 permutations)
gave approximately 1.20–1.44-fold acceleration for same-score CvM and
1.15–1.22-fold for dbRDA at m=50 and 400. Exact equality checks include every
permuted reference statistic, not only a matching final decision. These small
gains are secondary to spherical optimization.

Same-input, full-grid, one-group spherical training benchmarks gave:

| m | N | Grid points | Original R seconds | Native C seconds | Ratio |
|---:|---:|---:|---:|---:|---:|
| 50 | 523 | 80 | 3.853 | 0.491 | 7.85 |
| 100 | 1585 | 174 | 16.961 | 3.373 | 5.03 |

Maximum Euclidean differences between fitted sphere points were below 8e-9.
An m=400 microbenchmark using only 47 of the required 821 grid points measured
28.37 versus 12.63 seconds (2.25-fold); this is not a full-grid or end-to-end
measurement. It illustrates that the acceleration factor depends on N.

Numerical-equivalence and end-to-end verification are recorded in
`VERIFICATION.md`. Hardware, R/compiler versions, task mix, filesystem, and
cluster contention affect elapsed time. No full new production run has been
completed locally and no universal runtime or power ordering is promised.
