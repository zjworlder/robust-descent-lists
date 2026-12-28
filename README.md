# Ordered coverage inversion benchmarks

Version 1.0 accompanies *Critical Growth and Uniform Budget Inversion in Ordered Coverage Optimization*.

Download [ordered-coverage-data-v1.zip](ordered-coverage-data-v1.zip) for the input parameters, threshold brackets, certificates and timing records. Extract the archive and verify its contents with SHA256SUMS.txt. Files use the paths of the numerical supplement (Online Resource 2). The software and instructions for running the experiments are in that supplement.

## Data dictionary

- work/contact records growth, threshold enclosures, phase bounds and crossover profiles. n is the number of gaps. A list has n + 1 actions.
- work/measured compares search strategies, fractional orders and trial decisions. The new column in convex.csv is the convex certificate, while the guard in decisions.csv is its unsigned predecessor.
- work/repeated contains the repeated-search measurements, a cost breakdown and independent witnesses. reference/seed_checks.csv records starting-point checks.
- triple.csv uses lower and upper slack indices in units of 1e-18 for three competing powers. The coefficients are rational. A profile label groups the fixed or varying coefficients.
- sharp/certified.csv records conditional decisions. Y and N denote sufficient and insufficient slack. A question mark means deferred. One basis point is 0.01 percent. Margins and D are outward integers in units of 1e-12.
- sharp/residual.csv uses units of 1e-9 for interval columns marked 1e9. The sign convention is budget minus the passage integral minus the endpoint phase.
- sharp/contrasts.csv compares two budgets at fixed coefficients. Its last column is an asymptotic prediction. The mixed profile omits the pure-power exterior adjustment.
- sharp/quadratic.csv contains exact slack brackets and bounds for the scaled relative shortfall. Divide the last four columns by 1e10.
- sharp/times.csv and sharp/roots.csv give four paired runs each. Durations are in nanoseconds. Slack indices in roots.csv use units of 1e-22. Elapsed times depend on the host.
- Three identical input copies under sharp/ preserve the relative paths expected by the verification routines. The archive contains 27 data files with 24 distinct contents.

All cases are mathematical benchmarks. No physical measurements or participant data are included.

Archive SHA-256  `e4f6d7df3fef9c246178e26f54b47e045551b3beea1764e2c8f91e4e01d3016a`
