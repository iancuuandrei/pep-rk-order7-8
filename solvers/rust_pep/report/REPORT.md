# Generation 1 • Rust PEP

## Selected results

Each discovery row shows the cleanest method at the highest certified stability per stage, rounded to eight decimals for ties. Selection requires the requested orders, maximum coefficient at most 5 and a full pass of the locked referee. Where none passed, the row shows the lowest measured residual. A small residual alone does not establish a method.

| Target | Status | Mode | Max residual | Max coefficient | I/s | Tableau | Evidence |
|---|---|---|---:|---:|---:|---|---|
| PEP(5,2,6) | calibration | free | 2.27451651e-33 | 0.519532 | 0 | [blindcal_5_2_6_free_000005_hit.json](../../../results/raw/rust_pep/blindcal_5_2_6_free_000005_hit.json) | [cert_blindcal_5_2_6_free_000005_hit.json](../../../solvers/rust_pep/logs/cert_blindcal_5_2_6_free_000005_hit.json) |
| PEP(6,3,6) | calibration | free | 2.17268972e-33 | 0.725723 | 0.599086 | [test6blind_6_3_6_free_000003_hit.json](../../../results/raw/rust_pep/test6blind_6_3_6_free_000003_hit.json) | [cert_test6blind_6_3_6_free_000003_hit.json](../../../solvers/rust_pep/logs/cert_test6blind_6_3_6_free_000003_hit.json) |
| PEP(7,3,7) | near miss | free | 1.40909127e-09 | 19.468 | 0 | [long737_7_3_7_free_000013_hit.json](../../../results/raw/rust_pep/long737_7_3_7_free_000013_hit.json) |  |
| PEP(7,4,7) | near miss | free | 1.85596542e-09 | 24.0117 | 0 | [long747_7_4_7_free_000000_hit.json](../../../results/raw/rust_pep/long747_7_4_7_free_000000_hit.json) |  |
| PEP(8,3,7) | certified | free | 5.29630735e-33 | 1.18275 | 0.54 | [cont83_8_3_7_free_000000_hit.json](../../../results/raw/rust_pep/cont83_8_3_7_free_000000_hit.json) | [cert_cont83_8_3_7_free_000000_hit.json](../../../solvers/rust_pep/logs/cert_cont83_8_3_7_free_000000_hit.json) |
| PEP(8,4,7) | certified | c2d1 | 2.47680855e-32 | 4.92649 | 0.396 | [fine84_8_4_7_c2d1_000069_hit.json](../../../results/raw/rust_pep/fine84_8_4_7_c2d1_000069_hit.json) | [cert_fine84_8_4_7_c2d1_000069_hit.json](../../../solvers/rust_pep/logs/cert_fine84_8_4_7_c2d1_000069_hit.json) |
| PEP(9,4,7) | certified | c2d1 | 2.37890516e-33 | 0.759763 | 0.685 | [fine94_9_4_7_c2d1_000029_hit.json](../../../results/raw/rust_pep/fine94_9_4_7_c2d1_000029_hit.json) | [cert_fine94_9_4_7_c2d1_000029_hit.json](../../../solvers/rust_pep/logs/cert_fine94_9_4_7_c2d1_000029_hit.json) |
| PEP(9,4,8) | near miss | c2d1 | 5.45857459e-10 | 9.10881 | 0 | [final948_9_4_8_c2d1_000000_hit.json](../../../results/raw/rust_pep/final948_9_4_8_c2d1_000000_hit.json) |  |
| PEP(9,5,7) | certified | c2d1 | 2.79537238e-33 | 1.38582 | 0.52 | [cont95_9_5_7_c2d1_000081_hit.json](../../../results/raw/rust_pep/cont95_9_5_7_c2d1_000081_hit.json) | [cert_cont95_9_5_7_c2d1_000081_hit.json](../../../solvers/rust_pep/logs/cert_cont95_9_5_7_c2d1_000081_hit.json) |
| PEP(10,4,8) | certified | c2d1 | 1.35391122e-31 | 1.91292 | 0.243191 | [final104_10_4_8_c2d1_000000_hit.json](../../../results/raw/rust_pep/final104_10_4_8_c2d1_000000_hit.json) | [cert_final104_10_4_8_c2d1_000000_hit.json](../../../solvers/rust_pep/logs/cert_final104_10_4_8_c2d1_000000_hit.json) |
| PEP(10,5,8) | certified | c2d1 | 3.63464465e-31 | 1.71585 | 0 | [final105_10_5_8_c2d1_000009_hit.json](../../../results/raw/rust_pep/final105_10_5_8_c2d1_000009_hit.json) | [cert_final105_10_5_8_c2d1_000009_hit.json](../../../solvers/rust_pep/logs/cert_final105_10_5_8_c2d1_000009_hit.json) |
| PEP(11,4,8) | certified | c2d1 | 3.19374538e-31 | 0.542576 | 0.431111 | [sweep114_11_4_8_c2d1_000014_hit.json](../../../results/raw/rust_pep/sweep114_11_4_8_c2d1_000014_hit.json) | [cert_sweep114_11_4_8_c2d1_000014_hit.json](../../../solvers/rust_pep/logs/cert_sweep114_11_4_8_c2d1_000014_hit.json) |
| PEP(12,4,8) | certified | c2d1 | 2.54381509e-33 | 0.429883 | 0.36 | [cont124_12_4_8_c2d1_000000_hit.json](../../../results/raw/rust_pep/cont124_12_4_8_c2d1_000000_hit.json) | [cert_cont124_12_4_8_c2d1_000000_hit.json](../../../solvers/rust_pep/logs/cert_cont124_12_4_8_c2d1_000000_hit.json) |

## Measurements

The complete grid ran 2,376 starts across 11 targets and six modes on 16 Rayon workers in 110.206 seconds. It evaluated 5,012,552 binary64 residuals at 45,484/s, including 2,198,001 Jacobian evaluations at 19,945/s.

Across 35 discovery campaigns the solver processed 8,019 starts in 707.626 summed run seconds. The campaigns evaluated 23,111,135 binary64 residuals and 533,942 double-double residuals. The blended binary64 rate was 32,660/s, including 14,759 Jacobians/s. These are end-to-end solver rates including line searches, high-precision polishing and candidate writes. They exclude compilation, table loading and independent verification. Some other workloads ran concurrently.

The solver retained all 1,978 discovery runs below 1e-8 and a best near miss in each run group with no hit. 318 runs reached below 1e-25. Counts include revisited basins and repeated polishes. The archive has 2,093 files including calibration and 2,084 distinct serialized tableaux. Of the discovery files tested by the full referee, 66 passed and 32 passed the equations but failed empirical tests.

The max residual is the largest absolute classical or normalized PEP equation value in the ordered polisher specification. The 80-decimal recheck uses the stored strings. The separate structural column reports the requested simplifying identities. The referee also checks unnormalized annihilator rows, all lower orders and empirical ODE and BBM slopes. Tiny stability intervals for near misses can change drastically after polishing. The reference uses the first nonzero imaginary-axis coefficient above 1e-20.

Every serialized tableau was checked against the original polisher and stability polynomial. The maximum absolute differences from the stored Rust measurements were 1.542e-32 for residuals and 2.232e-14 for stability per stage. Independent equation checks use 80 decimal digits. The underlying Rust coefficient pairs carry about 31 decimal digits.

## Calibration and limits

Both published starting tableaux reached the requested residual threshold after double-double refinement. At 80 decimals the maximum equation residuals were 4.88163555e-33 for PEP(5,2,6) and 8.76201900e-33 for PEP(6,3,6). Both passed the algebraic and BBM checks, and both failed the separate empirical ODE gate. See the [five-stage calibration](../logs/cert_cal5_5_2_6_free_000000_hit.json) and [six-stage calibration](../logs/cert_cal6d_6_3_6_free_000000_hit.json). The selected calibration rows can also include independently found solutions.

The original float64 comparisons covered seven problem sizes through order 8. The worst absolute differences were 8.826e-15 for residuals and 1.191e-13 for Jacobian entries. Fourth-order centered differences of the search and auxiliary equations in all six modes agreed within 2.750e-13. The referee SHA-256 lock was verified before and after the checks.

The unresolved cases are numerical search results. They do not prove nonexistence or minimal stage counts. The empirical checks and high-precision residuals do not establish symbolic identities or publication priority.

## Files

- [Per-target selection](per_target.csv) and [all mode minima](per_mode.csv) include the saved paths, double-double values and independently evaluated residuals.
- [All candidate paths](all_candidates.csv) includes exact serialized duplicates and links each tested tableau to its referee output.
- [Full referee checks](certification.csv) includes failures.
- [Run totals and arguments](campaign.csv) and [aggregate measurements](totals.json) include the evaluation counts.
- [Evaluator comparison](../logs/validation.txt) and [Rust tests](../logs/test.txt) record Jacobian checks.

## Minimum residual by target and mode

This table ranks every saved tableau by its 80-decimal equation residual. The winner by residual can differ from a stable, fully tested choice above. The CSV retains 22 significant digits of each re-evaluated residual.

| Target | Mode | Starts | Below 1e-8 | Below 1e-25 | Max residual | Max structural residual | Max coefficient | I/s | File |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| PEP(5,2,6) | free | 33 | 17 | 14 | 2.27451651e-33 | 0.00000000e+00 | 0.519532 | 0 | [blindcal_5_2_6_free_000005_hit.json](../../../results/raw/rust_pep/blindcal_5_2_6_free_000005_hit.json) |
| PEP(6,3,6) | free | 584 | 60 | 9 | 2.17268972e-33 | 0.00000000e+00 | 0.725723 | 0.599086 | [test6blind_6_3_6_free_000003_hit.json](../../../results/raw/rust_pep/test6blind_6_3_6_free_000003_hit.json) |
| PEP(7,3,7) | c2 | 180 | 0 | 0 | 2.52211752e-08 | 2.54825465e-10 | 10.0331 | 0 | [g1q7_7_3_7_c2_000081_near.json](../../../results/raw/rust_pep/g1q7_7_3_7_c2_000081_near.json) |
| PEP(7,3,7) | c2d1 | 180 | 0 | 0 | 5.62751475e-08 | 5.64617386e-09 | 15.7027 | 0 | [g1q7_7_3_7_c2d1_000063_near.json](../../../results/raw/rust_pep/g1q7_7_3_7_c2d1_000063_near.json) |
| PEP(7,3,7) | c3d1 | 36 | 0 | 0 | 5.62591561e-06 | 1.20176924e-04 | 40 | 0.0832948 | [g1_7_3_7_c3d1_000034_near.json](../../../results/raw/rust_pep/g1_7_3_7_c3d1_000034_near.json) |
| PEP(7,3,7) | d1 | 36 | 0 | 0 | 5.34579697e-08 | 3.96608272e-10 | 2.90282 | 0.0229341 | [g1_7_3_7_d1_000028_near.json](../../../results/raw/rust_pep/g1_7_3_7_d1_000028_near.json) |
| PEP(7,3,7) | free | 319 | 29 | 0 | 1.40909127e-09 | 0.00000000e+00 | 19.468 | 0 | [long737_7_3_7_free_000013_hit.json](../../../results/raw/rust_pep/long737_7_3_7_free_000013_hit.json) |
| PEP(7,3,7) | sym | 36 | 0 | 0 | 3.33621904e-07 | 2.05457001e-08 | 41.375 | 0.304576 | [g1_7_3_7_sym_000015_near.json](../../../results/raw/rust_pep/g1_7_3_7_sym_000015_near.json) |
| PEP(7,4,7) | c2 | 180 | 0 | 0 | 2.41558007e-08 | 6.92421532e-10 | 9.39158 | 0.0236613 | [g1q7_7_4_7_c2_000060_near.json](../../../results/raw/rust_pep/g1q7_7_4_7_c2_000060_near.json) |
| PEP(7,4,7) | c2d1 | 180 | 0 | 0 | 5.69614920e-08 | 5.58018394e-09 | 15.6883 | 0 | [g1q7_7_4_7_c2d1_000084_near.json](../../../results/raw/rust_pep/g1q7_7_4_7_c2d1_000084_near.json) |
| PEP(7,4,7) | c3d1 | 36 | 0 | 0 | 6.82631113e-06 | 1.93222908e-04 | 40 | 0 | [g1_7_4_7_c3d1_000018_near.json](../../../results/raw/rust_pep/g1_7_4_7_c3d1_000018_near.json) |
| PEP(7,4,7) | d1 | 36 | 0 | 0 | 6.72470026e-08 | 1.58615777e-09 | 2.9041 | 0 | [g1_7_4_7_d1_000028_near.json](../../../results/raw/rust_pep/g1_7_4_7_d1_000028_near.json) |
| PEP(7,4,7) | free | 309 | 8 | 0 | 1.85596542e-09 | 0.00000000e+00 | 24.0117 | 0 | [long747_7_4_7_free_000000_hit.json](../../../results/raw/rust_pep/long747_7_4_7_free_000000_hit.json) |
| PEP(7,4,7) | sym | 36 | 0 | 0 | 4.22780512e-06 | 1.20967547e-07 | 40 | 0.0238516 | [g1_7_4_7_sym_000010_near.json](../../../results/raw/rust_pep/g1_7_4_7_sym_000010_near.json) |
| PEP(8,3,7) | c2 | 180 | 100 | 1 | 1.28384479e-32 | 6.74075481e-33 | 0.966014 | 0 | [g1_8_3_7_c2_000011_hit.json](../../../results/raw/rust_pep/g1_8_3_7_c2_000011_hit.json) |
| PEP(8,3,7) | c2d1 | 180 | 58 | 2 | 2.65221636e-33 | 9.24446373e-33 | 2.02979 | 0 | [g1q7_8_3_7_c2d1_000061_hit.json](../../../results/raw/rust_pep/g1q7_8_3_7_c2d1_000061_hit.json) |
| PEP(8,3,7) | c3d1 | 36 | 0 | 0 | 1.04519047e-06 | 1.93265212e-06 | 12.4057 | 0.0875435 | [g1_8_3_7_c3d1_000013_near.json](../../../results/raw/rust_pep/g1_8_3_7_c3d1_000013_near.json) |
| PEP(8,3,7) | d1 | 36 | 15 | 0 | 5.91735805e-09 | 9.15995671e-10 | 0.586194 | 0 | [g1_8_3_7_d1_000007_hit.json](../../../results/raw/rust_pep/g1_8_3_7_d1_000007_hit.json) |
| PEP(8,3,7) | free | 217 | 53 | 14 | 2.72037604e-33 | 0.00000000e+00 | 1.2848 | 0.546 | [fine83_8_3_7_free_000002_hit.json](../../../results/raw/rust_pep/fine83_8_3_7_free_000002_hit.json) |
| PEP(8,3,7) | sym | 36 | 9 | 0 | 4.44473899e-09 | 2.59917581e-10 | 10.0428 | 0 | [g1_8_3_7_sym_000013_hit.json](../../../results/raw/rust_pep/g1_8_3_7_sym_000013_hit.json) |
| PEP(8,4,7) | c2 | 180 | 82 | 0 | 1.48410200e-09 | 1.71999473e-10 | 0.712047 | 0 | [g1_8_4_7_c2_000023_hit.json](../../../results/raw/rust_pep/g1_8_4_7_c2_000023_hit.json) |
| PEP(8,4,7) | c2d1 | 430 | 61 | 15 | 1.37267900e-33 | 3.38963670e-32 | 2.60302 | 0.113161 | [q7shape_8_4_7_c2d1_000011_hit.json](../../../results/raw/rust_pep/q7shape_8_4_7_c2d1_000011_hit.json) |
| PEP(8,4,7) | c3d1 | 36 | 0 | 0 | 4.45859013e-07 | 3.33279502e-05 | 6.35248 | 0 | [g1_8_4_7_c3d1_000033_near.json](../../../results/raw/rust_pep/g1_8_4_7_c3d1_000033_near.json) |
| PEP(8,4,7) | d1 | 36 | 0 | 0 | 1.08622694e-08 | 1.10067326e-09 | 0.559602 | 0 | [g1_8_4_7_d1_000020_near.json](../../../results/raw/rust_pep/g1_8_4_7_d1_000020_near.json) |
| PEP(8,4,7) | free | 180 | 26 | 0 | 2.27488174e-10 | 0.00000000e+00 | 0.567461 | 0 | [g1q7_8_4_7_free_000116_hit.json](../../../results/raw/rust_pep/g1q7_8_4_7_free_000116_hit.json) |
| PEP(8,4,7) | sym | 36 | 0 | 0 | 1.98365693e-08 | 2.93340181e-11 | 1.98164 | 0.204812 | [g1_8_4_7_sym_000022_near.json](../../../results/raw/rust_pep/g1_8_4_7_sym_000022_near.json) |
| PEP(9,4,7) | c2 | 36 | 19 | 1 | 3.46927022e-33 | 7.70371978e-33 | 0.520818 | 0 | [g1_9_4_7_c2_000024_hit.json](../../../results/raw/rust_pep/g1_9_4_7_c2_000024_hit.json) |
| PEP(9,4,7) | c2d1 | 362 | 206 | 113 | 1.04922562e-33 | 6.46390238e-33 | 0.776721 | 0.61 | [cont94_9_4_7_c2d1_000073_hit.json](../../../results/raw/rust_pep/cont94_9_4_7_c2d1_000073_hit.json) |
| PEP(9,4,7) | c3d1 | 36 | 13 | 11 | 1.37120629e-33 | 1.38666956e-32 | 0.839631 | 0 | [g1_9_4_7_c3d1_000003_hit.json](../../../results/raw/rust_pep/g1_9_4_7_c3d1_000003_hit.json) |
| PEP(9,4,7) | d1 | 36 | 17 | 2 | 2.44502310e-33 | 2.67222780e-33 | 0.554855 | 0.18015 | [g1_9_4_7_d1_000034_hit.json](../../../results/raw/rust_pep/g1_9_4_7_d1_000034_hit.json) |
| PEP(9,4,7) | free | 36 | 13 | 0 | 1.04947728e-09 | 0.00000000e+00 | 0.983106 | 0 | [g1_9_4_7_free_000026_hit.json](../../../results/raw/rust_pep/g1_9_4_7_free_000026_hit.json) |
| PEP(9,4,7) | sym | 36 | 12 | 0 | 1.84597992e-10 | 5.42630344e-14 | 0.52808 | 0.00706409 | [g1_9_4_7_sym_000006_hit.json](../../../results/raw/rust_pep/g1_9_4_7_sym_000006_hit.json) |
| PEP(9,4,8) | c2 | 36 | 6 | 0 | 5.29446767e-09 | 2.01330679e-10 | 2.01257 | 0 | [g1_9_4_8_c2_000000_hit.json](../../../results/raw/rust_pep/g1_9_4_8_c2_000000_hit.json) |
| PEP(9,4,8) | c2d1 | 308 | 61 | 0 | 5.45857459e-10 | 1.26420978e-11 | 9.10881 | 0 | [final948_9_4_8_c2d1_000000_hit.json](../../../results/raw/rust_pep/final948_9_4_8_c2d1_000000_hit.json) |
| PEP(9,4,8) | c3d1 | 132 | 0 | 0 | 7.24038720e-07 | 3.55593387e-06 | 24.5485 | 0 | [g1q8_9_4_8_c3d1_000090_near.json](../../../results/raw/rust_pep/g1q8_9_4_8_c3d1_000090_near.json) |
| PEP(9,4,8) | d1 | 36 | 0 | 0 | 1.11830305e-08 | 1.54468277e-09 | 1.52211 | 0.0605755 | [g1_9_4_8_d1_000021_near.json](../../../results/raw/rust_pep/g1_9_4_8_d1_000021_near.json) |
| PEP(9,4,8) | free | 36 | 1 | 0 | 3.22505885e-09 | 0.00000000e+00 | 0.814601 | 0 | [g1_9_4_8_free_000000_hit.json](../../../results/raw/rust_pep/g1_9_4_8_free_000000_hit.json) |
| PEP(9,4,8) | sym | 36 | 0 | 0 | 6.27361049e-08 | 1.00620981e-10 | 3.89088 | 0.0156253 | [g1_9_4_8_sym_000017_near.json](../../../results/raw/rust_pep/g1_9_4_8_sym_000017_near.json) |
| PEP(9,5,7) | c2 | 36 | 8 | 0 | 9.40754403e-10 | 4.25408459e-11 | 0.88476 | 0.0114537 | [g1_9_5_7_c2_000002_hit.json](../../../results/raw/rust_pep/g1_9_5_7_c2_000002_hit.json) |
| PEP(9,5,7) | c2d1 | 262 | 138 | 68 | 1.18505367e-33 | 4.26112000e-33 | 1.5155 | 0.352413 | [cont95_9_5_7_c2d1_000068_hit.json](../../../results/raw/rust_pep/cont95_9_5_7_c2d1_000068_hit.json) |
| PEP(9,5,7) | c3d1 | 36 | 17 | 10 | 1.12092635e-33 | 2.77333912e-32 | 1.81409 | 0 | [g1_9_5_7_c3d1_000035_hit.json](../../../results/raw/rust_pep/g1_9_5_7_c3d1_000035_hit.json) |
| PEP(9,5,7) | d1 | 36 | 13 | 1 | 3.68011906e-33 | 1.57600901e-33 | 0.693787 | 0.197961 | [g1_9_5_7_d1_000031_hit.json](../../../results/raw/rust_pep/g1_9_5_7_d1_000031_hit.json) |
| PEP(9,5,7) | free | 36 | 5 | 1 | 5.63015329e-33 | 0.00000000e+00 | 0.952049 | 0.31285 | [g1_9_5_7_free_000034_hit.json](../../../results/raw/rust_pep/g1_9_5_7_free_000034_hit.json) |
| PEP(9,5,7) | sym | 36 | 0 | 0 | 4.95416870e-08 | 5.14771065e-09 | 5.92817 | 0.284804 | [g1_9_5_7_sym_000032_near.json](../../../results/raw/rust_pep/g1_9_5_7_sym_000032_near.json) |
| PEP(10,4,8) | c2 | 37 | 10 | 1 | 1.34960646e-31 | 1.84889275e-32 | 1.91292 | 0.243191 | [exact10_10_4_8_c2_000000_hit.json](../../../results/raw/rust_pep/exact10_10_4_8_c2_000000_hit.json) |
| PEP(10,4,8) | c2d1 | 841 | 305 | 5 | 1.14914640e-31 | 1.38666956e-32 | 1.63739 | 0 | [final104_10_4_8_c2d1_000002_hit.json](../../../results/raw/rust_pep/final104_10_4_8_c2d1_000002_hit.json) |
| PEP(10,4,8) | c3d1 | 316 | 0 | 0 | 1.31329946e-08 | 5.88508935e-10 | 3.66426 | 0.0700023 | [drop11_10_4_8_c3d1_000000_near.json](../../../results/raw/rust_pep/drop11_10_4_8_c3d1_000000_near.json) |
| PEP(10,4,8) | d1 | 37 | 13 | 1 | 1.35008639e-31 | 1.92592994e-33 | 1.91292 | 0.243191 | [exact10_10_4_8_d1_000000_hit.json](../../../results/raw/rust_pep/exact10_10_4_8_d1_000000_hit.json) |
| PEP(10,4,8) | free | 37 | 7 | 1 | 1.31883009e-31 | 0.00000000e+00 | 1.91292 | 0.243191 | [exact10_10_4_8_free_000000_hit.json](../../../results/raw/rust_pep/exact10_10_4_8_free_000000_hit.json) |
| PEP(10,4,8) | sym | 36 | 10 | 0 | 3.55626242e-09 | 1.88722208e-10 | 0.922612 | 0.0611552 | [g1_10_4_8_sym_000022_hit.json](../../../results/raw/rust_pep/g1_10_4_8_sym_000022_hit.json) |
| PEP(10,5,8) | c2 | 36 | 1 | 0 | 6.57227606e-09 | 6.10175883e-10 | 2.11969 | 0 | [g1_10_5_8_c2_000030_hit.json](../../../results/raw/rust_pep/g1_10_5_8_c2_000030_hit.json) |
| PEP(10,5,8) | c2d1 | 456 | 145 | 2 | 3.10436738e-31 | 1.23259516e-32 | 1.30803 | 0 | [final105_10_5_8_c2d1_000004_hit.json](../../../results/raw/rust_pep/final105_10_5_8_c2d1_000004_hit.json) |
| PEP(10,5,8) | c3d1 | 316 | 0 | 0 | 1.15665969e-08 | 8.65728177e-10 | 2.41339 | 0.0674512 | [drop11_10_5_8_c3d1_000014_near.json](../../../results/raw/rust_pep/drop11_10_5_8_c3d1_000014_near.json) |
| PEP(10,5,8) | d1 | 36 | 3 | 0 | 4.18207641e-09 | 2.33857881e-11 | 1.70805 | 0 | [g1_10_5_8_d1_000016_hit.json](../../../results/raw/rust_pep/g1_10_5_8_d1_000016_hit.json) |
| PEP(10,5,8) | free | 36 | 0 | 0 | 1.15523511e-08 | 0.00000000e+00 | 0.964173 | 0.0344538 | [g1_10_5_8_free_000004_near.json](../../../results/raw/rust_pep/g1_10_5_8_free_000004_near.json) |
| PEP(10,5,8) | sym | 36 | 0 | 0 | 1.50654769e-08 | 5.62946823e-10 | 2.56863 | 0.017233 | [g1_10_5_8_sym_000008_near.json](../../../results/raw/rust_pep/g1_10_5_8_sym_000008_near.json) |
| PEP(11,4,8) | c2 | 36 | 11 | 0 | 1.11838769e-09 | 5.26990925e-10 | 0.318021 | 0.0689505 | [g1_11_4_8_c2_000020_hit.json](../../../results/raw/rust_pep/g1_11_4_8_c2_000020_hit.json) |
| PEP(11,4,8) | c2d1 | 438 | 305 | 35 | 1.04549587e-31 | 9.24446373e-33 | 0.725078 | 0.359879 | [sweep114_11_4_8_c2d1_000003_hit.json](../../../results/raw/rust_pep/sweep114_11_4_8_c2d1_000003_hit.json) |
| PEP(11,4,8) | c3d1 | 274 | 44 | 27 | 1.05120961e-33 | 5.39260384e-33 | 0.605649 | 0.281132 | [q8shape_11_4_8_c3d1_000064_hit.json](../../../results/raw/rust_pep/q8shape_11_4_8_c3d1_000064_hit.json) |
| PEP(11,4,8) | d1 | 36 | 16 | 0 | 1.35372179e-10 | 8.82341531e-11 | 0.335482 | 0 | [g1_11_4_8_d1_000000_hit.json](../../../results/raw/rust_pep/g1_11_4_8_d1_000000_hit.json) |
| PEP(11,4,8) | free | 36 | 2 | 0 | 5.89084328e-09 | 0.00000000e+00 | 0.842715 | 0.0234321 | [g1_11_4_8_free_000035_hit.json](../../../results/raw/rust_pep/g1_11_4_8_free_000035_hit.json) |
| PEP(11,4,8) | sym | 36 | 13 | 0 | 5.40063404e-10 | 6.17724197e-13 | 0.385566 | 0.0215229 | [g1_11_4_8_sym_000000_hit.json](../../../results/raw/rust_pep/g1_11_4_8_sym_000000_hit.json) |
| PEP(12,4,8) | c2 | 36 | 22 | 0 | 1.82646841e-10 | 1.35819463e-11 | 0.329837 | 0.122658 | [g1_12_4_8_c2_000028_hit.json](../../../results/raw/rust_pep/g1_12_4_8_c2_000028_hit.json) |
| PEP(12,4,8) | c2d1 | 48 | 30 | 5 | 2.02501359e-33 | 7.70371978e-33 | 0.459243 | 0.38 | [cont124_12_4_8_c2d1_000001_hit.json](../../../results/raw/rust_pep/cont124_12_4_8_c2d1_000001_hit.json) |
| PEP(12,4,8) | c3d1 | 36 | 12 | 2 | 5.01614045e-33 | 1.23259516e-32 | 0.472513 | 0.334077 | [g1_12_4_8_c3d1_000021_hit.json](../../../results/raw/rust_pep/g1_12_4_8_c3d1_000021_hit.json) |
| PEP(12,4,8) | d1 | 36 | 24 | 0 | 8.98474502e-11 | 6.81574466e-12 | 0.285749 | 0 | [g1_12_4_8_d1_000032_hit.json](../../../results/raw/rust_pep/g1_12_4_8_d1_000032_hit.json) |
| PEP(12,4,8) | free | 36 | 12 | 0 | 8.19089346e-10 | 0.00000000e+00 | 0.235784 | 0.0698794 | [g1_12_4_8_free_000008_hit.json](../../../results/raw/rust_pep/g1_12_4_8_free_000008_hit.json) |
| PEP(12,4,8) | sym | 36 | 23 | 0 | 3.63649246e-10 | 6.90028485e-14 | 0.264102 | 0.438556 | [g1_12_4_8_sym_000020_hit.json](../../../results/raw/rust_pep/g1_12_4_8_sym_000020_hit.json) |
