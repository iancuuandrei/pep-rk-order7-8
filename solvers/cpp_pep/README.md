# cpp_pep: C++20 / OpenMP / AVX-512 variable-projection solver for explicit PEP(s,p,q) Runge-Kutta methods

Everything runs inside WSL2 (`g++`, `-O3 -march=native -fopenmp -lquadmath`), all files stay on `D:`.
`referee/` and `arena/` are only read (Python imports them with `sys.dont_write_bytecode = True`).

## Build and check

```bash
cd /mnt/d/pep-rk-arena/solvers/cpp_pep
python3 gen_tables.py                 # referee/tables_order8.json -> tables_gen.hpp
bash build.sh S P Q [prog] [PX] [PI0] [PRM] [PREL]   # -> build/<prog>_S_P_Q[_xPXiPI0][_rPRM]
bash verify.sh                        # residual + Jacobian against arena/polisher.py on 8 targets (< 1e-12)
bash check_build.sh                   # compiles every program for a representative target
build/gatetest_8_4_7                  # acceptance test must reject NaN / Inf / perturbed points
```

## Programs

| file | purpose |
|---|---|
| `pep_eval.hpp` | generated-table evaluators: form H (free-tree energy rows), L (rows exactly linear in `b`), R (the referee's own rows, always used for acceptance); reverse-mode Jacobian; optional structure rows; `Param` with rank-one auxiliary block |
| `pep_solver.cpp` | multistart campaign: 8 tableaux in lock-step per thread, VarPro (Kaufman) + LM + geodesic acceleration, quadrature-node seeding, coefficient-penalty homotopy, `__float128` polish |
| `pep_module.hpp` | the two hidden relations that make the 10-stage order-8 double roots regular (see below) |
| `modpol.cpp`, `modwalk.cpp` | polish / walk on the relation-augmented system |
| `pep_manifold.cpp` | evolution strategy on a solution manifold (fitness, I_stab/s, coefficients, error constants, p -> p+1) |
| `rescue.cpp`, `homot.cpp` | quad continuation and Newton homotopy for near points |
| `finalexport.py` | re-measures every record with the locked referee and writes `results/raw/cpp_pep` |
| `certbest.py` | full `certify_candidate` gate on the best exported files |
| `certtable.py`, `makeindex.py`, `nearexport.py` | summary per target; integrity check and `index.tsv`; best near points of unsolved targets |
| `stabcheck.py` | compares the C++ stability routine with `compute_exact_stability` |

## Output

* `results/raw/cpp_pep/PEP_S_P_Q_cpp_<hash>.json`: selected solutions, one file each.
* `results/raw/cpp_pep/all_PEP_S_P_Q.jsonl`: every distinct solution (same fields, one per line). Exception: (6,2,7), (7,2,7) and (9,2,8)
  are capped at about 300 of 2,997 / 9,487 / 2,029 distinct ones; the rest is in `pool/` and `build/gpool/`.
  Order label, `I_stab_per_s`, `max_coeff`, leading errors and `fitness` are referee values.
* `results/raw/cpp_pep/referee_checks.jsonl`: result of the full certification gate for each tested file.
* `results/raw/cpp_pep/index.tsv`: every single-file path with its values and gate result; `relabelled.tsv`: 41 early files whose
  true order was higher than their label.
* `results/raw/cpp_pep/near_misses.jsonl`: best near points for targets without a solution. These are **not** methods of that order.
* `pool/`, `build/gpool/`, `build/man/`: raw solver output (labels there are the *search target*, not the true order).

## The 10-stage order-8 family

`PEP(10,4,8)` and `PEP(10,5,8)` solutions are **double roots** of the order conditions, which is why a plain
Newton / LM iteration only creeps towards them (|r| ~ 1e-9 ... 1e-15). Structure: C(2) and D(1) hold except at the first
stages, `b_2 = b_3 = 0`, and stages 2-3 enter later rows only through `a_ij = beta_i alpha_j`. The raw equations see two
conditions p, q only through p^2 = pq = q^2 = 0. With `r4 = (bC)A`, `r5 = (bC^2)A` they are equivalent to

```
sum_{k<=3} l_k bC^k + l4 r4 + l5 r5 + l6 r4 A                  = 0
sum_{k<=3} m_k bC^k + m4 r4 + m5 r5 + m6 r4 C + m7 b o (A c^2) = 0
```

Adding both (15 extra unknowns) makes the root regular; Newton then converges quadratically to ~1e-34. The family has
dimension 4 for p = 4 and 3 for p = 5. These relations were found numerically; they are not proved here. The accepted methods
do not depend on them: acceptance always uses the referee's rows only.

## Known pitfalls

* `std::max(m, NaN)` returns `m`: use `nmax` and `referee_gate`.
* The first stability routine sampled |R(iy)| on a grid and missed narrow excursions. `istab_from_d` now isolates the roots
  through the critical points and agrees with the referee. Old JSONL files in `pool/` still hold a few wrong values;
  `results/raw/cpp_pep` does not.
* Minimising the classical error on a manifold runs into order p+1. `finalexport.py` relabels such points.
