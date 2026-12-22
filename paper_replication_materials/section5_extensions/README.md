# Section 5: Model extensions

Section 5.1 states that papillon with a minimum segment length returns the same segmentation as Optimal
Partitioning (OP) with the same constraint, on about 20,000 random Gaussian and Poisson configurations.
`minseglen_vs_op.R` runs that check.

**Run from this folder** (`paper_replication_materials/section5_extensions`). It needs the R package
`papillon` only (see `../README.md`).

```sh
Rscript minseglen_vs_op.R          # 20,000 configurations, about 15 seconds
Rscript minseglen_vs_op.R 100000   # more
```

Each configuration draws the loss (Gaussian or Poisson), n between 10 and 300, 1 to 10 true segments,
a minimum length between 1 and 20, and a penalty k log(n) with k ~ U(0.1, 10). It runs OP, PELT and
papillon, all with the minimum length, and checks that they return the same changepoints and the same
optimal cost, and that every segment is long enough. Expected output:

```
20000 configurations (10086 Gaussian, 9914 Poisson); the constraint binds in 4461 of them
papillon = OP (changepoints and cost): 20000 of 20000
PELT     = OP (changepoints and cost): 20000 of 20000
every segment of papillon has >= min_l points: 20000 of 20000
All checks passed.
```

The two other extensions of Section 5, the change in mean with exponential decay (5.2) and the CAPA
model (5.3), are checked in the applications that use them: Section 6.2 (`../section6_2_calcium`)
and Section 6.3 (`../section6_3_kepler`).
