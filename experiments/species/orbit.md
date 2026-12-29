# Spring layout for a full species network

`orbit.cpp` fits one training graph and writes the protein coordinates in input index order. The caller supplies training-only PPI and GO data, chooses the weight and seed, and converts coordinates to ranks. No evaluation pairs enter the solver.

## Run

From the repository root, build with a C++17 compiler. The example uses a 10% GO weight, seed 7 and 80 iterations.

```sh
c++ -std=c++17 -O3 -march=native -fno-math-errno experiments/species/orbit.cpp -o orbit
./orbit train.txt go.txt 10 7 80 > coordinates.txt
./orbit train.txt go.txt 10 7 80 exact > exact-coordinates.txt
```

Use one space-separated integer record per line. All vertex indices start at zero.

* The PPI file starts with the number of proteins and the number of undirected edges. Every subsequent row contains a pair of distinct protein indices. List each edge once.
* The GO file starts with the number of terms and the number of direct protein–term links. For each term in index order, give a parent count followed by that many parent indices. A root has a single zero on its line. The graph must be acyclic. The remaining rows contain one protein index and one term index each. Group annotations by protein and preserve parent and term traversal order for comparisons.
* A weight of `0` skips the GO file. A positive weight and a PPI header of `N 0` give an annotation-only fit on N proteins. Both fits keep protein repulsion.
* Output contains one row of three floating-point coordinates per protein. Raw coordinate distances within a fit induce the same ranking as distances divided by that fit's protein diameter. Rescaling matters when combining multiple layouts.

## Geometry and weights

The initialization follows [model.cjs](../../src/layout/model.cjs). The same 32-bit linear congruential generator draws protein coordinates and initial GO angles. Recursive visits insert reachable terms after their parents. The longest parent path determines a term's level. Adjacent swaps reduce crossings with the preceding level. The term's position in its row sets its orbit radius. Height stays fixed and each step projects the term onto its circle.

Every fit includes every training spring at every step. The PPI spring coefficient is 0.09 with rest length 0.19. The GO coefficient is 0.067 times the selected percentage divided by 100, with rest length 0.23. At 10%, this gives 0.0067. The distance floor, maximum step, damping and projection follow [solver.cpp](../../src/layout/solver.cpp). The number of iterations is explicit. A shorter run than the original 600 iterations can change the ranking.

## Two repulsion modes

`exact` evaluates all within-group pairs in double precision, with separate protein and GO groups. It uses the standard logarithm. The repulsive coefficient for a group of size N is 0.00054 divided by the square root of N. The work per step is quadratic in the larger group size.

The default mode approximates only the repulsion pair selection, and uses single-precision arithmetic throughout the force updates. Each step independently shuffles proteins and GO terms onto two circular lists. A vertex pairs with its next 12 neighbors, and each pair applies equal and opposite forces. With the preceding neighbors included, each vertex interacts with 24 distinct vertices. We scale these forces by (N − 1) / 24, the reciprocal inclusion probability under uniform shuffling. Groups of up to 25 vertices use all pairs. Separate seeded random streams keep the protein samples the same when GO changes. The default work per step is linear in the number of vertices and springs.

For positive squared distances, the fast spring logarithm uses exponent reduction followed by the odd series for twice the inverse hyperbolic tangent through degree seven. This reduces the cost of evaluating every spring. Neither force sampling nor rounding guarantees an unchanged trajectory. The movement cap, projection and later iterations are nonlinear. A seed fixes the samples, while floating-point results can vary by compiler and processor.

## Checks on the reconstruction

On the 140-protein 2026 yeast panel, I preserved the array order in the original input, initialized with seed 7, and compared with `model.cjs` plus `solver.cpp`. At a 10% GO weight, the largest absolute coordinate difference for `exact` was below 6.1 × 10⁻¹⁵ at 80 steps and 3 × 10⁻¹³ at 600. At 100% and 80 steps, the maximum rose to 4.53 × 10⁻⁵, with pairwise distance correlation above 0.99999999.

The following Pearson correlations compare the default and exact modes over all 9,730 protein-pair distances for that single initialization. They measure approximation sensitivity. They do not measure the ability to predict new interactions.

| GO weight | 80 steps | 600 steps |
| --- | ---: | ---: |
| 0% | 0.976 | — |
| 10% | 0.913 | 0.832 |
| 100% | 0.870 | — |

A synthetic timing check with 20,000 proteins, 20,000 GO terms, 700,000 PPI edges and 300,000 annotations took about 0.70 seconds for 80 default steps at 10% on one Apple silicon CPU core with Apple Clang 21. This included input and coordinate output. Runtime depends on layer widths, graph density and system load.
