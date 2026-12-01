# Two competing paths in 600 dimensions

**Question:** Can a method find both competing connections between known endpoints when the reactive directions are distributed across many observed coordinates? Do not give the solver a route-specific seed for a blind discovery comparison.

The model has a two-dimensional nonlinear reactive core and 598 stable transverse modes. A dense orthogonal change of coordinates hides the reaction directions in the observed basis. This is an analytically tractable 600-coordinate test, not evidence of generic high-dimensional performance and not the published nonconservative RKHS benchmark.

From the repository root:

```sh
python3 challenges/rotated-600d/check_reference.py
```

This tests the supplied parameters, round-trip coordinate transform, stationary energies, Hessian indices and analytic gradient. It does **not** search for a path. The prior native OPTIM validation used two distinct route-specific seeds, and both links were independently checked for saddle index and downhill connectivity. No native executable or source is bundled.

| Known saddle | Barrier above either minimum (kcal/mol) | Hessian index |
| --- | ---: | ---: |
| Lower route | 1.941528 | 1 |
| Upper route | 3.512742 | 1 |
| Centre | 10.000000 | 2 |

Coordinates are dimensionless. Start the solver from the two minima and declare exactly what it can see. Hold out the route-specific seeds and the latent-coordinate answer for a discovery test. Compare equally counted energy and gradient calls across independent seeds. Validate each candidate by Hessian index and downhill connection to the opposite endpoints, not by low energy alone. Runs given both routes are seeded refinement tests, not blind discovery.

[Precomputed and verified seeded OPTIM paths](reference/seeded_optim_paths.png). Keep this answer and the analytic stationary-point code outside the solver's working context if comparing blind discovery.
