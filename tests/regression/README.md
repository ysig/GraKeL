# Kernel regression tests

`pytest tests/regression/` runs the current GraKeL kernels against fixed output
matrices. It detects unintended behaviour changes; it does not install or run
historical GraKeL releases.

    data/graphs.json              fixed corpus
    data/specifications.json      graph split and nine kernel configurations
    expected/                     frozen train/test matrices and tolerances
    test_regression.py            the only test

The references were captured from GraKeL 0.1.10, except two that were
regenerated: `graphlet_sampling_k4.json` after graphlet counting was fixed in
0.1.12, and `nspd.json` after its distances and its hash were fixed in 0.2.1.
The new `nspd.json` was compared with the definition of the kernel, with an
exact test for isomorphism. The two for `NeighborhoodHash` were captured from
0.1.12 with `bits=20`: with so many bits, chance changes nothing on this corpus,
so the default of 0.2.1 has to give the same. All comparisons are exact to
`1e-9`. Update a frozen matrix only after intentionally reviewing a kernel
behaviour change.
