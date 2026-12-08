# Disproof of the L1 Total Influence Conjecture Inf^(1)[f] ≤ deg(f) via Subcube-Packing Lifting and Nonlinear Composition

Explicit bounded multilinear polynomials on the Boolean cube exceed the conjectured L1 total-influence bound in every degree at least two.

**Manuscript** [Read the paper (PDF)](paper/paper.pdf)  
**Status** Public preprint · **Version** v2 · 2026-12-08

## Problem and prior work

[Filmus, Hatami, Keller, and Lifshitz](https://arxiv.org/abs/1404.3396) studied L1 total influence for bounded low-degree polynomials. The constant-one bound, listed in the [Simons Institute open problems collection](https://simons.berkeley.edu/sites/default/files/openprobsmerged.pdf), asks whether the sum of the expected absolute coordinate derivatives is at most the degree.

## Main result

1. Two degree-2 examples in five and six variables have L1 total influences 25/12 and 9/4.
2. A subcube-packing construction yields a homogeneous degree-d polynomial in 2d + 2 variables with L1 total influence d + 1/4 for every d ≥ 2.
3. Nonlinear composition produces a degree-4 example in 36 variables with L1 total influence 18873/4096 and an asymptotic lower-bound slope of at least 18873/16384.

**Scope** These counterexamples disprove the constant-one bound. They do not rule out a bound of the form C d or disprove the Aaronson–Ambainis conjecture.

## Reproduce

From the repository root, run the standalone verifier. It uses Python's standard library and exact rational arithmetic, with no third-party dependencies. The archived [JSON certificate](artifacts/l1_influence_disproof_certificate.json) records the finite checks.

```bash
python3 code/verify_l1_influence_disproof.py
```

The verifier checks the two degree-2 examples, the subcube-packing examples for degrees 2–4, and the degree-4 composition. A successful run prints `ALL EXACT RATIONAL ASSERTIONS PASSED (0 FAILURES)` and writes `l1_influence_disproof_certificate.json` in the working directory. Use `--out` to write it elsewhere.

## Records and versions

- [Zenodo preprint v2, DOI: 10.5281/zenodo.24967047](https://doi.org/10.5281/zenodo.24967047) · Preferred paper record. The repository PDF matches the deposited file.

## Citation

See [CITATION.cff](CITATION.cff) for citation metadata.

## License

See [LICENSES.md](LICENSES.md) for the manuscript, verification code, and certificate licenses.
