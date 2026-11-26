# Scalar critical-profile certificate

This certificate supplies the scalar bounds used in Appendix A to construct
**one** smooth critical whole-line profile with its selected parameter a in
(0.689,0.690), and to prove fixed-parameter PDE coercivity in the rational
reference weight with constant 1/20. The analytic periodic transfer theorem
then gives smooth periodic blowup. The verification concerns this one
profile and its selected parameter; it does not assert stability of every
continuation profile or prescribe a in advance.

## What is computed

- One exactly normalized rational reference, with 97 rational coefficients.
- One-dimensional scalar integrals and polynomial inequalities on the entire
  compact angle interval, including the origin and infinite tail.
- A 4 by 4 finite-rank energy check, two residual norms, and scalar multipliers.
- Exact rational substitution into the analytic Newton and form-perturbation
  inequalities in Appendix A of the dynamics paper.

There is **no discretized integral-operator derivative matrix** and no
external certificate dependency. This remains a
computer-assisted proof; the coefficient list and interval arithmetic
are part of the evidence. Profile discovery, collocation, and sampled
plots are not used as verification.

## Reproduce

From the repository root, check the recorded proof assembly:

    python3 critical_scalar/check.py

Recompute all scalar continuum enclosures from the exact reference:

    python3 critical_scalar/verify.py --reference critical_scalar/reference.json --method charts --panels 4096 --charts 96 --precision 180 --output /tmp/critical-scalar-recomputed.json

The verifier also retains a demonstration mode for a simpler rational
reference; the command above explicitly selects the certified degree 96
reference. Recomputation needs only the Python standard library. The stored numerical
fields are deterministic for the documented binary64 arithmetic. The reference
file path can change provenance metadata without changing any
mathematical result. Do not overwrite the frozen files during ordinary
reproduction, since their hashes are checked by `manifest.json`.

## Files and arithmetic

`reference.json` defines f0 exactly through z=(1+x^2/25)^(-1) and
f0=z^5[1-20(1-z)+(1-z)^2 Q(z)]. It contains no sampled diagnostics.
`verify.py` computes exact rational polynomial identities, transforms them
to dyadic local Taylor charts with directed 180-digit Decimal arithmetic,
and encloses every scalar angle cell with outward binary64 operations.
Omitted Taylor coefficients are bounded by their absolute sum on the whole
chart. All discarded remainders are included. `interval.py` implements the
outward scalar arithmetic and encloses pi using Machin's identity with
alternating rational remainders. The sine enclosures in `verify.py` use
alternating Taylor series. Logarithm/exponential scalar evaluations in
`interval.py` use Decimal's correctly rounded operations with outward
neighboring values.

`scalar.json` contains the complete scalar report. `check.py` uses exact
rational arithmetic for every final inequality and checks all provenance
hashes. Its Gaussian/Hessian/image constants are analytic bounds proved
in Appendix A of the paper; the checker verifies their explicit hypotheses,
not an unproved convergence criterion. `nonlinear.json` is a readable
summary produced by `check.py --report`; it is not a new premise.

For the complete recomputation, including comparison of the
recorded and regenerated mathematical fields, use `python3 reproduce.py`
from the repository root as described in the main README. The recorded
report retains its original reference-path metadata; this does not affect
the mathematical checks.
