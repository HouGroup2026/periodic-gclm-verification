# Computer-assisted verification for periodic gCLM dynamics

Verification code and exact proof data accompanying

**The Periodic Generalized Constantin–Lax–Majda Equation II: Global Regularity and Singularity Formation**  
Thomas Y. Hou, Xiang Qin, and Peicong Song.

## Overview

This repository contains the scalar computations used in Appendices A and B
of the paper. Starting from one exact rational reference profile, the
verification encloses the residuals, coercivity gaps, and scalar quantities
needed by the analytic construction of a critical whole-line profile.
Together with the Newton and form-perturbation arguments in Appendix A,
these bounds give a profile with a selected parameter
`a_c in (689/1000, 690/1000)` and fixed-parameter coercivity constant
`1/20` in the reference weight.

The computation concerns this one profile and its selected parameter.
The existence, regularity, spectral, and periodic blowup arguments are
proved in the paper. Profile discovery, collocation, and sampled plots are
not premises of the verification.

Start with the commands below. The
[certificate documentation](critical_scalar/README.md) gives further
details on the arithmetic and direct use of the individual scripts.

## Requirements and setup

| Requirement | Details |
| --- | --- |
| Python | Python 3.10 or later; the verification has been run with CPython 3.12.14 on Linux |
| Arithmetic | IEEE 754 binary64 floating-point operations and the standard library's correctly rounded `Decimal` operations |
| Dependencies | Python standard library only; no third-party packages |
| Network | Needed to obtain the repository; not needed for verification |
| Output | A new or empty directory for a full recomputation |

Use ordinary Python execution with assertions enabled: do not pass `-O`
or `-OO`, and leave `PYTHONOPTIMIZE` unset. The verifier uses assertions
to check exact polynomial identities.

Clone the repository and enter its root directory:

```sh
git clone https://github.com/HouGroup2026/periodic-gclm-verification.git
cd periodic-gclm-verification
python3 --version
```

Alternatively, download the repository with **Code → Download ZIP**,
extract it, and open a terminal in the directory containing `reproduce.py`.

## Running the verification

### 1. Check the recorded certificate

```sh
python3 reproduce.py --check-only
```

This checks the integrity of the supplied proof files and uses the
recorded interval bounds to verify the numerical hypotheses of the
analytic arguments. Every final comparison is made with exact rational
arithmetic. A successful run prints a JSON summary containing

```text
"status": "PASS: exact critical profile and fixed-parameter coercivity"
```

This command does not recompute the continuum bounds. Use the next command
to regenerate them from the rational reference.

### 2. Recompute the continuum bounds and check the result

```sh
python3 reproduce.py --output-dir reproduced
```

The output directory must be absent or empty. To run the verification again,
choose another output directory. The command proceeds as follows:

1. Check the recorded certificate and copy the supplied files into the output directory.
2. Recompute all continuum enclosures from `reference.json`, using
   4096 angle cells, 96 dyadic polynomial charts, and 180-digit directed
   `Decimal` arithmetic for chart construction.
3. Check the regenerated report with `check.py`, using exact rational
   arithmetic for the final inequalities.
4. Compare the regenerated report with the recorded report, excluding only
   the location of the reference file.

Progress is written to `reproduced/continuum.log`. The regenerated
`scalar.json` contains the continuum bounds, and `nonlinear.json`
summarizes the subsequent rational checks. The supplied files remain
unchanged.

For a successful reproduction that also matches the recorded report,
check that **both** of the following lines appear:

```text
All recorded mathematical fields match exactly: True
PASS: regenerated continuum bounds and exact-rational assembly.
```

A `False` comparison means the reports differ, even if the final inequalities
pass. The comparison includes source-provenance fields; consequently, even
a comment-only edit to a verified source file requires consistent
provenance metadata. The last `PASS` line reports the successful verification
of the regenerated bounds, not the result of the equality comparison.

## Repository contents

| Path | Role |
| --- | --- |
| [reproduce.py](reproduce.py) | Runs the recorded check or the full recomputation and report comparison |
| [critical_scalar/reference.json](critical_scalar/reference.json) | Exact reference: 97 rational coefficients, spatial scale, and tail order |
| [critical_scalar/verify.py](critical_scalar/verify.py) | Forms exact polynomial identities and computes the continuum interval enclosures |
| [critical_scalar/interval.py](critical_scalar/interval.py) | Implements outward scalar interval arithmetic |
| [critical_scalar/scalar.json](critical_scalar/scalar.json) | Records the exact polynomials, interval bounds, and source provenance |
| [critical_scalar/check.py](critical_scalar/check.py) | Checks file integrity and assembles the analytic inequalities with exact rational arithmetic |
| [critical_scalar/nonlinear.json](critical_scalar/nonlinear.json) | Readable summary of the final checks; generated by `check.py --report` |
| [critical_scalar/manifest.json](critical_scalar/manifest.json) | Integrity metadata for the files checked by `check.py` |
| [critical_scalar/README.md](critical_scalar/README.md) | Further certificate documentation and direct-script commands |

The root-level `README.md` and `reproduce.py` provide the entry point;
the proof data and individual verification scripts are in `critical_scalar/`.

## Relation to the paper

| Paper component | Computation and files |
| --- | --- |
| Appendix A.1: the finite scalar certificate | `reference.json` specifies the reference; `reference_Q` and `certify_charts` in `verify.py` form its exact polynomials and enclose the scalar quantities |
| Reference coercivity and residual estimates | `scalar.json` records the Gram matrix, interval inertia calculation, residual norms, and separate augmented and fixed-parameter coercivity bounds |
| Appendix A.3: the scalar Newton construction | `check.py` checks the explicit scalar hypotheses, inverse bound, and Newton radius inequalities using the analytic constants proved in the paper |
| Appendix A.4: coercivity of the exact profile | `check.py` bounds the form perturbation and verifies that the resulting fixed-parameter coercivity gap exceeds `1/20` |
| Appendix B: finite data, arithmetic, and reproduction | `interval.py`, the chart construction in `verify.py`, and `reproduce.py` implement the documented arithmetic and reproduction procedure |

### Arithmetic and coverage

The reference is defined by
`z = (1 + x^2/25)^(-1)` and
`f0 = z^5 [1 - 20(1-z) + (1-z)^2 Q(z)]`.
The coefficients of `Q` are stored as exact rational numbers in ascending
powers of `z`. Internally, the verifier works with polynomials in
`u = 1-z = sin(theta)^2`, where `x = 5 tan(theta)`.

The verification has three arithmetic stages:

- **Exact identities.** Rational polynomial arithmetic constructs the
  reference, Hilbert transforms, potential, moments, and residuals,
  including cancellations needed at the endpoints.
- **Continuum enclosures.** Directed `Decimal` arithmetic constructs local
  polynomial charts. Outward binary64 interval operations then bound
  entire angle cells. Omitted polynomial coefficients are included in
  explicit remainder bounds. The first and last cells cover the origin
  and the full infinite spatial tail.
- **Final inequalities.** `check.py` interprets stored floating-point
  endpoints as their exact binary rational values and checks the Newton
  and form-perturbation inequalities using `Fraction` arithmetic.

The rational reference and the interval enclosures are part of the
computer-assisted proof. File hashes check consistency of the files;
they do not establish the mathematical enclosures. The analytic lemmas
remain part of the argument in the paper, and this repository is not a
proof-assistant formalization.

## Interpreting failures

- **Nonempty output directory:** choose a fresh directory for
  `--output-dir`.
- **Manifest or provenance mismatch:** use a consistent copy of the
  repository. Do not bypass the checks or combine files from different
  revisions.
- **Unresolved interval, denominator, damping, or inertia check:** the run
  has not established the required bound. Inspect `continuum.log`;
  a sampled numerical value is not a substitute for a successful enclosure.
- **Report comparison is `False`:** the regenerated report is not identical
  to the recorded report. Inspect the differing fields before claiming
  exact reproduction.

## Citation

Please cite the accompanying paper when using these verification files:

> Thomas Y. Hou, Xiang Qin, and Peicong Song,
> *The Periodic Generalized Constantin–Lax–Majda Equation II:
> Global Regularity and Singularity Formation*.

The repository provides the computer-assisted verification code and exact
data for that manuscript.
