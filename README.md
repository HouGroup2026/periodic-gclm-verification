# Computer-assisted verification for periodic gCLM dynamics

Verification code and exact proof data accompanying

**The Periodic Generalized Constantin–Lax–Majda Equation II: Global Regularity and Singularity Formation**  
Thomas Y. Hou, Xiang Qin, and Peicong Song.

The package supports the scalar verification in Appendices A and B of the
paper: the construction and quantitative coercivity estimate for one selected
critical profile with parameter `a` in `(0.689, 0.690)`. The existence,
regularity, spectral, and nonlinear arguments are given in the paper.
The computation does not assert stability of every continuation profile or
prescribe the critical parameter in advance.

Version **v1.0.0** is the verification package referenced in the manuscript.

## Requirements

Use Python 3.10 or later with IEEE 754 binary64 floats and the standard
library's correctly rounded Decimal operations. No third-party packages or
network access are required to run the verification.

## Reproduce the verification

Download the version referenced in the paper or clone this repository and
check out `v1.0.0`. Run the following commands from the repository root.

Check the recorded finite certificate:

```sh
python3 reproduce.py --check-only
```

Recompute all continuum enclosures from the exact rational reference and
check the resulting report:

```sh
python3 reproduce.py --output-dir /tmp/gclm-scalar-reproduced
```

The output directory must be absent or empty. The full command first checks
the frozen data, copies the certificate into that directory, recomputes all
continuum bounds, and checks the newly generated report with exact rational
arithmetic. The supplied files remain unchanged. Progress is written to
`continuum.log` in the output directory. A successful reproduction with
identical mathematical fields ends with:

```text
All recorded mathematical fields match exactly: True
PASS: regenerated continuum bounds and exact-rational assembly.
```

## Contents

| Path | Purpose |
| --- | --- |
| `reproduce.py` | Recorded-certificate check and full independent reproduction |
| `critical_scalar/reference.json` | 97 exact rational reference coefficients |
| `critical_scalar/verify.py` | Polynomial and continuum interval verification |
| `critical_scalar/interval.py` | Outward scalar interval arithmetic |
| `critical_scalar/scalar.json` | Recorded continuum verification report |
| `critical_scalar/check.py` | Exact-rational assembly of the analytic inequalities |
| `critical_scalar/nonlinear.json` | Readable summary of the exact-rational checks |
| `critical_scalar/manifest.json` | Integrity metadata for the supplied proof files |
| `critical_scalar/README.md` | Certificate documentation and arithmetic details |

The rational reference and interval bounds are part of the computer-assisted
proof. The manifest checks file integrity; the mathematical enclosures are
produced by `verify.py`, not by hashing. Profile discovery, collocation, and
sampled plots are not premises of the verification. This package does not
replace the analytic arguments in the paper and is not a proof-assistant
formalization. See [the certificate documentation](critical_scalar/README.md)
for further details.
