# gen/: the integrands of τ(z) and the Sinc engine (gBoundB50EH2)

## Sources (read-only templates, copied 29 Nov 2026)

| here | source | commit |
|---|---|---|
| `B50/gen.py`, `B50/diagrams.py`, `B50/sinc.c`, `B50/wrap.h`, `B50/b50.py`, `../tests/B50/check_integrands.c` | `~/gitProjects/VolkovC50/B50/` | 37bfaa1 (HEAD) |
| `B60/sinc3.c`, `B60/wrap.h`, `B60/sincvec3.cc`, `B60/vec.h`, `B60/wrapv.h`, `B60/vecify.py` | `~/gitProjects/B60Volkov/B60/` | 42d2714 (HEAD; the files last changed in d9abdc2) |
| `d4/gen.py` | `~/gitProjects/gBoundB60/hard/calc/d4/gen.py`, the committed version (`git show HEAD:`) | HEAD 55c4ca8; the file last changed in d69eb21 |

The copies under `B50/`, `B60/` and `d4/` are unmodified references.  Working copies:

- `sinc3.c`, `sincvec3.cc`: B60's, with `name_of` giving the catalog names of `diagrams.py` (`Cab|MCab` → `CAB.MCAB`);
  nothing else changed.
- `wrap.h`, `vec.h`, `wrapv.h`, `vecify.py`: B60's, unchanged.

## New

- `diagrams.py`: the 18 diagrams (3 positions of the line's Coulomb vertex × 6 loop orders; 9 up to Furry), their
  lines, momenta, Furry partners and mirror partners (the line read backwards, photons relabeled; 5 up to Furry and
  mirror).  `python3 diagrams.py -v` prints the catalog.
- `b50eh.py`: the z integral of Eq. (ht) and b50(EH) from a Sinc table and the two series (`python3 b50eh.py --test`
  checks its trapezoid sum against quadrature on a model).  A Sinc output does not name its header, so `file_set`
  takes it from the file name (`_al0_` or `_al0m_`, as `runs/s01_pts.sbatch` writes it) and checks every row's
  diagram index against `integrands_<set>.json`; rows of al0m are divided by their mirror factor, so both headers
  give values per diagram.
- `gen.py`: the Schwinger-parametric integrands as C (FORM 5.0.2 for the traces; about 2 s per diagram on the
  laptop).  The docstring states the conventions and the formula.  Options:
  - `--al A`: the share of the magnetic momentum q that leaves through the line's Coulomb vertex (default 1/2);
  - `--routing b`: the other photon carries the loop momentum (a test);
  - `--all`: all 18 diagrams, MULT 1 (tests); default: the 9 Furry representatives, MULT 2;
  - `--sum`: one function per line position, the sum of its loop orders at the same point (al = 1/2);
  - `--diag W1,W2`: chosen diagrams.

## Headers

| header | command (in `gen/`) | use |
|---|---|---|
| `integrands_al0.h` | `python3 gen.py --al 0 --out integrands_al0.h` | route A: 9 representatives, each convergent |
| `integrands_al0m.h` | `python3 gen.py --al 0 --mirror --out integrands_al0m.h` | route A, 5 functions (Furry and mirror) |
| `integrands_al12sum.h` | `python3 gen.py --sum --out integrands_al12sum.h` | route B: 3 sums over the loop orders, al = 1/2 (wrong; kept for the record) |
| `integrands_all.h` | `python3 gen.py --all` | tests: 18 diagrams, al = 1/2 |
| `integrands_all_rb.h` | `python3 gen.py --all --routing b --out integrands_all_rb.h` | tests: routing b |
| `integrands_all_al0.h` | `python3 gen.py --all --al 0 --out integrands_all_al0.h` | tests: 18 diagrams, al = 0 |

## Normalization

The functions return τ_d = −F_d/2 (`TAUNORM` in `gen.py`), where F_d is the projected amplitude in units of
(α/4π)² with the template's conventions.  With it, τ = Σ_d τ_d is the τ of Section 00 of `gBoundB50EH2.pdf`, in the
units where τ(0) = K0 = b40(EH) = (16 − 19π²)/108 (inference: derived in session 01 from the Feynman rules, the
uniform field and the projector; checks 1 and 2 test it numerically, `report/01sincIntegrands.tex`).

## The loop's logarithmic divergence and the route of q (prompt 01, action 3)

No term has Dexp = 0: Dexp = N − 4 − J ≥ 1 for every diagram (asserted by `gen.py`).  The light-by-light loop's
logarithmic ultraviolet divergence shows instead as a ray that does not decay: all four loop parameters → 0
(`tests/check_integrands.c`, part 4).

- Route B, al = 1/2 (the prompt's choice, as the hard series of gBoundB60): every single loop order has the
  divergence, and the six loop orders of a line position cancel it point by point (part 5).  But the finite sum is
  wrong.  At z = 1 the outer line position differs from route A by exactly 1/9 (to 1e-9), and as z → 0 route B grows
  without bound instead of approaching K0/2 (`report/01sincIntegrands.tex`).  Reading (inference): in four dimensions
  the six orders of the light-by-light loop leave a finite constant tensor, which is not gauge invariant (dimensional
  regularization gives none).  At al = 1/2, q runs through the photons and the line, so the derivative acting there
  multiplies that constant.
- Route A, al = 0 (production): q enters at the magnetic vertex and leaves at the loop's Coulomb vertex, so it runs
  only through loop lines.  Every order converges by itself (all rays decay).  A constant tensor has no q-derivative,
  so the artefact drops out, and the derivative of each order equals its value in dimensional regularization.  The
  derivative of the Coulomb potentials, which al = 0 omits, multiplies the amplitude with the magnetic vertex at
  zero momentum.  In a gauge-invariant regularization that amplitude vanishes after the sum over the six loop orders
  (Ward identity: the sum over insertions is a total derivative in the loop momentum).

Production headers: `integrands_al0.h` (9 representatives) and `integrands_al0m.h` (`python3 gen.py --al 0 --mirror
--out integrands_al0m.h`: the 5 representatives under Furry and mirror; τ = the sum of their 5 S values).  With
`integrands_al0.h` (binary `bin/sincvec_al0` on helios, used for all of session 01's values and the table), the five
independent functions are the diagram indices 0, 1, 2, 3, 5, and τ = 2 (S0 + S1 + S2) + 2 S3 + S5.

Verified (session 01): at small z, τ from route A agrees position by position with gBoundB50EH's exact series through
z^3, to 2e-8 in the outer positions and 4e-7 in the middle one (`python3 calc/smallz.py results/s01/s01v_al0_*.out`);
this confirms route A and the normalization.
