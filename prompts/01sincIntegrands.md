Prompt of session 01 of gBoundB50EH2. It was written on 29 Nov 2026 by the audit session of gBoundB60, which also
wrote the plan (Section 00 of `gBoundB50EH2.pdf`).
------------------------------------------------------------------------------------------------------
You run on Andrzej's laptop mubasher in `~/gitProjects/gBoundB50EH2`. If `pwd` shows another folder, stop and say so.

Read, in this order:
1. `CLAUDE.md`: the rules. Your section goes in `report/01sincIntegrands.tex` and your next prompt under number 02;
   then claude.org, HANDOFF.md, commit and push.
2. Section 00 of `gBoundB50EH2.pdf` (`report/00plan.tex`): the plan, Eqs. (b50) and (ht), the two checks, and the
   division of work with gBoundB50EH.
3. `HANDOFF.md`.
4. `papers/2008.07550.pdf`: Figs. 1–3 and Eqs. (8)–(13). `papers/1611.04875.pdf`: Section III and Eq. (9).
5. The template, read only: `~/gitProjects/VolkovC50/B50/README.md` (all of it); then `gen.py`, `diagrams.py`,
   `sinc.c`, `wrap.h`, `b50.py` and `tests/check_integrands.c`. The method is in
   `~/gitProjects/VolkovC50/Note/efactor.tex`, section "Two loops: B50" (from line 308).
6. The magnetic vertex, read only: `~/gitProjects/gBoundB60/hard/calc/d4/gen.py` (the docstring, "Vertex M" from line
   69, and the code of `--vertex M`), and `~/gitProjects/gBoundB60/hard/HANDOFF.md`, lines 426–450 and 505–540.
7. The faster engines: `~/gitProjects/B60Volkov/B60/README.md` (sinc3, sincvec3).

**Goal:** the integrands of τ(z) for the 18 Euler–Heisenberg diagrams (9 up to Furry), tested point by point and
normalized to the τ of Section 00. Then the first Sinc values on helios, at z = 1 and at a few small z, where checks
1 and 2 must show up.

Rules:
- Decide what you can yourself (global instructions). When a step needs Andrzej, add one line to claude.org,
  `NEEDS ANDRZEJ: <question>; recommended: <your answer>`, and go on with whatever does not depend on it.
- Blind check: Mariusz Puchalski has his own value of b50(EH). Never look for it, ask for it or guess it. On eagle,
  his account, stay inside `~/ac/`.
- The templates are read only. Copy what you use into `gen/` and `tests/`, and record each source and its commit in
  `gen/README.md`.
- Never write in `~/gitProjects/gBoundB50EH` or in a gBoundB60 clone. Message gBoundB50EH's live session
  (`ListAgents`) when you need a series term or have a result that changes its work. Don't message gBoundB60's
  sessions before there is a result to deliver.
- Never contact anyone. Load `ac:form` before writing FORM and `ac:cite` before any citation.
- Anything longer than about 30 seconds runs on a cluster (`CLAUDE.md`, "Computing"). Check jobs sparingly.
- Label every statement: verified, summary, inference or estimate.

Actions, in order:

1. Copy the template's files into `gen/` and `tests/`, with the source commits:
   `git -C ~/gitProjects/VolkovC50 rev-parse --short HEAD`
   `git -C ~/gitProjects/gBoundB60 log -1 --format=%h -- hard/calc/d4/gen.py`

2. The diagrams, in `gen/diagrams.py`:
   - the line, p → p, with three vertices: the two photons from the loop and the Coulomb vertex of momentum −Q;
   - the closed loop, with four vertices: B (momentum q → 0), the Coulomb vertex of momentum +Q, and the two
     photons k and Q − k;
   - 18 diagrams: three positions of the Coulomb vertex on the line, times six cyclic orders on the loop. The order
     of the two photons on the line is fixed, since they are interchangeable.
   Generate all 18. Furry pairs must agree point by point; then nine are summed with weight 2. Name the diagrams in
   the template's style (letters for the photons, C for a Coulomb vertex), with one catalog line each.

3. `gen/gen.py` with the closed loop and B on it:
   - The loop: a trace with the factor −1 over its four massive lines, which join the Cheng–Wu set.
   - The magnetic vertex as in the hard series' `--vertex M`, but on the loop. q enters at B and leaves at the two
     Coulomb vertices, −q/2 each, so it runs through loop lines, both photons, and the tree lines next to a Coulomb
     vertex. The derivative d/dq^j at q = 0 (dual numbers) acts on every line that carries q.
   - The projector on the line is the hard series' (1/96)(1 + p̸)[gP(μM), gP(νM)], with gP(i) = γ^i − p^i p̸.
   - Feynman gauge for the two photons; static Coulomb vertices γ⁰ = p̸, as in the template.
   No Volkov subtraction should be needed (Section 00, Route). If `check_integrands` finds a Dexp = 0 coefficient in
   a single loop order, either combine the six loop orders of each line position before the sums, or subtract.
   Record which you chose.

4. Point-by-point tests in `tests/`:
   - double against __float128 at random points;
   - Furry pairs, and the relabeling k ↔ Q − k;
   - no Dexp = 0 coefficient, and decay along random rays (`check_integrands`).

5. The normalization. Find the factor between the code's output and the τ of Section 00. The template's τ2 is in
   units of (α/4π)²; Section 00 has T = 16λ⁴τ/Q⁴, with the factor from energy to g. The factor must make τ(0) = K0
   give b40(EH) = (16 − 19π²)/108. Write it in `gen/README.md` and in HANDOFF.md.

6. First Sinc runs on helios (`CLAUDE.md`, "Computing"; build with `-march=znver4`; strict pruning
   `-e 1e-14 -m 9`). Time a single point before you submit a table. If the sums are too slow, try sincvec3 before
   you coarsen the lattice.
   - z = 1 at lattice steps h = 1.5 and 1.0: the cost per point, and S(h) against S(2h).
   - z = 0.05, 0.1 and 0.2, at the step that suffices: τ − K0 against K1√z. Take K0 and K1 from gBoundB50EH's
     `results/` when they are there; otherwise from check 1 and Eq. (check2), with your normalization. At z = 0.05
     the K1 term is −14% of K0, and −7% with the published b51, so modest precision decides.
   - z = 20 and 100: how τ behaves at large z.

7. If time remains: `gen/b50eh.py`, the z integral of Eq. (ht), modelled on the template's `b50.py` with the extra
   K1√z subtraction, and the set of nodes for session 02's table.

At the end:
- `report/01sincIntegrands.tex`, beginning with
  `\session{01}{<date>}{01sincIntegrands.md}{<result in one line>}{<resume id>}`;
- `report/state.tex`;
- `sh build.sh`;
- the claude.org entry and HANDOFF.md;
- prompt 02 and `PROMPT.md`;
- commit and push.

Last reply: the next action first, then the start command of session 02 in one line, then in a few lines where the
project stands (achieved, remaining, about how many sessions), then any open NEEDS ANDRZEJ lines.
