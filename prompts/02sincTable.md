Prompt of session 02 of gBoundB50EH2. It was written on 29 Nov 2026 by session 01.
------------------------------------------------------------------------------------------------------
You run on Andrzej's laptop mubasher in `~/gitProjects/gBoundB50EH2`. If `pwd` shows another folder, stop and say so.

Read, in this order:
1. `CLAUDE.md`: the rules. Your section goes in `report/02sincTable.tex` and your next prompt under number 03; then
   claude.org, HANDOFF.md, commit and push.
2. Sections 00 and 01 of `gBoundB50EH2.pdf` (`report/00plan.tex`, `report/01sincIntegrands.tex`):
   - the plan, with Eqs. (b50) and (ht);
   - what session 01 found. The magnetic momentum must leave through the loop's own Coulomb vertex (route A,
     al = 0), and the Sinc values agree with gBoundB50EH's exact small-z series position by position.
3. `HANDOFF.md`, section 7.
4. `gen/b50eh.py` (its docstring), `calc/smallz.py`, `runs/s01_pts.sbatch`.
5. gBoundB50EH's `results/` (read only): `series_small_z.res` (exact, per line position, through z^3; the next term
   is O(z^(7/2))) and, when its session 03 has written it, `series_large_z.res`. That session will tell this
   project's live session when the large-z series is ready.

**Goal:** b50(EH), from Eq. (ht), with an error budget, to 1e-3 or better (session 01 expects about 1e-5). Sources:
the Sinc table of τ on the nodes t = ln z = n/2, joined to gBoundB50EH's series at both ends.

Rules:
- Decide what you can yourself (global instructions). When a step needs Andrzej, add one line to claude.org,
  `NEEDS ANDRZEJ: <question>; recommended: <your answer>`, and go on with whatever does not depend on it.
- Blind check: Mariusz Puchalski has his own value of b50(EH). Never look for it, ask for it or guess it. On eagle,
  his account, stay inside `~/ac/`. Andrzej compares the two numbers once ours is in the report.
- Never write in `~/gitProjects/gBoundB50EH` or in a gBoundB60 clone. Message gBoundB50EH's live session
  (`ListAgents`) for series terms, or with a result that changes its work. Message gBoundB60's L session only to
  deliver the result.
- Never contact anyone. Load `ac:cite` before any citation and `ac:form` before writing FORM.
- Anything longer than about 30 seconds runs on a cluster (`CLAUDE.md`, "Computing"). Check jobs sparingly.
- Label every statement: verified, summary, inference or estimate.

Actions, in order:

1. Collect the table. Session 01 submitted it to helios on 29 Nov 2026 at 21:54 CET (HANDOFF.md, section 7):
   - jobs 27062762–27062769;
   - nodes n = −10..14 (t = −5..7), without n = 0, whose values are already in `results/s01/`;
   - the CAB functions at h = 0.5 and 0.75, the ACB functions at h = 0.75 and 1.0.
   Check the queue and the outputs in one ssh call. Then copy them:
   `rsync -a plganczarnecki@helios.cyfronet.pl:/net/scratch/hscra/plgrid/plganczarnecki/gBoundB50EH2/results/ ~/gitProjects/gBoundB50EH2/results/s01/`.
   If a job failed or ran out of time, resubmit its missing nodes with `runs/s01_pts.sbatch` (the commands are in
   `scratch/table_submit.sh` if it survives, else in HANDOFF.md).
2. Check the table:
   - the nodes t ≤ −3 against the series, per position: `python3 calc/smallz.py results/s01/s01v_al0_*.out`. The
     differences must stay at the size of the series' next term, z^(7/2), or of the lattice error. Session 01 found
     the middle position about 2e-7 below the series at z ≤ 0.02 (its error at h = 0.75). Decide whether the
     series or the table serves t between −5 and −3, whichever errs less;
   - smoothness in t (second differences);
   - the lattice error of every node (`b50eh.py` prints it).
3. Eq. (ht):
   `cd ~/gitProjects/gBoundB50EH2/gen && python3 b50eh.py ~/gitProjects/gBoundB50EH/results/series_small_z.res none -5 7 0.5 ../results/s01/s01v_al0_*.out`
   (`--test` must print ok first). The error budget:
   - lattice: the printed bound;
   - trapezoid: step 1 against 0.5, printed;
   - small-z join: ta = −4 and −3 instead of −5;
   - large-z tail: tb = 6 instead of 7, and the tail c z^-2 against c z^-2 (ln z / ln z_b)², since the leading power
     carries ln² z (gBoundB50EH);
   - series truncation: the next term, about 0.05 z^(7/2) in the middle position and −0.022 z^(7/2) in each outer
     one (session 01's residuals), at ta;
   - if `series_large_z.res` has come, the large-z join with it.
4. Write b50(EH) with its error in the report. Deliver it to gBoundB60's L session (`ListAgents`; the target is
   Eq. (rest) and the outlook of `paper/b63.tex`), or write `results/TO_gBoundB60.md` if no L session is live, and
   say which in the last reply. Tell gBoundB50EH's live session too.
5. If time remains: a second lattice (all functions one step finer at about five nodes spread over t), to confirm
   the error bound.

At the end:
- `report/02sincTable.tex`, beginning with `\session{02}{<date>}{02sincTable.md}{<result in one line>}{<resume id>}`;
- `report/state.tex`;
- `cd ~/gitProjects/gBoundB50EH2 && sh build.sh`;
- the claude.org entry and HANDOFF.md;
- prompt 03 and `PROMPT.md`;
- commit and push.

Last reply: the next action first, then the start command of session 03 in one line, then in a few lines where the
project stands (achieved, remaining, about how many sessions), then any open NEEDS ANDRZEJ lines.
