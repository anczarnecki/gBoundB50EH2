Not needed (29 Nov 2026, later): Andrzej gave Mariusz's value, −0.770(1), it agrees, and session 02 recorded the
comparison (Section 02, "The blind comparison") and closed the project. A session started with this prompt replies in
one line that the project is finished and stops.

Prompt of session 03 of gBoundB50EH2. It was written on 29 Nov 2026 by session 02.
------------------------------------------------------------------------------------------------------
You run on Andrzej's laptop mubasher in `~/gitProjects/gBoundB50EH2`. If `pwd` shows another folder, stop and say so.

Run this session only when Andrzej gives Mariusz Puchalski's value of b50(EH), or asks for a text for gBoundB60's
`paper/b63.tex`. Otherwise reply in one line that the project is finished (Section 02 of `gBoundB50EH2.pdf`) and stop.

Read, in this order:
1. `CLAUDE.md`: the rules. Your section goes in `report/03comparison.tex` and your next prompt, if any, under 04; then
   claude.org, HANDOFF.md, commit and push.
2. Sections 00 and 02 of `gBoundB50EH2.pdf` (`report/00plan.tex`, `report/02sincTable.tex`): Eqs. (target), (b50) and
   (ht), and the result, b50(EH) = −0.769918(2), with L = ln (Zα)⁻² and b51 = 56π/135.
3. `HANDOFF.md`, section 8, and `results/b50EH.md`.

**Goal:** the comparison of our b50(EH) with Mariusz's value, written in the report.
- If the two agree within the errors, say so in the report and in `results/b50EH.md`, tell gBoundB60's L session
  (`ListAgents`; the session in `~/gitProjects/gBoundB60low`) and gBoundB50EH's live session, and close the project.
- If they differ, find the cause, in this order:
  1. conventions: the logarithm (a logarithm ln (Zα)⁻² + a moves the constant by −a b51), b51 (56π/135; the
     published 28π/135 lacks a factor 2), the normalization of Δg ((α/π)², 1S), and which diagrams are included
     (the magnetic-loop class of arXiv:1711.00190 is not; Fig. 1 of arXiv:2008.07550 is);
  2. the split by line position: the two outer positions give +0.193 (with the constants of Eq. (b50)), the middle
     one −0.963 (`calc/budget.py`); ask Andrzej whether Mariusz has a split;
  3. the route of the magnetic momentum (Section 01): the symmetric route B changes τ by 1/9 at z = 1 in each outer
     position, and would change b50(EH);
  4. Eq. (b50) itself: the soft part with the 1S density and the cut at Q = m (Section 00 of gBoundB50EH.pdf).
  Never look for Mariusz's value elsewhere; only Andrzej supplies it.

Rules:
- Decide what you can yourself (global instructions). When a step needs Andrzej, add one line to claude.org,
  `NEEDS ANDRZEJ: <question>; recommended: <your answer>`, and go on with whatever does not depend on it.
- On eagle, Mariusz's account, stay inside `~/ac/`. Never contact anyone; drafts to Mariusz are text only, in Polish.
- Never write in `~/gitProjects/gBoundB50EH` or in a gBoundB60 clone.
- Anything longer than about 30 seconds runs on a cluster (`CLAUDE.md`, "Computing").
- Label every statement: verified, summary, inference or estimate.

At the end:
- `report/03comparison.tex`, beginning with `\session{03}{<date>}{03comparison.md}{<result in one line>}{<resume id>}`;
- `report/state.tex`;
- `cd ~/gitProjects/gBoundB50EH2 && sh build.sh`;
- the claude.org entry and HANDOFF.md;
- a prompt 04 and `PROMPT.md` only if work remains;
- commit and push.

Last reply: the next action first, then where the project stands in a few lines, then any open NEEDS ANDRZEJ lines.
