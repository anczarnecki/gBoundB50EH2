Not needed (29 Nov 2026, later): session 03 added the figure itself (gBoundB60 commits 82dd3ba and 387ecc8) and
pointed PROMPT.md back to "closed". A session started with this prompt replies in one line that the project is
finished and stops.

Prompt of session 04 of gBoundB50EH2. Session 03 wrote it on 29 Nov 2026 as a resume point, in case it was
interrupted before finishing (Andrzej had warned that Claude usage might run out).
------------------------------------------------------------------------------------------------------
You run on Andrzej's laptop in `~/gitProjects/gBoundB50EH2`. If `pwd` shows another folder, stop and say so.

First check whether session 03 finished: `git -C ~/gitProjects/gBoundB60low pull -q --rebase; git -C
~/gitProjects/gBoundB60low log -5 --format='%h %s' -- paper/`. If a commit adds Fig. 1 (the diagrams), reply in one
line that the work is done, point PROMPT.md back to "closed", commit and push, and stop.

Task (Andrzej, 29 Nov 2026, after session 03 put b51 = 56π/135 and b50(EH) into gBoundB60's `paper/b63.tex`):
"keep both clauses; add representative diagrams as figure(s)". "Keep both clauses" is done (gBoundB60 commit after
3b8a391: the CHECK line of Sec. VI became a note of his answer). Remains: the figure.

1. One figure, four panels, in the style of Andrzej's own papers (Fig. 1 of arXiv:1711.00190 and of
   arXiv:2008.07550, both in `papers/` here): thin solid line = electron, thick double line = nucleus, wavy lines =
   photons (the Coulomb ones too), circled cross = coupling of the external magnetic field.
   - (a)-(c): the two-loop self-energy (loop after loop, overlapping, nested), with the circled cross on the electron
     line between or inside the loops and Coulomb photons from the electron line to the nucleus.
   - (d): the light-by-light diagram of Sec. VI: two photons from the electron line to an electron loop, one photon
     from the loop to the nucleus, the circled cross (B) on the loop or at the end of a photon from the loop.
2. Draw it with TikZ (decorations.pathmorphing; tikz-feynman is installed but not needed) in a standalone file
   `~/gitProjects/gBoundB60low/paper/diagrams.tex`, built by pdflatex into `diagrams.pdf`, and include it with
   `\includegraphics` in `b63.tex`, placed near the introduction. Cite it there: "two-loop self-energy
   [Fig. 1(a)-(c)]". In Sec. VI, replace "[Fig.~1 of Ref.~\cite{Czarnecki:2020kzi}]" with "[Fig.~1(d)]". Caption
   in the paper's style, with the notation. Add the build of `diagrams.tex` to `paper/build.sh` (before b63) and
   `diagrams.pdf` to its commit step; note the figure in the header comment of `b63.tex`.
3. Build: `cd ~/gitProjects/gBoundB60low && sh paper/build.sh`. Render the page with the figure (`pdftoppm -r 90`)
   and look at it; fix the layout until it is clean.
4. In gBoundB60low commit only the files of this work (`paper/b63.tex`, `paper/diagrams.tex`, `paper/diagrams.pdf`,
   `paper/b63.pdf`, `paper/b63supp.pdf`, `paper/build.sh`), then `git pull --rebase` and `git push`. Tell the live
   sessions of gBoundB60's L line (ListAgents) in one message.
5. Here: a short `report/04diagrams.tex` (the `\session` line with an empty prompt argument is not needed: name
   `04diagrams.md`), `report/state.tex`, `claude.org`, `HANDOFF.md`; point `PROMPT.md` back to "closed"; `sh build.sh`;
   commit and push.

The paper is to go to the arXiv soon: keep everything as simple as possible.
