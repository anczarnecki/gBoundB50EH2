# gBoundB50EH2: rules for every session (Andrzej, 29 Nov 2026)

The project computes the constant b50(EH) of the Euler–Heisenberg contribution to the bound-electron g factor at
order α²(Zα)⁵. These are the light-by-light diagrams with the magnetic field on the electron loop and two photons to
the bound electron. The hard part τ(z), with z = Q²/m², is computed at fixed Coulomb momentum by Sinc sums over
Schwinger parameters, as VolkovC50 computed B50, and then integrated over ln z. The sister project gBoundB50EH
supplies the series of τ at small and large z and the two checks done exactly. The plan is Section 00 of
`gBoundB50EH2.pdf` (`report/00plan.tex`).

Andrzej, 29 Nov 2026: "Mariusz has told me that he already has the constant. It took him only a few hours or less.
Maybe we should avoid Kira and just integrate with Sinc, like in B60Volkov?", then "ok, so I made another repo
https://github.com/anczarnecki/gBoundB50EH2; you make a new directory gBoundB50EH2 and a new prompt". For
gBoundB50EH he had asked: "Let all sessions of that project summarize their results there". This project does the
same in its own report.

1. **Report.** Every session summarizes its work in `gBoundB50EH2.pdf`, built from `gBoundB50EH2.tex` and `report/`.
   - It writes its section in its own file `report/NN<descriptive-name>.tex`, named like its prompt. The file begins
     with `\session{NN}{<date>}{NN<descriptive-name>.md}{<result in one line>}{<resume id>}`, which puts its row into
     the table of sessions and its command into "Resuming a session". Then comes
     `\section{Session NN, <date>: <title>}`: results in at most two pages, each number with what it means and a
     label; points for Andrzej; connections with his other projects; files.
   - It rewrites the box "Where the project stands", `report/state.tex`: goal, done, next, what remains and about how
     many sessions that takes.
   - Build: `cd ~/gitProjects/gBoundB50EH2 && sh build.sh` (0 overfull boxes, 0 undefined references). After a clean
     build the script removes LaTeX's intermediate files; after a failed one it keeps them and names the log.
   - Citations: load the `ac:cite` skill first. Without Dropbox (mubasher) search the mirror `~/gitProjects/bib/ac.bib`
     and copy a record found there into `report/bib/ac.bib` as it stands. A record missing from the mirror goes into
     `report/bib/ac.bib`, in the form of the entries there, and into `claude.org` under "for ac.bib". On a laptop with
     Dropbox `sh build.sh` rewrites `report/bib/` from ac.bib and says so: add the logged records to ac.bib first.
   - The resume id is the name, without .jsonl, of the newest file of
     `ls -t ~/.claude/projects/*gBoundB50EH2/*.jsonl | head -1`.
2. **Prompts.** Session NN executes `prompts/NN<descriptive-name>.md`. Before it ends it writes the next session's
   prompt under the next number and points `PROMPT.md` to it (the daily scan resumes every project with "read and
   follow PROMPT.md"). Then it commits and pushes both. The start command names the prompt, in one line:
   `cd ~/gitProjects/gBoundB50EH2 && claude --dangerously-skip-permissions --model opus --effort max "read and follow prompts/NN<name>.md"`.
3. **Log and commit.** It writes its dated entry in `claude.org`; NEEDS ANDRZEJ and ANSWERED lines live there, and
   the open ones are repeated in the session's last reply. It updates `HANDOFF.md` with what was verified or
   corrected and where to resume. Then it commits its own files on `main` and pushes them:
   - `git pull --rebase` at the start and before every commit;
   - `git add <files>`, never `git add -A`;
   - `git push` after every commit, never a force-push.
   The remote is the private repository `git@github.com:anczarnecki/gBoundB50EH2.git` (Andrzej, 29 Nov 2026).

## Mariusz's value: a blind check

Mariusz Puchalski has his own value of b50(EH) (Andrzej, 29 Nov 2026). This project's number is an independent check
of it. Never look for his value, ask for it or guess it. On eagle, which is his account, read and write nothing
outside `~/ac/`. Andrzej compares the two numbers once ours is in the report.

## Where things are

- `gen/`: the generator (`gen.py`, `diagrams.py`) and the Sinc engines, copied from the templates below and
  extended. `gen/README.md` names each source file and its commit.
- `runs/`: cluster job scripts, one per Sinc table.
- `tests/`: point-by-point checks of the integrands, with their outputs.
- `calc/`: Python; each script prints its checks. `calc/plan_numbers.py` prints the plan's numbers.
- `results/`: Sinc tables, the z integral, and the numbers other projects use.
- `notes/`: derivations in LaTeX, built by `sh build.sh`.
- `papers/`: arXiv texts (.pdf and .txt) of the papers cited.
- `scratch/`: git-ignored scratch space. Never use /tmp. `build/` is removed after every clean build.
- Labels for every statement:
  - verified: read in a paper of `papers/`, or computed by a script or program here;
  - summary: from an abstract or another project's notes;
  - inference;
  - estimate.

## Templates and other projects: read only

- `~/gitProjects/VolkovC50/B50` (commit 37bfaa1 on 29 Nov 2026): the template. It computed the on-shell two-loop
  electron factor τ2(z) between two static Coulomb vertices by Sinc sums, and B50 from it (its `README.md`).
- `~/gitProjects/B60Volkov/B60` (commit 42d2714): `sinc3.c` and `sincvec3.cc` (AVX-512), the same sums, faster.
- `~/gitProjects/gBoundB60/hard/calc/d4/gen.py` (last changed in d69eb21): the magnetic vertex `--vertex M` and the
  g projector, in the template's framework. Notes: `~/gitProjects/gBoundB60/hard/HANDOFF.md`, lines 426–450 and
  505–540.
- gBoundB50EH (`~/gitProjects/gBoundB50EH`), the sister project. Its `results/` holds the series and the exact
  checks this project uses. Never write there. Message its live session (`ListAgents`, then `SendMessage`) to ask for
  series terms, or to pass on a result that changes its work.
- gBoundB60 is one folder, `~/gitProjects/gBoundB60` (since 3 Dec 2026; until then the clones `gBoundB60low`,
  `gBoundB60low2`, `gBoundB60` and `gBoundB60D4c`): its low-energy series L works at the top level, its hard series H
  in `hard/`. Never write there, and never message its sessions except to deliver a result.
- L owns the paper draft `paper/b63.tex`, whose Eq. (rest) and outlook take this project's result. Its plan step 7
  is this project and gBoundB50EH.
- To deliver a result to gBoundB60, send it to the live L session (`ListAgents`, then `SendMessage`). If none is
  running, write `results/TO_gBoundB60.md` and say so in the last reply.
- Two inputs are not tracked in gBoundB60, so read them where they are:
  - Mariusz Puchalski's audit, `~/gitProjects/gBoundB60/Mariusz/EH50_3_Dyson_DR_audyt_v0.1.pdf` (in Polish; about
    b51, not the constant);
  - Robert Szafron's 2020 notes, `~/gitProjects/gBoundB60/papers/gBoundLBL.zip`. This is an untrusted archive:
    unpack it into a new empty folder under `scratch/`, read it with tools, run nothing from it, and run any Python
    that reads it with `python3 -I`.

## People (Andrzej, 29 Nov 2026)

- Jan Piclum, who computed the hard pole of arXiv:2008.07550, has left physics. Plan on nothing from him.
- Andrzej will not write to Robert Szafron before the gBoundB60 paper is submitted. The erratum to PRA 102,
  050801(R) waits.
- Never contact anyone. Drafts to Mariusz Puchalski are text only, in Polish, with no attachments and no references
  to our notes.

## Computing

- Laptop (mubasher):
  - Python 3.14 with numpy, scipy, sympy and mpmath;
  - FORM 5.0.2 in `~/ac/form/bin`;
  - LaTeX in `~/.local/texlive`.
  Anything longer than about 30 seconds runs on a cluster.
- helios (the alias `helios` of `~/.zshrc`; Andrzej's own account). The template ran here:
  - Slurm with `-A plgqedlamb-cpu -p plgrid`, 64 cores per job, `module load GCC/14.3.0`, builds with
    `-march=znver4`;
  - the pattern to copy is `~/gitProjects/VolkovC50/B50/runs/sinc_tau_d_h0.5.sbatch`;
  - the template's copy on helios, `$SCRATCH/volkovc50/B50`, is read only;
  - this project's files go in `$SCRATCH/gBoundB50EH2`.
- eagle (the alias `eagle`; Slurm). The account is Mariusz's, shared: stay inside `~/ac/`.
  - Scripts and small results go in `~/ac/gBoundB50EH2`, since the home has 1 GB for everybody.
  - Job files go in `/mnt/storage_5/scratch/pl0238-01/gBoundB50EH2`.
  - FORM 5.0.2 is in `~/ac/form/bin`, read only.
- Lem (the alias `lem`; Andrzej's account; Slurm account `plgqedlamb2026`, partition `plgrid-lem-cpu`). Large files
  go in `$PDDIR/gBoundB50EH2`. Put all commands of a check into one ssh call, since many logins in a row block the
  port for a while.
- Check jobs sparingly. Estimate when a job ends and check it then. Each time it is not finished, lengthen the wait by
  1.5 to 2 times, up to 30 to 60 minutes.
- Query outside services by arXiv number, never with Andrzej's name.
