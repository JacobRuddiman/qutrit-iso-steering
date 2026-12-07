# Notes on this release folder (prepared 7 Dec 2026)

Source of the paper: Claude Doc "Exact POVM Steering Bound for Two-Qutrit Isotropic States" (rev 11). The mathematics, statements and numbers in `paper/paper.tex` are unchanged from that document. Nothing below has been "fixed" in the paper; these are items for the author to decide on.

## Conversion choices (not changes to content)

1. Document class: `article` (11pt, A4), not `revtex4-2`. RevTeX is not installed on the build machine and `texlive-publishers` had no installation candidate. Switching to `revtex4-2` should only need the preamble changed.
2. Identity operator: the document writes it as a double-struck 1 (𝟙). The `bbm`/`dsfont` packages are not available here, so the PDF shows a double-struck I (`\id` macro in the preamble). Change `\newcommand{\id}{...}` to `\mathbbm{1}` or `\mathds{1}` where those packages exist.
3. Added for the stand-alone paper, not in the document: the boxed AI disclosure under the title (built from the abstract's disclosure line and the first sentence of the "Verification status" section); the author line "Jacob Ruddiman, independent researcher (no affiliation)"; a short "Code and data" paragraph that points to the planned GitHub repository.
4. The reference-list preamble said "Entries marked † are preprints or unreviewed sources". The † marks do not carry through BibTeX, so it now reads "Entries 13–17 and 24 are preprints or unreviewed sources", which is the same set.
5. Reference numbering follows the document's list (forced by a `\nocite` in document order). 11 of the 24 entries are cited in the text; the other 13 (EPR, Jones–Wiseman–Doherty, Uola RMP, Nguyen–Milne–Vu–Jevtic, Nguyen–Nguyen–Gühne, Kotowski–Oszmaniec, Bavaresco et al., Quintino–Vértesi–Brunner, Uola–Moroder–Gühne, Uola–Budroni–Gühne–Pellonpää, Quintino et al. 2015, Strassen, the N21 page) are listed but never cited in the body, exactly as in the document. A journal will want them either cited or dropped.
6. `refs.bib` holds exactly those 24 entries. 23 come from `cite_check/refs_verified.bib`; their `note` fields were shortened to the arXiv identifier (the verifier's internal remarks were removed), and `url` fields were added to the four arXiv-only preprints. The Wang entry (`WangN21`) is not in the verified bib: it is a new `@misc` written from the document's text. Its repository URL (github.com/vexpaer/justsomepaper) comes from `cite_check/REPORT.md`, finding 3. That report saw the repository only through a GitHub listing summary, so the URL, the release tag v1.0.0, the date and the number 8275/23328 are all unverified. The report gives the author as Ximing Wang; the document and the bib use "X. Wang".
7. Jia et al.: the document says "(v2, 2026)". The verified bib has year 2025 (v1, 29 Dec 2025; v2, 21 Oct 2026), and the PDF prints 2025.

## Possible issues in the document (left unchanged)

1. Verification table, "Simulation" row: it says "6 × 10⁷ and 1.3 × 10⁸ particles in two independent codes; pooled estimate η = 0.41667 ± 0.00008". According to `proof/REFEREE_1.md` (line ~104), the ±0.00008 estimate is pooled over referee 1's 12 runs only (6.0 × 10⁷ particles). Referee 2's 1.28 × 10⁸-particle jump-chain runs test the finite-h prediction and are not part of that η estimate. Supplement S8 states this correctly; the table wording suggests both codes were pooled.
2. The symbol `a` means two things: an outcome label and the constant a = 3/8. In S5 both appear in one formula, e.g. "(c₀p_a + a tr M_a)". This is readable but a referee may object.
3. S4, step 2: the phase shift β in "(X_u + h, phase ± β)" is never defined. Presumably it is the phase change caused by the jump (the angle with tan β = √(h/X_u)).
4. S4 is numbered "1.", "2.", then a bold "Step 3"; the displayed adjoint identity ends with a comma that runs into a new sentence. Reproduced as written.
5. Discussion, "answers Zhang's geometric inequality (arXiv:2607.27757, Cor. 2) at d = 3": `cite_check/REPORT.md` confirms that Cor. 2 / Eq. (35) is the uniform-parent criterion and that d > 2 is left open there. It also notes that the paper never writes 5/12 for d = 3 (that substitution is ours). The logical link (an all-POVM Haar-parent model at r₃ = 5/12 implies the inequality at d = 3) looks right, but I did not check it against Zhang's exact formulation.
6. The counts "17 frames exact" and "22 more to 4 × 10⁻¹⁵" could not be reconciled one-to-one with the logs. Referee 2's 22 floating-point frames match (REFEREE_2.md line 105, n up to 150, 23 decades, 1 − c = 10⁻¹²). The exact checks are spread over referee 1's exact.py (10 frame/κ runs), exact_qi.py (Cayley frames, n = 4–20) and referee 2's exact_check.py (n = 4, 6, 7), and I did not recount the 17. "Negative controls 16 to 165 standard errors": I found the 165 (REFEREE_1.md line ~117) but did not locate the 16.
7. The discovery write-up (`proof/ORIGINAL_DISCOVERY.md`) states a one-parameter family κ ∈ [3/4, 12/11], a = (3 + κ)/10. Most of its simulations used κ = 1, a = 2/5; the paper uses only κ = 3/4, a = 3/8. This is consistent, but a reader of `code/discovery` will see the other constants.

## Code

1. Import paths: the hard-coded `/home/claude/work3/...` paths in `code/discovery/*.py`, and the `cd` lines in every `*.sh`, were replaced by paths relative to the script. Nothing else in the code was edited. `iso_mart28/frames.py` (needed by the discovery scripts) and `iso_tri31/near_onb.py` / `coarse.py` (needed by birth_quad.py) were copied into `code/discovery/`. The two referees each have their own `frames.py`, which is why the code sits in three subfolders.
2. Smoke-tested from a scratch copy, all of which ran: referee2 `det_check.py`, `analyze.py`, `exact_check.py`, `pdmp_sim.py` (small run); referee1 `exact.py <names>`, `exact_qi.py`, `gen1d.py`, `analyze.py` (on the unpacked out.tar.gz), and both C files compile with gcc; discovery `tilt_pred.py`, `birth_quad.py`, `check_gen.py` (small N). `smooth_bound.py`, `genmc.py`, `diff_sim.py` and `tilt_sim.py` were not run (long simulations).
3. Known: `python3 exact.py` with no arguments stops with "Cayley Q(i) n=4 not tight". The original run did the same (`exact_cayley.log`). REFEREE_1.md explains it as a sympy simplification problem, superseded by `exact_qi.py`. Run `exact.py` with frame names, as the README says.
4. Referee 1's raw simulator output (`tp_ref/out/`, 5.7 MB as files) is included as `code/referee1/out.tar.gz` (1.7 MB). Every file is under 5 MB, and the folder is about 6.7 MB in total. Not included: the `iso_mart28` npz libraries, `__pycache__`, compiled binaries, and the other `iso_tri31` exploration scripts (coarse LP, poly_sel, fs_lp, sharp_sim, the buggy v1 tilt_sim output).
5. The Markdown reports in `proof/` are verbatim copies. They contain a few absolute paths from the agents' machine and refer to file names as they were in the original folders (e.g. RESULT.md, tp_ref/, tp_ref2/). Mapping: iso_tri31/RESULT.md → proof/ORIGINAL_DISCOVERY.md, tp_ref/VERDICT.md → proof/REFEREE_1.md, tp_ref2/VERDICT.md → proof/REFEREE_2.md, iso_tri31/ → code/discovery/, tp_ref/ → code/referee1/, tp_ref2/ → code/referee2/.

## Licence files

`LICENSE` (MIT) is the full standard text. `LICENSE-CC-BY-4.0` is a short notice with a link to the legal code, not the full legal text. For the public repo, consider replacing it with the full text from https://creativecommons.org/licenses/by/4.0/legalcode.txt.

## Not done (as instructed)

No git init, push, GitHub repo, release, Zenodo deposit or DOI. The DOI in README.md and CITATION.cff is a placeholder.
