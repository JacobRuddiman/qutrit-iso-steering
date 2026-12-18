# Exact POVM steering bound for two-qutrit isotropic states

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24931203.svg)](https://doi.org/10.5281/zenodo.24931203)

**Result.** The two-qutrit isotropic state ρ_η = η |Φ⁺⟩⟨Φ⁺| + (1 − η) 𝟙/9 admits a local-hidden-state model for all POVMs (any number of outcomes, continuous outcomes included) whenever −1/8 ≤ η ≤ 5/12. This equals the Wiseman–Jones–Doherty threshold for projective measurements, so general POVMs give no steering advantage for this family. The model uses the uniform (Haar) hidden-state ensemble; its response function is the output law of an explicit jump process on ℂ³ (a complex Gaussian vector kicked tangentially along the normals of pairs of measurement directions), proved exactly Gaussian at every step size h and then taken to the limit h → 0 by compactness. Together with the preprint of Zhang & Chen, arXiv:2612.03902 (Werner states, all POVMs, threshold 1 − 1/d), this would settle the POVM steering thresholds of both the isotropic and Werner families at d = 3 (open problem N21 on openquantumproblems.com).

**Status: AI-generated proof, checked by independent AI agents; NOT yet reviewed in full by a human expert.**

**Version 1.1 (18 Dec 2026).** Rewritten after comments from a human reader. The proofs of exact Gaussianity (now Appendix D) and of the continuous-outcome closure (Appendix A) are written out in full, the birth-moment and second-moment derivations are added (Appendices C and E), and an overstated remark (old Supplement S7, now Appendix F) is corrected. The text is restructured with a notation table and figures, the tangential kick and the factor 1/(e^h − 1) are credited to Zhang and Chen, and the visibility range is extended to −1/8 ≤ η ≤ 5/12. New in v1.1 and worth a human check first: Lemma E.1 (unique solvability of the second-moment equation) and Proposition E.2 (error ≤ p_a h/2). v1.1 was checked by a third, cold AI referee (`proof/REFEREE_3_v1.1.md`) and by an agent that rebuilt the proof and simulation from the paper alone (`proof/REPRODUCTION_v1.1.md`).

## How this work was produced

The construction, the proof, the referee reports and all numerical checks were produced by AI agents (Anthropic Claude models), directed by Jacob Ruddiman, who chose the problem, ran the agents and decided what to check. One agent found the construction (`proof/ORIGINAL_DISCOVERY.md`). Two further agents refereed it independently with their own derivations and code; the second was blind to the first until its own draft was written (`proof/REFEREE_1.md`, `proof/REFEREE_2.md`). Both returned "valid with errata" and each repaired the exactness step differently; the paper uses the second referee's jump-chain argument. The numerics are consistency checks only and the proof does not depend on them.

What a human expert should check first: Lemma E.1 and Proposition E.2, the exact-Gaussianity argument (Appendix D), and the continuous-outcome closure (Appendix A).

## Files

```
paper/
  paper.tex, appendices.tex, refs.bib   LaTeX source (article class), appendices and references
  paper.pdf                compiled paper
proof/
  ORIGINAL_DISCOVERY.md    the discovering agent's write-up (general family kappa in [3/4, 12/11]; paper uses kappa = 3/4)
  REFEREE_1.md             first referee: valid with errata, exactness repaired by a smoothed process
  REFEREE_2.md             second referee: valid with errata, exactness repaired by the finite-h jump chain
  REFEREE_3_v1.1.md        cold referee of v1.1: minor revision
  REPRODUCTION_v1.1.md     agent rebuilding the proof and simulation from the v1.1 paper alone
code/
  discovery/               discovering agent's checks (closed-form prediction, birth moments, generator identity, simulation)
  referee1/                first referee: exact sympy/rational checks, C simulator, analysis
  referee2/                second referee: deterministic identity checks, exact-in-time jump-chain simulation, analysis
  verify_appendices.py     exact sympy checks of the v1.1 appendix identities (log in verify_appendices.log)
```

Absolute paths inside the Markdown reports refer to the machine the agents ran on; the scripts here have been adjusted to run from their own directory.

## Running the checks

Requirements: Python 3.10+ with numpy, scipy, sympy; a C compiler for the referee-1 simulator.

Second referee (the argument used in the paper):

```
cd code/referee2
python3 det_check.py          # pair identities, masses, stationarity, finite-h moments on many frames (float, ~1e-15); appends to det_check.jsonl
python3 analyze.py            # re-analyses the stored simulation output sim_*.jsonl / diff_*.jsonl -> analysis.json
python3 exact_check.py        # exact (sympy) checks on small frames
python3 pdmp_sim.py tetra4 0.2 ok 2 200000    # new simulation: frame, h, mode (ok|hard|rate|plane), chunks, particles per chunk
                                               # resumable: skips chunks already in sim_<frame>_h<h>_<mode>.jsonl
```

First referee:

```
cd code/referee1
python3 exact.py ONB tetra4 SIC9 P_e split two   # exact symbolic checks; run with frame names (the Cayley frames do not get through sympy, see exact_cayley.log)
python3 exact_qi.py                               # exact rational checks on Cayley-transform frames over Q(i), n = 4..20
python3 gen1d.py                                  # one-dimensional generator checks
gcc -O2 -o tp_sim tp_sim.c -lm && gcc -O2 -o tp_sim2 tp_sim2.c -lm
tar xzf out.tar.gz && python3 analyze.py          # re-analyse the stored simulator output
```

Discovery:

```
cd code/discovery
python3 tilt_pred.py          # closed-form moments vs the 5/12 target on many frames
python3 birth_quad.py         # birth moments by quadrature
python3 check_gen.py 0.75 0.375 200000   # generator identity E[f - Lf] = sigma(f) by Monte Carlo (kappa, a, N)
```

## Citation

```
@misc{Ruddiman2026qutritiso,
  author       = {Ruddiman, Jacob},
  title        = {Exact {POVM} Steering Bound for Two-Qutrit Isotropic States},
  year         = {2026},
  howpublished = {\url{https://github.com/JacobRuddiman/qutrit-iso-steering}},
  doi          = {10.5281/zenodo.24931203},
  note         = {AI-generated proof, checked by two independent AI referee agents; not yet reviewed by a human expert}
}
```

Archived on Zenodo: [doi:10.5281/zenodo.24931203](https://doi.org/10.5281/zenodo.24931203) (release v1.0.1). See also `CITATION.cff`.

## Licence

Text (paper, reports, README): CC BY 4.0, see `LICENSE-CC-BY-4.0`. Code: MIT, see `LICENSE`.
