# Conservative AdS-invariant boundary conditions in AdS4: the one-parameter family is complete

Cyrus White (whiteshade15), 2026-12-31.

Wald and Wang ([arXiv:2609.10805](https://arxiv.org/abs/2609.10805)) found a one-parameter family of boundary conditions, `E + alpha B = 0` at infinity, for Maxwell fields and for linearized gravity in four-dimensional anti-de Sitter space. They conjectured that no other local, AdS-invariant, conservative boundary condition exists.

**1. The conjecture as stated (local conditions).** [LOCAL-CASE.md](LOCAL-CASE.md) gives a one-page proof by irreducibility of the boundary currents under so(3,2). No energy hypothesis is needed. For Maxwell fields this argument is not ours: it was given by a maintainer ("Schuture") in a public comment on [physics-commons #15280](https://github.com/OpenRSI-Foundation/physics-commons/issues/15280), before this work. We restate it and note that it also covers linearized gravity.

**2. Without assuming locality.** [PROOF.md](PROOF.md) shows that the same one-parameter family is the only possibility for any closed, AdS-invariant space of solutions with a conserved energy, even if its boundary condition is not local (for instance, a different choice for each angular harmonic). "Conservative" is made precise by a positive conserved energy on the whole solution space, whose bilinear form agrees with the bulk energy whenever one of the two solutions has data vanishing near the boundary, and which is compatible with local convergence. These are Assumptions 3(i), (iii) and (iv) of Ishibashi and Wald ([gr-qc/0305012](https://arxiv.org/abs/gr-qc/0305012)), who impose them only on the span of time translates of solutions with compactly supported data.

**Idea of part 2.** An AdS boost turns a mode of frequency w into modes of frequency w+1. At the boundary the radial functions satisfy `m(w) m(w+1) = l(l+1) - w(w+1)`, where m is the ratio derivative/value. A conservative condition allows only a few values of m, and this relation leaves one angle, the same for every l. Time-derivative ("gyroscopic") and "frozen" conditions, which also conserve energy, are excluded as well.

## Reserves

- Reviewed twice by one separate AI agent with its own programs (`review/`), not by a human expert. The work was done with AI assistance (Claude).
- No priority is claimed for the local Maxwell case. For the rest, we found nothing earlier on 2026-12-31 (web, OpenAlex, arXiv, GitHub), which does not establish novelty.
- The gravitational energy formula, eq. (220) of Wald and Wang, is cited, not recomputed.
- In the non-local case we do not claim the result without the convergence clause on the energy (H3).
- Yang-Mills and nonlinear gravity, for which Wald and Wang state similar conjectures, are not covered.

## Reproduce

Python 3 with sympy and numpy.

    python3 scripts/identites.py   # radial identities, l and w symbolic: every line shows 0
    python3 scripts/kill_em.py     # boost on Maxwell tensors: residuals about 1e-16
    python3 scripts/grav.py        # boost on linearized Weyl tensors, ~1 min: errors about 1e-14, ratio i (seed 3)
    cd lean && lake exe cache get && lake env lean Adsb.lean

Lean (v4.37.1 with Mathlib, no `sorry`, standard axioms only) covers the algebraic core of section 4a and nothing else.

License: CC BY 4.0 (text), MIT (code).
