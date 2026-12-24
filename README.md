# Geometric flows of free gravitons on a spacelike slice are conformal

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
Proposals on the algebras of gravitational subregions use a flow along a vector field that looks like a boost near the edge of the region. Jensen, Sorce and Speranza ([arXiv:2306.01837](https://arxiv.org/abs/2306.01837)) assume that it is, on one Cauchy slice, the modular flow of some state, and left the graviton part to future work. Which vector fields generate a flow of the gauge-invariant local fields of free gravitons?

## Results
All statements are about smooth spacelike slices, one instant of time, and the free field.

1. **Four dimensions.** If a flow acts on the linearised Weyl tensor on one slice along a vector field, with an arbitrary matrix-valued term of order zero, then the vector field is on the whole slice the restriction of a conformal Killing field. This holds for every helicity s ≥ 3/2. For any local flow of first order the part that commutes with duality is of this form plus a constant. For photons and for spin 1/2 every vector field is possible.
2. **Edge.** If the edge is compact and the field is a boost there, the edge is one round sphere.
3. **State.** A faithful normal state with such a modular flow exists only for the double cone, and it is the vacuum. Here the flow has no c-number term; if one is allowed, coherent displacements of the vacuum occur as well. That the vacuum has this property was proved by Hislop in 1988.
4. **de Sitter space.** In the static patch of dS₄ the static Killing field and the Bunch–Davies state are the only possibility.
5. **Dimension D ≥ 5.** A flow along a vector field needs a Killing field or a dilation. Other local flows of first order exist, with an arbitrary function; they come from the quadratic Gauss–Bonnet density. We do not know whether they matter for modular flow.

## What is known, and credit
- Conformal Killing fields as symmetries of the field equations **in spacetime**, for every spin: Anco and Pohjanpelto ([math-ph/0306072](https://arxiv.org/abs/math-ph/0306072)). New here is that for s ≥ 3/2 one slice is enough.
- The constraint of a Weyl field on a bent slice: Christodoulou and Klainerman; Andersson and Moncrief ([gr-qc/0303045](https://arxiv.org/abs/gr-qc/0303045)). The related consistency condition on curved backgrounds: Buchdahl (1958).
- Geometric modular flow of the vacuum for every helicity: Hislop, Ann. Phys. 185 (1988) 193.
- **Null slices are different:** Satishchandran and Sorce ([arXiv:2607.20678](https://arxiv.org/abs/2607.20678), Appendix B.2) construct states of free gravitons with geometric modular flow on a null cone.
- The algebra of the linearised curvature: Benedetti, Casini and Magán ([arXiv:2111.12089](https://arxiv.org/abs/2111.12089)). Second-order constraints and Killing fields: De Vuyst, Eccles, Hoehn and Kirklin ([arXiv:2411.19931](https://arxiv.org/abs/2411.19931)).
- What was searched, and what was not, is stated at the end of Section 1.3 of the paper.

## What it does not say
- The conjecture of Jensen, Sorce and Speranza is **not** shown to be false. For gravitons its generator is not defined on the gauge-invariant free fields if the vector field is not special. The part about matter fields is not touched.
- Nothing is said about dressed observables, flows that are not local on the field strengths, null slices, edge modes or interacting gravity. The crossed product by the modular flow of any state exists.

## Programs
The proofs do not depend on them. Exact arithmetic, with controls; see `programs/README.txt`.

| Program | What it tests |
|---|---|
| `check_spinor.py` | the two linear equations of the proof, helicities 1 to 7/2 |
| `check_all_flows.py` | all local flows of order 1 and 2 on a flat slice in four dimensions |
| `check_flat_slice.py` | the defect of the flow along N on plane waves |
| `check_d5.py` | five dimensions, and the example with a free function |

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
