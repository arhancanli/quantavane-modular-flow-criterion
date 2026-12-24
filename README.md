# Geometric modular flow for regions with a curved edge: a criterion for free fields

**Arhan Canli** (Quantavane). Preprint, version 1.0, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
The vacuum is a thermal state for the boosts of a half space, and for a massless field also for a conformal flow of a ball. Take a general region with a curved edge, and a vector field that only looks like a boost near the edge. Its energy on one slice generates a flow of the algebra of the region. When is this flow the modular flow of a state, or of a weight?

Jensen, Sorce and Speranza ([arXiv:2306.01837](https://arxiv.org/abs/2306.01837), Section 6.3) need such flows for subregions in quantum gravity and ask how quickly the flow must approach the boost, and whether this depends on the extrinsic curvature of the edge.

## Results
Free scalar field with any smooth potential, a compact region with smooth edge in a curved spacetime, one side of the edge. The slice may have extrinsic curvature and the field may have a shift.

- **Dimension 3.** The flow is the modular flow of a normal weight if and only if the vector field satisfies the conformal Killing equation projected to the slice (with the matching term in the generator) and has one constant surface gravity.
- **Dimension 4.** Two conditions at the edge are necessary in addition: the edge is umbilic, and its mean curvature fixes the second-order term of the lapse and one coefficient of the generator. Together the conditions are sufficient if the edge is connected or its normal connection is exact.
- **Temperature.** In every dimension from 3 on the surface gravity is 2π times the modular parameter at every point of the edge. Two edge components with different surface gravities exclude every weight.
- **Slices.** On a slice of constant mean curvature in an Einstein spacetime the flow of the minimal stress tensor is modular only if the slice has no extrinsic curvature and the field has no shift.
- **State or weight.** Without extrinsic curvature and shift the weight is a state exactly if the lowest eigenvalue of the energy form is positive, for example for the minimal tensor and mass m > 0.
- **Not the vacuum.** For a massive field the vacuum has no flow of this kind on a bounded region of a flat slice.

## Why it is true
A cell of size ρ at distance ρ from the edge sees a boost up to a relative error ρ^a. There are about ρ^(−n) dρ such cells per unit area of the edge (n = D − 1). Two flows with this difference differ by unitary operators of the algebra if the sum of the squares is finite, that is if 2a > n − 1: order one is enough for D = 3, order two is needed for D = 4. A flow that differs from a modular flow in this way is again modular, for another weight (Connes). So one good reference is enough, and this is the thermal state of a stationary horizon.

## What is known, and credit
- Half space: Bisognano and Wichmann (1975, 1976). Ball, massless field: Hislop and Longo (1982); conformal field theories: Casini, Huerta and Myers ([arXiv:1102.0440](https://arxiv.org/abs/1102.0440)).
- That the behaviour at small distances fixes the temperature: Haag, Narnhofer and Stein (1984), Fredenhagen (1985), Kay and Wald (1991), Summers and Verch (1996).
- **Sorce** ([arXiv:2403.18937](https://arxiv.org/abs/2403.18937)) proved that a modular flow that is geometric in the whole region is conformal, and asked for a restriction on its scale at the edge and for constructions of states in free field theory. The flows here are geometric on one slice only.
- Satishchandran and Sorce ([arXiv:2607.20678](https://arxiv.org/abs/2607.20678)) studied the same conjecture on light-like slices.
- Reference states on horizons: Sanders ([arXiv:1310.5537](https://arxiv.org/abs/1310.5537)), Gérard ([arXiv:1608.06739](https://arxiv.org/abs/1608.06739), [arXiv:1806.07645](https://arxiv.org/abs/1806.07645)).
- The obstruction inside the region: Helfer ([arXiv:gr-qc/9602060](https://arxiv.org/abs/gr-qc/9602060), [arXiv:hep-th/9908011](https://arxiv.org/abs/hep-th/9908011)). The integration by parts for slices of constant mean curvature: York (1973).
- The necessary conditions for dimension 4 are from our earlier paper [quantavane-modular-flow-edge](https://github.com/arhancanli/quantavane-modular-flow-edge). The case without extrinsic curvature, under more hypotheses, and the question of both sides of the edge are in [quantavane-two-sided-modular-flow](https://github.com/arhancanli/quantavane-two-sided-modular-flow).
- What was searched, and the gaps of the search, are stated in Section 1.6 of the paper. We claim no priority.

## What it does not say
- Nothing about interacting fields, gravitons, the gravitational constraints or generalised entropy.
- Nothing about one vector for both sides of the edge.
- Half spaces and exterior regions are not covered, because the closure of the region must be compact.
- For dimension 4 and several edge components whose normal connection is not exact, sufficiency is open here.
- With extrinsic curvature or shift we have a weight and no criterion for a state.
- It is not shown that a given region has a suitable slice and vector field. Section 2 of the paper lists all limits.

## Program
The proofs do not depend on it. `programs/check_edge.py` (Python 3.9 or newer, no packages, about one second) tests formulas at the edge and three examples in exact rational numbers. It contains controls that must fail, and ends with the line `RESULT ALL CHECKS PASSED`.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content. Corrections are welcome: arhan@quantavane.com.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
