# When Does a Finite Seed Suffice? Statewise Constraints in Coordination Games

Tohid Atashbar. Version v1.0, 12 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25108768 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25108769 .

## What this is

A paper (`paper/finite_seed.pdf`, with its LaTeX source `paper/finite_seed.tex`) and the programs that check its
constructions on finite instances, with their saved outputs.

- `paper/`: the paper and its source.
- `code/`: four Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

A designer who sees the payoff state sends private messages to the players of a binary-action supermodular
game, and the players coordinate in the least equilibrium. A small incentive bonus is paid in a reserve state
with prescribed full adoption and a weakly safe adoption order, and the target outcome law is held exactly as
the bonus vanishes. The hidden support of a state is the number of product components needed to represent the
private messages conditional on that state. The question is whether the hidden support can stay bounded in
each of a chosen collection of states, the charged states, while the other states may use arbitrary
correlation.

## What is in the paper

1. An exact test (Theorem 1). Bounded hidden support in the charged states along the vanishing bonus is
   equivalent to a path-batch criterion: signed flows on a subset graph for each state, with single moves as
   atoms in charged states and whole path segments in the other states, a static balance condition, and forward
   and backward closures with pruning. The test is polynomial in explicit rational payoff tables. The same test
   decides bounded expected log support with a free public disclosure, and, when every state is charged,
   bounded observable alphabets. When it passes, finite alphabets work at every positive bonus with a charged
   support bound that does not depend on the bonus.
2. Separate bounds do not combine (Section 2.6). In a two-player game with a reserve state and two bad states,
   either bad state can be charged, with the reserve charged or not, but not both together.
3. Charge families (Proposition 2). Any nonempty downward-closed family of collections of the states other than
   the reserve is, in some game with an uncharged reserve state, the family of collections that can be charged
   together; with succinctly encoded payoffs, finding a largest chargeable collection is NP-hard.
4. Endogenous scales (Theorem 3 and Proposition 4). With one strategic threshold and a scale chosen by each
   type, the test becomes a matrix test with several payoff comparisons per type; calibrated copies of a
   reserve state allow distinct lower and upper optima. These are proved by stating the changes to each step of
   the proof of Theorem 1.
5. Partially specified terminal laws (Section 3.1): a sketch only, with no theorem and no complete proof.

## What is known and is used as such

Much of the machinery is taken from companion texts by the same author: the transport of probability over
subsets of adopters, the pooled condition for inactive types, forward and backward support tests with maximal
supports and pruning, finite execution by a forward prefix, equal interpolated blocks and a reversed backward
suffix, and the passage from bounded alphabets to a limiting weak chart by compactness are in Atashbar (2026),
When Do Finitely Many Private Messages Suffice? (Zenodo, doi:10.5281/zenodo.25105734); closures for finite weak
charts and strict repair by a fixed seed are in Atashbar (2026), The Value of Private Message Capacity (Zenodo,
doi:10.5281/zenodo.25105799). Message counts, entropy costs and total-correlation costs of private messages are
studied in three further companion texts (Zenodo, doi:10.5281/zenodo.25105024, 10.5281/zenodo.25105864 and
10.5281/zenodo.25107860). Morris, Oyama and Takahashi (2024) characterize least-equilibrium implementation by
sequential obedience, leave open the smallest number of types, construct finite type spaces and show that a
bounded number of types fails as the dominance state becomes rare; the reserve here is a finite form of their
grain of dominance. The closure scheme follows the reachability characterization of continuous Petri nets of
Fraca and Haddad (2015). What the paper adds is the vanishing-bonus question with a fixed exact target; hidden
support charged state by state, with path atoms in uncharged states and their polynomial multicommodity
representation; the first-exit proof of necessity for bounded mixtures of product laws; the public
log-support result; the charge families; and the extensions to endogenous scales.

## Limits

- Binary actions in Theorem 1 and one strategic threshold in Section 3; finite supermodular games, a fixed prior,
  explicit payoff tables. The running time is polynomial in a table whose size grows as 2^n in the number of
  players; with succinct payoffs choosing a largest chargeable collection is NP-hard.
- The test decides whether the charged support can stay bounded, not the smallest bound or the rate of growth.
- Necessity, the public result and the polynomial running time rest on the proofs alone. No program implements
  the commodity-flow algorithm; the programs decide small fixtures by exact enumeration of basic solutions or
  check given certificates.
- The proofs of Theorem 3 and Proposition 4 state only the changes to the proof of Theorem 1; Section 3.1 is a
  sketch.
- `check_boundaries.py` comes from the first draft: its three cost-mode fixtures support no statement of the
  paper, and its gain-mode fixtures decide the criterion with every state charged. In
  `check_path_commodities.py` the part on a weakly safe reserve is an arithmetic check of the credit that one
  reserve cohort supplies, and the finite charts are checked through strict serialized label bills, which by the
  induction in Section 2.5 give the exact least-equilibrium outcome. `check_aligned_scales.py` verifies a given
  winning schedule against the static maximal support and both closures, and builds the exact strict finite
  chart; it does not run the pruning to a decision.
- The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

The programs need Python 3 and use only the standard library and exact rational arithmetic. Run every command
from the folder `code/`:

- `python3 -I check_path_commodities.py` (about 20 seconds): path commodities, the joint-only example in a
  four-state game, explicit finite charts with micro ranks and a product reserve, and the batch count of a
  geometric schedule of the kind used for Proposition 2.
- `python3 -I check_aligned_scales.py` (about 20 seconds): a given winning schedule and exact strict charts in a
  two-actor aligned-scale game, and the zero aggregate scale margin of the example after Theorem 3.
- `python3 -I check_calibration_blocks.py` (about a second): exact cancellation of the lower-choice bonus across
  calibration copies and strict repaired rows.
- `python3 -I check_boundaries.py` (about a second): six fixtures from the first draft with single-edge moves in
  every state.

`code/README.md` says what each program checks and what it does not check. The saved outputs are in
`code/outputs/`.

To build the paper, run `pdflatex finite_seed.tex` three times in `paper/`. The reference list is written out in
the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
the results and proofs were obtained mainly with Astra 6.2; Claude Fable 5.2 was used for further checks and
corrections. See the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any
errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *When Does a Finite Seed Suffice? Statewise Constraints in Coordination Games.* Version 1.0, 12 December 2026. https://doi.org/10.5281/zenodo.25108768 (all versions); https://github.com/tatashbar/finite-seed-statewise-constraints-coordination-games.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
