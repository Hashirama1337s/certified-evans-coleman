# The critical ball of light exists, with exactly one way to fall

**A collapsing ball of radiation balanced exactly between becoming a black hole and flying apart is proved to exist, and among round disturbances to have exactly one way to fall; this confirms, with proof, numbers first computed in 1994-1996.**

![The edge of a black hole: A solution sits right at the edge of collapse, and we prove it exists. One growing mode, counting round disturbances only.](brand/header.svg)

[![DOI 10.5281/zenodo.24303877](brand/doi.svg)](https://doi.org/10.5281/zenodo.24303877) ![Licence: text and data CC BY 4.0, code MIT](brand/licence.svg) [![Moki & Julio lab map](brand/lab.svg)](https://github.com/Hashirama1337s)

Moki & Julio · 2026 · version 1.0.2

**Read** [paper.md](paper.md) · **PDF** [paper.pdf](paper.pdf) · **Re-run** [tools/reproduce.md](tools/reproduce.md) · **Check** [CLAIMS.md](CLAIMS.md) and [SCORECARD.md](SCORECARD.md) · **Specialists** [TECHNICAL.md](TECHNICAL.md)

## At a glance

| | |
|---|---|
| **What we found** | The ball of radiation balanced exactly between collapse and escape exists, and has exactly one way to fall among small, smooth, round disturbances. |
| **How sure we are** | Proved, with guaranteed error bars on every number. The numbers themselves were first computed by others in 1994-1996. Not yet reviewed by a human expert. |
| **Still open** | Lopsided disturbances, large disturbances, and the black-hole mass law. |

## In plain words

**The question.** When a ball of light collapses under its own gravity, a tiny change in the push decides its fate: a black hole, or a cloud that spreads out again. What happens exactly on the dividing line?

**The analogy.** Roll a ball up a hill road. Too gentle and it rolls back; too hard and it goes over. Exactly right, and it balances on the crest. A road crest has one way to fall off, while a mountain top has many. Which kind is this?

**The surprise.** On the dividing line, the collapse keeps its shape while it shrinks. Evans and Coleman found this in simulations in 1994. Others then computed that it behaves like the road crest: one way to fall, whose rate sets how fast the black hole's size grows as you push past the line.

**What nobody knew.** As far as our dated search found, there was no checkable proof that this solution exists, or that it has only one way to fall.

**Where we are.** We proved both, for small, round disturbances that are smooth where the gas moves at the speed of sound. Of nine sealed tests, four held, three failed and two were void.

**Why it matters.** It puts a proof under numbers physicists have used since the 1990s, and turns infinitely many possibilities into a finite count.

**Magic-trick line.** Walk once around a half-disc of possible growth rates, and one number makes exactly one half-turn: one way to fall.

**Ceiling line.** Round and small disturbances only. We do not prove that the solution is the only one of its kind.

<details>
<summary><b>The longer story: credits, exact numbers and every miss</b></summary>

**The question.** When a ball of light collapses under its own gravity, a tiny change in the push decides its fate:
a black hole, or a cloud that spreads out again. What happens exactly on the dividing line?

**The analogy.** Roll a ball up a hill road. Too gentle and it rolls back; too hard and it goes over the top. Exactly
right, and it balances on the crest: the **Evans-Coleman solution**. A road crest has one way to fall off (along the
road, forward or back); a mountain top has many. Which is this? Where the picture breaks: this crest shrinks forever
while keeping its shape, so "falling off" means growing relative to the shrinking; and we test only round pushes, not
lopsided ones.

**The surprise.** On the dividing line the collapse keeps its shape as it shrinks. Evans and Coleman found it in
simulations in 1994, and Koike, Hara, Adachi and Maison computed its one unstable direction, whose rate sets the
"critical exponent": how fast the black hole's size grows as you push past the line. Those numbers are theirs.

**What nobody knew.** As far as our prior-art search found (refreshed to 16 November 2026), there was no checkable
proof that this solution exists, or that it has only one way to fall.

**Where we are.** We proved both, with every number carrying a guaranteed error bar. Two programs, built in different
ways, each prove that a solution exists in a tiny box (that both found the same one is not proved). To count the ways
to fall, the computer walks around a region of possible growth rates and counts how often a function turns, and a
certified "Far Wall" shuts out everything beyond it. Answer: **exactly one**, among small, round pushes that are smooth
where the gas moves at the speed of sound. Each test had its pass rule written down and hashed before it ran: of nine,
four held, three FAILED and two were VOID. The misses are the earlier existence attempts: three did not certify, one
first scored as a pass was corrected to VOID when a library default was found to have cut an input short, and one
duplicate seal was never run. Checked by the lab's own seats, not peer reviewed; full limits below.

**Why it matters.** It confirms, with proof, numbers first computed in 1994-1996, and the Far Wall turns infinitely
many possibilities into a finite count.

**Magic-trick line.** Walk once around a half-disc of possible growth rates and the counted function turns exactly one
half-turn: one way to fall, proved, with the growth rate 2.810552549 boxed to within 3.83 × 10⁻¹⁰.

**Ceiling line.** Round disturbances only, linear only, no proof that the solution is the only one in its box, and the
black-hole mass law itself is not proved; lopsided pushes are the next door.

</details>

If you want to build on this, re-run the quick checks in about 20 minutes: `python tools/reproduce.py --tier quick`
ends with `[reproduce] ALL CHECKS PASS`.

![Left: the plane of growth rates with the counting path of radius 40 and the Far Wall beyond it; right: the net turning of D ends at exactly one half-turn, so exactly one growing mode](figures/one-way-to-fall.svg)

*How we counted the ways to fall. Left: every possible growth rate is a point in this plane; the computer walks the
blue path around a half-disc of radius 40, and the green "Far Wall" proves that no growing disturbance lies beyond it, out to
infinity. Right: along the path, the counted function turns by 1.0000 ± 0.0000242 half-turns, which means exactly one
growing disturbance inside, with rate κ\* = 2.810552549 ± 3.83 × 10⁻¹⁰. A fake "clock-shift" mode is removed exactly.*

## What we found

| Result | Kind | How it was checked | Sealed test |
|---|---|---|---|
| The solution exists: regular at the centre, smooth (real-analytic) through a saddle-type sonic point, one zero of the fluid velocity, no second sonic point; sonic velocity V0 ∈ [0.1124394013880983362 ± 3.31e-20] | PROVED, computer-assisted | Taylor models and a Krawczyk test; the same pipeline first had to find an exact answer it was never told (flat Friedmann expansion at p = ρ/2, sonic velocity −2√2/5), and boxes moved slightly off the solution are refused | E5 `d0af75803f` ![HOLD](brand/chips/hold.svg) |
| A blind second existence proof, whose box agrees with the first to 19 digits | PROVED, computer-assisted (the agreement is POST HOC) | Chebyshev series and Poincaré-Miranda, written without seeing the first | B5C `71904980c4` ![HOLD](brand/chips/hold.svg) |
| Exactly one growing round (spherical) disturbance, analytic through the sonic point, not counting the clock-shift (gauge) mode; it is real and simple: κ\* ∈ [2.810552549 ± 3.83e-10], so γ = 1/κ\* ∈ [0.3558019224 ± 6.97e-11] | PROVED, computer-assisted | exact gauge deflation; a winding count on a half-disc of radius 40; the Far Wall: no growing mode with \|κ\| ≥ 40, certified in three bands up to infinity | M `b1b0ee1cde` ![HOLD](brand/chips/hold.svg) |
| A blind second computation of the growth rate, on the second solution: 2.8105525488272 ± 7.32e-14, inside the first enclosure (13 digits) | PROVED, computer-assisted (beyond the sealed bar) | own equations, own gauge, own code; instruments pinned after the run (disclosed) | G2 `8a1c27c7fb` ![HOLD](brand/chips/hold.svg) |
| Earlier existence attempts | | three did not certify; one first scored HOLD was corrected to VOID when a library default was found to have truncated an input; one duplicate seal was never run | E, E2, E4 ![FAILED](brand/chips/failed.svg); E3, E5 dup ![VOID](brand/chips/void.svg) |

A clean-room replay from this repository alone (fresh copy, documented commands only) regenerated every data file bit
for bit and reproduced every certified run, including the count and the blind growth rate:
[results/CLEANROOM-REPORT.md](results/CLEANROOM-REPORT.md). Lean checks one step of the Far Wall (the Collatz step); its entries come from ball arithmetic, so the Far Wall as a whole is not Lean-checked.

If the two solutions coincide (not claimed), the 1996 table value 2.8105525488 of Hara, Koike and Adachi is right to
its last digit and two certified digits are added; our first engine alone already agrees with their 9-digit text
value 2.81055255.

![Scorecard of every sealed test](scorecard.svg)

*The scorecard lists every test whose pass rule was written down and hashed before it ran: nine here. Four held,
three failed and two were void, and every one stays on the record. Details:
[SCORECARD.md](SCORECARD.md).*

## What we do not claim

- **No local uniqueness.** Neither proof shows the solution is the only one in its box, and we do not claim the two
  proofs found the same solution (their enclosures coincide to 19 digits).
- **Linear and spherical only.** No nonlinear stability, no proof of the black-hole mass law M ∝ (p − p\*)^γ (γ = 1/κ\*
  is the exponent the KHA/Maison scaling argument predicts), nothing about lopsided (non-spherical) perturbations.
- **Modes, not the full spectrum** of an evolution operator. Perturbations that are not smooth at the sonic point (kink
  modes) are covered only by Harada's criterion: no kink-mode instability, since the sonic point is a certified
  saddle. Harada calls this a necessary condition, so we do not say "stable".
- **Lean does not check the Far Wall.** It checks only the Collatz step (the rational rows and the implication of
  Corollary 3.1's first sentence). The entries themselves come from ball arithmetic.
- **Agreement with the literature is after the fact (POST HOC)**, and so is the agreement of the two existence proofs.
- **Conditions.** Ball arithmetic (arb) is trusted. Classical theorems (Frobenius, Briot-Bouquet, strong-unstable
  manifold, argument principle, Brouwer, Poincaré-Miranda) are used without proof.

## Open doors

What this work leaves open, for anyone who wants to take the next step.

- **Lopsided pushes: does any non-round disturbance grow.** Our count covers only round (spherical) disturbances.
  Numerical work by Gundlach (1999) found no growing non-round mode for this fluid, but we found no proof. *Status:* in
  progress by us (November 2026). *Start here:* paper.md, Sections 3, 5 and 7. *Ceiling:* the word "spherical"
  removed from the theorem.
- **Newton's version: the first Hunter solution.** A gas cloud at one fixed temperature in Newton's gravity has a family
  of self-similar collapses, the Hunter solutions; constructing the first one was stated as an open problem.
  *Status:* open according to Sandine 2025 ([arXiv:2508.05817](https://arxiv.org/abs/2508.05817), Section 1.1; no
  later construction found in our search of 17 November 2026). *Update, 23 December 2026:* Yukie Maeda has since posted
  a claimed existence proof for a first Hunter-type solution (18 November 2026,
  [Zenodo 24346418](https://doi.org/10.5281/zenodo.24346418)), with follow-ups on its modes
  ([24397489](https://doi.org/10.5281/zenodo.24397489)) and on uniqueness within an enclosure
  ([24430572](https://doi.org/10.5281/zenodo.24430572)). It does not claim that the solution is the one known
  numerically as Hunter (A). We have not checked the proofs. *Start here:* our two existence engines, built for a
  solution through a sonic point matched to a regular centre. *Ceiling:* an existence proof for the first Hunter
  solution.
- **Stiff matter: does the solution survive past k ≈ 0.89.** For pressure p = kρ with k above about 0.89 the sonic
  point changes character, and published numerical studies give different pictures (Maison 1995: up to k ≈ 0.888; Neilsen and Choptuik, as reported by a review: up to 1). *Status:* UNTESTED. *Start here:*
  `code/engine/cert/run_v32.py`, `code/b5/close_b5.py`, paper.md Section 11. *Ceiling:* a proof that settles which
  numerical picture is right.
- **Is the solution alone in its box.** *Status:* UNTESTED. *Start here:* paper.md Section 11 and CLAIMS.md (claim C4):
  a derivative bound on the tail of the matching map, and the node-segment gap of the blind proof. *Ceiling:* local
  uniqueness, which would also make the blind 13-digit growth rate a statement about the same solution as the main
  count.
- **The Far Wall as a tool for other problems.** Measuring errors along the natural wave directions (one error term fell
  from 1.65e-2 to 1.43e-7) and the Far Wall may carry over to other certified eigenvalue problems with a large
  parameter. *Status:* UNTESTED. *Start here:* paper.md Sections 6.1 and 7; `code/engine/cert/fw_cert3.py`,
  `code/engine/cert/fw_tail2.py`.

Each door is written out in full in [TECHNICAL.md](TECHNICAL.md), "Open doors".

## Loose ends

- **Two proofs, possibly two solutions.** Local uniqueness is not proved, so the 19-digit agreement of the two
  existence proofs and the 13-digit blind growth rate are not claimed to be about the same solution. Other analytic,
  centre-regular solutions with one zero of the velocity near the node segment of the sonic line are not excluded
  (a disclosed gap of the blind proof).
- **The blind growth-rate test pinned its instruments after the run**; this is disclosed in its bar.
- **The count has no exact-solution positive control.** The planned control (the k = 1/2 Friedmann solution) failed as
  an instrument during the build and is not part of the sealed count. The far leg of the blind proof also has no
  exact-solution control.
- **Digits.** The first engine certifies κ\* to about 10 significant digits; the 13-digit enclosure comes from the blind
  second implementation alone, on its own solution.
- **Three observations about the old papers.** KHA's printed eq. (18) third line looks like a misprint;
  HKA's printed gauge mode 0.35699 looks like a dropped digit of 0.356992; Evans and Coleman's printed m/r and Ω sit
  0.25% and 4% above both of our implementations, cause untested.
- **The release text had one internal referee round** (READY WITH FIXES, fixes applied); prior-art refresh to
  16 November 2026. The referee file it names, `seats/REFEREE-RELEASE.md`, is not shipped in this repository.
- **The blind seats' disclosures** (what each saw, and what not) are listed in paper.md, Section 9.

## Start here

1. **Two minutes.** Read "In plain words" and look at the counting picture: one half-turn means one way to fall.
2. **Twenty minutes.** Run `python tools/reproduce.py --tier quick` (about 20 minutes; last line
   `[reproduce] ALL CHECKS PASS`) and read [SCORECARD.md](SCORECARD.md), failures included.
3. **The real thing.** [paper.md](paper.md) states the results with exact hypotheses and writes out the main
   estimates; [CLAIMS.md](CLAIMS.md) gives every claim's status and every number's source file;
   [TECHNICAL.md](TECHNICAL.md) has the full specialist summary and two more figures.

## How it works

```mermaid
flowchart LR
  A[Self-similar equations: a 3-D ODE with a sonic point] --> B[Proof 1: Taylor models + fixed-point test]
  A --> C[Proof 2, blind: Chebyshev series + sign-change theorem]
  B --> D[Solution exists; the two proofs agree to 19 digits]
  C --> D
  D --> E[Linear modes: one function D of the growth rate kappa]
  E --> F[Remove the fake coordinate mode exactly]
  F --> G[Count zeros on a half-disc of radius 40: one]
  F --> H[Far Wall: no zeros with abs kappa at least 40]
  G --> I[Exactly one way to fall; gamma = 1/kappa*]
  H --> I
```

Because the solution keeps its shape while it shrinks, the field equations become ordinary differential equations in
one variable. They have a special point where the fluid moves at the speed of sound relative to the shrinking pattern.
The solution must pass through that point smoothly and be regular at the centre; we trap it in a tiny box and prove
that a solution lies in the box. Small disturbances grow like e^(κs); one complex function D(κ) has the physical growth
rates as its zeros, and counting how many times D winds around zero along the half-circle gives the number of growing
modes inside. Measuring errors along the natural directions of the waves shrank one key error term from 1.65e-2 to
1.43e-7: the first counting design needed 21.5 hours, the sealed count ran in 63 minutes.

## Reproduce and reuse

From the repository root (Python 3.11, python-flint 0.9.0):

```
python tools/check_pins.py
python tools/reproduce.py --tier quick
python tools/reproduce.py --tier full
```

`check_pins.py` checks every sealed file against its ledger pin and every file against `MANIFEST.sha256`. The quick
tier (about 20 minutes) runs the E5 controls, the blind B5 closure, the Far Wall tail and κ\*; the full tier (about
5 hours) runs everything, with every data file regenerated from source. Expected last line:
`[reproduce] ALL CHECKS PASS`. Loading a pickle can execute code: the full tier never loads the shipped pickles (it
regenerates them), and the quick tier loads them only after their sha256 matches the pin. Details:
[tools/reproduce.md](tools/reproduce.md).

**Reuse.** Certified invariant manifolds through a sonic point; a gauge-deflated Evans-type function for self-similar
problems; a Far Wall recipe that turns "no eigenvalue at large \|κ\|" into finitely many interval inequalities.

## Credit and prior work

- **Not new.** The solution, its exponent and the uniqueness of the relevant mode are numerical results of Evans and
  Coleman (1994), Koike, Hara and Adachi (1995), Hara, Koike and Adachi (1996, κ = 2.8105525488) and Maison (1995).
  Hara, Koike and Adachi (1996) asserted existence via a shooting argument and proposed a computer-assisted proof.
- **Method precedents.** A frequency split (analytic bounds at the extremes, interval arithmetic in between) has a
  Newtonian precedent (Guo, Hadžić, Jang, Schrecker 2025), and the Choptuik (echoing) mode count was done by Gonçalves
  (2026). Existence proofs for two other self-similar critical solutions are by Bizoń-Wasserman and
  Reiterer-Trubowitz.
- **What we found no earlier version of** (prior-art search refreshed to 16 November 2026): an interval-arithmetic
  certificate of existence of this solution; an existence proof for a self-similar critical solution of a perfect
  fluid; a certified mode count for a continuously self-similar critical solution of gravitational collapse.

## Words you will meet

- **Critical solution**: the solution sitting exactly on the boundary between collapse to a black hole and dispersal.
- **Self-similar**: keeps its shape while it shrinks; here continuously, as opposed to the "echoing" Choptuik solution
  of a scalar field.
- **Sonic point**: where the fluid moves at the speed of sound relative to the shrinking pattern; the solution must be
  smooth (analytic) there.
- **Mode, growth rate κ**: a small disturbance that grows like e^(κs); Re κ > 0 means it grows.
- **Gauge mode**: a fake mode caused by the freedom to shift the clock; it is removed exactly.
- **Critical exponent γ**: 1/κ\* for the single growing mode; numerically it controls how small black holes get near
  the threshold.
- **Ball arithmetic**: every number carries a guaranteed error radius, so results are bounds.
- **Far Wall**: our proof that no mode exists with \|κ\| ≥ 40.
- **Sealed test**: a prediction and its pass bar, hashed before the run and scored as written.
- **Seat**: a separate internal working session of the lab with its own files. Referee seats and blind seats are
  internal checks, not external peer review.

## How to cite

```
Moki & Julio (2026). A certified Evans-Coleman critical solution: existence, one growing spherical mode, and its exponent. Version 1.0.2. Zenodo. https://doi.org/10.5281/zenodo.24303877
```

The DOI always resolves to the newest archived version. Version 1.0.2 is
[10.5281/zenodo.24327088](https://doi.org/10.5281/zenodo.24327088); version 1.0 is
[10.5281/zenodo.24303878](https://doi.org/10.5281/zenodo.24303878). Machine-readable: [CITATION.cff](CITATION.cff).
Text and data: CC BY 4.0 (`LICENSE`). Code: MIT (`LICENSE-CODE`).

v1.0.1: adds Open doors and figures; no change to the certified results.
v1.0.2: privacy correction (2026-11-17): two path-patch entries redacted (see PATCHES.md); no change to the certified results.

## Related projects

- [certified-page-instanton](https://github.com/Hashirama1337s/certified-page-instanton): another one-unstable-mode count, for the Page instanton (a Lambda>0 Einstein instanton), proved with two replayable certificates (DOI 10.5281/zenodo.24638248).
- [certified-quantum-ball](https://github.com/Hashirama1337s/certified-quantum-ball): the certified one-loop quantum push on the Evans-Coleman critical solution, and its sign (toward trapping)
- [certified-page-time](https://github.com/Hashirama1337s/certified-page-time): certified Page evaporation constants (entropy ratio and Page time) of a Schwarzschild black hole emitting photons and gravitons
- [certified-bowen-york-spin](https://github.com/Hashirama1337s/certified-bowen-york-spin): the certified spin ceiling of Bowen-York black holes
- [certified-kummer-k3](https://github.com/Hashirama1337s/certified-kummer-k3): a certified closeness bound for a Kummer K3 surface
- [certified-chen-lebrun-weber](https://github.com/Hashirama1337s/certified-chen-lebrun-weber): a certified approximation of the Chen-LeBrun-Weber Einstein metric
- All projects: [the Moki & Julio lab map](https://github.com/Hashirama1337s)

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
