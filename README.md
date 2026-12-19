# PC-1147: Disk-Like Global Surfaces of Section for All Subcritical Collision-Regularized Planar Restricted Three-Body Flows

This repository provides a complete computer-assisted mathematical resolution of **PC-1147** (*Disk-like global surfaces of section for subcritical collision-regularized three-body flows*, Birkhoff's 1915 global disk-section conjecture across all finite mass ratios and all subcritical energies), accompanied by a Lean 4.35.0 formalization of supporting algebraic lemmas and a standalone Python verifier.

## Main Result

**Theorem.** In the planar circular restricted three-body problem with primaries of mass fractions $\mu$ and $1-\mu$ ($0 < \mu < 1$), for **every** mass ratio $\mu \in (0, 1)$, **every** strictly subcritical rotating-frame energy $E < E_1(\mu)$ below the first collinear Lagrange value $L_1$, and **either** bounded Hill region, the Levi–Civita collision-regularized flow on the $S^3$ double cover admits a **smooth embedded disk-like global surface of section** bounded by a simple lifted retrograde periodic orbit, whose interior is everywhere transverse to the flow and is intersected in both forward and backward time by every trajectory outside the binding (including collision orbits).

The theorem constructs one explicit binding and disk section per system; it makes no claim of uniqueness of the binding, of a section for every retrograde orbit, or of smooth return-map extension at the binding.

### Proof Architecture (`PROOF.md` & `verify_pc1147.py`)

1. **Regularization & exact force bounds (`PROOF.md` §1 & Appendix):** Levi–Civita regularization on either primary component (handling each primary's distinct shifted Jacobi parameter $c = -E - m - m^2/2$ with $c - C = E_1 - E > 0$) yields smooth global flow equations and sharp angular/radial force bounds certified via exact integer polynomial positivity (`verify_pc1147.py`).
2. **Retrograde periodic graph via Fourier fixed point (`PROOF.md` §§2–3):** A coupled $\ell^1$ Fourier contraction / Schauder fixed-point scheme resolves the mode-1 small denominator cleanly across the entire range $(p, e) \in (0, 1) \times (0, e_c(p))$ (including arbitrarily negative energies $e \downarrow 0$), producing a smooth simple lifted periodic orbit upstairs.
3. **Global angular drift & finite parameter cover (`PROOF.md` §§4–5):** High-precision outward-rounded arithmetic (`verify_pc1147.py`, pure Python stdlib `Decimal` at 80 digits with `ROUND_CEILING`, verified independently with exact rational arithmetic) partitions the full $(p, e)$ parameter rectangle into **152 accepted boxes** and **62 rigorously excluded inadmissible boxes** (0 undecided boxes), certifying strictly negative angular velocity of a corrected complex velocity $\widehat{w}$ everywhere off the binding — including inner neighborhood of the binding, outer panels up to the zero-velocity boundary, and a smooth cutoff at collision.
4. **Embedded smooth disk & two-sided global return (`PROOF.md` §6):** An explicit global diffeomorphism onto $S^3$ sends each constant-phase page to a smooth embedded disk bounded once by the simple lifted orbit; the uniform strict angular drift floor guarantees transverse interior hits in finite forward and backward time for every orbit outside the binding.

## Verification Scope

> **Checker note:** Although the problem index lists `has_checker: true`, no public `Challenge.lean`/`Solution.lean` comparator is specified for this problem. Accordingly, `PC1147.lean` formalizes six core algebraic lemmas (`phase_product`, `phase_reduction`, `mode_inverse`, `radial_monotone`, `inner_quadratic`, and `interval_cost`) rather than a full end-to-end formalization of the Fourier fixed point, finite parameter cover, or $S^3$ diffeomorphism. The complete mathematical and computer-assisted proof resides in `PROOF.md` and `verify_pc1147.py`.

## Repository Contents

- `PROOF.md` — Complete self-contained mathematical proof (§§1–6 & Appendix).
- `PC1147.lean` — Lean 4.35.0 / Mathlib formalization of 6 supporting algebraic lemmas (zero `sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only).
- `verify_pc1147.py` — Pure Python 3 standard-library verifier checking the exact integer polynomial positivity identities and certifying all 152 accepted boxes and 62 exclusions across the complete subcritical parameter range.
- `check_lean.sh`, `lakefile.toml`, `lean-toolchain`, `lake-manifest.json` — Reproducible Lean 4.35.0 build configuration.
- `outputs/verification_output.txt` — Recorded verification transcript.
- `trace/session_trace.jsonl` & `AI_TRAJECTORY.md` — Redacted chronological UTC session trajectory.
- `SHA256SUMS.txt` — SHA-256 manifest of repository artifacts.

## Offline Reproduction

```sh
sh check_lean.sh
python3 -I -B verify_pc1147.py
shasum -a 256 -c SHA256SUMS.txt
```
