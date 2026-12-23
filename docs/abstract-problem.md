# The problem. (Revision 3, consolidated)

---

## About this revision

Revision 3 consolidates revisions 2.1–2.39 into one reading order. The mathematics is unchanged
from `abstract-problem-v2.md`, and every result keeps the label it had there. What changed is the
layout:
- this front section, with one table of where every problem stands, replaces the accumulated
  revision notes;
- inside §8, each problem's statement is followed by its results in the order they were
  obtained. Each result block carries its revision number as a tag (for example **[Rev. 2.36]**),
  so cross-references such as "revision 2.27" still resolve;
- statements that later revisions overtook ("untouched", "still open") carry a pointer to the
  result that overtook them;
- the old planning tiers and the revision-by-revision notes and results table are kept verbatim
  in Appendix B.

Results added after the consolidation are tagged **[Rev. 3.x]**. *Revision 3.1* answers the
lumpability half of C2. It gives a computable, uniform-in-time certificate whose partition factor
is a start-free index (C2.2), plus an entropy form (C2.3). It also shows that a lumped chain's
slowest rate can only be too fast (C2.4): energy-basin partitions overestimate it 2.2–2.5 times by
recrossing, and no merge of basins certifies them from improbable starts.
*Revision 3.2* replaces basins by core sets and committors. The slow rate becomes exact to 4–5 digits,
with a two-sided Kato–Temple bracket (C2.7). Errors from improbable starts fall from 0.5–0.7 to
0.002–0.03. A mode-resolved certificate (C2.5–C2.6) covers the design, though `χ²` makes it vacuous
from improbable starts.
*Revision 3.3* removes `χ²` from C2. A corrector `w = Q⁺h` gives a bound that holds for every start
at once (C2.8): two cores at `β = 3` are certified to 3% from any start. Committors reduce to
sub-products on fibres (C2.9), and surrogates are certified as they are. For G5 (ζ′), a gap certificate
becomes an entropy-decay rate at an extensive loss (G5.14), and a weighted decomposition gives the gap
from block data (G5.15′). The long end of the quench is then certified from extensive inputs, though
16–60 times later than the true relaxation.
*Revision 3.4* factorises entropy over the nesting tree (G5.17). The local constants beat the global
bound 3–4.5 times, but top-level arc sets are fast variables and the coupling loses 200–500 times.
A simpler route works instead: through `log(1 + χ²)`, the gap certifies the long end at 3.4 times the
true time (G5.16). For B1, outer reference laws carried by the outer semigroup give a rank-2
certificate in the middle window (B1.8). It is 100–25,000 times sharper than before and does not grow
with the region size, though it uses the law's boundary density.
*Revision 3.5* reduces the gap problem to weighted Poincaré constants. Every segment chain splits
by its first position into a star of sub-chains and products (G5.18), so a gap recursion over `O(n³)` chains
exists. With the plain constants its loss compounds, to 10⁻⁸–10⁻¹² of the true gap at 17 bases. With exact
weighted constants it stays within 10–50 times (G5.19). Product blocks reduce to closed regions without
loss (G5.20), but the general recursion for weighted constants still compounds, by about 2.5 times per
level (G5.21).
*Revision 3.6* makes the certificate fully recursive (G5.22). It is sound and polynomial, but at 17
bases it is only 3·10⁻⁷ (`β` = 1) and 10⁻⁸ (`β` = 2) of the true gap. The error enters in one place:
the exit constants of blocks whose first position is unpaired, over-estimated by about 5× per position.
Those exit weights are spiky, but their exact constants stay within 2–3× of `mean(w)/λ_B`. So the open
problem is now a single spread bound.

Markers kept from revision 2:
- **[Corrected]** fixes an error in a statement or proof of the original;
- **[Reframed]** changes a definition or the problem statement;
- **[New result]** is a theorem with a proof that was not in the original.

Every result was checked numerically, by exact enumeration where the state space allows it and by
recursions beyond that. The scripts are in `checks/` (Appendix A).

## Where things stand

Of the 31 problems in §8, 25 have substantive results, and every lettered problem has been worked
on. The table gives each problem's status, the results that carry it, and what is still open.

| Problem | Status | Main results | Still open |
| --- | --- | --- | --- |
| A1 transient certificate | answered | A1.1–A1.3 | — |
| A1′ localising `M` | answered | A1.4–A1.5 | — |
| A1″ the constants | largely answered: within 3–5× of the true error | A1.6–A1.9 | A1‴: convergence rate at long horizons (A1.10–A1.12 give a slow one) |
| A2 frozen-separator defect | answered | A2.1–A2.3 | — |
| A3 goal-oriented certificates | answered: negative on cost, positive on certificates | A3.1–A3.6 | an adjoint class smaller than the primal; the long-time gap of A3.3 |
| A4 conditioning in the data | answered | A4.1–A4.4, A3.5–A3.6 | a uniform-in-time form for `π′ ≠ π` |
| A5 signed low-rank certificates | answered | A5.1–A5.5 | cancellation between steps |
| B1 rank across a separator event | partly answered; B1.6 certified a posteriori for one-sided anchors | B1.1–B1.8 | an a priori bound on the re-entry non-flatness; two-sided anchors |
| B2 separator selection | answered | B2.1, B2.3–B2.4 | a greedy guarantee under the Gibbs constraint; the truncated objective |
| B3 the kinetic support | answered | B3.1–B3.2 | approximation hardness for the unrestricted barrier |
| C0 artefact of the move set? | answered | C0.1–C0.2 | an edge-weighted a posteriori version |
| C1 complexity of P | answered along the natural route | Proposition 2.1, C1.1 | an a priori transient lower bound on the width |
| C2 adiabatic–quench crossover | answered: lumping certified (C2.2–C2.4); core sets with two-sided slow rates (C2.5–C2.7); a start-free certificate (C2.8); committors on fibres (C2.9) | C2.1–C2.9 | a decaying certificate across the initial layer; committors for cores that couple many regions |
| C3 beyond non-crossing | answered for fixed anchors | C3.1–C3.3 | the transient law under a crossing budget; non-additive energies; choosing anchors |
| D1 retirement | answered | D1.1–D1.5 | certificates for regions too large to enumerate (A1‴) |
| D2 a priori cost | answered | D2.1–D2.7 | a polynomial search over `E_ε` for the truncated objective; the transient version (B1) |
| D3 a kinetic width | answered one-sidedly | D3.1–D3.2 | an a priori transient lower bound; the §7 instance |
| E1 laminar generalisation | (i)–(ii) answered | E1.1 | (iii), which is C3 |
| E2 endogenous schedule | answered | E2.1 | — |
| E3 without reversibility | answered in part | E3.1–E3.3 | an exact representation under generic driving |
| E4 fast-coupling reduction | answered | E4.1 | a time-uniform certificate |
| F1 accumulation across the schedule | bound proved | F1.1 | the damping constant |
| F2 query complexity | answered | F2.1–F2.6 | signed rank 2; basins and laws off a fibre |
| F3 path functionals | answered | F3.1–F3.7 | the rank of the killed law; off a fibre |
| F4 identifiability | answered for linear readouts and a known generator | F4.1–F4.2 | an unknown generator; design under noise |
| F5 the object wanted | answered | F5.1 | configuration-dependent stopping |
| G1 which decomposition | partly answered | G1.1–G1.5 | a theorem behind the equilibrium-predicts-transient rule |
| G2 discrete or continuous | equilibrium answered; transient partly | G2.1–G2.8 | a recursive family linear in the number of cuts; moments without enumeration |
| G3 truncate or project | by-product of G2 | G2.3–G2.4 via G2.7–G2.8 | a direct treatment |
| G4 primal or dual | by-product of A3 | A3.2′ | a direct treatment |
| G5 Markov or memory | answered for the reversible model; quench certified at short times; long end certified at 3.4× the true time from the gap; a polynomial gap recursion, sound but compounding; the loss located in one block type | G5.1–G5.22 | (ε) a cluster recursion polynomial in `j`; (ζ⁶) a spread bound for the exit weights of `U` blocks |

**The open items worth most, in order.**
1. **G5 (ζ⁶): a spread bound for `U`-block exit weights.** The fully recursive gap certificate (G5.22) is
   sound and polynomial. All of its compounding comes from over-estimating the exit constants of the
   "first position unpaired" blocks; exact ones are within 2–3× of `mean(w)/λ_U`.
2. **B1 (α″): an a priori bound on the re-entry non-flatness.** B1.8 certifies rank 2 in the middle
   window to `10⁻⁴`–`10⁻²`, size-independently, but uses the law's boundary density.
3. **C2 (γ′): a certificate that decays across the initial layer.** C2.8 certifies every start, but
   uniformly in time.
4. **E3 under generic driving.** A tree-structured analogue of the matrix product ansatz over the
   nesting forest is the natural candidate.
5. **A1‴ and D1 (α): certificates that converge at long horizons for regions too large to
   enumerate.**
6. Sharpenings: F2 at signed rank 2, approximation hardness for B3, a transient lower bound for D3,
   and the transient law of C3.

**Corrections to the original.**

| # | Where | Issue | Fix |
|---|---|---|---|
| 1 | Abstract, §1.2 | the exponential base for `θ = 3` is `≈ 2.2888` (Stein–Waterman), not `2.27`; `2.27` is the finite-`n` ratio at `n = 200`, still carrying the `n^{−3/2}` prefactor | stated correctly |
| 2 | §1.3, T1 | **face additivity alone does not make `Z_n` polynomial-time.** With an arbitrary face weight, computing `Z_n` is `#P`-hard (Proposition T1.2). The `O(n³)` claim needs a *regularity* condition on multiloop and exterior faces, which is the McCaskill condition | assumption S2 split into S2a (additivity: all of §4) and S2b (regularity: T1 only); Theorem T1.1 states exactly what is needed |
| 3 | Thm 4, §5.1 | `ε_eq = 1 − π(T)` is the **total-variation** distance; the `L¹` distance is `2(1 − π(T))`. The certificate `slack + Σ ε_eq` mixes `L¹` and TV terms | factor 2 restored; `certified_outside` now returns the L1 figure, and `examples/07_certificate_audit.py` shows the bare weight was a violated bound at `tol = 1e-2`, `t = 1` |
| 4 | Problem P | as literally posed (output an explicit vector, sub-exponential in `N`) **P is impossible**: for `w ≡ 0` every `ε`-accurate vector needs exponentially many entries (Proposition 2.1), and the anchored product class collapses to a flat vector too | P reformulated as P′ (succinct output class, cost measured against an instance width) and P_f (functionals) |
| 5 | B3, C1 | the NP-hardness in the literature is for **direct** paths (no temporary arcs) under the arc-counting energy. The unrestricted barrier `B(A)`, which allows temporary arcs, is not known to be NP-hard | claims narrowed (§10) |
| 6 | G1 | "bounded nesting depth" is not a mild restriction here: every base pair of a helix adds one level of nesting, so realistic depths are tens. The a priori bond-dimension bound is also false unless `w` is finite-state | G1 restated |
| 7 | Lemma 2 proof | "the elements `x ∈ B_a` owns all lie in `P_a`" is false when `x` encloses an anchor arc | wording fixed; conclusion unaffected |
| 8 | §5 item 2 | Richardson extrapolation of backward Euler is L-stable but **not positivity-preserving** (its stability function is negative at, e.g., `z = −10`) | noted; the implementation clipped the undershoot silently, and now charges what the clip removes to the reported error |
| 9 | §5.1 | for a sub-probability joint of mass `m`, the product of its two marginals has mass `m²`; the mass-preserving rank-one surrogate is `p_in ⊗ p_out / m` | noted; **checked: the implementation is correct.** `promote` divides the joint by `held` before measuring, so both it and `p_in ⊗ p_out` have mass 1, and `held` is carried by exactly one factor |
| 10 | throughout | the problem count (29) disagreed with "twenty-four" and "fifteen" in the text; §10 was cited but missing; three tables were broken by unescaped `\|` | fixed; §10 written |

---

## Abstract

Let `Σ` be a finite alphabet, `R ⊆ Σ × Σ` symmetric, `θ ∈ ℕ`, and `c : [N] → Σ` a word. For
each `n ≤ N` let `S_n` be the set of **non-crossing partial matchings** of `[n]` whose
elements `{i,j}` satisfy `j − i − 1 ≥ θ` and `(c(i), c(j)) ∈ R`; `|S_n|` grows exponentially
(base `≈ 2.2888` for `θ = 3` and `R` total). Let `H : S_n → ℝ` be **additive over the faces
of the nesting forest**, with *regular* multiloop and exterior weights where polynomial-time
statics are needed, let `π ∝ e^{−βH}`, and let `Q_n` be the generator of the reversible chain
whose moves insert or delete one element. The spaces are nested, `S_n ⊂ S_{n+1}`, and a
schedule advances `n` in time.

**Problem P** (as originally posed). Compute `p_n(t)`, the law at each length, to
`‖·‖₁ ≤ ε`, *with a computable a-posteriori bound*, in time sub-exponential in `N`.
**[Reframed]** Proposition 2.1 shows that this is impossible for an explicit output vector.
The revised problem P′ (§2) asks for a *succinct* representation, whose cost is measured
against an instance width; the variant P_f asks only for certified functionals.

Three structural facts make this more than a generic master equation, and all three are
consequences of the definitions (T1 also needs the regularity condition S2b). **(T1)**
`Z_n = Σ e^{−βH}` is computable in `O(n³)` without enumeration, conditionally as well as unconditionally, so `π` can be interrogated
exactly while `p_n(t)` cannot. **(T2)** `H` is additive across any element of the matching.
**(T3)** Non-crossing means a present element *separates the remaining admissible elements*,
so conditioning on it yields an exact Cartesian product.

From these: conditional on a set of elements, the generator is a **Kronecker sum** and the
semigroup a **tensor product** (Theorem 3), so a rank-one law is propagated exactly on a
fibre at cost `Σ_a |S[P_a]|` in place of `∏_a |S[P_a]|`; an anchored interior region's
generator is **independent of `n`** (Corollary 3.1), so it is sealed against the schedule;
and the minimum support for a given `ε` is bounded *above and below* by Rényi entropies
computable from `Z(αβ)` (Theorem D2.1). The method is therefore an *adaptive, certified, conditionally-Kronecker*
integrator. Measured: 3.1× over a flat solver at 82 positions, growing with `n`; nothing at
all on instances whose equilibrium marginals are diffuse, which §7 predicts from the
statement alone.

None of the three theorems is new (§10): Lemmas 1–2 are the standard non-crossing recursion
and loop decomposition, and Theorem 3 is the local term of a stochastic automata network.
What may be new is that the components are **not declared by the model** but discovered at
runtime from the state space's combinatorics, change while the computation runs, and carry a
price computed rather than bounded.

**Status.** In the original, two of the facts the method reports a certificate from were not
theorems (A1, A2). Both are now theorems with computable bounds (A1.1–A1.12, A2.1–A2.3). §8
states **thirty-one open problems in seven groups**: what the number means, what to store, how
hard the problem is, what can be deleted, what happens when the potential is itself a state, what
the output is for, and whether the formulation is forced at all. Twenty-five now have substantive
results; the table at the front of this document says which, and what is still open in each.

---



## 1. The objects

Fix once and for all:

- a finite **alphabet** `Σ`;
- a symmetric **compatibility relation** `R ⊆ Σ × Σ`;
- a **gap** `θ ∈ ℕ`;
- an inverse temperature `β > 0` and a rate scale `κ > 0`;
- a **face weight** `w`, defined in §1.3.

These five are the entire input. Nothing else in this document depends on them.

### 1.1 Ground set and configuration space

A **word** is a map `c : [n] → Σ`, where `[n] = {1, …, n}`. Given `c`, the **ground set** is

```
E_n  =  { {i, j} ⊆ [n] :  j − i − 1 ≥ θ  and  (c(i), c(j)) ∈ R }
```

A set `A ⊆ E_n` is a **configuration** if it is

- a *matching*: no position lies in two elements of `A`; and
- *non-crossing*: there are no `{i,j}, {k,l} ∈ A` with `i < k < j < l`.

Write `S_n(c)` for the set of configurations, or `S_n` when `c` is fixed. Elements of a
configuration are **arcs**. `S_n` is a finite set containing the empty configuration.

Two remarks on what has *not* been assumed. The non-crossing condition is imposed here as
part of the definition of the state space; dropping it (allowing `i < k < j < l`) is a
well-defined and strictly larger problem to which nothing in §3–§4 applies, and which is
the subject of a separate line of work. And `w` has not yet been constrained at all — it
is constrained in §1.3, and that constraint is the second of the three things that make
the problem tractable.

**[Reframed] A useful equivalent description.** Call two elements of `E_n` *in conflict* if
they share a position or cross, and let `G_n` be the conflict graph on `E_n`. Then `S_n` is
exactly the family of **independent sets of `G_n`**: being a matching and being non-crossing
are both pairwise conditions. So `S_n` is down-closed (an abstract simplicial complex). Its
move graph (§1.4) is the Hasse diagram of inclusion, and `Q_n` is a Metropolis-type
**Glauber dynamics for a hard-core gas on `G_n`** whose activities are replaced by face
weights. If all positions are drawn on a circle, `G_n` is a circle graph plus shared-endpoint
edges. This identification places the model inside a large literature on Glauber dynamics
for independent-set models (§10) and makes the down-closedness used in §1.4 immediate.

### 1.2 Counting

`|S_n|` grows exponentially. With `Σ` a single letter and `R` total (so `E_n` is every
pair at distance `> θ`), `|S_n|` satisfies

```
f(0) = 1,    f(n) = f(n−1) + Σ_{j = θ+2}^{n} f(j−2) · f(n−j)
```

— condition on whether position 1 is free, and if not, on its partner `j`, which splits
`[n]` into an interior `{2, …, j−1}` and an exterior `{j+1, …, n}` that are independent
and mutually non-crossing. (That splitting argument is the whole of §4 in embryo.) For
`θ = 0` this is the Motzkin numbers, `f(n+1)/f(n) → 3`. For `θ = 3` (recomputed exactly,
`checks/counting.py`; the table is correct):

| `n` | `\|S_n\|` | `f(n)/f(n−1)` |
|---|---|---|
| 10 | 6.5 × 10¹ | 2.031 |
| 20 | 1.07 × 10⁵ | 2.137 |
| 30 | 2.41 × 10⁸ | 2.183 |
| 50 | 1.81 × 10¹⁵ | 2.223 |
| 100 | 6.32 × 10³² | 2.255 |
| 200 | 2.07 × 10⁶⁸ | 2.272 |

**[Corrected]** The ratio column converges slowly, because `f(n) ∼ C n^{−3/2} γ^n`, so
`f(n)/f(n−1) ≈ γ(1 − 3/(2n))`. Correcting for the prefactor gives `γ = 2.2888…` (already
`2.28897` from the `n = 200` ratio and `2.28880` at `n = 2000`). This is the classical
constant for secondary structures with minimum hairpin 3 (Stein–Waterman 1979;
Hofacker–Schuster–Stadler 1998). The abstract's `≈ 2.27` is the finite-`n` ratio, not the base.

A real `R` on a real word cuts the base of the exponential — typically to somewhere near
`1.5`–`1.8` — and changes nothing structural. At `n = 200` the state space has more
elements than one could index, let alone store a vector over.

### 1.3 The potential

This is the assumption that does the work, and it is worth stating slowly.

Let `A ∈ S_n`. For a position `k ∉ ⋃A`, define `owner(k)` to be the arc of `A` that
contains `k` and is innermost among those that do (`⊥` if none contains it). Extend
`owner` to arcs: for `a ∈ A`, `owner(a)` is the innermost arc of `A` strictly containing
`a`, or `⊥`. Then the **faces** of `A` are the fibres of `owner`, each tagged with the arc
that defines it:

```
F_a(A)  =  {a} ∪ owner⁻¹(a)        for a ∈ A
F_⊥(A)  =  owner⁻¹(⊥)              the exterior face
```

Each face is a finite set of positions and arcs. The non-crossing condition is what makes
`owner` well defined: without it an element can be "inside" two arcs that are inside
neither.

**Assumption (face additivity).** There is a function `w`, from faces to `ℝ`, depending on
a face only through the sorted sequence of positions it involves and the letters `c`
assigns to them, such that the potential is

```
H(A)  =  Σ_{faces F of A}  w(F)
```

This is strictly weaker than "`H` is a sum over arcs" and strictly stronger than
"`H` is arbitrary". It is the statement that the potential is *local with respect to the
nesting forest*. Equivalently, and this is the form used in §4: `H` is a Markov random
field whose dependency structure is the nesting forest of `A`, with cliques = faces.

**[Corrected] Additivity is not enough for T1.** Call the assumption above **S2a**. It is all
that Lemma 2, Theorem 3 and Corollary 3.1 use. It does **not** make `Z_n` polynomial-time:
a single face (the exterior face, say) can carry an arbitrary function of its whole
arrangement of children, and Proposition T1.2 turns that into a `#P`-hard count. The
dynamic program of T1 needs a second condition, which the nearest-neighbour model satisfies
by design:

**Assumption S2b (regular face weights).** Classify faces by the number of child arcs.
- *Hairpin faces* (no child): `w` is an arbitrary function of the closing arc `(i, j)` and
  the letters `c(i..j)`, computable in time `τ`.
- *Interior faces* (exactly one child `(k, l)`): `w` is an arbitrary function of
  `(i, j, k, l)` and the letters involved, provided the loop size `(k−i−1) + (j−l−1)` is at
  most a constant `L`. Larger interior loops are scored by the multiloop rule below.
- *Multiloop faces* (two or more children) *and the exterior face*: `w(F)` is computed by a
  deterministic weighted finite automaton with `s` states. The automaton reads the face's
  boundary from left to right, one symbol per free position (its letter) and one per child
  arc (its two letters and a bounded window of neighbours), and `w(F)` is the sum of the
  transition weights. The affine multiloop rule
  `a + b·(#branches) + c·(#unpaired)`, with or without dangles, is the case `s = O(1)`.

Under S2a + S2b, Theorem T1.1 gives `Z_n` in `O(n²τ + n²L² + s² n³)`.

Define the Gibbs measure and its normaliser

```
π(A)  =  exp(−β H(A)) / Z_n,        Z_n  =  Σ_{A ∈ S_n} exp(−β H(A))
```

### 1.4 The move graph and the generator

Let the **move graph** on `S_n` have an edge `A ↔ A ∪ {e}` whenever `A, A ∪ {e} ∈ S_n` and
`e ∉ A`. Single-element insertion and deletion; nothing else. Two facts about this choice,
both cheap and both load-bearing:

- it is **symmetric by construction** — the inverse of an insertion is the deletion of the
  same element, so the move graph is undirected with no case analysis;
- it **connects** `S_n` — any configuration reaches `∅` by deleting arcs one at a time,
  and every intermediate set is still a non-crossing matching.

(The first point is not automatic for richer move sets. A move set defined at the level of
*maximal runs* of nested arcs — the natural "helix" move — is not self-inverse: measured on
one 40-position instance, 119 of 1155 edges existed in one direction only, which destroys
reversibility before any rate is chosen. That is a theorem-shaped reason to prefer the
single-element move set, not a taste.)

Fix a rate function `r : ℝ → (0, ∞)` with

```
r(Δ) / r(−Δ)  =  exp(−β Δ)
```

— Metropolis, `r(Δ) = κ · exp(−β max(0, Δ))`, is the choice in the implementation. Define
the generator `Q_n` on `S_n` by

```
Q_n(A, B)  =  r(H(B) − H(A))        for A ↔ B an edge
Q_n(A, A)  =  − Σ_{B ≠ A} Q_n(A, B)
Q_n(A, B)  =  0                     otherwise
```

Then `Q_n` is irreducible and, by the ratio condition, reversible with respect to `π`.

**Stiffness.** With `β⁻¹ ≈ 0.62` in the units of `w`, and face weights spanning roughly
`±15`, the nonzero off-diagonal entries of `Q_n` span about **eleven orders of magnitude**
(`κ = 10⁷` down to `κ e^{−15β} ≈ 3 × 10⁻⁴`). This single number dictates most of the
numerical analysis: explicit integration is hopeless, the matrix is far from normal, and
any method that is not L-stable will produce negative probabilities.

### 1.5 The schedule

The problem is not posed on one `S_n`. Let `c : [N] → Σ` and let `c_n` be its restriction
to `[n]`. Then

```
E_n ⊆ E_{n+1},        S_n ⊆ S_{n+1}
```

— a configuration on `[n]` is a configuration on `[n+1]` that happens to leave position
`n+1` free. Let `ι_n : S_n ↪ S_{n+1}` be that inclusion. Note that `H` is *not* invariant
under `ι_n`: adding a position changes the exterior face, so `H_{n+1}(ι_n A) ≠ H_n(A)` in
general. Also `E_{n+1} ∖ E_n` is exactly the set of admissible pairs ending at `n+1`.

A **schedule** is an increasing sequence of times `t_{n_0} < t_{n_0+1} < ⋯ < t_N`. The
process is the time-inhomogeneous Markov chain that runs `Q_n` on `S_n` during
`[t_n, t_{n+1})` and at `t_{n+1}` pushes its law forward along `ι_n`:

```
p_{n+1}(t_{n+1})  =  (ι_n)_* p_n(t_{n+1}⁻)
```

The pushforward is exact and lossless — it is an injection, so no mass is merged. **This
depends on the schedule being exogenous and deterministic**, which is assumed here and
questioned in E2: if the growth times are random with an intensity that depends on the
configuration, then `n` is correlated with `A`, "the law at length `n`" is a *conditional*
law, and the identity above acquires a size-biasing correction. All the
irreversibility of the schedule is in the fact that `S_n` is small when the chain is in it:
the law at `t_{n+1}` is supported on `S_n`, a set whose `π_{n+1}`-mass is typically small
(it is not literally measure zero), and the
subsequent evolution has to carry it out into the larger space. This is the entire reason
the problem is not just "solve for `π_N`".

---

### 1.6 The standing assumptions, and where each is questioned

Ten choices have been made (S2 of the original is split into S2a and S2b). Each buys something specific, and each is challenged by a
numbered problem in §8 — which is the short answer to whether the structure above is forced.
It is not.

|        | Assumption                                            | What it buys                                        | Questioned by          |
| ------ | ----------------------------------------------------- | --------------------------------------------------- | ---------------------- |
| **S1** | configurations are **non-crossing**                   | Lemma 1, hence T3 and the product                   | C3, E1(iii)            |
| **S2a** | `H` is **additive over faces**                       | Lemma 2, hence T2, Theorem 3, Corollary 3.1         | E1(i)                  |
| **S2b** | multiloop/exterior weights are **regular** (§1.3)    | T1 (polynomial `Z`), hence every certificate        | Proposition T1.2       |
| **S3** | rates satisfy **detailed balance**                    | Theorem 4, T1, every certificate in the document    | E3                     |
| **S4** | moves insert or delete **one element**                | a self-inverse move graph; the product in Theorem 3 | C0                     |
| **S5** | the schedule is **exogenous and deterministic**       | `ι_n` carries the law exactly (§1.5)                | E2                     |
| **S6** | the law is a **vector over an explicit retained set** | truncation, and `ε_eq` as a computable bound        | G3                     |
| **S7** | the decomposition follows the **nesting forest**      | Corollary 1.1, Corollary 3.1                        | G1                     |
| **S8** | the deliverable is a **time-marginal**                | Problem P as posed                                  | F3, F5                 |
| **S9** | arithmetic is **exact**                               | everything, silently                                | *deliberately unposed* |

S3 deserves emphasis because it is the one whose failure is total rather than partial.
Reversibility plus locality is what makes `π` interrogable; without it there is no Gibbs
measure, `Z` is not a partition function, and T1, Theorem 4, §5.1, every certificate and
every bound in Group D fall together. Everything else in this document degrades; S3 collapses.

## 2. The problem

> **Problem P.** Given `(Σ, R, θ, β, κ, w)`, a word `c : [N] → Σ`, a schedule, and a
> tolerance `ε > 0`, compute for each `n` a vector `p̂_n` with
> 
> ```
> ‖ p̂_n − p_n(t_{n+1}⁻) ‖₁  ≤  ε
> ```
> 
> together with a **certificate**: a number computed by the algorithm, from the data it
> has, that is a valid upper bound on that `L¹` distance. Do it in time and space
> sub-exponential in `N`.

Three clauses deserve emphasis, because dropping any of them gives a problem that is
already solved and is not this one.

- **"at each `n`", not "as `t → ∞`".** The limit `p_n(∞) = π_n` is computable in `O(n³)`
  (§3, T1). Problem P is a transient problem and the equilibrium algorithm does not touch
  it.
- **"with a certificate".** Without this clause, sampling solves P: simulate the
  time-inhomogeneous chain exactly by the standard jump-chain construction and average.
  What sampling does not give is a *computed bound* — only a confidence interval on
  functionals one thought to measure in advance, with no statement about the mass sitting
  on configurations no trajectory visited. The certificate clause is what makes P a
  deterministic-numerics problem rather than a Monte-Carlo problem, and it is the only
  clause that distinguishes this formulation from the trajectory samplers that dominate
  the field.
- **"sub-exponential in `N`".** `|S_N|` is exponential (§1.2), so P is asking for a
  representation that is not a vector over `S_N`.

### 2.1 [Reframed] P is infeasible as written

The third clause cannot be met for an *explicit* vector, and the reason is the output, not the
computation.

**Proposition 2.1 (output lower bound).** Let `p` be a probability vector on a finite set,
and let `m_p(ε)` be the least number of states carrying mass `≥ 1 − ε`. Every `p̂` with
`‖p̂ − p‖₁ ≤ ε` has `|supp p̂| ≥ m_p(ε)`. If `w ≡ 0`, then for every `ε < 1` and all
sufficiently well-separated schedule times, every admissible output at length `n` has at least
`(1 − ε)|S_n| − 1` entries, which is exponential in `n` by §1.2. Moreover, for `ε < 1/2`
every anchored product representation (§5) of such a law has an empty anchor set, so it is a
flat vector.

*Proof.* `‖p̂ − p‖₁ ≥ p(supp(p̂)ᶜ) ≥ 1 − (mass of the |supp p̂| largest entries of p)`,
which gives the first claim. If `w ≡ 0`, then `π_n` is uniform on `S_n`, and
`p_n(t) → π_n` as `t → ∞` (irreducibility). So for long enough intervals `p_n(t_{n+1}⁻)` is
within any `η` of uniform, and `m(ε) ≥ (1 − ε − η)|S_n|`. For the anchored class: the map
`S ↦ S ∖ {e}` injects `{S : e ∈ S}` into `{S : e ∉ S}`, so under the uniform law every
element has marginal `≤ 1/2`, and `p(Φ_A) ≤ 1/2 + η` for any nonempty `A`. A representation
whose support lies in `Φ_A` therefore has error `≥ 1/2 − η > ε`. ∎

The same argument applies whenever the law is close to a Gibbs measure with large min-entropy.
Theorem D2.1 turns this into a computable statement: `log m_n(ε) ≥ H_∞(π_n) + log(1 − ε)`.
For long words at fixed `β`, `H_∞(π_n)` grows linearly in `n`, so explicit retained sets are
exponential in `N` for every instance whose laws ever approach equilibrium.

### 2.2 The revised problems

> **Problem P′ (succinct, width-parametrised).** Fix a representation class `𝓡` (for
> definiteness, the anchored products of §5: an anchor set together with one explicit vector
> per region; tree tensor networks over the nesting forest are the natural enlargement). Given
> the data of P, output for each `n` a member `p̂_n ∈ 𝓡` with a certificate
> `‖p̂_n − p_n(t_{n+1}⁻)‖₁ ≤ ε`, in time `poly(N, 1/ε, κ(t_N − t_0)) · g(W_𝓡(c, ε))`, where
> `W_𝓡(c, ε)` is the least possible size, over the whole schedule, of an `ε`-accurate member
> of `𝓡`. (This is D3's kinetic width, made the parameter.)

> **Problem P_f (functionals).** Given in addition a fixed finite family of functionals
> `f_1, …, f_q` (marginals, basin indicators), output numbers `y_{n,i}` with certified
> `|y_{n,i} − ⟨f_i, p_n(t_{n+1}⁻)⟩| ≤ ε`.

P′ is the honest version of what §5 attempts. P_f is what is actually consumed downstream,
and Proposition A4.1 shows it is the only version that stays meaningful once the uncertainty
in `w` is taken seriously. The original question C1 becomes: *is P′ fixed-parameter tractable
in `W`?*

---

## 3. Three gifts: T1, T2, T3

A generic finite reversible Markov chain with an exponentially large state space admits
none of the following. All three are consequences of §1.1–§1.3 and nothing else.

### T1 (gift). The normalising constant is polynomial-time

`Z_n` is a sum of exponentially many terms and is computable in `O(n³)` time and `O(n²)`
space, by dynamic programming over intervals: let `Z[i, j]` be the restricted sum over
configurations of the subword `c(i..j)`, and recurse on the fate of position `i` exactly as
in §1.2, with face additivity (T2) supplying the weight of the face that closes. The same
recursion with `w ≡ 0` gives the counts of §1.2; the same recursion run outside-in gives
the marginals `π({i,j} ∈ A)` for all pairs at once.

This is not an incidental convenience. It is the single asymmetry between the statics and
the dynamics of this model, and the whole method is built on exploiting it:

> `π` can be interrogated exactly, at any `n`, including conditionally on a partial
> configuration. `p_n(t)` cannot be interrogated at all except by the thing we are trying
> to build.

Hence every certificate in Theorem 4 and §5 is ultimately a difference between something
computed about `p` and something computed exactly about `π`.

**[Corrected] Theorem T1.1 (scope of T1).** Under S2a + S2b, `Z_n`, every restricted
partition function `Z_n(Φ_A)`, and all pair marginals `π({i,j} ∈ S)` can be computed in time
`O(n²τ + n²L² + s²n³)` and space `O(s n²)`.

*Proof sketch (McCaskill's recursion, written for S2b).* For `i < j` let `Zᵇ[i,j]` be the
weighted sum over configurations of `[i, j]` that contain the arc `(i, j)`. The face closed by
`(i, j)` is a hairpin, an interior face with one child `(k, l)`, or a multiloop. So
`Zᵇ[i,j] = e^{−β w_hp(i,j)} + Σ_{(k,l): loop size ≤ L} e^{−β w_int(i,j,k,l)} Zᵇ[k,l] + Zᵐ_{q₀→q_f}[i+1, j−1]`.
Here `Zᵐ_{q→q′}[u,v]` sums, over all ways of filling `[u, v]` with free positions and closed
children, the product of `Zᵇ` of the children and `e^{−β·(transition weights)}` of the
automaton run from state `q` to state `q′`. It obeys the left-to-right recursion
`Zᵐ_{q→q′}[u,v] = Σ_{q″} [ e^{−βω(q, c(u), q″)} Zᵐ_{q″→q′}[u+1, v] + Σ_{l} e^{−βω(q, (u,l), q″)} Zᵇ[u,l] Zᵐ_{q″→q′}[l+1, v] ]`.
Without loss of generality the automaton has one start and one final state, so for fixed
`q′` this is `O(s n)` work per entry, and `O(s² n³)` overall. The exterior face is
`Zᵐ_{q₀→q_f}[1, n]` with the exterior automaton. Restricted sums `Z_n(Φ_A)` force the arcs
of `A`: entries whose interval would cross an anchor are set to zero. Marginals follow from
the outside recursion, at the same cost. ∎

**Proposition T1.2 (face additivity alone is `#P`-hard).** There is a family of polynomial-time
computable face weights satisfying S2a, but not S2b, for which computing `Z_n` exactly is
`#P`-hard. The weights vary only on the exterior face; all other faces get the fixed weight
`0` or `M`.

*Proof.* Reduce from #SAT. Take `θ = 0`, one letter, `R` total, and for a CNF formula on
variables `x_1, …, x_v` let `n = 3v`. Give the hairpin faces of the arcs `(3i−2, 3i−1)` and
`(3i−1, 3i)` weight `0`, and every other non-exterior face weight `M`. These two arcs share
position `3i−1`, so at most one of them is present: read "left" as `x_i = 1` and "right" as
`x_i = 0`. Let the exterior face have weight `0` if its children are exactly one such arc per
block and the encoded assignment satisfies the formula, and weight `M` otherwise. This is a
polynomial-time function of the face. Then `Z_n = #SAT + r` with `0 ≤ r ≤ |S_n| e^{−βM}`.
Choosing `βM > log(2|S_n|) = O(n)` gives `r < 1/2`, so `#SAT = round(Z_n)`. ∎

So the tractability that the whole document trades on is a property of the *nearest-neighbour
form* of `w`, not of face additivity. The two hypotheses also play different roles: S2a is used
by every structural result in §4, S2b only by the statics (T1), and therefore by every
certificate.

### T2 (gift). The potential is additive across any arc

Stated and proved as Lemma 2 in §4.

### T3 (gift). An arc separates the ground set

Stated and proved as Lemma 1 in §4. This is where non-crossing earns its place: it is
precisely the condition under which a present arc partitions the *remaining admissible
elements*, not merely the positions.

---

## 4. The theorems

Fix `n` and a configuration `A ∈ S_n`, to be called the **anchor set**. Its arcs define
`owner` as in §1.3. Let the **regions** of `A` be the fibres of `owner` restricted to free
positions:

```
P_a  =  { k ∈ [n] ∖ ⋃A  :  owner(k) = a }        for a ∈ A ∪ {⊥}
```

Note each endpoint of an anchor arc belongs to **no** region: it is consumed. (Getting this
wrong — leaving anchor endpoints in their own region — produces an apparent 45 straddling
pairs in Lemma 1 where the truth is 0. It cost an afternoon.)

Let `k = |A| + 1` be the number of regions and write the **fibre over `A`** as

```
Φ_A  =  { S ∈ S_n  :  A ⊆ S }
```

### Lemma 1 (separation)

*Let `S ∈ Φ_A` and let `e = {i, j} ∈ E_n` with `i, j ∉ ⋃S` and `S ∪ {e} ∈ S_n`. Then `i`
and `j` lie in the same region of `A`.*

**[New] Short proof.** Let `x ∈ A`. Since `S ∪ {e}` is a non-crossing matching, `e` and `x`
share no position and do not cross. So either `x` contains both `i` and `j`, or `x` contains
neither (it is disjoint from `e` or nested inside it). Hence the set of anchor arcs containing
`i` equals the set containing `j`. `owner` is the innermost element of that set (or `⊥`), so
`owner(i) = owner(j)`. ∎

This proof uses only that every anchor is *laminar with* `e` (nested or disjoint), which is
why it transfers verbatim to the laminar families of E1. The original case analysis is kept
below for reference.

**Original proof.** Adjoin a formal outermost arc `⊥ = {0, n+1}` containing every position, so that
`owner` is a total map into `A ∪ {⊥}` and "contains" is a forest order with root `⊥`.
Suppose `owner(i) = a`, `owner(j) = b`, `a ≠ b`, and WLOG `i < j`. Let `g` be the innermost
element of `A ∪ {⊥}` containing both `i` and `j`; it exists, since `⊥` does. Both `a` and `b`
are `≤ g` in the forest order, and `a ≠ b`, so at least one of them is strictly below `g`.

*Case `a ≠ g`.* Then `a = {p, q}` is strictly inside `g` with `p < i < q`. If `a` contained
`j` as well, `a` would be an element containing both `i` and `j` strictly inside `g`,
contradicting the choice of `g`. So `j ∉ (p, q)`, and since `i ∈ (p, q)` and `i < j` this
forces `j > q` (note `j ≠ q`, because `q ∈ ⋃A ⊆ ⋃S` while `j ∉ ⋃S`). Hence
`p < i < q < j`: the arcs `{p,q}` and `{i,j}` cross.

*Case `a = g`.* Then `b ≠ g`, so `b = {s, t}` is strictly inside `g` with `s < j < t`. If `b`
contained `i`, then `owner(i)` would be `b` or an element strictly below `b`, hence strictly
below `g = a` — contradicting `owner(i) = a`. So `i ∉ (s, t)`, and `i < j < t` forces `i < s`
(again `i ≠ s`). Hence `i < s < j < t`: the arcs `{i,j}` and `{s,t}` cross.

In both cases `S ∪ {e}` has a crossing, contradicting `S ∪ {e} ∈ S_n`. Finally, if `g = ⊥`
the argument is unchanged, and the crossing it produces involves a genuine arc of `A` in
either case, since the strictly-lower element is never `⊥`. ∎

**Corollary 1.1.** `Φ_A` is a Cartesian product. Writing `S_n[P]` for the configurations
supported on positions `P`,

```
Φ_A  ≅  ∏_{a ∈ A ∪ {⊥}}  S_n[P_a],        S ↦ (S ∩ E_n[P_a])_a
```

with inverse `(B_a)_a ↦ A ∪ ⋃_a B_a`. In particular `|Φ_A| = ∏_a |S_n[P_a]|`.

**[Corrected] The converse direction needs its own argument.** Lemma 1 shows that the map is
well defined and injective. That the inverse lands in `S_n` must also be checked. Let
`e = {i, j} ∈ B_a` and let `f` be an arc of `A` or of some `B_b`. The positions are disjoint,
because regions are disjoint and exclude anchor endpoints. If `f ∈ A`, then by definition of
`P_a` the anchor `f` either contains both ends of `e` (if `f = a` or `f` is an ancestor of `a`)
or contains neither. So `e` and `f` do not cross. If `f ∈ B_b` with `b ≠ a`: when `b` is a
descendant of `a`, `f` lies inside some child `c` of `a` while both ends of `e` lie outside
`c`, so `e` either encloses `c` or is disjoint from it, and in both cases does not cross `f`.
The case where `a` is a descendant of `b` is symmetric, and otherwise the two regions lie in
disjoint intervals. ∎ Note that an arc of `B_a` **may enclose anchor arcs** (children of `a`);
this is allowed and is the case the original Lemma 2 proof overlooked.

*Checked exhaustively* (`checks/check_structure.py`): every word over `{a, b}` of length
`2–9`, with `R = {ab, ba, bb}` and `θ ∈ {0, 1}`, every anchor set — 320,874 fibres in all. The
product identity, Lemma 2 and Theorem 3 hold on every one (Theorem 3 to `10⁻¹²`).

*Checked exhaustively:* over every configuration on `n ≤ 10` for `θ ∈ {0, 3}` with `R`
total — 820 configurations, 1,727 admissible extensions — the number that straddle two
regions is **0**. *Measured on the implementation:* for a 45-position instance with five
regions, `∏_a |S_n[P_a]| = 640` and the enumerated fibre has exactly 640 elements; over 200
random fibre elements, 0 straddling pairs (`tests/test_factor.py`).

### Lemma 2 (additivity)

*With `A` and regions as above, let `B_a ⊆ E_n[P_a]` be a configuration in each region, and
`S = A ∪ ⋃_a B_a`. Then*

```
H(S)  =  Σ_a H(A ∪ B_a)  −  (k − 1) · H(A)
```

**Proof.** Index faces by their defining element, so the faces of a configuration `X` are
`F_x(X)` for `x ∈ X ∪ {⊥}`, and `H(X) = Σ_{x ∈ X ∪ {⊥}} w(F_x(X))`. Note the faces of the
anchor set itself are indexed by `A ∪ {⊥}`, which is exactly the index set of the regions:
faces of `A` and regions of `A` are in bijection.

Fix `a ∈ A ∪ {⊥}` and consider `X = A ∪ B_a`. Its elements are `A ∪ B_a`, so its faces are
indexed by `A ∪ B_a ∪ {⊥}`, and they split in two:

- For `x ∈ B_a ∪ {a}`: `F_x(A ∪ B_a) = F_x(S)`. Indeed if `x ∈ B_a` the elements `x` owns
  are positions of `P_a`, arcs of `B_a`, or arcs of `A` (children of `a` that `x` encloses)
  **[corrected wording]**, and `S` and `A ∪ B_a` agree on all three; and if `x = a` the elements `a` owns are
  the positions of `P_a` left free by `B_a` together with the outermost arcs of `B_a`, which
  is the same in `S` because by Lemma 1 no arc of any other `B_{a'}` lies in `P_a`.
- For `x ∈ (A ∪ {⊥}) ∖ {a}`: `F_x(A ∪ B_a) = F_x(A)`, since `B_a` touches no position of
  `P_x`.

Hence

```
H(A ∪ B_a)  =  Σ_{x ∈ B_a ∪ {a}} w(F_x(S))  +  Σ_{x ∈ (A ∪ {⊥}) ∖ {a}} w(F_x(A))
```

Now sum over the `k` values of `a`. The sets `B_a ∪ {a}` partition `S ∪ {⊥}`, so the first
sum totals `H(S)`. In the second, each `x ∈ A ∪ {⊥}` is omitted for exactly one `a` and
included for the other `k − 1`, so it totals `(k − 1) H(A)`. Therefore

```
Σ_a H(A ∪ B_a)  =  H(S)  +  (k − 1) H(A)
```

which rearranges to the claim. Sanity checks: with every `B_a = ∅` it reads
`H(A) = k H(A) − (k−1) H(A)`; with `A = ∅` (so `k = 1`) it is a tautology. ∎

*Measured:* residual `0.00000000` over 200 random five-region configurations on a 45-position
instance; in floating point the two sides differ by about `7 × 10⁻¹⁶` from association order.

### Theorem 3 (the semigroup factorises on a fibre)

*Let `Q_n^A` be `Q_n` restricted to `Φ_A` with reflecting boundary (Theorem 4), i.e. with all
moves that would delete an arc of `A` removed. Let `Q^{(a)}` be the generator built by the
recipe of §1.4 on `S_n[P_a]` with potential `B ↦ H(A ∪ B)`. Then*

```
Q_n^A  =  ⊕_a Q^{(a)}        (Kronecker sum)
```

*and consequently*

```
exp(t Q_n^A)  =  ⊗_a exp(t Q^{(a)})
```

**Proof.** Under the identification of Corollary 1.1, a move out of `S ∈ Φ_A` that
preserves `A` inserts or deletes a single `e ∈ E_n`; by Lemma 1 that `e` lies in one region
`P_a`, so it changes exactly one coordinate of the product. Hence the move graph on `Φ_A`
*is* the Cartesian product of the per-region move graphs, which is the combinatorial
content of a Kronecker sum. For the rates: a move in region `a` changes `B_a` to `B_a'` and
by Lemma 2

```
H(S') − H(S)  =  H(A ∪ B_a') − H(A ∪ B_a)
```

since all other terms and the `−(k−1)H(A)` cancel. The rate depends on the configuration
only through this difference, so the rate assigned in `Q_n^A` equals the one assigned in
`Q^{(a)}`. Off-diagonals therefore agree; diagonals agree because both are minus the row
sum. The exponential identity is the standard property of Kronecker sums of commuting
tensor factors. ∎

*Measured:* against an enumerated 640-state fibre, the two matrices agree to
`10⁻¹⁵` relative with identical sparsity patterns, and the two evolutions agree to
`< 10⁻⁶` end to end over a full schedule (`tests/test_factor.py`).

**This is the mathematical content of the whole program**, and it is worth saying in
words — while noting at once, per §10, that as *mathematics* it is forty years old: it is
the local term of a stochastic automata network, where a system of non-interacting
components has a generator equal to the Kronecker sum of theirs. What is not standard is
that here nobody declares the components. The content below is therefore the *observation*
that this state space has that structure, not the structure itself. A tree decomposition of a constraint system is classically a statement about a
*measure*: conditioning on a separator makes the parts independent. Theorem 3 says that
here it is also a statement about the *generator*: conditioning on a separator makes the
semigroup a tensor product. The graphical-model structure is inherited by the dynamics and
not only by the statics. Consequently, on a fibre, a rank-one representation of the law is
not an approximation — it is exactly preserved by the flow.

Cost, in the only comparison that matters:

```
storage and work        ⊗-representation:  Σ_a |S_n[P_a]|
                        dense vector:      ∏_a |S_n[P_a]|
```

### Corollary 3.1 (sealing)

*Let `a ∈ A` be an anchor arc (not `⊥`). Then `Q^{(a)}` does not depend on `n`: it is the
same matrix for every transcript length at which `a` is anchored.*

**Proof.** By Lemma 2 the rates in region `a` depend on the configuration only through
differences of `H(A ∪ B_a)`, and by the face decomposition every face that changes when
`B_a` changes is owned by `a` or by an arc of `B_a`, hence involves only positions in the
interval spanned by `a`. Faces owned by other elements are constant in `B_a` and cancel in
the difference. Growth adds position `n+1`, which `owner` assigns to `⊥`, and by Lemma 1
every new admissible pair `{i, n+1}` has both ends in the exterior region. So nothing
entering `Q^{(a)}` is a function of `n`. ∎

*Remark.* Only *differences* of `H(A ∪ B_a)` are `n`-independent in general. Absolute
energies also include the exterior face, which changes with `n` whenever the exterior weight
sees unpaired positions or 3′ dangles. The measurement below found absolute agreement, which
says something about the implementation's exterior rule, not about the theorem.

*Measured:* for an anchor `{0, 12}` on a 59-position word, the region's 13 configurations
give off-diagonal rates that agree across transcript lengths 20, 25, 30, 40 and 59 to
**exactly `0.000e+00`** relative difference — indeed the absolute energies agree, not only
the differences.

**What this means.** Only one region is ever touched by the schedule: the exterior one.
The instant an arc is anchored, everything inside it is sealed off from the remainder of the
computation — its generator is a fixed matrix, its evolution is autonomous, and no later
nucleotide can reach it while the anchor holds. Combined with T1, which gives that region's
*conditional* equilibrium in closed form at `O(|P_a|³)`, this is what makes Group D below a
question about **deletion** rather than representation, and it is the only question on this
list that could reduce the live cost rather than merely represent it better.

### Theorem 4 (reflecting restriction, and what it certifies)

*Let `Q` be reversible w.r.t. `π` on a finite set `Ω`, and `T ⊆ Ω`. Define the reflecting
restriction `Q^T` on `T` by `Q^T(x,y) = Q(x,y)` for `x ≠ y ∈ T` and
`Q^T(x,x) = −Σ_{y ∈ T, y≠x} Q(x,y)`. Then `Q^T` is reversible with respect to
`π|_T / π(T)`, and*

```
‖ π|_T / π(T)  −  π ‖_TV  =  1 − π(T)
```

**[Corrected]** In `L¹`, which is the norm of Problem P, the identity reads
`‖π|_T/π(T) − π‖₁ = 2(1 − π(T))`. This is Kelly's truncation lemma for reversible processes
(Kelly 1979, §1.6), and the stationary half of the sFSP bounds of Gupta–Mikelson–Khammash
(2017).

**Proof.** Detailed balance `π(x)Q(x,y) = π(y)Q(y,x)` is inherited verbatim for
`x, y ∈ T`, and `Q^T` has zero row sums by construction, so `π|_T/π(T)` is stationary; the
total-variation identity is immediate since `π|_T/π(T)` puts no mass outside `T`. ∎

**Why this is the right boundary.** The alternative is the *absorbing* restriction of the
Finite State Projection, which deletes the returning transitions too. That one comes with a
genuine transient bound — the absorbed mass bounds the `L¹` error at every `t` — and in
this model the bound is useless: measured on a 40-position instance it reaches `1.0`,
because the chain crosses `∂T` constantly and almost always comes straight back. The
reflecting restriction is the statement that those excursions are short, and its price is
that the rigorous transient bound is gone (see §8, Open Problem 1).

**The certificate.** By T1 both `Z_n` and, for any `T`, the restricted sum
`Z_n(T) = Σ_{S ∈ T} e^{−βH(S)}` are computable, the latter directly since `T` is explicit.
So

```
ε_eq(T)  =  1 − Z_n(T) / Z_n
```

is an exactly computed number, not an estimate. It is a valid bound on the error of the
`t → ∞` limit **in total variation**; the `L¹` certificate is `2ε_eq(T)`. It is the quantity
the engine reports. The transient error is the subject of A1, now largely resolved by
Theorem A1.1.

### Lemma 5 (certificates add across a product)

*If `p_a, q_a` are nonnegative vectors of mass at most 1 (probability or sub-probability
vectors — §5.1 deliberately does not renormalise) with `‖p_a − q_a‖₁ ≤ ε_a`, then*

```
‖ ⊗_a p_a  −  ⊗_a q_a ‖₁  ≤  Σ_a ε_a
```

**Proof.** Telescope: replace factors one at a time. The `k`-th difference is
`(⊗_{a<k} q_a) ⊗ (p_k − q_k) ⊗ (⊗_{a>k} p_a)`, whose `L¹` norm is `‖p_k − q_k‖₁` because
the other factors have mass `≤ 1` and `‖x ⊗ y‖₁ = ‖x‖₁‖y‖₁`. Triangle inequality. ∎

This is the reason a per-region tolerance of `ε/k` gives a global tolerance of `ε`, and the
reason the engine can report one number assembled from `k` independent truncations.

---

## 5. The algorithm, derived rather than designed

Everything in `src/rona/master/` now follows, in the sense that each piece is forced by one
of the results above.

1. **Represent the law as a sparse vector over an explicit retained set `T ⊆ S_n`**, with
   reflecting boundary (Thm 4). Report `ε_eq(T)` from T1.
2. **Integrate with an L-stable implicit method.** Forced by the eleven orders of magnitude
   in §1.4. Backward Euler with step halving and one Richardson extrapolation; the
   generator restricted to `T` is a weakly diagonally dominant M-matrix up to the leak, so
   `(I − hQ)⁻¹` is nonnegative and the iteration cannot manufacture negative mass.
   **[Corrected]** That holds for backward Euler itself, not for the Richardson-extrapolated
   step. Its stability function `R(z) = 2/(1 − z/2)² − 1/(1 − z)` tends to `0` as
   `z → −∞` (so the scheme is L-stable), but it is negative on part of the negative axis:
   `R(−10) ≈ −0.035`. Stiff modes can therefore produce small negative entries. Either clip
   and add the clipped mass to the certificate, or use a positivity-preserving higher-order
   scheme (for instance an exponential integrator on the reflecting generator).
3. **Grow `T` by expanding the states that currently carry probability** — not the ones
   that carried it initially; and **prune on both the current probability and the
   equilibrium weight**, so the retained set can shrink as well as grow. Pruning on
   probability alone ratchets: states that mattered at `t = 0` are never released.
4. **Seed `T` across barriers.** A greedy walk on the move graph cannot cross a ridge, so
   the retained set has to be primed with configurations enumerated by energy, not by
   reachability.
5. **Condition on anchors and carry a tensor product (Thm 3).** The adaptive step is
   §5.1 below.
6. **Push forward along `ι_n` at each schedule time (§1.5)** and let the new positions join
   the exterior region, which is exactly the region that `owner` assigns them to.

### 5.1 Promotion, and its exactly computable price

Promoting an element `e` to the anchor set does two things, each with a price that is a
number the algorithm can compute rather than bound.

Let `p` be the current law and let `m = p(Φ_{A ∪ {e}}) / p(Φ_A)` be the fraction of the
represented mass on which `e` is present.

- **Conditioning.** Discarding the complement costs exactly `1 − m` in `L¹`. Call it
  `conditioned`.

- **Rank-one truncation.** On the new fibre, Corollary 1.1 splits one region into two; the
  conditional law is a joint distribution over that pair of regions and the representation
  stores only its two marginals. The price is exactly
  
  ```
  factorised  =  ‖ joint  −  p_in ⊗ p_out ‖₁
  ```
  
  which is a computed sum over the enumerated joint, not a bound. (It is `0` iff the two
  new regions are independent under the current law — not under `π`, under `p(t)`.)
  **[Check]** If the joint is a sub-probability vector of mass `m < 1`, its two marginals
  each have mass `m`, so `p_in ⊗ p_out` has mass `m²`. The mass-preserving surrogate is
  `p_in ⊗ p_out / m`, and the price should be computed against that.

The step is taken only if `conditioned + factorised` is within budget, and the accepted
cost is added to a running `slack`. The reported certificate is

```
slack  +  Σ_a ε_eq(T_a)
```

which is valid by Lemma 5 **only as a stationary certificate, and only after doubling the
`ε_eq` terms (TV → `L¹`)**. The transiently valid replacement, which adds the escape term of
Theorem A2.1 and the truncation term of Corollary A1.3 window by window, is given in
§8.A ("The repaired certificate"). Three honest notes:

- **Releasing an anchor is not an undo.** Multiplying the marginals back out is a lossless
  *operation*, but the marginals do not remember the joint, so a promote/release round trip
  moves the law by exactly the `factorised` term (measured: `1.4 × 10⁻⁵` relative on a
  26-position instance; the test asserts equality with the recorded cost, not zero).
- **Mass is deliberately not renormalised.** `Σ p` drifts below 1 by the compounded
  conditioning terms (`a + b − ab` for two of them), and leaving it visible is how one sees
  that conditioning happened. Renormalising hides exactly the quantity being certified.
- **The budget must not be the threshold.** An early version raised the promotion threshold
  on each refusal, which permanently blocked later legitimate promotions; the fix is a
  per-round refusal set.

---

## 6. What the restatement is worth, measured

Two claims that the abstract statement makes and the implementation confirms. Every figure
in this document that is labelled *measured* was produced by the implementation named in §9;
the ones with a named test (`tests/test_factor.py`, `tests/test_anchored.py`) are checked on
every run, and the rest come from scripts recorded in this document's commit history. A
reader without the implementation should treat the measurements as reported evidence, not
as reproducible from the text.

**Unconditional factorisation fails.** If the method were "find a cut point and split", it
would need some `m` with `Z_n ≈ Z[1..m] · Z[m+1..n]`. Measured as `1 − Z_L Z_R / Z` over
every cut, the best cut gives `2.8 × 10⁻²` on a 50-position designed instance, `0.995` on
one 60-position instance, `0.78` on a 70-position instance. Not a single cut anywhere below
`10⁻³`. There is no useful unconditional product structure. Theorem 3 is not a dressed-up
cut point; conditioning is doing all the work.

**Conditional factorisation pays.** Same word, same tolerance `10⁻³`, 82 positions:

|                  | states stored | states represented | wall time |
| ---------------- | ------------- | ------------------ | --------- |
| flat vector      | 820           | 820                | 156.7 s   |
| ⊗-representation | 1,292         | 973,824            | 50.8 s    |

A factor of `3.1`, growing with `n` (at 70 positions: `124.9 s` vs `35.8 s`). And at a
45-position instance across tolerances, flat/⊗ state counts are `252/98` at `10⁻²`,
`538/147` at `10⁻³`, `1905/218` at `10⁻⁴`, `2586/343` at `10⁻⁵`.

---

## 7. Where the restatement says the method must fail

Theorem 3 buys nothing when `A` is empty or when the regions it induces are lopsided,
because the gain is `∏|S[P_a]| / Σ|S[P_a]|`, which is `1` when one region holds everything.
Since `A` is chosen from positions where `π` is near-certain, the abstract prediction is:

> The method's advantage vanishes on instances whose equilibrium pair marginals are diffuse,
> and can be *negative* when the certain elements leave one large region plus several tiny
> ones.

Both halves were observed. At 55 positions on one instance the anchors leave a single
37-position region and the `⊗` representation needs **more** states than the flat one
(1,745 vs 1,118). And on a 316-position word drawn from a letter distribution that makes
`R` sparse and `w` shallow, the solver reaches ~40 positions with 6,725 states and a
certificate still at `1.8 × 10⁻²`: no element is certain enough to anchor, so there is
nothing to condition on.

This is the main thing the restatement gives that the physical description did not. The
failure is not "the energy model is wrong" or "more states are needed". It is that the
instance has no separator with high marginal probability, and the entire method is a
statement about such separators.

---

## 8. Open problems

These are the questions the restatement makes well-posed. They are stated so that each has
an answer, and grouped by what they are about: **A**, what the reported number means;
**B**, what the algorithm should store; **C**, how hard the problem intrinsically is; **D**,
what can be thrown away; **E**, what happens when the potential is itself a state; **F**,
what the output is and what can be done with it; **G**,
whether any of this structure is forced.

Two of them — A1 and A2 — are not merely open. They are error terms that the engine
currently does not account for and reports a certificate anyway. *[Both are now theorems with computable bounds: A1.1–A1.12 and A2.1–A2.3.]*

### A. Certification — what the number means

**A1 (the transient certificate).** Let `Q` be reversible w.r.t. `π` on a finite `Ω`, let
`T ⊆ Ω` with `π(Ω ∖ T) = δ`, let `p(0)` be supported in `T`, and set `p(t) = e^{tQ}p(0)`,
`p^T(t) = e^{tQ^T}p(0)` for the reflecting restriction. Bound

```
sup_{t ≤ τ} ‖ p(t) − p^T(t) ‖₁
```

in terms of `δ`, the spectral gap of `Q`, and the relaxation time of `Q` conditioned to
`Ω ∖ T` — *or* exhibit a family showing no such bound exists.

`ε_eq(T)` from Theorem 4 bounds the `t → ∞` error and is reported as though it bounded the
error at `t`. The known transient bound (absorbing FSP) is rigorous, applies to a different
operator, scales with `t` and with the largest rate, and is therefore vacuous here. Note
that the quantity being bounded is *not* small merely because `δ` is: the evidence that
`p^T` tracks `p` is that excursions outside `T` return fast, which is a statement about the
conditioned chain, so the conditioned relaxation time has to appear. Until this is settled,
every number this engine reports as a certificate is a certificate of the stationary error
and a well-tested heuristic for the transient one.

**[Rev. 2] A1 is largely resolved.** A computable, uniform-in-time bound exists. It cannot be
stated in terms of `δ` and the conditioned relaxation time alone: the gap of the *reflecting
chain* has to appear, and so does the concentration of the initial law.

*Notation.* `π_T = π|_T/π(T)`. `q_out(z) = Σ_{y∉T} Q(z,y)`, the rate of leaving `T` from
`z ∈ T`, which is nonzero only on the inner boundary `∂T`. `λ_T` is the spectral gap of
`Q^T`, which is reversible with respect to `π_T` (Theorem 4). Further,

```
M  =  max_{x∈T} p(0,x)/π(x),        Γ_T  =  Σ_{z∈∂T} π(z) q_out(z)²,
J(s)  =  Σ_{z∈T} p^T(z,s) q_out(z)        (the computed leak rate).
```

**Theorem A1.1 (reflecting truncation, uniform in time).** Let `p(0) ≥ 0` be supported in
`T`, with any total mass. Then for all `t ≥ 0`,

```
‖p(t) − p^T(t)‖₁  ≤  2Mδ  +  M √(π(T) Γ_T) · (1 − e^{−λ_T t}) / λ_T ,
```

where the last factor is read as `t` if `λ_T = 0`. In addition, for all `t`,

```
‖p(t) − p^T(t)‖₁  ≤  2 ∫_0^t J(s) ds .
```

*Proof.* Use row vectors. Let `Q̃` be `Q^T` on `T × T` and zero elsewhere, so that
`p^T(t) = p(0)e^{tQ̃}`. The error `e = p − p^T` satisfies `ė = eQ̃ + p(Q − Q̃)`, hence

```
(i)   e(t) = ∫_0^t p(s)(Q − Q̃) e^{(t−s)Q̃} ds,        (ii)  e(t) = ∫_0^t p^T(s)(Q − Q̃) e^{(t−s)Q} ds.
```

*Second bound.* In (ii), `p^T(s)(Q − Q̃) = Σ_{z∈T} p^T(z,s) Σ_{y∉T} Q(z,y)(δ_y − δ_z)` has
`L¹` norm `2J(s)`, and `e^{uQ}` is an `L¹` contraction.

*First bound.* Write `σ(s) = p(s)(Q − Q̃)`. On `T` it equals
`ρ(z) = Σ_{y∉T} p(y)Q(y,z) − p(z) q_out(z)`, the inflow minus the outflow at `z`. Since
`e^{uQ̃}` is `e^{uQ^T}` on `T` and the identity on `Tᶜ`, (i) gives
`e(t)|_{Tᶜ} = p(t)|_{Tᶜ}` and `e(t)|_T = ∫_0^t ρ(s)e^{(t−s)Q^T} ds`. Split
`ρ = m·π_T + ρ̃` with `m = ρ(T) = d/ds p(s)(T)` and `ρ̃(T) = 0`. Because `π_T Q^T = 0`, the
first part integrates to `(p(t)(T) − p(0)(T))·π_T`, whose norm is `p(t)(Tᶜ)`. For the second
part, the `L²(π_T)` spectral bound for the reversible `Q^T`, followed by Cauchy–Schwarz, gives

```
‖ρ̃ e^{uQ^T}‖₁  ≤  ‖ρ̃/π_T‖_{L²(π_T)} e^{−λ_T u}  ≤  ‖ρ/π_T‖_{L²(π_T)} e^{−λ_T u}.
```

Now `p(0) ≤ Mπ` entrywise implies `p(s) ≤ Mπ e^{sQ} = Mπ` (positivity of `e^{sQ}`; no
reversibility needed). The inflow and outflow at `z` are both nonnegative, and both are at most
`Mπ(z)q_out(z)`, using reversibility `Σ_{y∉T} π(y)Q(y,z) = π(z)q_out(z)` for the inflow. So
`|ρ(z)| ≤ Mπ(z)q_out(z)`, and therefore `‖ρ/π_T‖²_{L²(π_T)} = Σ_z ρ(z)²/π_T(z) ≤ M²π(T)Γ_T`.
Integrating `e^{−λ_T(t−s)}` over `s` and adding `2p(t)(Tᶜ) ≤ 2Mπ(Tᶜ) = 2Mδ` completes the
proof. ∎

Every quantity on the right-hand side is computable from data the algorithm holds:
- `δ` and `π` on `T` come from T1;
- `M` and `Γ_T` take one pass over `T`, enumerating the `O(n²)` neighbours of each boundary
  state;
- `λ_T` is the gap of an *explicit* symmetric matrix of size `|T|`, so a certified enclosure
  (Lanczos with residual bounds, or interval arithmetic) suffices;
- `J` is the leak rate of the computed solution.

**Proposition A1.2 (what a bound must depend on).** There are families of reversible chains
showing that the transient error of the reflecting restriction is not controlled by:
- (i) `δ` together with the relaxation time of the chain conditioned to `Ω ∖ T`, even when
  that relaxation time is `O(1)`; or
- (ii) `δ` together with `λ_T` and `Γ_T`, without the initial concentration `M`.

*Proof.* (i) Take three states `0 – 1 – 2` with `π ∝ (1, ε, 1)`, `Q(0,1) = Q(2,1) = ε` and
`Q(1,0) = Q(1,2) = 1`. Let `T = {0, 2}` and `p(0) = δ_0`. Then `δ = ε/(2+ε) → 0`, and from
state 1 the chain leaves `Ω ∖ T` at rate 2. But `Q^T` has no edges, so `p^T(t) = δ_0`
forever, while `p(t) → π`. The error at `t = 10/ε` is `≥ 1 − O(ε)`. (Here `λ_T = 0`, and
Theorem A1.1 correctly returns a bound growing in `t`.)
(ii) Take `z ∈ T`, `y ∉ T`, `r ∈ T` with `π ∝ (ε, ε, 1)`. Set
`Q(z,y) = Q(y,z) = Q(y,r) = Q(z,r) = 1` and `Q(r,y) = Q(r,z) = ε`. Then `δ ≈ ε`,
`λ_T ≈ 1`, and `Γ_T ≈ ε`. Starting from `p(0) = δ_z`, the true chain routes
a constant fraction of its mass through `y`, while the reflecting chain cannot. The `L¹` error peaks at `0.385`,
independently of `ε` (`checks/check_certificates.py`, for `ε = 10⁻², 10⁻⁴, 10⁻⁶`). Here
`M = 1/π(z) ≈ 1/ε`, and Theorem A1.1's bound is `O(1)`, as it must be. ∎

So the answer to A1 *as posed* ("a bound in terms of `δ`, the spectral gap, and the
conditioned relaxation time") is **no**. Part (i) shows that a gap must appear, and that the
natural computable choice is `λ_T`, not the global `λ₂`. Part (ii) shows that some measure of
how far `p(0)` is from `π` must also appear. Theorem A1.1 uses exactly these quantities.

*Measured.* On 72 random (instance, retained set, initial law) triples, `n = 7–9`,
`β ∈ {0.5, 1, 2}`, and 40 log-spaced times each, the bound held in every case. The worst ratio
of true error to bound was `0.108`, and typical ratios were `10⁻²–10⁻³`.

**Corollary A1.3 (windowed hybrid certificate).** Partition `[0, t]` at times `s_0 < s_1 < ⋯`,
and allow the retained set `T_k` to change at each `s_k`. Pruning there discards computed
mass `μ_k` (not renormalised). With `p̂` the computed law,

```
‖p(t) − p̂(t)‖₁  ≤  Σ_k [ μ_k  +  min( 2∫_{s_k}^{s_{k+1}} J_k ds ,  B_k ) ]  +  (time-integration error),
```

where `B_k` is the first bound of A1.1 for `T_k`, initial data `p̂(s_k)`, and
`M_k = max p̂(s_k)/π`.

*Proof.* `L¹` contraction of `e^{hQ}` together with the triangle inequality, applied to
`p(s_{k+1}) − p̂(s_{k+1}) = (p(s_k) − p̂(s_k))e^{hQ} + (p̂(s_k)e^{hQ} − p̂(s_k)e^{hQ̃_k})`. ∎

In practice the leak integral is the cheaper term early on, when `M_k` is huge and `t` is
short, and `B_k` takes over once `p̂` is no longer concentrated far from equilibrium.

**A1′ (localising `M`).** The factor `M = ‖p(0)/π‖_∞` is the weak point. After a kinetic trap
forms, `p` can sit on states with `π(x) ~ 10⁻⁶`, and then `B_k` is useless unless
`δ < 10⁻⁹`. Proposition A1.2(ii) shows `M` cannot simply be dropped. But in that example the
concentrated mass sits *on the boundary*. The question is whether `M` can be replaced by a
**localised** quantity: the maximum of `p/π` over states within move-graph distance `d` of
`∂T`, plus a term decaying in `d`. If so, A1 is closed for trapped mass that sits deep inside
`T`.

**[Rev. 2.1] A1′ is answered affirmatively, in a dynamical rather than graph
metric.** A second localisation turned out to be needed as well. When the trap lies *inside*
`T`, the reflecting chain is itself metastable, so `λ_T` is tiny and A1.1's constant blows up,
even after `M` is localised. Both fixes are below.

*Additional notation.* For an explicit `T`, let `0 = λ_1 < λ_2 = λ_T ≤ λ_3 ≤ ⋯` be the
eigenvalues of `−Q^T`, with eigenfunctions `φ_k` orthonormal in `L²(π_T)`. Write
`φ_λ(t) = (1 − e^{−λt})/λ` (read as `t` at `λ = 0`), `q*_out = max_{z∈∂T} q_out(z)`, and

```
ℓ_t(x)  =  2 ∫_0^t (e^{sQ^T} q_out)(x) ds          (twice the expected number of exit attempts
                                                     of the reflecting chain from x by time t),

C_T^{(K)}(t)  =  2δ  +  Σ_{k=2}^{K} min_{c∈ℝ} [ 2δ|c| + φ_{λ_k}(t) Σ_{z∈∂T} π(z) q_out(z) |φ_k(z) − c| ]
                 +  √(π(T)Γ_T) · φ_{λ_{K+1}}(t),          K = 1, 2, …
```

`C_T^{(1)}(t)` is exactly A1.1's constant. For `K ≥ 2`, a slow mode `k` costs only its
*oscillation over the boundary*, so a metastable mode that is nearly constant on `∂T` (a trap
far from the boundary) contributes almost nothing. The cost of the fast remainder is governed
by `λ_{K+1}`, not by `λ_2`.

**Theorem A1.4 (localised certificate).** Let `p(0) ≥ 0` be supported in `T`. For every
`K ≥ 1` and every `t ≥ 0`,

```
(a)  ‖p(t) − p^T(t)‖₁  ≤  inf_{M ≥ 0} [ M · C_T^{(K)}(t)  +  Σ_{x∈T} (p(0,x) − Mπ(x))₊ ℓ_t(x) ].
```

More generally, for any split `p(0) = p_D + p_K` into nonnegative parts, with `m_D = p_D(T)`
and `V_D = Σ p_D²/π − m_D²`,

```
(b)  ‖p(t) − p^T(t)‖₁  ≤  min{ M_D C_T^{(K)}(t),  B_χ(p_D, t) }  +  ⟨p_K, ℓ_t⟩,
     M_D = max p_D/π,
     B_χ = 2m_Dδ + 2√(δV_D) + √(π(T) q*_out) · √(V_D/2) · √((1 − e^{−2λ_T t})/(2λ_T)).
```

*Proof.* (1) *Linearity.* The error `e[p(0)](t) = p(t) − p^T(t)` is linear in `p(0)`, so
`‖e[p(0)]‖ ≤ ‖e[p_D]‖ + ‖e[p_K]‖`.

(2) *The excess part.* The second bound of A1.1, applied to `p_K`, gives `2∫_0^t J[p_K](s) ds`,
and `J[p_K](s) = p_K e^{sQ^T} q_out = Σ_x p_K(x)(e^{sQ^T}q_out)(x)`. So `‖e[p_K](t)‖₁ ≤ ⟨p_K, ℓ_t⟩`.

(3) *The bounded part, localised spectrally.* Reuse the proof of A1.1 for `p_D`: `ρ̃` is
`ρ` minus its mass part. Expand `ρ̃(s)/π_T` in the eigenbasis. The coefficient on `φ_k`,
`k ≥ 2`, is `a_k(s) = Σ_z ρ(z,s) φ_k(z)`, because the mass part is orthogonal to `φ_k`.
For any constant `c_k`, write `a_k = Σ_z ρ(z)(φ_k(z) − c_k) + c_k m(s)`, where `m = d/ds p_D(s)(T)`.
- The first piece is at most `M_D Σ_{∂T} π q_out |φ_k − c_k|` in absolute value, since
  `|ρ(z)| ≤ M_D π(z) q_out(z)` as in A1.1.
- For the second piece, integrate by parts against `e^{−λ_k(t−s)}`. With
  `P(s) = −p_D(s)(Tᶜ) ∈ [−M_Dδ, 0]`, the result is
  `|∫_0^t m(s)e^{−λ_k(t−s)}ds| = |P(t) − λ_k ∫_0^t P(s)e^{−λ_k(t−s)}ds| ≤ 2M_Dδ`.

Since `‖φ_k‖_{L¹(π_T)} ≤ ‖φ_k‖_{L²(π_T)} = 1`, modes `2..K` contribute at most the middle sum
of `C_T^{(K)}`, times `M_D`. The projection of `ρ̃/π_T` onto the span of the remaining modes
has `L²(π_T)` norm `≤ ‖ρ/π_T‖ ≤ M_D √(π(T)Γ_T)`, and it decays at rate `λ_{K+1}`. Adding the
`2p_D(t)(Tᶜ) ≤ 2M_Dδ` term gives `M_D C_T^{(K)}`.

(4) *The bounded part, `χ²` version.* Write `f = p_D(s)/π`. From the inflow/outflow form,
`ρ(z) = π(z) Σ_{y∉T} Q(z,y)(f(y) − f(z))`. Cauchy–Schwarz gives
`‖ρ/π_T‖²_{L²(π_T)} ≤ π(T) q*_out E_∂(f)`, where `E_∂ ≤ E` is the boundary part of the
Dirichlet form. The energy identity `d/ds ‖f‖²_{L²(π)} = −2E(f)` gives
`∫_0^t E(f(s)) ds ≤ V_D/2`. Cauchy–Schwarz in `s` against `e^{−λ_T(t−s)}` gives the last term
of `B_χ`. The outside mass satisfies `p_D(t)(Tᶜ) ≤ m_Dδ + √(δV_D)`, by Cauchy–Schwarz against
`1_{Tᶜ} − δ` and the `L²` contraction.

(5) *Optimal split.* For fixed `M`, the objective in (b) with the first branch is minimised by
`p_D = min(p(0), Mπ)`, because `ℓ_t ≥ 0`. That gives (a). ∎

*Computability.* `ℓ_t` is one backward solve of the explicit reflecting system
(`dℓ/ds = Q^T ℓ + 2q_out`). The slow pairs `(λ_k, φ_k)`, `k ≤ K`, are a few extreme
eigenpairs of an explicit symmetric matrix. They are needed with certified enclosures: the
proof uses that their span is invariant, and approximate eigenvectors spoil that by an amount
that has to be bounded. The objective in (a) is convex and piecewise linear in `M`, with
breakpoints at the values `p(0,x)/π(x)`, so the infimum is exact after one sort.

**Corollary A1.5 (the literal form asked for).** If `x` is at move-graph distance `≥ d` from
`∂T`, and `q̄` bounds the total jump rate out of any state of `T`, then

```
ℓ_t(x)  ≤  2 q*_out · t · P(Poisson(q̄ t) ≥ d).
```

So mass at distance `d` is charged a weight that decays super-exponentially in `d` once
`d ≫ q̄t`. *Proof.* By uniformisation, the reflecting chain makes at most a `Poisson(q̄ t)`
number of jumps by time `t`. `ℓ_t(x) ≤ 2q*_out · E_x[time in ∂T before t]`, which is at most
`2q*_out · t · P_x(hit ∂T before t)`. ∎

In this model `q̄ t` is enormous, since `κ ≈ 10⁷`, so the graph-distance form is nearly
useless. The *dynamical* weight `ℓ_t(x)` is the right notion of "distance from the boundary":
it is small for states from which the reflecting chain rarely reaches `∂T` in time `t`, such as
the bottom of a trap, however close the trap is in move-graph distance.

*Measured* (`checks/check_a1_local.py`). First, a 41-state Metropolis chain: a trap at state 4
holds all the initial mass (`π(trap) = 1.2 × 10⁻⁵`, so `M = 8.4 × 10⁴`), behind a barrier from
the global basin. `T` = states `0–32`, `δ = 3.9 × 10⁻⁴`, and `λ_T = 2.0 × 10⁻⁴` (the reflecting
chain is itself metastable).

| `t` | true error | A1.1 | `M·C_T^{(K)}` (optimal `K`) | A1.4(a), one window | A1.4(a), optimal windows |
| --- | --- | --- | --- | --- | --- |
| 10² | 5.1 × 10⁻⁶ | 4.4 × 10³ | 4.7 × 10² | **4.3 × 10⁻⁵** | — |
| 10³ | 1.3 × 10⁻⁴ | 3.9 × 10⁴ | 4.7 × 10² | **1.5 × 10⁻²** | — |
| 10⁴ | 6.7 × 10⁻⁴ | 1.9 × 10⁵ | 4.7 × 10² | 0.99 | **0.11** |
| 10⁵ | 7.8 × 10⁻⁴ | 2.2 × 10⁵ | 4.7 × 10² | 17 | **0.25** |
| 10⁶ | 7.8 × 10⁻⁴ | — | 4.7 × 10² | — | **0.31** |

"Optimal windows" applies A1.4(a) on each window of Corollary A1.3, restarting from the
computed law, with the window ends chosen by an exact shortest-path optimisation over a
28-point geometric time grid. Spectral localisation makes the A1.1-type term uniform in time
(it saturates at `M·C ≈ 4.7 × 10²` instead of growing to `2 × 10⁵`). Splitting off the trap
excess and charging it by `ℓ_t` makes the certificate small while the trap holds. Windowing
re-classifies escaped mass as bounded-density mass, so the certificate stays `O(0.3)` out to
`10⁶`, which is about 200 relaxation times of the reflecting chain.

Second, the toy face-additive model: three words with `n = 10` and `β = 1.5`, `T` the
lowest-energy 35% of states, and 70% of the initial mass on a high-energy retained state.
Across 216 (instance, time) cases the bound held every time, with worst ratio `0.994`. The
median gain over A1.1 was `2.3 × 10⁴`, and the largest `7 × 10⁵`. On these instances the
`χ²` branch `B_χ` beat the sup branch in every comparison made, so both branches are worth
keeping.

**A1″ (the constants).** On the trap chain the windowed certificate above is `0.3`, against a
true error of `8 × 10⁻⁴`. A per-window breakdown (`checks/diag_a1.py`) located the slack in
the escape transient (`10³`–`3 × 10⁴`), and identified two causes:
- *Recharging.* Each window of Corollary A1.3 restarts from the full computed law. So mass
  that already has bounded density is charged `M·C` again in every window.
- *A loose constant.* `C_T^{(K)}` (`≈ 5.6 × 10⁻³` here) is about 7× the stationary floor `2δ`.

**[Rev. 2.2] The gap falls from ≈ 400× to 3–5×, and what remains is located.**
There are three improvements (A1.6–A1.8) and one benchmark (A1.9). All four are proved below
and checked numerically.

**Theorem A1.6 (triangle-route constant).** For `z ∈ ∂T` let

```
F_z^{(K)}(u) = ‖ (δ_z e^{uQ^T})_{>K} ‖₁ = Σ_{x∈T} π_T(x) | Σ_{k>K} φ_k(z) φ_k(x) e^{−λ_k u} |,
```

the `L¹` norm of the fast part (modes `k > K`) of the reflecting chain started at `z`. Then

```
C̃_T^{(K)}(t) = 2δ + Σ_{k=2}^{K} min_c [ ⋯ as in C_T^{(K)} ⋯ ]  +  Σ_{z∈∂T} π(z) q_out(z) ∫_0^t F_z^{(K)}(u) du
```

may replace `C_T^{(K)}` everywhere in Theorem A1.4.

*Proof.* In step (3) of A1.4, do not bound the fast part of `ρ̃/π_T` through its `L²` norm.
The fast projection commutes with `e^{uQ^T}` and is linear, so the fast part of
`∫_0^t ρ(s) e^{(t−s)Q^T} ds` equals `∫_0^t Σ_z ρ(z,s) (δ_z e^{(t−s)Q^T})_{>K} ds`. Its `L¹`
norm is at most `∫_0^t Σ_z |ρ(z,s)| F_z^{(K)}(t−s) ds`, and `|ρ(z,s)| ≤ M π(z) q_out(z)`. ∎

`F_z^{(K)}` is non-increasing in `u`, because `e^{uQ^T}` contracts `L¹` on signed measures.
So an upper Riemann sum on any grid is a rigorous upper bound for the integral. Past the last
grid point `u_0`, use `F_z^{(K)}(u) ≤ ‖·‖_{L²(π_T)} ≤ e^{−λ_{K+1}(u−u_0)} ‖·(u_0)‖_{L²(π_T)}`.
The `L²` route pays `√(π(T)Γ_T)`, a square root of a boundary sum. The triangle route pays the
boundary sum itself, times a decay profile. Neither dominates in general, so take the minimum.

**Theorem A1.7 (cascade certificate).** Fix windows `0 = s_0 < s_1 < ⋯ < s_N = t`, with
`h_k = s_{k+1} − s_k`. Choose any levels `M_0, …, M_{N−1} ≥ 0`; they may be chosen adaptively
from computed quantities. Define the carried excess by

```
x_0 = p(0),   r_k = min(x_k, M_k π),   x′_k = x_k − r_k,   x_{k+1} = x′_k e^{h_k Q^T}.
```

Then

```
‖p(t) − p^T(t)‖₁  ≤  Σ_{k<N} min{ M_k Ĉ_T(t − s_k),  B_χ(r_k, t − s_k) }  +  Σ_{k<N} ⟨x′_k, ℓ_{h_k}⟩,
```

where `Ĉ_T` is the smallest available constant: `C_T^{(K)}`, `C̃_T^{(K)}` or `C^flux_T` (Theorem
A1.8), over `K`.

*Proof.* Write `E_h[v] = v e^{hQ} − v e^{hQ^T}` for `v ≥ 0` on `T`; by step (2) of A1.4,
`‖E_h[v]‖₁ ≤ ⟨v, ℓ_h⟩`. Since `x_k = r_k + x′_k` and `x′_k e^{h_k Q} = x_{k+1} + E_{h_k}[x′_k]`,
induction on `k` gives

```
p(0)e^{tQ}    =  Σ_k r_k e^{(t−s_k)Q}    +  Σ_k E_{h_k}[x′_k] e^{(t−s_{k+1})Q}  +  x_N,
p(0)e^{tQ^T}  =  Σ_k r_k e^{(t−s_k)Q^T}  +  x_N.
```

Subtract the two lines. Each `r_k` term is bounded by Theorem A1.4, or by A1.6 or A1.8, over
horizon `t − s_k`, with `M_D ≤ M_k`. Each `E` term is bounded by its leak, because
`e^{(t−s_{k+1})Q}` contracts `L¹`. ∎

The difference from Corollary A1.3 is in how mass is charged:
- Bounded-density mass is **peeled off once** and charged the uniform-in-time constant for the
  whole remaining horizon. It is never charged again.
- Only the excess is carried forward. In each window it is charged its exit attempts for that
  window alone.

Everything stays on `T`. A1.4(b) is the case `N = 1`. The bounded terms add up to at least
`Ĉ_T · Σ_k M_k`, and `Σ_k M_k ≥ Σ_k r_k(T)`. So the cascade is efficient exactly when the
peeled mass is distributed roughly like `π`. Any rule for choosing `M_k` gives a valid
certificate. The one used below is myopic: it trades `M_k Ĉ_T(t − s_k)` against the leak the
excess would incur over a look-ahead horizon `τ_dec`.

**Theorem A1.8 (flux integration by parts).** Write `Φ_∂ = Σ_{z∈∂T} π(z) q_out(z)`. For any
probability `ν` on `∂T`, set

```
TV_ν(t)    =  ∫_0^t ‖ ν Q^T e^{uQ^T} ‖₁ du            (L¹ length of the path u ↦ ν e^{uQ^T}),
D_{z,ν}(u) =  ‖ (δ_z − ν) e^{uQ^T} ‖₁,
C^flux_T(t) =  min_ν [ δ (2 + TV_ν(t))  +  Σ_{z∈∂T} (π(z)q_out(z) + Φ_∂ ν(z)) ∫_0^t D_{z,ν}(u) du ].
```

Then `C^flux_T` may replace `C_T^{(K)}` in Theorem A1.4.

*Proof.* Let `P(s) = p(s)(Tᶜ) ∈ [0, Mδ]`, by the maximum principle. Then the mass of `ρ(s)` is
`m(s) = −P′(s)`. Split `ρ(s) = m(s)ν + σ(s)`, so that `Σσ = 0`.

For the `ν` part, put `w(u) = ν e^{uQ^T}`. Integrating by parts in `s`,
`∫_0^t m(s) w(t−s) ds = −P(t) w(0) − ∫_0^t P(s) w′(t−s) ds`. Its norm is at most
`Mδ (1 + TV_ν(t))`.

For the `σ` part, `σ = Σ_z σ(z)(δ_z − ν)`, with `|σ(z,s)| ≤ |ρ(z,s)| + |m(s)| ν(z)`. This is at
most `M(π(z)q_out(z) + Φ_∂ ν(z))`, so that part costs `M Σ_z (⋯) ∫_0^t D_{z,ν}`.

The outside mass `P(t) ≤ Mδ` contributes the remaining `δ`. ∎

A1.8 is the full-semigroup version of the `2δ|c|` trick in A1.4. A1.4 integrates the *mass* of
the boundary flux by parts, mode by mode. A1.8 does it for the whole semigroup at once. It
then pays only for the path length of `ν e^{uQ^T}`, plus how far the boundary states are from
each other under the dynamics.

When `|∂T| = 1`, `σ ≡ 0`, and `C^flux_T = δ(2 + TV)`. `TV ≥ ‖ν − π_T‖₁`, and TV is close to
that value when the path is nearly monotone. Both profiles are non-increasing, for the same
contraction reason as `F_z`, so upper Riemann sums are rigorous. A1.8 needs no eigenvectors:
the profiles come from the reflecting semigroup. The only spectral input is a certified lower
bound on `λ_T`, for the tail past the grid. That makes it the easiest of the three constants to
certify.

**Proposition A1.9 (benchmark for the constant).** Any certificate of the form
`‖e(t)‖₁ ≤ M·C(t)`, valid for all `0 ≤ p(0) ≤ Mπ` on `T`, needs `C(t) ≥ C*(t)`, where

```
C*(t)  =  sup_{0 ≤ p(0) ≤ π|_T} ‖p(t) − p^T(t)‖₁,
```

with the supremum attained at some `p(0) = π·1_A`, `A ⊂ T`. On a finite irreducible chain,
`C*(t) ≥ ‖e[π|_T](t)‖₁ → 2δ(1 − δ)`.

*Proof.* The error is linear in `p(0)`, and the norm is convex, so the supremum over the box
is attained at a vertex. Started from `π|_T`, `p^T(t) = π|_T` for all `t`, while
`p(t) → (1 − δ)π`. ∎

`C*` itself is a cut-norm-type quantity: a maximum over subsets. It is not offered as a
certificate. It shows how much of the remaining gap any constant of this form must leave.

*Measured* (`checks/check_a1_cascade.py`, `check_a1_flux.py`, `check_a1_cstar.py`). On the trap
chain, alternating maximisation over vertices and sign vectors gives
`C*(t) ≥ 7.78 × 10⁻⁴ = 2δ` for `t ≥ 10²`. The constants compare as follows:
- the `L²` route (A1.4): `5.6 × 10⁻³ = 7.2 C*`;
- the triangle route (A1.6): `3.8 × 10⁻³ = 4.9 C*`;
- flux integration by parts (A1.8): `2.25 × 10⁻³ = 2.9 C*`.

The cascade below uses 2048 geometric windows and `τ_dec = 30`. These were picked from a small
scan, and every scanned choice was also a valid certificate.

| `t` | true error | A1.1 | windowed A1.4 | cascade A1.7 with A1.6 | cascade A1.7 with A1.6 + A1.8 | ratio to true |
| --- | --- | --- | --- | --- | --- | --- |
| 10² | 5.1 × 10⁻⁶ | 4.4 × 10³ | 3.8 × 10⁻⁵ | 2.6 × 10⁻⁵ | **2.0 × 10⁻⁵** | 3.8 |
| 10³ | 1.3 × 10⁻⁴ | 3.9 × 10⁴ | 4.1 × 10⁻³ | 6.7 × 10⁻⁴ | **4.3 × 10⁻⁴** | 3.3 |
| 10⁴ | 6.7 × 10⁻⁴ | 1.9 × 10⁵ | 0.11 | 4.2 × 10⁻³ | **2.6 × 10⁻³** | 3.9 |
| 10⁵ | 7.8 × 10⁻⁴ | 2.2 × 10⁵ | 0.25 | 5.6 × 10⁻³ | **3.7 × 10⁻³** | 4.7 |
| 10⁶ | 7.8 × 10⁻⁴ | 2.2 × 10⁵ | 0.31 | 5.9 × 10⁻³ | **4.0 × 10⁻³** | 5.1 |

At `t = 10⁶` the certificate splits into two parts:
- *Bounded part, `2.5 × 10⁻³`.* This is `C^flux` times `Σ M_k ≈ 1.1`, so peeled mass is
  charged at almost exactly its `π`-density.
- *Leak part, `1.5 × 10⁻³`.* This is mass charged by exit attempts while it is still trapped
  or escaping.

So of the remaining factor 5:
- about 2.9 is the constant (`C^flux / C*`);
- about 2 is leak charging.

On the toy face-additive model (48 cases with A1.8, and 96 cascade certificates), every bound
held, with worst ratio `0.948`. There the instances have no deep trap, so the cascade
gains little. A1.8 improves the constant by a median of 1.14×, and at most 1.5×.

**Still open (A1‴).** Two factors of roughly 2–3 remain, and neither is structural:
- (i) *A computable upper bound on `C*` closer than `C^flux`.* `C^flux` still bounds
  `|σ(z,s)|` pointwise in time. On a boundary with many states, the inflow and outflow at
  each `z` cancel when `p/π` is flat across `∂T`, and no current bound uses that.
- (ii) *A leak charge that credits returns.* `ℓ_t` counts exit *attempts*, including those
  that come straight back. The exact correction is the leak of the reflecting chain with
  `T ∪ N(T)` retained, where `N(T)` is a one-step neighbourhood of `T`. That chain is computable
  if `N(T)` is enumerated, so this is a cost-versus-tightness trade-off, not a missing theorem.

**[Rev. 2.10] A1‴ at long horizons: why every certificate so far plateaus, and one
that does not.** D1 (revision 2.9) found that the bottleneck to retirement is the truncation
certificate at long times. On the D1 region it stays at `0.26`, while the true error falls to
`2 × 10⁻⁴`. This has a structural cause and a structural fix, at a price in rate.

**Lemma A1.10 (monotone certificates cannot converge).** Suppose `C(t) ≥ ‖e(t)‖₁` for all
`t`, and `C` is nondecreasing. Then `C(t) ≥ max_{s≤t} ‖e(s)‖₁`. This applies to all of the
following:
- the two bounds of A1.1;
- A1.4(a) and (b) for fixed `K` (each is an infimum of nondecreasing functions of `t`);
- the constants `C̃_T^{(K)}` and `C^flux_T` (integrals of nonnegative profiles, or minima of
  them);
- the leak vector `ℓ_t`.

So no certificate built from them by contraction can fall below the **transient peak** of the
true error. The A1.7 cascade is not monotone in general, because its windows depend on `t`,
but it is built from these pieces, and on the benchmarks it never falls by more than 1.5×.

*Proof.* `C(t) ≥ C(s) ≥ ‖e(s)‖₁` for every `s ≤ t`. ∎

The peak can be far above the limit: the truncation error from a concentrated start rises
while mass explores the boundary, then falls to `‖π − π_T‖₁ = 2δ`. On the 85-state retained set
below, the peak is `0.31` and the limit is `0.02`. On the D1 region the peak is `0.044` and the
limit is `2 × 10⁻⁴`. To converge, a certificate must credit the **decay of past errors**, and
contraction alone cannot. Two ways to get that credit follow: one uses only data on `T`, the
other uses one more shell.

**Theorem A1.11 (energy certificate; converges using `T`-data only).** Assume A1's setting,
with `p(0)` a probability law on `T`. Write `f_t = p(t)/π`, `V = χ²(p(0) ‖ π)`, `M = max f_0`,
and `E_0 = E(f_0)`, the Dirichlet form of the full chain, which needs only the edges at `T`.
Let `q*` be the largest exit rate from `∂T`.
- (a) *Certified relaxation of the full chain.*
  `χ²(p(t) ‖ π) ≤ Ṽ(t) := min{V, c_M + V e^{−2λ_T t}}`, where `c_M = max(1, (M−1)²) δ/π(T)`.
- (b) *The certificate.* For all `t`,

```
‖p(t) − p^T(t)‖₁  ≤  2 P̄(t)  +  √(π(T) q*) ∫_0^t min{ √E_0 , √(Ṽ(s/2)/s) } e^{−λ_T (t−s)} ds,
P̄(t)  =  min{ Mδ ,  δ + √(δ Ṽ(t)) }.
```

The integral tends to zero like `t^{−1/2}/λ_T`. So the bound converges to `2P̄(∞)`. For a
relaxed start (`p(0) = π_T`, `M = 1/π(T)`) this limit is `2δ(1 + O(δ))`, which is the exact limit
of the true error.

*Proof.*
- *(a).* `d/dt Var_π(f) = −2E(f) ≤ −2E_T(f)`, where `E_T` keeps only the edges inside `T`. Then
  `E_T(f) = π(T) E_{Q^T}(f|_T) ≥ π(T) λ_T Var_{π_T}(f|_T)`.
- *The outside variance.* Split `Var_π(f) = Σ_T π(f−1)² + Σ_{Tᶜ} π(f−1)²`. The first part is
  `π(T) Var_{π_T}(f|_T) + (P − δ)²/π(T)`, where `P = p(t)(Tᶜ) ∈ [0, Mδ]` by the maximum
  principle. On `Tᶜ`, `0 ≤ f ≤ M`. Together these give `Var_π(f) − π(T) Var_{π_T}(f|_T) ≤ c_M`.
- *Conclusion of (a).* So `d/dt Var ≤ −2λ_T (Var − c_M)`. Grönwall's inequality, together with
  `Var` nonincreasing, gives (a).
- *(b), the decomposition.* From the proof of A1.1,
  `‖e(t)‖₁ ≤ 2P(t) + ∫_0^t e^{−λ_T(t−s)} ‖ρ(s)/π_T‖_{L²(π_T)} ds`. By A1.4 step (4),
  `‖ρ/π_T‖² ≤ π(T) q* E_∂(f_s) ≤ π(T) q* E(f_s)`.
- *The energy decays.* For a reversible chain `E(f_s)` is nonincreasing, since
  `d/ds E = −2‖L f_s‖²`. So `(s/2) E(f_s) ≤ ∫_{s/2}^s E = ½(Var(f_{s/2}) − Var(f_s))`, hence
  `E(f_s) ≤ Ṽ(s/2)/s`. Also `E(f_s) ≤ E_0`.
- *The outside mass.* Finally `P(t) = δ + Σ_{Tᶜ} π(f−1) ≤ δ + √(δ Var(f_t))`, by
  Cauchy–Schwarz, and `P ≤ Mδ`. ∎

The rate is the price of using `T`-data only. The `1/s` decay of the energy is what a reversible
chain gives with no gap, and `1/λ_T` is the cost of moving boundary imbalances through `T`. Part
(a) is of independent use for D1. It certifies that the *full* region chain relaxes at rate
`λ_T`, down to a floor `c_M`, without enumerating the region. That gives D1.5's forecast for
regions too large for D1.5 itself, with a floor in place of convergence to zero.

**Proposition A1.12 (one-shell certificate; credits returns).** Let `T ⊂ T′`, for example
`T′ = T ∪ N(T)`. For any certificate `c_{T′}` of the `T′`-truncation,

```
‖p(t) − p^T(t)‖₁  ≤  ‖p^{T′}(t) − p^T(t)‖₁  +  c_{T′}(t),
‖p^{T′}(t) − p^T(t)‖₁  ≤  ∫_0^t Σ_{z∈∂T, y∈T′∖T} p^T(z,s) Q(z,y) ‖(δ_y − δ_z) e^{(t−s)Q^{T′}}‖₁ ds.
```

*Proof.* The first bound is the triangle inequality. For the second, `d = p^{T′} − p^T` solves
`ḋ = d Q̃′ + p^T (Q̃′ − Q̃)`, where the source row at `z` is `Σ_{y∈T′∖T} Q(z,y)(δ_y − δ_z)`.
Variation of constants, then the triangle inequality. ∎

The second line is A1‴(ii) made exact: each exit attempt is charged by how far apart `z` and
`y` stay under the `T′` dynamics, instead of 2. That decays to zero at rate `λ_{T′}`. So the
first term converges, to `‖π_{T′} − π_T‖₁`. In practice it is cheaper to compute it exactly,
with one integration on `T′`. The second term carries the plateau, but at `T′`'s boundary,
where the flux is lower.

*Measured* (`checks/check_a1t.py`). The table uses word `xxbaaaayyababba` (296 states) with
`T` = top `1 − 10⁻²` of `π` plus the empty structure (85 states, `λ_T = 1.2 × 10⁻³`), and
`T′ = T ∪ N(T)` (224 states, `δ′ = 5.5 × 10⁻⁴`). Each entry is
`t = 10² / 10⁴ / 10⁶`.

| start | true error | running max | cascade A1.7 on `T` | energy A1.11 | shell A1.12 |
| --- | --- | --- | --- | --- | --- |
| unfolded (`M = 35`) | 0.30 / 0.020 / 0.020 | 0.31 | 14 / 29 / 27 | 160 / 46 / 5.1 | **1.2 / 1.6 / 1.3** |
| relaxed (`M = 1.01`) | 0.020 / 0.020 / 0.020 | 0.020 | 2.8 / 14 / 8.9 | 2.8 / 1.4 / **0.15** | **0.13** / 0.82 / 0.53 |

The energy bound at long horizons (same word):

| retained set | start | `t = 10⁶` | `10⁸` | `10¹⁰` | `10¹²` | limit `2P̄(∞)` | true limit `2δ` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `1 − 10⁻²` (85 states) | relaxed | 0.15 | 0.033 | 0.021 | 0.020 | 0.020 | 0.020 |
| `1 − 10⁻⁴` (D1's set) | unfolded | 0.13 | 0.019 | 8.0e-3 | 6.9e-3 | 6.8e-3 | 1.9e-4 |
| `1 − 10⁻⁴` (D1's set) | relaxed | 3.9e-3 | 5.7e-4 | 2.3e-4 | 2.0e-4 | 1.9e-4 | 1.9e-4 |

Every certificate held at every time. Lemma A1.11(a) held at every time.

What the numbers say:
- **The cascade plateaus.** Lemma A1.10 sets a floor at the running maximum, and the leak
  charging puts the cascade 50–1,000× above that floor on this small `T`.
- **The shell certificate is 10–20× lower than the cascade** at every time past `t = 10`. Its
  exact part converges to `2(δ − δ′)` as predicted. All of its excess is the `T′` cascade's
  plateau.
- **The energy certificate is the only one that converges.** From a relaxed start it reaches
  the true limit `2δ` (to two digits by `t = 10¹²`). On D1's retained set it beats the cascade's
  `0.26` from `t ≈ 10⁶`, and reaches `10⁻²` near `t = 10⁹`. Exact retirement there happens at
  `t ≈ 10³`. So the D1 bottleneck is lifted in principle, but at a rate that is not yet useful.
  From a concentrated start its limit is `2Mδ`, not `2δ`, because the maximum principle is the
  only control of the outside.
- **A disconnected retained set defeats everything, correctly.** On the second word
  (`xxbbbaabbyyababba`, `T` of 102 states), `λ_T = 0`: the reflecting chain cannot cross
  between the pieces of `T`. The true truncation error is then itself `O(1)` (1.9). The energy
  and cascade bounds grow without limit, and the shell bound stays near 20. So a retained set
  should be chosen connected, a constraint the mass-based rule of D2 does not impose.

*Still open in A1‴.* The original two items, (i) the constant and (ii) the leak charge, stand.
(ii) is now Proposition A1.12, with its cost made explicit. Two new items:
- (iii) *A faster rate in A1.11.* The `t^{−1/2}` comes from the energy decay with no gap. Using
  (a) inside the integral already removes `V` in favour of `c_M`. Getting exponential decay
  would need a gap for the outside, which is exactly what `T`-data cannot provide (A1.2(i)).
- (iv) *A floor below `2Mδ` from concentrated starts.* This needs a control of `f` outside `T`
  that is sharper than the maximum principle. A cascade that applies A1.11 to each peeled part
  `r_k` (density bound `M_k ≈ 1`) is valid, by the linearity used in A1.7. But its leak terms on
  the carried excess still do not decay, so it lowers the floor only for mass that has already
  been peeled.

**A2 (the frozen-separator defect).** Write `Q_n = Q_n^A + Q_n^∂`, where `Q_n^∂` carries
exactly the moves that delete an arc of the anchor set. Theorem 3 factorises `Q_n^A`.
Between reviews the integrator advances `exp(dt·Q_n^A)` and `Q_n^∂` is **not integrated at
all** — not split, not approximated, omitted. So the defect is first order in `dt`, not the
`O(dt²‖[·,·]‖)` of a Lie–Trotter splitting:

```
‖ e^{dt·Q_n} p  −  e^{dt·Q_n^A} p ‖₁   =   dt · Φ(p)  +  O(dt²),
Φ(p)  =  Σ_{S ∈ Φ_A} p(S) · Σ_{e ∈ A} r(H(S ∖ e) − H(S))
```

The `conditioned` term of §5.1 is measured **once, at promotion**, and bounds mass off the
fibre at that instant; nothing accounts for mass that should flow off the fibre during the
interval. Demotion is an equilibrium test, so it is a guard, not an accounting.

Unlike A1, this one looks *closable with data already in hand.* Deleting `e ∈ A` merges the
two regions adjacent to `e`, so by Lemma 2 the rate `r(H(S∖e) − H(S))` depends on `S` only
through those two factors. Under the stored product law `Φ(p)` is therefore a double sum
over two regions' supports — exactly the cost of the joint that `promote` already forms. So
the conjecture is: `Φ(p)` is computable at each step at no new asymptotic cost, and
`∫ Φ(p(s)) ds` is a valid additional certificate term. Prove it, compute it, and add it to
`slack`. If it turns out large, the review interval is too long and the measurement says by
how much.

**[Rev. 2] A2 is resolved: the conjecture holds, with one correction.** The first-order term
is `2dt·Φ(p)`, not `dt·Φ(p)`. Mass leaves the fibre, and the fibre's reflecting generator keeps
it, so the `L¹` defect counts the mass twice: once where it is and once where it is not.

**Theorem A2.1 (escape certificate).** Let `p(0)` be supported in `Φ_A`, and let
`p^A(s) = p(0)e^{sQ̃_A}`, where `Q̃_A` is the reflecting restriction of `Q_n` to `Φ_A`
(extended by zero). Then for all `t ≥ 0`,

```
‖p(0)e^{tQ_n} − p^A(t)‖₁  ≤  2 ∫_0^t Φ(p^A(s)) ds,        Φ(p) = Σ_{S∈Φ_A} p(S) Σ_{e∈A} r(H(S∖e) − H(S)),
```

and the bound is sharp to first order: the left side is `2tΦ(p(0)) + O(t²)`.

*Proof.* This is the second bound of Theorem A1.1 with `T = Φ_A`. The only moves that leave
`Φ_A` delete an anchor, so `p^A(s)(Q_n − Q̃_A) = Σ_S p^A(S) Σ_{e∈A} r_e(S)(δ_{S∖e} − δ_S)`.
The positive parts sit off the fibre and the negative parts on it, so no cancellation occurs,
and the norm is exactly `2Φ(p^A(s))`. Sharpness follows from expanding both exponentials to
first order. ∎

**Proposition A2.2 (two-region cost).** If `p = ⊗_a p_a` is an anchored product law, then

```
Φ(p)  =  Σ_{e∈A}  Σ_{B_e, B_{par(e)}}  p_e(B_e) p_{par(e)}(B_{par(e)}) · r(Δ_e(B_e, B_{par(e)})),
```

where `par(e)` is the anchor (or `⊥`) that owns `e`. The cost is `Σ_{e∈A} |T_e|·|T_{par(e)}|`.

*Proof.* Deleting `e` merges the face `F_e` with the face of `par(e)` and changes no other
face. By face additivity (S2a),
`H(S∖e) − H(S) = w(merged face) − w(F_e(S)) − w(F_{par(e)}(S))`, which depends on `S` only
through the coordinates `B_e` and `B_{par(e)}`. Under a product law, the other coordinates
sum out to 1. ∎

*Measured* (`checks/check_certificates.py`): over all 95 anchor sets of two words
(`n = 7, 8`), with both the conditional-Gibbs and the point-mass initial laws, the ratio of
true defect to `2∫Φ` never exceeded `0.995`. That is the first-order sharpness predicted by
A2.1. The two-region formula agreed with direct summation to `10⁻¹⁰` on all 308 anchor sets of
a length-10 word.

**Corollary A2.3 (uniform in time).** Theorem A2.1 grows linearly in `t`, like any FSP bound.
Theorem A1.1 with `T = Φ_A` gives a bound that does not. Every ingredient factorises:
- `π_{Φ_A}` is the product of the regions' conditional Gibbs measures (Lemma 2), so
  `δ = 1 − π(Φ_A)` comes from T1;
- `λ_{Φ_A} = min_a λ(Q^{(a)})`, since the eigenvalues of a Kronecker sum are sums of the
  factors' eigenvalues;
- `M = π(Φ_A)⁻¹ ∏_a max_B p_a(B)/π_a(B)`;
- `Γ_{Φ_A} ≤ π(Φ_A)·|A|·Σ_{e∈A} Σ_{B_e,B_{par(e)}} π_e(B_e) π_{par(e)}(B_{par(e)}) r_e²`
  (Cauchy–Schwarz on `q_out = Σ_e r_e`) is again a sum of two-region terms.

So the fibre-escape error can be certified uniformly in time at two-region cost, given the
regional gaps. Those gaps are exactly what D1 needs anyway (Corollary D1.1).

**The repaired certificate.** Combining Lemma 5, A1.3 and A2.1, the transiently valid `L¹`
certificate for the anchored solver on one review interval is

```
slack  +  Σ_a  min(leak term, B-term) for T_a     +  2∫Φ(p^A)   (or the A2.3 bound)
```

accumulated across intervals by Proposition F1.1. The `2ε_eq(T_a)` terms of the original are
the `t → ∞` limit of the per-region `B`-terms, so they are subsumed.

**A3 (goal-oriented certificates).** Every reported output is a low-dimensional linear
functional `⟨f, p⟩` — a marginal, a basin occupancy. Certifying `‖p̂ − p‖₁` certifies all
functionals at once, which is the most expensive thing one can ask for. Pose instead: solve
the adjoint equation `−dφ/ds = Q_n^⊤ φ` backward from `φ(t) = f`, and certify
`|⟨f, p̂⟩ − ⟨f, p⟩|` by a residual weighted by `φ`, in the manner of goal-oriented a
posteriori estimation for differential equations (Becker–Rannacher). Two questions. Does
the adjoint inherit the structure — is `(⊕_a Q^{(a)})^⊤ = ⊕_a (Q^{(a)})^⊤`, so that `φ`
is representable in the same tensor form? (It is, trivially; the content is whether the
*retained set* for `φ` is as small.) And does the resulting estimate admit a genuine
certificate rather than an asymptotic estimate? If yes, the retained set would be chosen by
importance to `f` instead of by probability, which is a different algorithm and plausibly a
large constant factor.

**[Rev. 2.11] A3 is answered, with a twist.** For reflecting truncation, the
adjoint correction is *exactly* the primal solved on a larger set. So goal orientation buys no
new approximation. What it buys is a new kind of **certificate**: one that depends on the
observable only through its variance and its Dirichlet energy, and that grows only like
`√(δ′t)` over long horizons, where every `L¹` certificate grows linearly.

Throughout, `f` is a function on `Ω`, `osc f = max f − min f`, and `φ_u = e^{uQ} f`, so that
`φ_u(x) = E_x f(X_u)`. This is the adjoint solution: it solves `∂_u φ = Qφ` with `φ_0 = f`.
Write `e(t) = p(t) − p^T(t)`.

**Theorem A3.1 (exact dual-weighted representation).** For `p(0)` supported in `T`,

```
⟨e(t), f⟩  =  ∫_0^t Σ_{z∈∂T} Σ_{y∉T} p^T(z,s) Q(z,y) [ φ_{t−s}(y) − φ_{t−s}(z) ] ds.
```

*Proof.* Pair formula (ii) in the proof of A1.1 with `f`. The source `p^T(s)(Q − Q̃)` is
`Σ p^T(z,s) Q(z,y)(δ_y − δ_z)`, and `⟨δ_x e^{uQ}, f⟩ = φ_u(x)`. ∎

So the error in a functional is the primal boundary flux weighted by the adjoint's
**differences across boundary edges**. Since `|φ(y) − φ(z)| ≤ osc f`, it is never more than
`(osc f / 2)` times the leak bound `2∫J`. The adjoint has the anchored structure, as A3
expected: `(⊕_a Q^{(a)})ᵀ = ⊕_a (Q^{(a)})ᵀ`.

**Lemma A3.2′ (the dual-weighted estimate is a larger primal).** Let `T* ⊇ T ∪ N(T)` and
`φ̂_u = e^{uQ^{T*}} f|_{T*}`, the adjoint of the reflecting chain on `T*`. Define `η(t)` as the
right-hand side of A3.1 with `φ̂` in place of `φ`. Then

```
⟨p^T(t), f⟩ + η(t)  =  ⟨p^{T*}(t), f⟩.
```

*Proof.* `η(t) = ⟨p^{T*}(t) − p^T(t), f⟩` by the variation-of-constants formula of A1.12, paired
with `f`. Every exit from `T` lands in `T*`. ∎

This answers A3's first question in the negative, for this approximation class. The adjoint's
retained set must contain the primal's outer shell, and so it is *larger* (measured
`|T*|/|T| ≈ 5` for one shell, 12–15 for two). Using the adjoint there costs one solve on `T*`
per functional, which is what solving the primal on `T*` costs for *all* functionals. A
cheaper algorithm would need an approximation that is not a truncation.

**Theorem A3.2 (certified dual-weighted residual).** With `T*`, `φ̂` and `η` as above,

```
|⟨e(t), f⟩ − η(t)|  ≤  osc f · ∫_0^t Σ_{z,y} p^T(z,s) Q(z,y) [ π*_{t−s}(y) + π*_{t−s}(z) ] ds,
```

where `π*_u(x) = min{1, ℓ*_u(x)/2}`, and `ℓ*` is A1.4's leak vector for `T*`.

*Proof.* Couple the true chain and the reflecting chain on `T*` from `x` with the same clock,
until the first proposed jump out of `T*`. Up to then they coincide. Both values lie in
`[min f, max f]`. So `|φ_u(x) − φ̂_u(x)| ≤ osc f · P_x(an exit attempt before u)`, and that
probability is at most the expected number of attempts, `ℓ*_u(x)/2`. Insert this into A3.1. ∎

The remainder is second order: primal flux into `N(T)`, times the probability that the adjoint
leaves `T*`.

**Lemma A3.4 (certified relaxation of an observable).** Let `T′` be any set whose reflecting
chain has gap `λ′ > 0`, and let `δ′ = π(Ω ∖ T′)`. Then

```
Var_π(φ_u)  ≤  V_f(u)  :=  min{ Var_π f ,  δ′ (osc f)² + Var_π f · e^{−2λ′u} }.
```

*Proof.* `d/du Var_π(φ_u) = −2E(φ_u) ≤ −2E_{T′}(φ_u)`, where `E_{T′}` keeps only the edges inside
`T′`. Then `E_{T′}(φ) = π(T′) E_{Q^{T′}}(φ) ≥ π(T′) λ′ Var_{π_{T′}}(φ)`. Centring at the `π_{T′}`
mean gives `Var_π(φ) ≤ π(T′) Var_{π_{T′}}(φ) + δ′ (osc f)²`, since `φ_u` takes values in
`[min f, max f]`. So `d/du Var ≤ −2λ′(Var − δ′(osc f)²)`. Apply Grönwall. ∎

This is A1.11(a) for functions. Because `φ` is bounded by `f`'s range, the floor is
`δ′(osc f)²`, not `M²δ`.

**Proposition A3.3 (gradient certificate; no adjoint solve).** With `c_e = π(z)Q(z,y)` and
`f_s = p^T(s)/π`,

```
|⟨e(t), f⟩|  ≤  ∫_0^t √( Σ_{e=(z,y)} c_e f_s(z)² ) · √( min{ E(f), V_f((t−s)/2)/(t−s) } ) ds.
```

The same bound with `T` replaced by `T*` certifies the corrected value `⟨p^{T*}, f⟩` of A3.2′.

*Proof.* Apply Cauchy–Schwarz to A3.1 over edges:
`Σ_e c_e f_s(z)|∇_e φ| ≤ √(Σ_e c_e f_s(z)²) · √(Σ_e c_e |∇_e φ|²)`. The last sum is at most
`E(φ_{t−s})`. As in A1.11, `E(φ_u)` is nonincreasing, so `E(φ_u) ≤ Var(φ_{u/2})/u ≤ V_f(u/2)/u`
by A3.4. ∎

The observable enters only through `Var_π f` and `E(f)`. For an arc indicator, both are
partition-function quantities (T1). Without A3.4 the bound grows like `√t`. With it, the growth
is `2 osc f · √(δ′ t)` on top of a constant of order `√(Var_π f / λ′)`. This is the "importance
to `f`" that A3 asked for, located in the certificate rather than in the retained set.

*Measured* (`checks/check_a3.py`). Two words with `T` = top `1 − 10⁻²` of `π` plus the empty
structure. Both `T` are disconnected (`λ_T = 0`), so the primal is genuinely poor: from the
unfolded start its `L¹` error is 1–2. `T*_2 = T ∪ N(T) ∪ N²(T)`, of 1,243 and 1,829 states. Two
observables were used: the most probable arc (`π`-marginal 0.93 and 0.98) and the open-chain
indicator. Entries are at `t = 1 / 10² / 10⁶`.

| word, start, `f` | true `⟨e,f⟩` | `(osc f/2)` · cascade `L¹` | A3.3 + A3.4 on `T` | error of corrected value | A3.2 remainder | A3.3 + A3.4 on `T*_2` (certifies corrected value) |
| --- | --- | --- | --- | --- | --- | --- |
| `xxbbbaabbyyababba`, unfolded, arc | 0.015 / 0.52 / 0.93 | 0.41 / 36 / 7.6e4 | 0.56 / 18 / 41 | 2e-5 / 3e-4 / 9e-5 | 2.5e-3 / 9.0 / 3e5 | **0.011 / 0.47 / 0.27** |
| `xxbbbaabbyyababba`, relaxed, open chain | −8e-4 / −3e-4 / −4e-5 | 0.013 / 0.93 / 6.0e3 | 6e-3 / 0.13 / 1.8 | 3e-7 / 6e-7 / 2e-7 | **3.5e-5** / 0.23 / 3e4 | 1.1e-4 / **0.013 / 0.19** |
| `xxbbbaaaaaayyababba`, unfolded, arc | 0.025 / 0.80 / 0.98 | 0.82 / 82 / 8.2e5 | 6.2 / 196 / 5.4e3 | 2e-3 / 0.028 / 8e-4 | **0.14** / 161 / 2e6 | 0.54 / **6.6 / 1.7** |
| `xxbbbaaaaaayyababba`, relaxed, open chain | −5e-5 / −1e-5 / −1e-6 | 0.012 / 1.05 / 540 | 1e-3 / 0.022 / 2.3 | 3e-7 / 4e-6 / 9e-8 | 7.8e-5 / 0.51 / 2.4e4 | **2.9e-5 / 4.3e-3 / 0.55** |

All 16 (word, start, observable) runs passed at every time:
- the A3.1 identity, to quadrature accuracy (at most `4 × 10⁻⁶`);
- the A3.2′ identity;
- every enclosure.

What the numbers say:
- **The corrected value is excellent**, with error `10⁻⁷`–`3 × 10⁻²`, even where `T` is
  disconnected and the primal's `L¹` error is `O(1)`. That is A3.2′: it is the `T*_2` primal.
- **At short times the second-order remainder (A3.2) is the best certificate**, 10–100× below
  even the oracle `L¹` bound. It grows linearly afterwards, like every contraction-based bound
  (Lemma A1.10).
- **At long times the gradient certificate on `T*_2` is the only one that grows slowly**, like
  `√(δ′t)`. It is 0.19–1.7 at `t = 10⁶`, against 540–8 × 10⁵ for the `L¹` cascade. It is still far above the
  true error of the corrected value.

*Still open in A3.*
- (α) An approximation class where the adjoint's retained set is genuinely smaller than the
  primal's: for example, a low-rank or anchored adjoint for a localised `f` (G1, A5), not a
  truncation.
- (β) Closing the gap between the A3.3 certificate and the true error at long times. A3.3 still
  bounds the energy decay at the gap-free rate `1/u`, and it loses a Cauchy–Schwarz factor over
  the boundary edges.

*Literature.* Adjoint-weighted a posteriori estimation for the master equation has been used
for **time-integration** error (Kormann 2016, arXiv:1610.03232), as estimates. A certified
dual-weighted residual for **state-space truncation**, the identity A3.2′, and the gradient
certificate A3.3 were not found.

**[Rev. 2.17] Parameter sensitivity of observables (A3 applied to A4).** The
representation in A3.1 also measures sensitivity to the energy parameters. It gives each
parameter's exact effect on an observable at every time, from one forward solve and one backward
solve for all parameters together. On the toy model, the transient sensitivity can exceed the
equilibrium one by 270×, can reverse its sign, and can reorder the parameters by importance.

**Theorem A3.5 (adjoint sensitivity).** Let `w` be an energy parameter, `Φ_w = ∂H/∂w` its feature
count, and `Q` the Metropolis generator. Then

```
S_w(t)  :=  d/dw ⟨p_t, f⟩  =  ∫_0^t ⟨ p_s , B_w φ_{t−s} ⟩ ds,          φ_u = e^{uQ} f,
B_w(x, y)  =  −β (Φ_w(y) − Φ_w(x)) Q(x, y) 1[H(y) > H(x)]   (x ≠ y),     rows of B_w sum to 0.
```

At moves with `H(y) = H(x)` the rate has a kink, and `S_w` is the one-sided derivative. As
`t → ∞`, `S_w(t) → d/dw ⟨π, f⟩ = −β Cov_π(f, Φ_w)`.

The forward solve `p_s` and the backward solve `φ_u` do not depend on `w`. So all parameters cost
one primal solve, one dual solve, and one sum over edges per parameter. This is the adjoint
method. In the symmetrised eigenbasis it has a closed form, the Daleckii–Krein formula for the
derivative of `e^{tQ}`:

```
S_w(t)  =  Σ_{k,j} a_k b_j M^w_{kj} (e^{λ_k t} − e^{λ_j t}) / (λ_k − λ_j),        M^w = Uᵀ D^{1/2} B_w D^{−1/2} U,
```

where `D = diag(π)`.

*Proof.* Differentiate `p′ = pQ` in `w`. Then `ṗ := ∂_w p` satisfies `ṗ′ = ṗQ + pB_w` with
`ṗ(0) = 0`, so `ṗ_t = ∫_0^t p_s B_w e^{(t−s)Q} ds`; pair it with `f`. The form of `B_w` comes from
differentiating `e^{−β max(0, ΔH)}`. The limit follows from `p_t → π` and
`∂_w π = −β π (Φ_w − ⟨π, Φ_w⟩)`. ∎

**Corollary A3.6 (on a truncation).** Replace `p_s` by the reflecting-truncation law `p^T_s`
(A1). The change in `S_w` is at most
`∫_0^t ‖p_s − p^T_s‖₁ · ‖B_w φ_{t−s}‖_∞ ds ≤ β · max|ΔΦ_w| · q* · osc(f) · ∫_0^t ‖p_s − p^T_s‖₁ ds`.
So any A1 certificate gives a certified sensitivity. The dual `φ` can be truncated as in A3.2′.
This corollary was not exercised here.

*Measured* (`checks/check_a3s.py`, `xxbaaaayyababba`, 296 states, `β = 1`). Eight parameters, two
starts (unfolded; quench at `β₀ = 0.3`), and two observables (the occupancy of the most probable
arc; the open chain). Times run from `10⁻²` to `10⁷`.
- *Checks.* The adjoint agrees with central finite differences to a relative `1.4·10⁻⁵` in the
  worst case, and to `10⁻⁸` or better for the parameters of common faces. The `t → ∞` limit equals
  `−β Cov_π` in every case.
- *Linear range.* For a finite shift `η = 0.1`, the linear prediction `η S_w` is within 0.5–10% of
  the true change at the peak time. The one exception is `hp_len` at late times (33%), where `η`
  is multiplied by hairpin lengths of up to 9.

Peak transient sensitivity against equilibrium sensitivity:

| observable, start | parameter | peak size of `S_w(t)` (at `t`) | size of `d/dw ⟨π, f⟩` | ratio |
| --- | --- | --- | --- | --- |
| open chain, unfolded | `hp_len` | 1.27 (5) | 0.114 | 11 |
| open chain, unfolded | `int_len` | 0.136 (9) | 0.0079 | 17 |
| open chain, unfolded | `multi`, `multi_branch` | 4.8·10⁻⁶, 9.6·10⁻⁶ (4.5) | 3.8·10⁻⁸, 7.7·10⁻⁸ | 130 |
| open chain, quench | `multi`, `multi_branch` | 1.0·10⁻⁵, 2.1·10⁻⁵ (1.6) | as above | 270 |
| arc `(1,7)`, unfolded | `hp_len` | 0.353 (11), **sign opposite** to equilibrium | 0.246 | 1.4 |
| arc `(1,7)`, either start | `stack` | 0.182 (`10⁴`) | 0.182 | 1.0 |

Four findings:
- **Kinetic and thermodynamic sensitivities can have opposite signs.** Raising the hairpin
  length penalty raises the equilibrium occupancy of arc `(1,7)`. During folding from the
  unfolded state it lowers that occupancy, because it slows the nucleation that the arc's
  competitors share.
- **The ranking of parameters changes over time.** For the open-chain observable from the
  unfolded state, equilibrium ranks the parameters `hp_len > stack > hairpin > int_len > interior`.
  At the transient peak the order is `hp_len > hairpin > int_len > stack ≈ interior`. A
  parameter study done at equilibrium would point at the wrong parameters for kinetics.
- **Rare-face parameters show up mainly in the transient.** This is A4.4 at the level of an
  observable: the multiloop parameters are 130–270× more influential during folding than at
  equilibrium.
- **Some parameters cannot be told apart.** `hairpin` and `ext_branch` have identical
  sensitivities at every time. In this word every hairpin is an exterior branch, so their
  features are collinear on `S_n`. Only their sum is identifiable, from equilibrium or from
  kinetics. This is a property of the instance, which A3.5 exposes at no extra cost.

*Literature.* The adjoint method for ODE sensitivities is standard (Cao, Li, Petzold and Serban
2003). The Fréchet derivative of the matrix exponential is classical (Daleckii–Krein; Higham
2008, ch. 10). Adjoint parameter sensitivity of master-equation *observables* appears in reaction
networks, typically by simulation. Neither its use with a certified truncation (A3.6) nor the
kinetic-against-thermodynamic sign reversal for folding energy parameters was found.

*Still open.*
- (α) Running A3.6 with certified truncations on instances beyond enumeration.
- (β) A certified bound on the linearisation remainder for finite `η`. It is `O(η²)` away from
  kinks, but it is first order at moves with `ΔH = 0`.

**A4 (conditioning in the data).** `w` is known to finite precision. Bound

```
‖ p_n(t; w) − p_n(t; w') ‖₁  ≤  C_n(t) · ‖w − w'‖_∞
```

and determine whether `C_n(t)` can be taken uniform in `t`. A crude argument gives only
`C_n(t) ∼ κ t (e^{β‖w−w'‖} − 1)`, which is astronomically large; reversibility should do
better, since the *stationary* perturbation obeys a standard Gibbs bound linear in
`β‖w − w'‖`. This is not a side issue. If `C_n(t) ≫ 10³` at the times of interest, then
computing `p_n(t)` to `L¹` tolerance `10⁻³` is answering the wrong question to spurious
precision, and the entire certificate program is calibrated to the wrong scale. The answer
determines what `ε` in Problem P should even be.

**[Rev. 2] The stationary half, which already settles the scale question.**

**Proposition A4.1.** Let `η = ‖w − w′‖_∞` and let `F_n = ⌊n/2⌋ + 1` be the largest possible
number of faces. Then `‖π_w − π_{w′}‖₁ ≤ 2(1 − e^{−2βF_nη})`. Conversely, if `w′ = w + η` on
all hairpin faces, then `π_{w′}` is `π_w` exponentially tilted by the hairpin count `h(S)`.
When `h` has standard deviation `σ_h` under `π_w`, the `L¹` distance is
`βη σ_h √(2/π) + O((βησ_h)²)` (with `π` here the number 3.14159…).

*Proof.* `|H_w(S) − H_{w′}(S)| ≤ F_n η` for every `S`, so `π_{w′}(S)/π_w(S)` lies in
`[e^{−2βF_nη}, e^{2βF_nη}]`, and `TV ≤ 1 − e^{−2βF_nη}`. For the converse, expand the tilt
to first order: the `L¹` distance is `βη E|h − Eh| + O(η²)`, and `E|h − Eh| ≈ σ_h√(2/π)` when
`h` is approximately Gaussian. ∎

The hairpin count of a random secondary structure grows linearly in `n`, and so (generically)
does its variance. So `σ_h ∝ √n`, and the stationary `L¹` sensitivity to a uniform hairpin
shift grows like `βη√n`. Even before that growth: with parameter uncertainty
`η ≈ 0.1` kcal/mol and `β ≈ 1.6` mol/kcal, the induced `L¹` uncertainty is
`≈ 0.13 σ_h`. This exceeds `10⁻³` as soon as the hairpin count fluctuates by more than about
`0.01`, which is every nontrivial instance. **An `L¹` tolerance of `10⁻³` on the full law is
below the uncertainty of the model itself.** Low-dimensional functionals (pair marginals,
basin occupancies) do not suffer this `√n` amplification, which is the argument for P_f (§2.2)
and A3. The transient half (uniformity of `C_n(t)` in `t`) was open, as a twin of C0; see revision 2.16 below.

**[Rev. 2.16] A4, the transient half.** Revision 2.16 gives three results:
- transient sensitivity is not controlled by stationary sensitivity, and the gap can be a factor of
  `10⁶`;
- a gap-free a priori bound;
- on the toy model, the transient sensitivity stays within 1.5× of the stationary one, except for
  parameters of faces that are rare at equilibrium.

*Setting.* `H → H′` changes both `π` and the rates. Let
`ε = max over moves x → y of |(H′(y) − H′(x)) − (H(y) − H(x))|` be the edge-local change. A
uniform shift of one parameter by `η` changes at most three faces per move, so `ε ≤ 3η` per unit of
that parameter's multiplicity. For Metropolis or Glauber rates, `Q′(x,y)/Q(x,y) ∈ [1/σ, σ]` with
`σ = e^{βε}`. Unlike in C0, the ratio is not symmetric, and `π′ ≠ π`.

**Theorem A4.2 (gap-free transient bound).** From a common start,

```
‖p_t − p′_t‖₁  ≤  2(σ − 1) · min{ N(t),  √(q* Γ_t t) },
N(t) = ∫_0^t E_{p′_s}[q] ds,        Γ_t = sup_{s≤t} (1 + χ²(p′_s ‖ π)),
```

where `q(x) = −Q(x,x)` and `q* = max q`.

*Proof.*
- *Duhamel.* `p′_t − p_t = ∫_0^t p′_s (Q′ − Q) e^{(t−s)Q} ds`. Test against `|g| ≤ 1`, put
  `φ_u = e^{uQ}g`, and use that rows of `Q′ − Q` sum to zero. The integrand becomes
  `Σ_{x,y} p′_s(x) (Q′ − Q)(x,y) [φ(y) − φ(x)]`.
- *Rate change.* `|Q′ − Q| ≤ (σ − 1)Q`.
- *First form.* `|∇φ| ≤ 2` gives `2(σ − 1)N(t)`.
- *Second form.* Cauchy–Schwarz in `π` gives `(σ − 1)√(q* Γ) · √(2E(φ_u))`. Then use
  `E(φ_u) ≤ Var_π(g)/(2u)` (`E` is nonincreasing along the semigroup and integrates to at most
  `Var/2`), and `∫_0^t u^{−1/2} du = 2√t`. ∎

**Corollary A4.3.** For any `T`, `sup_t ‖p_t − p′_t‖₁` is at most the larger of two terms:
- the A4.2 bound at `T`;
- `‖π − π′‖₁ + √χ²(p_0‖π) e^{−λT} + √χ²(p_0‖π′) e^{−λ′T}`, using both gaps (D1.5).

**Proposition A4.4 (stationary sensitivity is no proxy, and the growth in depth is real).**
For every `ε > 0` and `η < 2`, there is an energy change with edge-local size `ε` and
`‖π − π′‖₁` arbitrarily small, and a start, such that `sup_t ‖p_t − p′_t‖₁ ≥ η`.

*Proof.*
- *The construction.* Take a binary tree of depth `k`, with flat intermediate levels and deep
  leaves. Tilt the intermediate nodes by `+ε/2` (left children) and `−ε/2` (right children).
- *`π` hardly moves.* Only the intermediate nodes move in `π`, and their mass is
  `O(2^k e^{−β·deep})`.
- *The leaf laws.* From the root, the hitting law of the leaves is the current distribution of a
  unit flow into the grounded leaves. At each node, current splits in proportion to the effective
  conductances of the two subtrees. Those subtrees differ only in their first edge. So both leaf laws
  are products of Bernoullis over levels, with different parameters. Their `L¹` distance tends to
  2 (Kakutani). Deep leaves hold it for as long as escape takes. ∎

The mechanism is the same as in C0.2, now driven by energies that are invisible at equilibrium.
Under Metropolis it needs *uphill or level* branching. A choice between two downhill moves has rate
1 either way, whatever the energies, so it cannot be biased. Under Glauber it can.

*Measured* (`checks/check_a4t.py`). On the toy model, the word `xxbaaaayyababba` (296 states),
`β = 1`. Three starts: unfolded, quench at `β₀ = 0.3`, and relaxed (`π` on its top 99%). Four
perturbations:

| perturbation | `σ` | `‖π − π′‖₁` | sup over `t` of `‖p_t − p′_t‖₁` (three starts) | A4.2 `≤ 10⁻²` up to `t =` |
| --- | --- | --- | --- | --- |
| hairpin + 0.1 | 1.105 | 0.042 | 0.042–0.063 | 0.02–0.09 |
| stack + 0.1 | 1.221 | 0.047 | 0.049 | 0.01–0.04 |
| stack + 0.02 | 1.041 | 0.0091 | 0.0097–0.0099 | 0.05–0.2 |
| multiloop branch + 0.1 | 1.221 | 4.8·10⁻⁷ | 4.8·10⁻⁷–1.7·10⁻⁵ | 0.01–0.04 |

The tilted tree (A4.4, `ε = 0.4`, Metropolis): `‖π − π′‖₁ ≤ 1.8·10⁻⁷` at every depth. The sup over
`t` of the `L¹` distance grows with depth:

| depth | 2 | 4 | 6 | 8 | 10 (2,047 states) |
| --- | --- | --- | --- | --- | --- |
| sup over `t` of `‖p_t − p′_t‖₁` | 0.13 | 0.19 | 0.23 | 0.26 | 0.28 |

This growth is roughly `√depth`, which is what a product of biased Bernoullis gives before saturation.

Three findings:
- **On the toy model, transient sensitivity ≈ stationary sensitivity** (at most 1.5×) for the
  parameters that matter at equilibrium. The worst case is the unfolded start under a hairpin
  shift, at `t ≈ 5`.
- **Parameters of rare faces show A4.4 in the wild.** A multiloop-branch shift moves `π` by
  `5·10⁻⁷`, but moves the transient by up to `1.7·10⁻⁵`, 35× more, at `t ≈ 0.5` after a quench.
  Multiloops are visited in passing but not held at equilibrium. So stationary sensitivity
  analyses under-report how uncertain the kinetics are for exactly the parameters that kinetics
  depend on.
- **The a priori bounds are weak.** A4.2 certifies `10⁻²` only up to `t ≈ 0.01–0.2`. Corollary
  A4.3 is vacuous (2) from far-from-equilibrium starts, and 0.20–0.28 from the relaxed start, where
  the truth is `5·10⁻⁷`–`0.05`. The cause is the gap: `λ ≈ 3·10⁻³`, so the late branch takes over
  only after the early branch has grown.

*Consequence for the framing.* The problem's accuracy target is relative to a fixed energy model.
A4 (stationary) and A4.4 (transient) together say that:
- below about `βη√n` on the full law, the target is below model uncertainty at equilibrium;
- in the transient, the uncertainty can be larger still. That happens through parameters invisible
  at equilibrium, and it is uncontrolled by any stationary quantity.
Low-dimensional observables (A3) are again the remedy. A3.1's representation applies verbatim with
`Q′ − Q` in place of the truncation flux. That gives a computable first-order sensitivity of
`⟨p_t, f⟩` to each parameter.

*Still open in A4.*
- (α) A uniform-in-time bound of C0.1's form, `C(σ)·√χ²(p_0‖π) + C′·‖π − π′‖`, for `π′ ≠ π`.
  A4.4 does not rule it out, because its start has huge `χ²`.
- (β) Using A3.1 with `Q′ − Q` as a certified parameter-sensitivity tool.

**A5 (certificates for signed low-rank).** Lemma 5 gives additivity of `L¹` errors across a
*product*. For a rank-`ρ` representation `Σ_{i≤ρ} λ_i ⊗_a p_a^{(i)}` the analogous
statement carries `Σ_i |λ_i|`, which is not `1` once the `λ_i` are signed — as they are
after any orthogonalisation. Whether a numerically usable certificate exists for signed
low-rank representations is open, and determines whether B1's answer could ever be used.

**[Rev. 2.6] A5 is resolved, with one caveat.** A numerically usable certificate
exists. The fix is to stop doing `L¹` bookkeeping term by term. Instead:
- measure each *defect* (truncation, rounding, splitting) as a single low-rank tensor, in a
  product-weighted `L²` norm that factorises over regions and bounds `L¹`;
- propagate the defects in `L¹`, where every Markov semigroup is a contraction for signed
  vectors as well as for probabilities.

`Σ_i |λ_i|` then never appears. The caveat is that summing defects over a trajectory loses
cancellations between steps, as every telescoping certificate does.

Notation: `x = Σ_{i≤ρ} λ_i ⊗_a x_a^{(i)}` is a signed rank-`ρ` tensor on `Π_a S_a`, with no sign
or mass conditions. For a product probability `μ = ⊗_a μ_a` with full support, write
`‖x‖²_{1/μ} = Σ x² / μ`.

**Theorem A5.1 (product bracket).** For every signed `x` on `Π_a S_a`,

```
L(x) := max_{σ_a ∈ {±1}^{S_a}} ⟨x, ⊗_a σ_a⟩   ≤   ‖x‖₁   ≤   U(x) := inf_{μ = ⊗_a μ_a} ‖x‖_{1/μ}.
```

Both sides equal `‖x‖₁` when `x` has rank one. For `x` of rank `ρ`, both are computed by
alternating updates, each of which is monotone and closed-form:
- for `U`: `μ_a ∝ √c_a`, with `c_a(s) = Σ_{other coordinates} x²/Π_{b≠a} μ_b`. This costs
  `O(ρ² Σ_a |S_a|)` per sweep.
- for `L`: `σ_a = sign(Σ_i λ_i x_a^{(i)} Π_{b≠a} ⟨x_b^{(i)}, σ_b⟩)`. This costs `O(ρ Σ_a |S_a|)`
  per sweep.

Any value reached along the way is a valid bound.

*Proof.*
- *Bracket.* The left inequality is Hölder's, since `|⊗σ_a| = 1`. The right one is
  Cauchy–Schwarz: `Σ|x| = Σ (|x|/√μ)√μ ≤ ‖x‖_{1/μ}`, using `Σμ = 1`.
- *Rank one.* If `x = λ ⊗ x_a`, take `σ_a = sign x_a` and `μ_a = |x_a| / ‖x_a‖₁`.
- *Evaluating the norm.* `‖x‖²_{1/μ} = Σ_{i,j} λ_i λ_j Π_a ⟨x_a^{(i)}, x_a^{(j)}⟩_{1/μ_a}`
  factorises.
- *The `U` update.* With the other factors fixed, this is
  `min Σ_s c_a(s)/μ_a(s)` subject to `Σ μ_a = 1`, whose minimiser is `μ_a ∝ √c_a`.
- *The `L` update.* With the other factors fixed, the objective is linear in `σ_a`. ∎

**Theorem A5.2 (cascade).** Run any scheme `q̃_{k+1} = q_k e^{h_k Q}`, `q_{k+1} = q̃_{k+1} − d_{k+1}`
from `q_0 = p(0)`, where `d_k` is the defect introduced at step `k`. Then, with `s_k` the time
remaining after step `k`,

```
‖p(t) − q_K‖₁  ≤  Σ_k  min{ U(d_k),  |m_k| + e^{−λ s_k} (‖d_k‖²_{1/π} − m_k²)^{1/2} },        m_k = Σ d_k.
```

If `d_k` is supported on a fibre, `π|_{Φ_A} = π(Φ_A) ⊗_a π_a` is a product by Lemma 2. So
`‖d_k‖_{1/π}` is computed exactly, at the same cost as `U`.

*Proof.* The error telescopes: `p(t) − q_K = Σ_k d_k e^{s_k Q}`. Each `e^{sQ}` is a stochastic
matrix, so `‖y e^{sQ}‖₁ ≤ ‖y‖₁` for signed `y`. That gives the first term, by A5.1. For the
second, write `d = mπ + (d − mπ)`. The second part has mass zero, so by reversibility its
`L²(1/π)` norm decays like `e^{−λs}`. Then `‖·‖₁ ≤ ‖·‖_{1/π}`, and
`‖d − mπ‖²_{1/π} = ‖d‖²_{1/π} − m²`. ∎

The `q_k` may be signed. Every reported functional still carries error at most the certificate,
and so does the negative mass, since `p ≥ 0` gives `Σ (q_K)₋ ≤ ‖p − q_K‖₁`.

**Theorem A5.3 (truncation, with its own certificate).** Fix a product `μ`. Scaling each mode
by `μ_a^{−1/2}` makes `L²(1/μ)` the Frobenius norm. So the truncation of `x/√μ` (SVD for two
regions; TT or hierarchical-Tucker rounding for more) gives the best rank-`k` approximation in
`L²(1/μ)`, and

```
‖x − x_k‖₁  ≤  ‖x − x_k‖_{1/μ}  ≤  ( Σ_{discarded} σ_j² )^{1/2}.
```

For two regions the second inequality is an equality (Eckart–Young). For trees it is the TT-SVD
bound (Oseledets 2011). The rounding works on the low-rank format itself, at cost polynomial in
the ranks and linear in `Σ_a |S_a|`.

**Corollary A5.4 (the factorised term of §5.1).** Let `X ≥ 0` on two regions, with mass `m`,
normalised law `P`, and `μ = P_in ⊗ P_out` (its marginals). Then the top weighted singular pair
is `(√P_in, √P_out)`, with `σ₁ = m`, and the rank-one truncation is exactly the factorised law
`m P_in ⊗ P_out` of §5.1. Its certificate is

```
‖X − m P_in ⊗ P_out‖₁  ≤  m · χ²(P ‖ P_in ⊗ P_out)^{1/2},
```

which is Pearson's mean-square contingency between the regions. The higher weighted singular
values are the canonical correlations of the Lancaster expansion. So the rank needed to
represent the law across a separator is controlled by the tail of the inter-region
canonical-correlation spectrum. In statistics this is correspondence analysis (Lancaster 1958;
Greenacre 1984), applied here to the regions of a fibre.

**Proposition A5.5 (where `Σ|λ_i|` does belong).** If each factor of each term is perturbed,
`‖x_a^{(i)} − y_a^{(i)}‖₁ ≤ ε_a^{(i)}`, with all factors of mass `≤ 1`, then
`‖x − y‖₁ ≤ Σ_i |λ_i| Σ_a ε_a^{(i)}`, and this is sharp.

*Proof.* The bound is Lemma 5 applied term by term. For sharpness, take `λ = (L, −L)` with equal
terms, so that `x = 0`, and perturb one factor of the first term by `δ`. The error is `Lδ`. ∎

This is the bound the original A5 feared. It is the right bound only if errors are propagated
factor by factor. A5.1–A5.2 avoid that by measuring the defect tensor as a whole.

*Measured* (`checks/check_a5.py`):
- *A5.1, random tensors.* On 240 random signed tensors (2–4 factors, rank 1–5), the bracket
  held and was exact on rank one. The worst ratios were `L/‖·‖₁ = 0.44` and `U/‖·‖₁ = 1.39`.
- *A5.1 and A5.3, the B1 fibre laws.* Weighted-SVD truncation at ranks 1–3 was applied to the
  B1 fibre laws: 18 cases, 6 times each, with `μ` set either to the marginals of `|X|` or to
  `π_F`. That gave 576 truncations, and all certificates held. Ratios to the true `L¹` error,
  median / max:

| bound | rank 1 | rank 2 | rank 3 |
| --- | --- | --- | --- |
| `U` (A5.1) | 1.00 / 1.12 | 1.03 / 1.15 | 1.04 / 1.16 |
| `L` (A5.1) | 1.00 / min 0.68 | 0.98 / min 0.75 | 0.97 / min 0.75 |
| discarded `σ` (A5.3), `μ` = marginals | 2.5 / 192 | 5.4 / 524 | 7.3 / 813 |
| term by term (sum of the discarded terms' exact `L¹` norms) | 1.01 / 1.39 | 1.15 / 1.55 | 1.16 / 1.58 |

  So `U` certifies a truncation to within 16%. Use A5.3 to choose the truncation and A5.1 to
  certify it. (For truncation defects the term-by-term bound also does well. The `Σ|λ|`
  blow-up of A5.5 needs cancelling terms, which SVD truncation does not produce.)
- *A5.2, cascades.* The full dynamics was run with the fibre block truncated to rank `k ∈ {1, 2}`
  after every step: 48 runs of 30–60 steps, to `T = 30` or `300`. The certificate held in every
  run.
  - Summing `U(d_k)` overestimates the true final error by 2–12,600×.
  - With the decayed term it overestimates by 2–479×. The decay helps when `λT ≫ 1`: on the
    fastest-mixing word at `T = 300`, it cuts the ratio from 280–12,600 to 9–479.
  - The remaining looseness is cancellation between successive defects, which no telescoping
    certificate sees. It matches the 3.3–5.1× of the A1 cascade at short horizons, and grows
    with the number of steps.

*Still open in A5.*
- (α) Truncating less often. Each truncation costs a certificate term, so a cascade should
  truncate only when the rank actually exceeds the budget. With B1's rank `1 + k`, that is rare
  on a fixed fibre.
- (β) A certificate that sees cancellation between steps, e.g. by propagating `d_k` in
  low-rank form and re-measuring the sum.
- (γ) Whether `U/‖·‖₁` stays bounded for TT formats with many regions. The measurements here
  have two regions.

### B. Representation — what to store, and how to choose it

**B1 (rank across a separator event).** Theorem 3 holds on a fixed fibre. The schedule and
the dynamics both destroy fibres: an anchor's arc breaks and two regions merge. Starting
from a rank-one law on `Φ_A`, what is the rank of the law on `Φ_{A'}` after a merge, as a
function of elapsed time? A bound of the form “rank `≤ ρ(βΔ)`, independent of region size”
would turn the adaptive heuristic of §5.1 into an algorithm with a complexity statement.

**[Rev. 2.5] B1, partly answered.** Revision 2.5 does four things:
- it says exactly which parts of the law keep rank one across a separator event;
- it shows that the rest enters through one channel, re-formation of the anchor, whose flux has
  an explicit form;
- it proves rank `≤ 2` for the common case of a one-sided break rate, up to a local-equilibrium
  defect;
- it measures the `ε`-rank on explicit chains.

The size-independent bound the problem asks for holds at both ends of time. In between it is
measured, and it is proved only in the structural form of Theorem B1.5.

*Setting.* Fix one anchor `a`. Let `F = Φ_{a}` be its fibre, with inner region `P_in` (inside
`a`) and outer region `P_out`. By Theorem 3, `F ≅ S[P_in] × S[P_out]`. Write the law on the fibre
as a matrix `X(t)(B_in, B_out) = p(t)(a ∪ B_in ∪ B_out)`, and start from a product,
`X(0) = u ⊗ v`. For several anchors, apply this to one anchor at a time, with the other regions
riding along as product factors.

The only moves that leave `F` delete `a`, at rate `r(S) = r(H(S∖a) − H(S))`. So the
sub-generator of `Q_n` on `F` is

```
Q_FF  =  Q_in ⊕ Q_out − diag(r),
```

where `Q_in ⊕ Q_out` is the reflecting generator `Q̃_A`, a Kronecker sum by Theorem 3. Write
`ρ_k(X) = min { ‖X − Y‖₁ : rank Y ≤ k }`, with signs allowed (A5).

**Theorem B1.1 (rank one at both ends).** For all `t`,

```
ρ_1(X(t))  ≤  min {  2∫_0^t Φ(p^A(s)) ds ,   M · C_{Φ_A}(t) ,   √χ²(p(0)‖π) · e^{−λ t}  }.
```

Here `λ` is the spectral gap of the full chain on `S_n`, merged regions included.

*Proof.* The first two terms bound `‖X(t) − p^A(t)‖₁`: they are Theorem A2.1 and Theorem A1.1
with `T = Φ_A`. Since `p^A(t)` is a product by Theorem 3, it has rank one. For the third,
`π|_F` has rank one by Lemma 2, and `‖X(t) − π|_F‖₁ ≤ ‖p(t) − π‖₁`. ∎

The first two terms cost two regions each (Proposition A2.2, Corollary A2.3); the third needs
the gap `λ` (D1). Together they certify rank one, to accuracy `ε`, on two windows:
- early: `t ≲ ε / (2⟨p^A, r⟩)`;
- late: `t ≳ λ⁻¹ log(χ/ε)`.

In between, as measured below, rank one genuinely fails.

**Proposition B1.2 (mass that never left).** Let `Y(t) = (u ⊗ v) e^{t Q_FF}` be the mass that
has stayed in `F` throughout. Choose `f, g ≥ 0` with `f ⊕ g ≤ r`, and put `h = r − f ⊕ g ≥ 0`.
Then

```
p^K(t)  =  (u e^{t(Q_in − diag f)}) ⊗ (v e^{t(Q_out − diag g)})          (rank one)
‖Y(t) − p^K(t)‖₁  ≤  ∫_0^t ⟨p^K(s), h⟩ ds.
```

If `h` has separation rank `k`, i.e. `h = Σ_{i≤k} α_i ⊗ β_i`, the right side costs `k` region
evolutions. In particular, **if the break rate is additive, `r = f ⊕ g`, then `Y(t)` has rank
exactly one at all times**. Killing at an additive rate does not create rank; only the
non-additive part `h` does.

*Proof.* `Q_FF = K − diag(h)`, with `K = (Q_in − diag f) ⊕ (Q_out − diag g)`. The semigroup
`e^{tK}` is the tensor product of the two region semigroups, so it maps products to products.
Duhamel's formula gives `Y(t) − p^K(t) = −∫_0^t p^K(s) diag(h) e^{(t−s)Q_FF} ds`. Since
`e^{τ Q_FF}` is sub-Markov, it is an `L¹` contraction. ∎

**Proposition B1.3 (re-entry is the only other channel).** `X(t) = Y(t) + R(t)`, where
`R(t) ≥ 0` and

```
R(t)  =  ∫_0^t j(s) e^{(t−s) Q_FF} ds,        j(s)(S)  =  π(S) · r(S) · G_s(S ∖ a),        G_s = p(s)/π.
```

So `‖R(t)‖₁ ≤ N_r(t)`, the expected number of re-formations of `a` up to time `t`.

*Proof.* Mass enters `F` only by adding `a`, so `d/dt X = X Q_FF + j`, where
`j(s)(S) = p(s)(S∖a) · q(S∖a → S)`. By detailed balance,
`π(S∖a) q(S∖a → S) = π(S) q(S → S∖a) = π(S) r(S)`. Integrate, and note that `∫‖j‖₁ = N_r`. ∎

So the re-entry flux is the fixed product-shaped weight `π_F ∘ r`, modulated by the law's
density on the boundary of the fibre. If that density is flat on the boundary, which is local
equilibrium off the fibre, the flux is `θ(s) · π_F ∘ r`. This has the separation rank of `r`.

**Lemma B1.4 (one-sided break rates).** Suppose the face just outside `a`, `F_par`, and the face
formed when `a` is deleted, both follow the same affine law in their branch count and unpaired
count. Examples: both are exterior loops; or both are multiloops under the linear multiloop
model. Then `r(S)` depends on `S` only through `B_in`.

*Proof.* Deleting `a` moves the branches and unpaired positions of `F_in` (and `a`'s two
endpoints) into `F_par`. Under a common affine law, `w(merged) − w(F_par)` is an affine function
of `F_in`'s counts. So `H(S∖a) − H(S) = w(merged) − w(F_par) − w(F_in)` is a function of `F_in`
alone, and `F_in` is determined by `B_in`. ∎

The same holds for any rate function of `ΔH`, Metropolis included. In the toy model the exterior
loop is affine, so every outermost anchor is one-sided. An anchor whose outer face is a stack or
an interior loop is not, because deleting it changes the face's type.

**Theorem B1.5 (rank two for one-sided rates, up to local equilibrium).** Let `r = f(B_in)`. Let
`θ(s)` be the `π_F ∘ r`-weighted mean of `G_s` on the boundary `{S∖a : S ∈ F}`, and let
`ω(s) = Σ_{S∈F} π(S) r(S) |G_s(S∖a) − θ(s)|`. Then

```
X(t)  =  (u e^{t(Q_in − f)}) ⊗ (v e^{t Q_out})   +   Θ(t) ⊗ π_out   +   E(t),
Θ(t)  =  ∫_0^t θ(s) (π_in ∘ f) e^{(t−s)(Q_in − f)} ds,        ‖E(t)‖₁  ≤  ∫_0^t ω(s) ds.
```

Hence `ρ_2(X(t)) ≤ min{ N_r(t), ∫_0^t ω }`. The second term is bounded uniformly in `t`, since
`ω(s) → 0` at the rate `λ`.

*Proof.* The first term is `Y(t)`, by Proposition B1.2 with `g = h = 0`. Split the flux:
`j(s) = θ(s) π_F ∘ r + (π_F ∘ r) ∘ (G_s − θ(s))`. Now `π_F ∘ r = (π_in ∘ f) ⊗ π_out` and
`e^{τ Q_FF} = e^{τ(Q_in − f)} ⊗ e^{τ Q_out}`. Also `π_out e^{τ Q_out} = π_out`, because `π_out`
is stationary for `Q_out`. So the `θ` part of `R(t)` is `Θ(t) ⊗ π_out`. The remainder is bounded
by contraction, as in B1.2. ∎

The two terms have a plain reading: mass that never left, and mass that left and came back with
its outer region at equilibrium. B1.5 is structural, not a certificate: `θ(s)` needs the merged
chain. As the table shows, its error term is loose by orders of magnitude, because most of the
boundary density's non-flatness is itself of low rank.

*Measured* (`checks/check_b1.py`). Words `xx·L_in·yy·ababba` (pairs `x–y`, `a–b`), with stacking
−2, −3, −4, `|L_in| = 5, 7, 9`, `β = 1`, `|S|` up to 6,388. The initial law is a product of
regional Gibbs laws at `β₀ = 0.3` (a quench). Times run from `10⁻²` to `10⁶`, 33 per case. Each
case is run with two anchors: the outer stem pair (one-sided, by B1.4) and the inner one
(two-sided). Bounds B1.1–B1.3 held at every time point, 594 in all.

The table shows the time at which rank one is worst, and the `L¹` error of SVD truncation there
(an upper bound on `ρ_k`, with `‖X‖₁ ≤ 1`):

| anchor (separation rank of `r`) | stacking | regions | worst `t` | rank 1 | rank 2 | rank 3 |
| --- | --- | --- | --- | --- | --- | --- |
| outer (1) | −2 | 8 × 7 | 2e+01 | 3.3e-04 | 1.3e-06 | 4.1e-08 |
| outer (1) | −2 | 36 × 7 | 2e+01 | 1.4e-03 | 6.6e-06 | 2.6e-06 |
| outer (1) | −2 | 86 × 7 | 2e+01 | 2.5e-03 | 4.6e-06 | 1.1e-06 |
| outer (1) | −3 | 10 × 7 | 1e+01 | 1.5e-04 | 1.2e-07 | 1.8e-08 |
| outer (1) | −3 | 24 × 7 | 3e+01 | 1.9e-03 | 1.0e-06 | 4.6e-07 |
| outer (1) | −3 | 126 × 7 | 2e+01 | 1.3e-03 | 8.7e-07 | 2.0e-07 |
| outer (1) | −4 | 2 × 7 | 2e+01 | 5.0e-05 | < 10⁻¹⁵ | < 10⁻¹⁵ |
| outer (1) | −4 | 42 × 7 | 1e+01 | 1.6e-04 | 9.0e-08 | 3.5e-08 |
| outer (1) | −4 | 158 × 7 | 3e+01 | 1.5e-03 | 3.6e-07 | 1.6e-07 |
| inner (2) | −2 | 4 × 14 | 6e-01 | 3.3e-02 | 6.0e-06 | 2.5e-07 |
| inner (2) | −2 | 18 × 14 | 1e+01 | 3.0e-03 | 1.2e-03 | 1.8e-05 |
| inner (2) | −2 | 43 × 14 | 6e-01 | 2.9e-02 | 2.5e-05 | 3.2e-06 |
| inner (2) | −3 | 5 × 14 | 6e-01 | 1.1e-02 | 2.7e-06 | 1.2e-06 |
| inner (2) | −3 | 12 × 14 | 3e+00 | 3.1e-03 | 3.3e-05 | 4.2e-06 |
| inner (2) | −3 | 63 × 14 | 6e-01 | 2.8e-02 | 6.3e-06 | 3.0e-06 |
| inner (2) | −4 | 1 × 14 | 2e+03 | < 10⁻¹⁵ | < 10⁻¹⁵ | < 10⁻¹⁵ |
| inner (2) | −4 | 21 × 14 | 6e-01 | 6.6e-03 | 2.4e-06 | 7.9e-07 |
| inner (2) | −4 | 79 × 14 | 6e-01 | 2.0e-02 | 8.5e-06 | 1.5e-06 |

Three findings:
- **Rank one fails in the middle window.**
  - For one-sided anchors the error is at most `2.5·10⁻³`, at `t ≈ 10–30`, after about one
    break per unit mass.
  - For two-sided anchors it reaches `3·10⁻²` already at `t ≈ 0.6`. There the non-additive part
    of `r` (up to 0.9 of the maximal rate) spoils even the mass that never left, as B1.2
    predicts.
  - Both ends of time are certified by B1.1.
- **One extra rank per separable term of the break rate captures almost everything.** One-sided
  anchors (separation rank 1) need rank 2. Two-sided anchors (separation rank 2) need rank 3.
  The residual is at most `7·10⁻⁶` (one-sided) and `2·10⁻⁵` (two-sided), uniformly in time, and
  **it does not grow with the region size** over a 20-fold range (8 to 158 inner configurations).
  Rank 2 is not enough for two-sided anchors: one case is at `1.2·10⁻³`.
- **The rigorous bounds are far from this.** `N_r(t)` grows linearly in `t`. `sup_t ∫ω` is
  finite but ranges from 0.2 to 6, which is vacuous above 2.

*Conjecture B1.6 (supported by the table, not proved).* `ε`-rank of `X(t)` ≤ `1 + k`, where `k`
is the separation rank of `r` on `F`, uniformly in `t` and in region size, for `ε` of the order
of the local-equilibrium defect. By B1.4, `k` is at most the number of face types the outer face
can take, which is a constant of the energy model. If true, this is the `ρ(βΔ)` of the problem
statement, with `βΔ` replaced by the face-type count.

*Still open in B1.* Three things:
- (α) A proof of B1.6, or a certificate for `ρ_2` sharper than `∫ω`. The obstacle is that
  `∫_0^t a(s) ⊗ b(s) ds` has no finite rank in general. Theorem B1.5 escapes it only because
  `π_out` is stationary.
- (β) Signed rank-`ρ` laws can now enter a certificate through A5.1–A5.2 (revision 2.6). What
  is still missing is a cascade that truncates only when the rank exceeds `1 + k`.
- (γ) The merge of two fibres in the schedule (`A → A ∖ {a}`), as opposed to the dynamics, is
  covered by the same decomposition. Its use in §5.1 is not yet worked out.

**[Rev. 2.13] B1, the middle window.** Revision 2.13 finds where the rank comes from. It
does not come from the anchor breaking: it comes from arcs that cross the anchor's *interval*. One
consequence is exact: when no such arc can form, the law stays exactly rank one at all times, whether
or not the anchor is present. In general, the crossing flux replaces the break flux in B1.1's
certificate, and that is 10–110× tighter at early times. Conjecture B1.6 itself remains open.

*Setting.* Let `I = [i, j]` be the interval of the anchor `a = (i, j)`. Let
`W_I = {S : no arc of S has exactly one endpoint in I}`, and let `C_I = S_n ∖ W_I` be the crossing set.
Then `W_I ≅ S[I] × S[I^c]`, as a set. The fibre `F = Φ_{a}` lies in `W_I`, and as a matrix it is the
rows of `W_I` in which `a` is present. Write `Z(t) = p(t)|_{W_I}` as a matrix over `(S_I, S_{I^c})`.
This is G1's tree cut at `I`, restricted to the crossing-number-0 block (G1.1).

**Theorem B1.7 (interval seal).** Suppose the face that encloses `I` (the exterior loop, or a linear
multiloop whose closing arc is held) follows an affine law in its branch and unpaired counts. Then:
- (i) `H` is additive on `W_I`, and the reflecting chain on `W_I` is a Kronecker sum
  `Q_I ⊕ Q_{I^c}`. So, from a product start, `p^{W}(t)` is a product, computed by two independent
  region evolutions. Note that `Q_I` includes making and breaking `a` itself.
- (ii) If `C_I` cannot be entered from `W_I`, then `Z(t)` is a product for all `t`, exactly. Then so
  is `X(t)`, being a block of rows of `Z(t)`.
- (iii) In general,
  `ρ_1(X(t)), ρ_1(Z(t)) ≤ min{ 2∫_0^t Φ_C(p^{W}(s)) ds,  M·C_{W}(t),  √χ²(p(0)‖π)·e^{−λt} }`,
  where `Φ_C(q) = Σ_{S∈W} q(S)·Σ_{S′∈C} Q(S,S′)` is the flux into the crossing set.

*Proof.*
- (i) Every face of `S ∈ W_I` lies either inside `I`, or outside `I`, or is the enclosing face. The
  enclosing face splits additively over positions, because its law is affine. So
  `H(S) = h_I(S_I) + h_{I^c}(S_{I^c})`. A move within `W_I` changes one side only, and its `ΔH`
  depends on that side only. That includes toggling `a`, by Lemma B1.4.
- (ii) If `C_I` cannot be entered, the generator restricted to `W_I` is the Kronecker sum itself,
  and its semigroup maps products to products.
- (iii) The three terms are Theorem A2.1, Theorem A1.1 and Theorem B1.1's third term, each applied
  with `T = W_I` in place of `Φ_A`. The equilibrium `π|_W` is a product by (i). Taking a block of
  rows cannot increase `ρ_1`. ∎

B1.7 says that the seal of Corollary 3.1 needs no anchor. A region is autonomous as long as nothing
crosses its boundary. The anchor's arc is one way to guarantee that, and the alphabet is another.
For the schedule of §5.1, this changes what to monitor. The question is not "has the anchor
broken?" but "has a crossing arc formed?". The crossing flux is usually far smaller, because a
crossing arc has to open a face that spans both sides.

*Measured* (`checks/check_b1m.py`).
- *(ii), exact rank one.* On words in which the inside and outside alphabets cannot pair
  (`x·L_in·y·L_out`, 110 and 686 states), `σ₂/σ₁` of the law stays below `2·10⁻¹³` at every time
  from `10⁻¹` to `10⁴`. That holds even as the anchor's mass falls to 0.16.
- *(iii) against B1.1, on B1's words* (`xx·L_in·yy·ababba`, 1,617 and 5,549 states). The tables
  below report the certificates. *Certified window* means the time until the certificate reaches
  `ε = 10⁻²`.

Certificates at early times:

| quantity | t = 0.1 | t = 1 | t = 3 |
| --- | --- | --- | --- |
| B1.7: `2∫Φ_C` | 4.6–6.2 × 10⁻⁴ | 2.8–4.1 × 10⁻² | 0.12–0.21 |
| B1.1: `2∫Φ_break` | 5.6–7.9 × 10⁻² | 0.42–0.65 | 0.85–1.6 |
| true `ρ_1(Z)` | ≤ 1.3 × 10⁻⁴ | ≤ 4.2 × 10⁻³ | ≤ 1.0 × 10⁻² |

The certified window grows from about `0.02` to about `0.4`.

Late times:

| case | equilibrium mass of the crossing set, `π(C)` | `ρ_1(Z)` peak | `ρ_1(Z)` at `t = 10⁴` |
| --- | --- | --- | --- |
| all three | 0.91–0.998 | 0.020–0.023, at `t ≈ 10–30` | below `1.4·10⁻⁵` |

In these words the anchor's interval is *not* sealed at equilibrium. Most of `π` lies on states
where the inner `a/b` letters pair with the outer `ababba`. So the middle window is a crossover
between two different rank-one regimes:
- early, the product `p^{W}` on `W_I`;
- late, `π`, whose restriction to `F` is rank one by Lemma 2.

The rank defect is largest while mass is moving into `C_I`. The distance `‖Z − p^{W}‖₁` equals the
crossing mass `p(t)(C)` to two digits at every time, so B1.7's certificate is loose only by the
factor 2 and by not crediting returns.

*Measured, structure of the re-entry* (B1.3, one-sided outer anchor; same three cases).
- The re-entry forcing `J(s) = π_F ∘ r ∘ G_s(·∖a)` has relative rank-2 truncation error at most
  `2.4·10⁻³` at all times. Its rank-1 error is `2·10⁻³`–`2.6·10⁻²`.
- Its non-flat part `D = J − θ·π_F ∘ r` is *not* rank one: the relative error is 0.05–0.7. But it is
  rank two to `10⁻²`.
- The re-entered mass `R = X − Y` has relative rank-2 error at most `1.4·10⁻³`, and rank-3 error at
  most `1.5·10⁻⁴`.

So the "one extra rank" of B1.6 is already visible in the forcing: the boundary density `G_s` on
`F′` is numerically of rank two. The obstacle to a proof is unchanged. A time integral of rank-`m`
forcings need not have rank `m`, and B1.5 escapes it only through the stationarity of `π_out`.

*Still open in B1 after revision 2.13.*
- (α) B1.6, as before.
- (α′) A version of B1.7 that credits returns from `C_I`. This would combine A1.11's energy method
  with the crossing-flux form.
- (δ) Choosing the seal interval `I` to minimise `∫Φ_C`. This is a separator-selection problem of
  the same kind as G1's selection rule.

**[Rev. 3.4] B1 (α): rank two in the middle window is certified a posteriori, sharply and
independently of size.** Checked in `checks/check_b1o.py`, on B1's nine one-sided cases.

*Idea.* The obstacle in B1.5 was that `∫ a(s) ⊗ b(s) ds` has no finite rank. But it does whenever
`b(s)` is carried by the outer semigroup. If `b(s) = b₀ e^{sQ_out}`, then
`∫ a(s) e^{(t−s)(Q_in − f)} ⊗ b(s) e^{(t−s)Q_out} ds = (∫ a(s) e^{(t−s)(Q_in−f)} ds) ⊗ b(t)`, which has
rank one. B1.5 used only the stationary law `b = π_out`. The outer law `v(t) = v e^{tQ_out}` from the
start is a second such law. Re-entered mass that left recently still carries it, because breaking
`a` does not reset the outer region.

**Theorem B1.8 (outer reference laws).** Let `r = f(B_in)` be one-sided (Lemma B1.4), and let
`J(s)(S) = p_s(S∖a) q(S∖a → S)` be the re-formation flux of B1.3, viewed as a matrix. Take outer
reference laws `b_k(s) = b_k e^{sQ_out}`, `k = 1..K`. Write each row of `J(s)` as
`Σ_k c_k(s, B_in) b_k(s) + J_⊥(s, B_in, ·)`, with any coefficients such that `J_⊥` has zero row sums.
Then

```
X(t)  =  Σ_k ( δ_{k1} u(t) + ∫₀ᵗ c_k(s) e^{(t−s)(Q_in − f)} ds ) ⊗ b_k(t)  +  R_⊥(t),       b₁ = v,

‖R_⊥(t)‖₁  ≤  ∫₀ᵗ δ_out(t − s) σ_in(t − s) ‖J_⊥(s)‖₁ ds,
```

so `ρ_K(X(t))` is at most the right side. Here:
- `δ_out(u)` is the Dobrushin coefficient of `e^{uQ_out}`;
- `σ_in(u)` is the largest row sum of `e^{u(Q_in − f)}`.

Both are computed on one region. The cases used here:
- `K = 1` with `b₁ = v`: the approximant is `(u + r_in) ⊗ v(t)`, with `r_in` the inner marginal of
  `X − Y`;
- `K = 2` with `{v, π_out}`.

*Proof.*
1. Start from `X = Y + R`, with `R(t) = ∫ J(s) e^{(t−s)Q_FF} ds` and
   `e^{uQ_FF} = e^{u(Q_in−f)} ⊗ e^{uQ_out}` (B1.2–B1.3).
2. Each reference term integrates to rank one, since `b_k(s) e^{(t−s)Q_out} = b_k(t)`.
3. On a matrix `Z`, `A ⊗ B` acts as `AᵀZB`. Here `B` contracts zero-sum rows by `δ_out`, and
   `A ≥ 0` has row sums at most `σ_in`. ∎

The a priori form `‖J_⊥‖ ≤ 2·(max formation rate)` gives `ρ ≤ 2τ_out`, which is vacuous here
(7–33). The theorem is useful a posteriori: `J(s)` is the law's density on the boundary of the
fibre, which needs the merged chain, like `θ` in B1.5.

*Measured.* Sup over `t ∈ [10⁻², 10⁶]` of each quantity. The SVD errors are the truncation errors
of the true `X(t)`, an upper bound on `ρ_k`.

| stacking | regions | rank 1, `v`: certified | SVD rank 1 | rank 2, `{v, π_out}`: certified | SVD rank 2 | B1.5 `∫ω` |
| --- | --- | --- | --- | --- | --- | --- |
| −2 | 8 × 7 | 3.1·10⁻³ | 3.5·10⁻⁴ | 6.2·10⁻⁴ | 1.4·10⁻⁶ | 0.58 |
| −2 | 36 × 7 | 7.6·10⁻³ | 1.5·10⁻³ | 1.2·10⁻³ | 3.0·10⁻⁵ | 0.45 |
| −2 | 86 × 7 | 5.8·10⁻³ | 2.5·10⁻³ | 3.2·10⁻⁴ | 1.3·10⁻⁵ | 3.0 |
| −3 | 10 × 7 | 1.7·10⁻³ | 1.5·10⁻⁴ | 3.4·10⁻⁴ | 1.6·10⁻⁶ | 1.1 |
| −3 | 24 × 7 | 1.2·10⁻² | 1.9·10⁻³ | 6.7·10⁻³ | 2.8·10⁻⁵ | 0.84 |
| −3 | 126 × 7 | 2.4·10⁻³ | 1.3·10⁻³ | 2.5·10⁻⁴ | 7.5·10⁻⁶ | 6.2 |
| −4 | 2 × 7 | 2.5·10⁻³ | 5.0·10⁻⁵ | 2.6·10⁻⁵ | < 10⁻¹⁵ | 0.22 |
| −4 | 42 × 7 | 1.1·10⁻³ | 1.6·10⁻⁴ | 3.2·10⁻⁵ | 1.1·10⁻⁶ | 0.24 |
| −4 | 158 × 7 | 2.7·10⁻³ | 1.5·10⁻³ | 1.1·10⁻⁴ | 1.3·10⁻⁵ | 1.7 |

The certificates bound the explicit approximants, whose true errors are within 1.1–3.5 times the
certificate.

*What this settles of B1.6.*
- **For one-sided anchors, B1.6 is certified a posteriori.** Rank 2 holds to 2.6·10⁻⁵–6.7·10⁻³,
  uniformly in time. That is 100–25,000 times tighter than `∫ω`.
- **The bound does not grow with the inner region.** Over 2 to 158 inner configurations it stays
  flat.
- **Rank one is also certified to about 10⁻², through `v(t)` alone.** The mechanism is plain:
  re-entered mass keeps its outer configuration. The "+1" of B1.6 is the part that stayed away long
  enough for its outer region to equilibrate.
- **What it does not give.** The certified rank-2 error is 10–1,000 times the optimal SVD error,
  because the two reference laws are fixed in advance rather than fitted.

*Still open in B1.*
- (α″) An a priori bound on `‖J_⊥(s)‖`: the outer non-flatness of the boundary density, relative to
  `v(s)` and `π_out`, from two-region data.
- (α‴) Two-sided anchors, where `Y` itself is not rank one. Reference laws for the inner side would
  be needed as well.
- (β) and (γ), as before.
- For G1 (α): B1.8 applies to G1's tree cut at an anchor. The equilibrium-predicts-transient rule
  for general cuts is still open.

**B2 (separator selection).** Currently an anchor is chosen greedily by marginal
probability, with no theory whatever. The problem it is heuristically solving is: given the
current law `p` and a budget `ε`, choose `A` maximising the gain

```
Γ(A)  =  ∏_a |S_n[P_a]|  /  Σ_a |S_n[P_a]|       subject to   1 − p(Φ_A) ≤ ε
```

Three questions, in increasing order of value. (i) Is the decision version NP-hard? (ii) Is
`A ↦ Σ_a |S_n[P_a]|` supermodular — equivalently, does greedy carry a `(1 − 1/e)`
guarantee? (iii) **Since a nested anchor set induces a forest on intervals, is the optimal
`A` computable by an interval dynamic program — the same `O(n³)` structure that makes `Z_n`
easy (T1)?** If (iii) holds, anchor selection stops being a heuristic and becomes exact,
and it is the cheapest of all these problems to attempt: the objective, the constraint and
the recursion are all already implemented.

**[Rev. 2] B2, partly answered.** First a reframing: the ratio `Γ(A)` is a figure of merit,
not a cost. What the solver pays is storage and work, `f(A) = Σ_a |S_n[P_a]|` (or
`Σ_a |T_a|` after truncation), so that is the objective to minimise.

**Theorem B2.1 (monotone, diminishing returns).** On anchor sets ordered by inclusion,
`f` is non-increasing and has diminishing returns. For `A ⊆ A′` and any `e` compatible with
`A′`,

```
ρ(e | A)  ≥  ρ(e | A′)  ≥  0,        ρ(e | A) := f(A) − f(A ∪ {e}).
```

Equivalently, the reduction `g(A) = f(∅) − f(A)` is monotone and submodular.

*Proof.* Adding `e` only affects the region `P` containing its endpoints. That region splits
into `P_in` (inside `e`) and `P_out = P ∖ (P_in ∪ e)`, so
`ρ(e|A) = |S[P]| − |S[P_in]| − |S[P_out]|`.
*Monotone:* `S[P_in]` and `S[P_out]` embed in `S[P]`, meeting only in `∅`, and `{e} ∈ S[P]`
lies in neither image. So `|S[P]| ≥ |S[P_in]| + |S[P_out]|`.
*Diminishing returns:* in `A′` the region containing `e` is some `P′ ⊆ P`, with
`P′_in ⊆ P_in` and `P′_out ⊆ P_out`. All admissible sets are defined by the same pairwise
condition, so `S[P′] ⊆ S[P]`, and likewise inside and outside. Then
`ρ(e|A) − ρ(e|A′) = |S[P] ∖ S[P′]| − |S[P_in] ∖ S[P′_in]| − |S[P_out] ∖ S[P′_out]|`.
The identity map sends `S[P_in] ∖ S[P′_in]` and `S[P_out] ∖ S[P′_out]` into `S[P] ∖ S[P′]`,
because each such configuration uses a position of `P ∖ P′`. The two images are disjoint,
since their members are nonempty and live on disjoint position sets. ∎

The same proof applies verbatim to any cost of the form `Σ_a φ(S[P_a])` with `φ` monotone and
*superadditive over disjoint unions*. Counting is one example; a retained-set size that is
monotone under inclusion of the region is another.

*Checked* (`checks/check_b2.py`): every nested triple with `|A′| ≤ 3` on `n = 10`, one
letter, `θ = 0`; and 16,167 comparisons on random two-letter words with `n = 8–12` and
`θ ∈ {0, 1, 3}`. No violations.

*Why this does not yet give the `(1 − 1/e)` greedy guarantee.* That guarantee needs the
feasible family to be a matroid (or a `p`-system with small `p`). The non-crossing anchor
sets form an independence system, but a single new arc can cross arbitrarily many anchors, so
they are not `p`-extendible for any bounded `p`. The budget constraint `p(Φ_A) ≥ 1 − ε` is not
a knapsack constraint either, since `log p(Φ_A)` is not additive in `A`. B2(ii) as posed
(supermodularity) is therefore **yes**; the guarantee it was meant to deliver is open and now
reduces to the constraint structure.

*On (iii).* Both the objective and the constraint are face-additive functions of `A`. Under
`π`, `log π(Φ_A) = −βH(A) + Σ_a log Z_a(F_a(A)) − log Z` (Lemma 2), and `f` is a sum over the
faces of `A`. So exact selection *is* an interval DP over anchor configurations, but with face
weights `log Z_a(F_a(A))` and `|S[P_a]|` that are **not regular** in the sense of S2b (they
depend on the whole arrangement of children). By Proposition T1.2's mechanism, that is exactly
where polynomial time can fail. The precise open question is whether these particular
non-regular weights admit a polynomial DP, perhaps via a nested inner DP over the region. A
cheap alternative is to replace them by regular surrogates (for example, an affine upper bound
on `log |S[P_a]|` in the gap lengths), which makes selection an exact `O(n³)` Lagrangian DP for
the surrogate. **[rev. 2.4]** For the equilibrium version of the problem, Theorem D2.6 shrinks
the search space from all of `S_n` to the subsets of the single near-certain configuration `E_ε`.

**[Rev. 2.7] B2(iii) is answered, in two halves.**
- *Transient half: no.* For the laws the solver actually holds, explicit sparse vectors over a
  retained set, exact selection is NP-hard. It is even NP-hard to approximate within
  `2^{n^{1−δ}}`. The hardness lives in the constraint, not in the non-regular face weights: on
  the hard instances the objective depends on `|A|` alone.
- *Equilibrium half: yes, up to a parameter.* Under the Gibbs law both the objective and the
  constraint are sums of face values over a known forest. A Pareto DP on that forest is exact,
  and it is polynomial when the forest has a bounded number of leaves.

Problem B2, in the reframed form, is to minimise `f(A) = Σ_a |S[P_a]|` subject to
`p(Φ_A) ≥ 1 − ε`.

**Theorem B2.3 (hardness for explicit laws).** The input is a word, a law `p` on `S_n` given as
an explicit list of its support, `ε`, and `K`. Deciding whether some anchor set `A` has
`p(Φ_A) ≥ 1 − ε` and `f(A) ≤ K` is NP-complete. For every `δ > 0`, approximating `min f` within
a factor `2^{n^{1−δ}}` is NP-hard. Both remain true for `ε < 1/2`, where every feasible `A`
lies in the non-crossing set `E_ε(p)`. (The proof of D2.6 uses only that `p` is a probability,
so it applies to any law.)

*Proof.*
- *Membership in NP.* Given `A`, the sum `p(Φ_A)` is a sum over the listed support. Each
  `|S[P_a]|` is a restricted count of T1.1, an integer with `O(n)` bits.
- *The source problem.* Reduce from Maximum `k`-Intersection: given sets `F_1, …, F_m ⊆ [N]`, do
  some `k` of them have intersection of size `≥ t`? This is NP-complete (Vinterbo 2002; for
  inapproximability see Clifford & Popa 2011, Xavier 2012).
- *The word.* Use one letter, all pairs allowed, `θ = 0`, and `n = 2bN`. Element `u` becomes a
  block of `b` disjoint adjacent arcs `(2x, 2x+1)`, and set `F_i` becomes the structure `S_i`
  made of its blocks.
- *The law.* Let `p` be uniform on `{S_i}` and `1 − ε = k/m`. To get `ε < 1/2`, add `U` copies
  of the structure of all blocks and set `1 − ε = (U + k)/(U + m)`.
- *Feasible sets.* `A` is feasible exactly when `A ⊆ ∩_{i∈C} S_i` for some `k` indices `C`.
- *The objective.* An adjacent arc encloses nothing and can be crossed by nothing. So each
  anchor's inner region contributes `|S[∅]| = 1`, and the outer region consists of
  `n − 2|A|` free positions in a row, carrying every non-crossing partial matching. That gives
  `f(A) = |A| + M_{n−2|A|}`, where `M` is the Motzkin number. This is strictly decreasing in
  `|A|` for `|A| < n/2`.
- *Equivalence.* `min f ≤ bt + M_{n−2bt}` if and only if the answer is yes, since the best `A` is
  a whole intersection of blocks.
- *Gap.* In a no instance every feasible `A` has `|A| ≤ b(t−1)`. Since `M_{j+2} ≥ 4M_j` for
  `j ≥ 1`, the optimum then exceeds a yes instance's by a factor at least `4^b/(1 + bt)`.
  Take `b = N^{c}`, with `c` large. ∎

So greedy selection (§5.1) is justified for the transient problem: no algorithm can do much
better in the worst case. The obstruction is the one B2(ii) already named: the constraint
`p(Φ_A) ≥ 1 − ε` is a coverage condition, not anything to do with face weights.

**Theorem B2.4 (exact selection at equilibrium).** Let `p = π` and `ε < 1/2`. By D2.6 every
feasible `A` lies in the non-crossing configuration `E_ε`. Regard `E_ε` as a forest: the parent
of an arc is the innermost arc of `E_ε` enclosing it, and `⊥` is the root. For `A ⊆ E_ε` and
`v ∈ A ∪ {⊥}`, let `D_v(A)` be the antichain of `v`'s nearest anchored descendants. Define

```
φ(v, D) = |S[P_v]|  for the anchor set {v} ∪ D,
c(⊥, D) = log π(Φ_D) + log Z,        c(v, D) = log π(Φ_{{v}∪D}) − log π(Φ_{{v}}).
```

Then for every `A ⊆ E_ε`,

```
f(A)  =  Σ_{v ∈ A∪{⊥}} φ(v, D_v(A)),        log π(Φ_A) + log Z  =  Σ_{v ∈ A∪{⊥}} c(v, D_v(A)).
```

So `OPT` is computed exactly by a bottom-up Pareto DP over pairs `(f, log π)`. Each face value
is a restricted count or partition function of T1.1, costing `O(n³)`. The number of face
evaluations is `Σ_v #{antichains strictly below v} ≤ (|E_ε| + 1)(h + 1)^ℓ`, where `ℓ` is the
number of leaves (innermost helices) of `E_ε` and `h` its depth. For bounded `ℓ` the DP is
polynomial, apart from the size of the Pareto fronts.

*Proof.*
- *Faces of `v` and of `⊥`.* The face of `v` in `A` is bounded by `v` and the arcs of `D_v(A)`,
  whatever else `A` contains. So its region, and `φ(v, D_v(A))`, depend only on `(v, D_v(A))`.
  The same holds for `⊥`.
- *Additivity of `log π(Φ_A)`.* By Lemma 2,
  `log π(Φ_A) + log Z = Ψ(⊥, D_⊥) + Σ_{v∈A} Ψ(v, D_v)`. Here `Ψ(v, D)` is the log of the face's
  restricted partition function minus `β` times its bare weight, so it is face-local.
- *From `Ψ` to `c`.* Expanding the definition gives
  `c(v, D) = Ψ(v, D) + Σ_{d∈D} Ψ(d, ∅) − Ψ(v, ∅)`, and
  `c(⊥, D) = Ψ(⊥, D) + Σ_{d∈D} Ψ(d, ∅)`. Sum over the tree. Each anchor appears exactly once as
  a child, so the `Ψ(·, ∅)` terms cancel.
- *The DP.* With `v` anchored, the subproblems below different members of `D_v` are disjoint.
  So the Pareto set at `v` is the Pareto pruning of
  `∪_D {(φ(v,D), c(v,D))} ⊕ Σ_{d∈D} P(d)`, where `⊕` is the Minkowski sum. ∎

This is the "nested inner DP" the original asked for. The inner DP is T1.1, which evaluates
each non-regular face weight. The outer DP runs over antichains of a forest that is fixed a
priori, instead of over all of `S_n`. It is also the polynomial case promised in D2(ii)(α).
Theorem B2.3 shows that the exponent `ℓ` cannot be removed for general laws: there `E_ε(p)` is
`|E_ε|` disjoint roots, `ℓ = |E_ε|`, and the problem is hard.

*Measured* (`checks/check_b2iii.py`):
- *B2.3 gadget.* For `n = 12`, `f(A) = |A| + M_{n−2|A|}` was checked by enumeration for all 64
  anchor sets of disjoint adjacent arcs.
- *B2.4.* Words were the designed two-domain words of D2(ii), branching words with a separate
  stem alphabet per helix, and random strong-stacking words, up to four independent helices (`ℓ = 4`), with
  `β ∈ {0.7, 1, 1.5, 2}` and
  `ε ∈ {10⁻¹, 10⁻², 10⁻³}`. Three things held:
  - the face-additive formulas for `f` and `log π(Φ_A)` held on every subset of `E_ε`
    (30,834 subsets in 33 cases);
  - the DP optimum equalled the brute-force optimum in every case;
  - the DP needed at most 280 face evaluations, against up to 4,096 subsets, with Pareto
    fronts of at most 27 points.

| word | `β` | `ε` | size of `E_ε` | leaves `ℓ` | face evaluations / subsets | Pareto front | `f(∅)` | `OPT f` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `xxababyyxxbabayyxxababyy` | 0.7 | 10⁻¹ | 11 | 1 | 78 / 2,048 | 20 | 74,004 | 12 |
| `xxxabababyyyxxxbabababyyy` | 1.0 | 10⁻² | 7 | 1 | 36 / 128 | 20 | 204,030 | 36 |
| `cccxxababyyaeebabaffddd` | 1.0 | 10⁻¹ | 9 | 2 | 82 / 512 | 14 | 4,760 | 84 |
| `xxxabyyycccbadddeeeabfff` | 2.0 | 10⁻³ | 9 | 3 | 82 / 512 | 12 | 8,143 | 405 |
| `xxxayyycccbdddeeeafffgggbhhh` | 1.5 | 10⁻¹ | 12 | 4 | 280 / 4,096 | 18 | 161,602 | 13 |
| `xxxayyycccbdddeeeafffgggbhhh` | 2.0 | 10⁻³ | 12 | 4 | 280 / 4,096 | 18 | 161,602 | 8,043 |
| `bbaabaababaabaa` (random) | 1.5 | 10⁻¹ | 6 | 1 | 28 / 64 | 8 | 5,865 | 7 |

The gains are large because `f` counts whole regions, untruncated. They are an upper envelope
on what anchoring buys; the truncated storage `OPT(ε)` of D2(ii) is the realistic figure.

*Still open in B2.*
- (ii′) A constant-factor guarantee for greedy under the Gibbs constraint. Theorem B2.3 rules one
  out only for explicit laws.
- (iii′) Removing the exponent `ℓ` at equilibrium, or a hardness proof for Gibbs laws.
- (iv) The truncated objective `Σ_a m_a` of D2(ii) couples regions through `Π_a F_a`, so it is
  not face-additive, and B2.4 does not apply to it directly. A Lagrangian in
  `Σ_a log F_a(m_a)` is face-additive for each fixed multiplier, which suggests the route.

**B3 (characterising the kinetic support).** The retained set must contain, to within `ε`,
the support of `p_n(t)`, which is neither a sublevel set of `H` nor a ball in the move-graph
metric. Freidlin–Wentzell asymptotics say mass at time `t` sits where the **barrier
functional**

```
B(A)  =  min over move-graph paths A_0 → A  of  max_{A' on the path} H(A')
```

satisfies `B(A) − H(A_0) ≲ β⁻¹ log(κ t)`. So: is `B` computable?

**[Corrected]** The original said "No, modulo P ≠ NP", citing NP-hardness of the
minimum-barrier problem on this state space and move set. What the literature proves is
narrower. Maňuch, Thachuk, Stacho and Condon (2011) show NP-completeness of the barrier between
two given non-crossing structures for **direct** paths, which only add arcs of the target and
remove arcs of the source (no temporary arcs). They use the arc-counting energy (each arc
`−1`), which is regular and face-additive, so it is a special case here. Bayegan and Clote
(2018) prove a related hardness for a move set with shifts. `B` as defined here minimises over
**all** paths, temporary arcs included, and temporary arcs can lower the barrier strictly
(Dotu et al. 2010; Mathieson–Condon). The complexity of that unrestricted problem is, as far as
the search for this revision found, **open**. So `B` is "NP-hard for the direct-path
restriction; open in general". That does not change the conclusion below, which only needs
that no efficient algorithm is known.

But the algorithm does not need `B`. It needs a *superset* of a sublevel set of `B`, so a
**poly-time lower bound** `B̃ ≤ B` suffices: its sublevel sets contain the true ones, and a
retained set built from `B̃` is safe by construction. Find a non-trivial poly-time
`B̃ ≤ B`, or show that even approximating `B` from below within an additive constant is
hard. This is the reformulation that turns a known hardness result into a usable question.

**[Rev. 2.35] B3 answered: a polynomial-time lower bound that is exact in about 95%
of pairs, and a flux certificate for any retained set built from it.** The checks are in
`checks/check_b3.py`, on the 1,422-state word.

**Theorem B3.1 (class-lattice lower bounds).** Fix a start `A₀` and a target `A`, put
`D = |A₀ △ A|`, and give each configuration the class `(d₀, d₁) = (|S △ A₀|, |S △ A|)`. A move
changes both coordinates by exactly 1. So every path is a lattice path with `(±1, ±1)` steps from
`(0, D)` to `(D, 0)`, possibly leaving the box `d₀, d₁ ≤ D` (temporary arcs). Let `m(d₀, d₁)` be the
minimum energy over a class. Then

```
B(A)  ≥  B₂(A) := min over lattice paths of the max of m along the path        (a bottleneck on an O(n²) grid)
      ≥  B₁(A) := max( H(A₀), H(A), max_c min_{d₀−d₁=c} m(d₀, d₁) )            (every level c = −D, −D+2, …, D is crossed)
      ≥  max(H(A₀), H(A)).
```

The class minima `m(d₀, d₁)` are exactly what a two-distance dynamic program returns: the minimum
energy at each pair of base-pair distances from two references, as in RNA2Dfold (Lorenz, Flamm &
Hofacker 2009). For a face-additive `H` that program is polynomial. So `B₂` is a polynomial-time
`B̃ ≤ B`. More references refine the lattice, at `n^{O(k)}` classes for `k` references.

*Proof.* Each configuration on a path lies in some class, and its energy is at least that class's
minimum. The sequence of classes along the path is a lattice path of the stated kind. ∎

**Theorem B3.2 (flux certificate).** For any reversible chain and any set `L` containing the
support of `p₀`,

```
p_t(L^c)  ≤  p₀(L^c)  +  t ‖p₀/π‖_∞ Φ(L),          Φ(L) = Σ_{x∈L, y∉L} π(x) Q(x, y).
```

Take `L` to be the barrier component `{B ≤ H₀ + Δ}` with Metropolis rates. Then `π(x)Q(x, y) =
κ min(π(x), π(y))`, so `Φ(L)/π(A₀) ≤ κ|∂L| e^{−βΔ}`. This is the rigorous form of the
Freidlin–Wentzell estimate that B3 starts from. Any superset of `L` is certified too, in particular
`{B̃ ≤ H₀ + Δ}` for any lower bound `B̃`.

*Proof.* `d/dt p_t(L^c) ≤ Σ_{x∈L, y∉L} p_t(x) Q(x, y)`, and `p_t(x) ≤ ‖p₀/π‖_∞ π(x)`, because `p/π` is
an `L^∞` contraction for a reversible chain. ∎

*Measured.* The rates are Metropolis with `κ = 1`, checked exactly.
- **B3.1 from the unfolded state** (all 1,422 targets). `B₂` is exact in 95.6% of pairs, with mean gap
  0.02 and maximum gap 1.0. The level-set bound `B₁` is exact in 93.4%, and the trivial bound in 93.1%.
- **B3.1 from the 11 other local minima** (15,642 pairs). `B₂` is exact in 94.9%, with mean gap 0.04;
  the trivial bound is exact in 93.9%, with mean gap 0.09.
- **The hard case, local minimum to the native structure.** `B₂` cuts the mean gap from 3.22 (trivial
  bound) to 0.73, and is exact in 1 case of 11.
- **B3.2**, at `ε = 10⁻³` and `β = 3`, for the quench from the unfolded state. The certified barrier
  sets have 1, 1, 133, 253, 412 and 596 states at `t` = 0.1, 1, 10, 100, 10³ and 10⁴. The `B₂`
  supersets are the same, except 144 against 133 at `t = 10`. The energy sublevel set at the same
  level has 14 states at short times, because it includes structures beyond a barrier, so the barrier
  set is the smaller one there. The certificate holds everywhere, but it is loose: the actual leak is
  10⁻²–10⁻⁹ against the bound's 10⁻³.
- **At `β = 1`** the landscape is shallow. Every certified set covers 80–100% of the states.

*Still open in B3.* Whether approximating the unrestricted `B` within an additive constant is hard.
The 9% exactness on local-minimum-to-native pairs says the class lattice misses the shape of the
real saddles. Finer coarse-grainings help, at polynomial cost for each extra reference.

### C. Structure and complexity — how hard, and is it even well posed

**C0 (is the answer an artefact of the move set?).** `p_n(t)` depends on the move graph and
the rate function, both modelling choices. The move graph has a defence: the single-element
graph is the Hasse diagram of inclusion restricted to `S_n`, so it is canonical given the
ground set, and any coarser move set is a composition of its edges. The *rates* have none.
Every `r` with `r(Δ)/r(−Δ) = e^{−βΔ}` is admissible — Metropolis, Glauber, heat-bath —
and they agree only at `t = ∞`. Two such rate functions differ by an edge-dependent
symmetric factor `s(A,B) ∈ [1/σ, σ]`, which is an edge-wise time reparametrisation and not
a global one. (For orientation: Metropolis over Glauber is
`min(1, e^{−βΔ})(1 + e^{βΔ}) ∈ [1, 2]`, so `σ = 2` for that pair, uniformly in the
instance.) Bound `‖p(t) − p'(t)‖₁` in terms of `σ`. Comparison theory
(Diaconis–Saloff-Coste) does this for spectral gaps and mixing times; the transient law is
what is wanted here. Until there is such a bound, “compute `p_n(t)` to `10⁻³`” names a
quantity that is only defined relative to a choice made for convenience, and A4's question
about `w` has a twin about `r`.

**[Rev. 2.12] C0 is answered.** The dependence on the rate rule is bounded uniformly
in time by `σ` and the initial law's `χ²`. No bound free of the initial law exists. On the toy
model, Metropolis and Glauber rates differ by at most 5% in `L¹` at any time, and by at most 3%
after one global change of time units.

*Setting.* `Q` and `Q′` are reversible with respect to the same `π`, and `Q′(x,y) = s(x,y) Q(x,y)`,
where `s` is symmetric and `s ∈ [1/σ, σ]`. Write `p_t = p_0 e^{tQ}`, `p′_t = p_0 e^{tQ′}`,
`f_t = p_t/π`, and `E` for the Dirichlet form of `Q`. A global rescaling of time is free, because
the rate constant `κ` is a choice of units. So `σ` should be computed after dividing `s` by its
best constant, `√(max s · min s)`. For Metropolis against Glauber,
`s = 1/(1 + e^{−β|ΔH|}) ∈ [½, 1)`, which gives **`σ = √2`**, not 2.

**Theorem C0.1 (uniform-in-time rate comparison).** With `κ_σ = (σ − 1)/√σ`,

```
‖p_t − p′_t‖²_{L²(1/π)}  ≤  (κ_σ²/2) ∫_0^t E(f_s) ds  ≤  (κ_σ²/4) χ²(p_0 ‖ π),
hence   sup_t ‖p_t − p′_t‖₁  ≤  (σ − 1)/(2√σ) · √χ²(p_0 ‖ π).
```

*Proof.*
- *The equation for the difference.* Let `h = (p′ − p)/π`. Then `∂_t h = L′h + (L′ − L)f`, so
  `d/dt ‖h‖² = −2E′(h) − 2[E′(h, f) − E(h, f)]`.
- *Bounding the bracket.* It equals `Σ_e c_e (s_e − 1) ∇_e h ∇_e f`, with `c_e = π(x)Q(x,y)`. By
  Cauchy–Schwarz it is at most `√E′(h) · √(Σ_e c_e (s_e − 1)²/s_e · |∇_e f|²)`. Since
  `(s − 1)²/s ≤ κ_σ²` on `[1/σ, σ]`, this is at most `κ_σ √(E′(h) E(f))`.
- *Integrating.* Young's inequality gives `d/dt ‖h‖² ≤ (κ_σ²/2) E(f_t)`. Integrate, and use
  `∫_0^∞ E(f_s) ds ≤ ½ χ²(p_0 ‖ π)`.
- *Back to `L¹`.* Finally `‖·‖₁ ≤ ‖·‖_{L²(1/π)}`, by Cauchy–Schwarz. ∎

The bound is uniform in time and in the instance. It depends on the chain only through `σ`,
and on the initial law only through `χ²`. If a gap `λ′` of `Q′` is known, the other split in
Young's inequality gives `‖h_t‖² ≤ κ_σ² ∫_0^t e^{−λ′(t−s)} E(f_s) ds`, which tends to 0.

**Proposition C0.2 (no bound free of the initial law).** For every `σ > 1` and every `η < 2`,
there is a reversible chain, a start `p_0 = δ_x`, and a time window of any prescribed length on
which `‖p_t − p′_t‖₁ ≥ η`.

*Proof.* Take a binary tree of depth `k` that descends in energy, with deep leaves. Scale the
left edges by `σ` and the right edges by `1/σ`; the scaling is symmetric per edge, so `π` is
unchanged. The chain picks each branch with probability ½ under `Q` and `σ²/(σ² + 1)` under
`Q′`. So the leaf distributions are two product measures, and their `L¹` distance tends to 2 as
`k → ∞`. Deep leaves hold this distance for as long as escape takes. ∎

So "compute `p_n(t)` to `10⁻³`" is meaningful across rate rules only for initial laws whose
`χ²` is small compared with `(2√σ/(σ − 1) · 10⁻³)²`. In the worst case, concentrated starts
are rate-dependent at order 1.

*Measured* (`checks/check_c0.py`):
- *Two-state chain, tightness.* The supremum over `t` of the true discrepancy is 0.74, 0.71
  and 0.49 times the C0.1 bound, for `σ = 1.1`, 2 and 10.
- *The cascade family* (`σ = 2`). The discrepancy reaches 0.61, 0.73, 0.93, 1.03 and 1.15 at
  depths 1, 2, 4, 6 and 8 (up to 511 states), growing toward 2 as C0.2 says.
- *Metropolis against Glauber on the toy model.* Four instances (296 and 1,422 states; `β = 1`,
  2), three starts each:

| start | `χ²(p_0‖π)` | sup over `t` of `L¹`, raw | after the best single global rescaling (≈ 1.05×) | C0.1 bound (`σ = √2`), capped at 2 |
| --- | --- | --- | --- | --- |
| unfolded | 34–320 | 0.005–0.053 | 0.005–0.022 | 0.75–2 |
| quench (`β₀ = 0.3`) | 39–2.7 × 10⁶ | 0.028–0.039 | 0.025–0.029 | 0.80–2 |
| relaxed (`π` on its top 99%) | 0.008–0.010 | ≤ 0.001 | ≤ 0.001 | 0.008–0.013 |

The bound held in every case. It is 5–15× loose here, because most moves of the toy model have
`|βΔH| ≫ 1`, where Glauber and Metropolis coincide (`s → 1`). The worst-case `σ` is set by the
few nearly degenerate moves.

*Consequence for the framing.* A rate rule should be stated as part of the problem, like the
energy (A4's twin). Results at accuracy below about `10⁻²`, from far-from-equilibrium starts,
are statements about that rule. C0.1 is the a priori modelling-uncertainty bar to report next to
any certificate.

*Still open in C0.* An edge-weighted version: replace the worst-case `κ_σ²` with
`Σ_e c_e (s_e − 1)²/s_e |∇_e f|² / E(f)`, the ratio actually seen along the flow, as an
a posteriori indicator. On the toy model it would credit the many moves with `s ≈ 1`.

*Literature.* Comparison theory bounds gaps and mixing times (Diaconis–Saloff-Coste). Peskun
ordering compares asymptotic variances. Perturbation bounds for transient laws (Mitrophanov
2003) scale with `‖Q − Q′‖` times a mixing time. A uniform-in-time transient bound in terms of
the edge-ratio range `σ` and `χ²` alone was not found.

**C1 (the complexity of Problem P).** Is there an algorithm for P with runtime polynomial
in `N` and `1/ε`? Note what the answer cannot be. It cannot be blocked by `#P`-hardness of
counting, because `Z_n` is in `P` (T1). **[Corrected]** One adjacent functional is known to
be hard: the *direct-path* minimum-barrier problem of B3 is NP-complete on this state space
under the arc-counting energy. The unrestricted version is not known to be hard (B3). So the
gap between the statics and the kinetics is established only for that restricted functional.
**[Reframed]** By Proposition 2.1, C1 cannot be asked of explicit outputs at all: the answer
there is trivially "no". The meaningful question is whether P′ is fixed-parameter tractable in
the width `W` (§2.2), or whether P_f is polynomial for face-local functionals. What is open
is whether hardness **transfers**: does `ε`-approximating `p_n(t)` at a fixed `t` inherit the
hardness of a min-max optimisation over paths? The reduction is not immediate — P fixes `t`
and `ε` and asks for a distribution, while the barrier problem is an optimisation — and
settling it either way would be the first real complexity statement about this problem
rather than about its equilibrium shadow.

**[Rev. 2.35] C1: the hardness of the barrier does not transfer to Problem P along the
natural route.**

**Proposition C1.1.** Problem P at time `t` needs the barrier only through a set that carries the
law. By B3.2, any `L ⊇ {B ≤ H₀ + Δ}` with `t‖p₀/π‖_∞Φ(L) ≤ ε` carries the law to within `ε`. A
superset of that set is available in polynomial time from B3.1, `{B₂ ≤ H₀ + Δ}`. So P reduces,
with a certificate, to the master equation on a set obtained without solving any min–max path
problem. Its cost is the size of that set. Whatever is hard about the unrestricted barrier (open)
or about direct paths (NP-complete) therefore cannot be the source of hardness for P along this
route. What remains is the size of the certified retained set, which is D3's width.

The measured gap supports this. At `β = 3` the `B₂` supersets are within 0–8% of the exact barrier
sets at every time tested (B3 above). Replacing `B` by its polynomial lower bound costs almost
nothing. What costs a great deal is the certificate itself. The certified sets have 1–596 states,
against true widths of 1–14 (D3 below). So the open complexity question for P is the one posed in
§2.2: is P′ fixed-parameter tractable in the width? It is not a question about barrier
optimisation.

**C2 (the adiabatic–quench crossover, and approximate lumpability).** Define

```
α_n  =  (t_{n+1} − t_n) · λ₂(Q_n)
```

As `α_n → ∞` the schedule is adiabatic, `p_n(t_{n+1}) → π_n`, and P collapses to `N`
applications of T1 — i.e. **into P**. As `α_n → 0` it is a pure quench and the answer is the
pushforward of the initial law. Bound `‖p_n(t_{n+1}) − π_n‖₁` as a function of `α_n`, to get
a computable test for when the expensive computation is unnecessary at all.

**[Rev. 2] Proposition C2.1 (computable adiabaticity test).** For any initial law `p(0)` on
`S_n` and any retained set `T ⊇ supp p(0)`,

```
‖p(t) − π_n‖₁  ≤  e^{−λ₂ t} √χ²(p(0) ‖ π_n)                                         (a)
‖p(t) − π_n‖₁  ≤  B_{A1.1}(t)  +  e^{−λ_T t} √χ²(p(0) ‖ π_T)  +  2(1 − π_n(T))       (b)
```

where `χ²(p‖π) = Σ p(x)²/π(x) − 1`, which equals `Z Σ p(x)² e^{βH(x)} − 1` and is computable
by T1 for explicit `p`.

*Proof.* (a) is the standard `L²(π)` contraction for a reversible chain. (b) is the triangle
inequality through `p^T(t)` and `π_T`, using Theorem A1.1, the `L²(π_T)` contraction of
`Q^T`, and Theorem 4 in `L¹`. ∎

(a) is the textbook form, and it needs the uncomputable `λ₂`. **(b) is computable in full**: it
involves `λ_T` for an explicit matrix and no global spectral quantity. So the
adiabatic-regime test asked for here exists, with the same caveat as A1 (the factor `M` hidden
in `B_{A1.1}`). Right after a growth step, `p(0) = (ι_n)_* p_n` carries no mass on
configurations that pair position `n+1`, so `χ²` is at least `1/π_{n+1}(S_n) − 1`. The test
correctly reports that the first moments after growth are never adiabatic.

The companion question is what to do when the test fails. In the metastable regime
`λ₂(Q_n)` is exponentially small, yet the quantities actually reported are *basin*
occupancies, which equilibrate far faster than the slowest mode. So: characterise the
finest partition `𝒫` of `S_n` on which the induced process is Markov to within `ε`.
Exact lumpability is classical (Kemeny–Snell); approximate lumpability *with a computable
certificate* is open. If such a `𝒫` were computable, the problem could be posed on `𝒫`
from the start, and the explosion would be in `|𝒫|` rather than `|S_n|`. This is the one
problem on the list whose answer would make the others moot.

**[Rev. 3.1] C2, the lumpability half: a computable certificate exists, and energy basins fail it
by recrossing.** Checked in `checks/check_c2.py`, on the 1,422-state word at `β` = 2 and 3.

*Setting.* Take a partition `𝒫 = {B}` with block-indicator matrix `Π`, and let `Λ` have rows `π_B`,
the equilibrium law conditioned on each block. Then:
- the aggregate is `a_t = p_t Π`;
- the lumped generator is `Q̄ = Λ Q Π`, which is reversible with respect to `π̄(B) = π(B)`;
- the lumped law is `ā_t = a₀ e^{tQ̄}`.

Write `p = aΛ + r`; then `r` sums to zero on every block.

**Theorem C2.2 (Duhamel identity and an `L²` certificate).** The error satisfies

```
a_t − ā_t  =  ∫₀ᵗ (r_s Q Π) e^{(t−s)Q̄} ds,

‖a_t − ā_t‖₁  ≤  √( I_𝒫(t) · χ²(p₀‖π) / 2 ),          I_𝒫(t) = K₂ · τ̄(t),

K₂ = Σ_B π(B) s_B² / λ_B,      s_B = Σ_{B′} sd_{π_B} Q(·, B′),      τ̄(t) = ∫₀ᵗ δ̄(u)² du.
```

Here:
- `λ_B` is the spectral gap of the reflecting chain on `B`;
- `δ̄(u) = ½ max_{B,B′} ‖e^{uQ̄}(B,·) − e^{uQ̄}(B′,·)‖₁` is the Dobrushin coefficient of the lumped
  chain.

*Proof.*
1. `a′ = aQ̄ + rQΠ`. The vector `rQΠ` sums to zero, so `e^{uQ̄}` contracts it by `δ̄(u)` in `L¹`.
2. With `f = p/π`, `(rQΠ)(B′) = Σ_B Σ_{x∈B} π(x)(f(x) − f̄_B)(Q(x,B′) − q̄_{BB′})`. By Cauchy–Schwarz
   in `L²(π_B)` this is at most `Σ_B π(B) sd_B(f) sd_B(Q(·,B′))`.
3. Poincaré on each block gives `π(B) Var_{π_B} f ≤ E_B(f)/λ_B`. Cauchy–Schwarz over blocks then
   gives `‖r_s QΠ‖₁² ≤ K₂ Σ_B E_B(f_s) ≤ K₂ E(f_s)`.
4. `∫₀^∞ E(f_s) ds ≤ χ²(p₀‖π)/2`. Cauchy–Schwarz in time finishes the proof. ∎

For a start at local equilibrium, `p₀ = a₀Λ`, we have `χ²(p₀‖π) = χ²(a₀‖π̄)`, which is a block-level
quantity. `I_𝒫 := I_𝒫(∞)` depends only on the partition. It is a **start-free lumpability index**,
computable from block data (block gaps, and the `π_B`-spreads of the rates out of each block)
together with the `m`-state lumped chain. The bound holds uniformly in time.

**Theorem C2.3 (entropy form).**
`‖a_t − ā_t‖₁ ≤ √(K_ent · KL(p₀‖π) · τ̄(t))`. Here `K_ent = max_B κ_B²/(2ρ_B)` and
`κ_B = Σ_{B′} osc_B Q(·,B′)`, and `ρ_B` is the modified log-Sobolev constant of block `B`. By
Diaconis–Saloff-Coste it satisfies `ρ_B ≥ 4λ_B(1 − 2π*_B)/log(1/π*_B − 1)`, with `π*_B` the smallest
value of `π_B`.

*Proof.*
1. `|(rQΠ)(B′)| ≤ Σ_B a(B) TV_B osc_B Q(·,B′)`, where `TV_B` is the total-variation distance from the
   conditional law on `B` to `π_B`.
2. Pinsker bounds `TV_B` by relative entropy, and the modified log-Sobolev inequality bounds that by
   the block's entropy production.
3. `Σ_B a(B) I_B ≤ I`, and `∫ I = KL₀ − KL(p_t) ≤ KL₀`. ∎

This form replaces `χ²`, which is exponential in `n`, by the extensive `KL`. The price is `osc` in
place of `sd`, and that loses heavily on blocks whose boundary states have large exit rates: here
`K_ent` is 10³–10⁵, against `K₂` = 10⁻⁸–10⁻⁴.

**Proposition C2.4 (the Rayleigh obstruction).** The lumped chain's gap satisfies `λ̄ ≥ λ₂`, with
equality exactly when a slowest mode is constant on blocks.

*Proof.* On block functions, `Q̄`'s Dirichlet form and `π̄`-variance equal `Q`'s Dirichlet form and
`π`-variance of the lifted block-constant function. The Rayleigh quotient is minimised over a
subspace. ∎

A partition whose blocks cut through the slow mode's transition region therefore overestimates the
slow rate. Mass that crosses a block boundary and recrosses is counted as a transition: this is the
classical overestimate of transition-state theory.

*Measured, with steepest-descent energy basins (12 at each `β`).*

| | `β = 2` | `β = 3` |
| --- | --- | --- |
| true slowest rate | 3.29·10⁻⁵ | 2.62·10⁻⁷ |
| basin-lumped slowest rate | 8.13·10⁻⁵ (×2.48) | 5.65·10⁻⁷ (×2.16) |
| largest ratio of mean exit rate to internal gap, over basins | 0.20 | 0.11 |
| index `I_𝒫` | 0.34 | 0.028 |
| from local equilibrium in the most probable block: true / certified | 4.9·10⁻⁴ / 1.3·10⁻² | 8.1·10⁻⁶ / 5.0·10⁻⁴ |
| worst true error over local-equilibrium starts | 0.79 | 0.71 |
| quench from `β₀ = 0.3`: true error over `t ∈ [0.1, 10⁶]` | 0.03–0.35 | 0.04–0.26 |

- **Basins look well separated, yet they fail.** By the time-scale test basins pass, with exit
  slower than internal mixing by 5–10 times or more. Yet lumping fails by a factor above 2 in the
  slow rate, because the slowest mode varies inside four of the twelve basins. At finite `β` the
  dynamical transition regions are not where steepest descent puts them.
- **The certificate is never wrong.** It holds from probable starts, within 30–60 times of the
  truth. From improbable blocks (`χ²` from 10⁵ to 10⁸) it is vacuous, and the true error there is
  0.4–0.8.
- **Merging does not rescue basins.** A greedy agglomeration that merges the adjacent pair
  minimising `I_𝒫` never gets the index below 0.022 (`β = 3`) or 0.27 (`β = 2`). The worst error
  over local-equilibrium starts stays at 0.6–0.8 at every block count from 12 down to 2.
- **The quench has two error sources.** Restarting the lumped chain from the exact aggregate at
  `t = 10` cuts the short-time error 10–1,000 times; that part is the quench's initial layer, before
  each basin equilibrates internally. The long-time error does not change; that part is the
  recrossing error of C2.4.

*What this settles of C2's second half.*
- **(a) Approximate lumpability has a computable, uniform-in-time certificate (C2.2).** Its
  partition factor is a start-free index. At scale, taking blocks to be fibres makes each `λ_B` a
  minimum of region gaps (Theorem 3), and makes the spreads single-move sums (as in Lemma G5.6). So
  the index needs no enumeration of `S_n`.
- **(b) The partition the problem had in mind, basin occupancies, is not lumpable here.** The
  failure is from improbable starts, and C2.4 identifies the cause. So the hope that C2 "makes the
  others moot" does not survive in its plain form.
- **(c) "The finest partition" depends on the class of starts.** From starts with
  `χ²(a₀‖π̄) ≤ X`, the certified partitions are those with `I_𝒫 ≤ 2ε²/X`.

*Still open in C2.*
- (α) Core-set (milestoning) partitions. They leave transition regions unassigned, which absorbs
  recrossings, and their slow-rate error is bounded in the Markov-state-model literature. A
  certificate of C2.2's kind for them is open.
- (β) An entropy form with `sd` in place of `osc`.
- (γ) A certified restart across the quench's initial layer.

**[Rev. 3.2] C2 (α): core sets remove the recrossing error, and a mode-resolved certificate covers
them.** Checked in `checks/check_c2b.py`, on the same word and basins as revision 3.1.

*Setting.*
- **Cores.** Take disjoint core sets `C_1, …, C_m` that do not cover `S_n`. Here each is a basin's
  states within `δ` of its minimum.
- **Committors.** `q_i(x)` is the probability of reaching `C_i` before the other cores. It equals
  `δ_ij` on `C_j`, satisfies `Q q_i = 0` off the cores, and `Σ_i q_i = 1`.
- **Observable.** `a_t = p_t q`, the law of the next core to be hit (milestoning).
- **Galerkin model.** `M = qᵀ diag(π) q`, `K = qᵀ diag(π) Q q`, `Q̂ = M⁻¹K`, and `â_t = a₀ e^{tQ̂}`.

With `q` equal to block indicators this is exactly the lumping of revision 3.1.

**Theorems C2.5–C2.6 (the committor identity C2.5, and the mode-resolved certificate C2.6).** Let `P` be the `π`-orthogonal projector onto `span(q)`,
`f = p/π` and `g = (I − P) f`. Then

```
a′ = a Q̂ + ε,      ε_i = ⟨g, h_i⟩_π,      h = Q q − q M⁻¹K = (I − P) Q q.
```

`h` measures how far `span(q)` is from invariant. Off the cores `Qq = 0`, so `h` there is
`−q M⁻¹K`. Let:
- `λ̂_k, c_k` be the Ritz pairs, `−K c_k = λ̂_k M c_k`, normalised by `c_kᵀ M c_l = δ_kl`;
- `r_k = h c_k`, which is exactly the residual `Q u_k + λ̂_k u_k` of the Ritz vector `u_k = q c_k`;
- `μ_q = inf_f E(f)/‖(I − P)f‖²_π`, the smallest eigenvalue of a Schur complement of the Dirichlet
  form.

That identity is C2.5. For C2.6, work in the coordinates `e = Σ_k e_k (M c_k)ᵀ`, where `‖e‖_{M⁻¹} = (Σ e_k²)^{1/2} ≥ ‖e‖₁`, each mode
satisfies `e_k′ = −λ̂_k e_k + ⟨g, r_k⟩`. Hence

```
sup_t ‖a_t − â_t‖₁  ≤  √( J′_q · χ²(p₀‖π) / 4 ),          J′_q = Σ_{k≥2} ‖r_k‖²_π / (λ̂_k μ_q).
```

*Proof.*
1. `e = a − â` sums to zero, so it has no component on `k = 1` (`r₁ = 0`).
2. `|⟨g, r_k⟩| ≤ ‖g‖ ‖r_k‖`, and `‖g_s‖² ≤ E(f_s)/μ_q`, with `∫₀^∞ E(f_s) ds = χ²/2`.
3. Solve each mode, apply Cauchy–Schwarz in time, and sum. Finally,
   `‖e‖₁ ≤ ‖e‖_{M⁻¹}·(1ᵀM1)^{1/2} = ‖e‖_{M⁻¹}`. ∎

The cruder version, which lets every mode decay at the slowest rate, has
`J_q = η²/(λ̂₂ μ_q)`, with `η² = λ_max(M^{−1/2}(hᵀ diag(π) h)M^{−1/2})`. That costs a factor
`λ̂_k/λ̂₂`, which is 10²–10⁵ here.

**Proposition C2.7 (certified slow rates).** Rayleigh–Ritz gives `λ̂₂ ≥ λ₂`. Kato–Temple, with
`‖r₂‖` and the spectral bound `μ_q`, gives `λ̂₂ − ‖r₂‖²/(μ_q − λ̂₂) ≤ λ₂` when `μ_q > λ̂₂`. So
`span(q)` brackets the slowest rate from both sides. With the indicators of revision 3.1 the
lower bound is negative, so basins give no bracket. ∎

*Measured, `β = 3` (true `λ₂` = 2.6188·10⁻⁷).*

| design | Ritz rate | Kato–Temple lower | `J′_q` | most probable core: true / certified | an improbable core (`χ²`): true | quench: true |
| --- | --- | --- | --- | --- | --- | --- |
| 12 basins as blocks (3.1) | ×2.156 | none | 19 | 0.49 / – | 0.55 (2.5·10⁵) | 0.34 |
| 12 cores, `δ = 1` | ×1.0000 | 2.6188·10⁻⁷ | 0.062 | 5·10⁻¹¹ / 1.7·10⁻³ | 9.6·10⁻³ (4.5·10⁸) | 9.4·10⁻³ |
| 4 cores, `δ = 1` | ×1.0001 | 2.6185·10⁻⁷ | 0.059 | 9·10⁻⁹ / 1.7·10⁻³ | 2.1·10⁻³ (3.3·10⁵) | 4.9·10⁻² |
| 2 cores, `δ = 1` | ×1.001 | 2.6115·10⁻⁷ | 0.0038 | 1.3·10⁻⁸ / 4.2·10⁻⁴ | 2.1·10⁻³ (1.0·10⁵) | 4.5·10⁻³ |

At `β = 2` the pattern is the same:
- **12 cores:** the Ritz rate is 3.2847·10⁻⁵ against the true 3.2846·10⁻⁵, and the Kato–Temple
  lower bound is 3.2844·10⁻⁵. The improbable-start error is 2.8·10⁻².
- **Basins:** the rate is ×2.48 and the errors are 0.56–0.67.

Taking cores within `δ = 1` of each minimum, rather than the minima alone, changes the dynamics
error little. It does lower `χ²` for starts inside a core, which tightens the certificate 3–10
times.

*What this settles of C2 (α).*
- **(a) The recrossing error is removed.** Keeping only cores and letting committors fill the
  transition regions takes the error from improbable starts from 0.5–0.7 to 0.002–0.03, and the
  quench error from 0.34 to 0.005–0.05. The slow rate becomes exact to 4–5 digits.
- **(b) Core partitions are certified, with two-sided slow rates (C2.7) and a uniform-in-time
  error bound (C2.6).** The bound is meaningful from probable starts (10⁻³ or better) and vacuous
  from improbable ones. Its `χ²` factor is the same obstruction as in G5. In `L²(π)` an improbable
  start is an exponentially large vector, whichever projection is used.
- **(c) "The finest partition" has a usable answer.** Choose cores at the basin minima, keep as
  many as the slow spectrum has well-separated modes, and accept the design if `J′_q·χ²/4 ≤ ε²`
  for the class of starts of interest.

*Still open in C2.*
- (α′) Committors at scale. Here they are linear solves on `S_n`. Whether they factorise on fibres,
  as the laws do by Theorem 3, is the question.
- (β) A relative-entropy form of C2.6, to remove `χ²` for improbable starts.
- (γ) The quench's initial layer, as before. Core sets already shrink it 7–70 times.

*Literature.* Schütte, Noé, Lu, Sarich and Vanden-Eijnden, *Markov state models based on
milestoning* (J. Chem. Phys. 2011), introduced the committor Galerkin model used here. Sarich, Noé
and Schütte (2010) and Djurdjevac, Sarich and Schütte bound its propagation and eigenvalue errors
by projection errors of the dominant eigenfunctions. What is added here:
- the a posteriori, mode-resolved index `J′_q`, built from Ritz residuals and the Schur-complement
  constant `μ_q`;
- the Kato–Temple bracket from the same quantities;
- the measured comparison with basin lumping.

**[Rev. 3.3] C2 (α′), (β), (γ): a certificate that holds for every start, committors on fibres,
and where the initial layer comes from.** Checked in `checks/check_c2c.py`.

**Theorem C2.8 (a corrector certificate with no `χ²`).** Take any `q` whose span contains the
constants. Let `a_t = p_t q`, `Q̂ = M⁻¹K` and `h = Qq − qQ̂` as in C2.5. Then `πh = 0`, so
`Qw = h` has a solution `w = Q⁺h`, found by one linear solve. For every start `p₀`, every
`c ∈ ℝ^m` and every `t`,

```
a_t − â_t  =  (p_t w − c) − (p₀ w − c) e^{tQ̂} + ∫₀ᵗ (p_s w − c) Q̂ e^{(t−s)Q̂} ds,

sup_{p₀, t} ‖a_t − â_t‖₁  ≤  ω_q (1 + L̂ + R̂),       ω_q = min_c max_x ‖w(x,·) − c‖₁,

L̂ = max_i sup_u ‖e_i e^{uQ̂}‖₁,      R̂ = max_i ∫₀^∞ ‖Q̂(i,·) e^{uQ̂}‖₁ du.
```

*Proof.*
1. `p_s h = p_s Q w = d/ds (p_s w)`. Substitute this into the Duhamel formula of C2.5 and integrate
   by parts.
2. The constant `c` cancels, since `Q̂1 = 0`.
3. Each `p_s` is a probability vector, so `‖p_s w − c‖₁ ≤ ω_q`.
4. `v ↦ ∫‖vQ̂e^{uQ̂}‖₁du` is a seminorm, so its maximum over the `L¹` ball is reached at a unit
   vector. The same holds for `L̂`. ∎

`ω_q` measures how far `span(q)` is from invariant, in the sup norm rather than in `L²(π)`.
`L̂` and `R̂` are properties of the `m`-state model. The error is linear in `p₀`, so the true worst
case over all starts is a maximum over point masses, and here it was computed exactly. The theorem
needs no committor property, so it certifies approximate committors as they are.

*Measured: certified bound against the true worst case over all starts.*

| design | `ω_q` | `R̂` | `β = 2`: certified / true | `ω_q` | `R̂` | `β = 3`: certified / true |
| --- | --- | --- | --- | --- | --- | --- |
| 12 basins as blocks | 6.70 | 5.10 | 47.6 / 1.80 | 5.69 | 5.42 | 42.3 / 1.86 |
| 12 cores | 0.370 | 5.11 | 2.63 / 0.198 | 0.185 | 5.43 | 1.37 / 0.138 |
| 4 cores | 0.552 | 3.27 | 2.91 / 0.261 | 0.436 | 3.42 | 2.36 / 0.193 |
| 2 cores | 0.0278 | 2.00 | 0.111 / 0.042 | 0.0074 | 2.00 | 0.030 / 0.013 |

`L̂ = 1.00` in every case.

- **Two cores are certified for every start at `β = 3`.** The worst error from any start, including
  the improbable ones and the quench, is at most 3%. The bound is 2.3–2.6 times the truth for two
  cores and about 10 times for twelve.
- **This replaces the planned entropy form (β).** That form would still have grown with the start's
  relative entropy. C2.8 has no start dependence at all.

**(γ) Where the initial layer comes from.** For 12 cores at `β = 3`, the worst error over all starts
is reached at `t ≈ 3`, from a transition state next to a core with `q ≈ 0.98`.

| after time | 1 | 10 | 100 | 1,000 |
| --- | --- | --- | --- | --- |
| worst error, all starts (`β = 3`) | 0.138 | 0.107 | 0.010 | 0.0021 |
| worst error, starts inside cores (`β = 3`) | 0.067 | 0.053 | 8·10⁻⁴ | 1.3·10⁻⁴ |
| worst error, all starts (`β = 2`) | 0.198 | 0.127 | 0.009 | 0.0015 |

- **The layer is the model's fast modes.** The 12-state model carries internal Ritz rates, and the
  next-core observable from a near-core state relaxes on the internal time scale. That is where the
  model is wrong, and the error ends by `t ≈ 100`.
- **Two cores have no layer.** Their worst error, 0.013 at `β = 3`, comes at `t ≈ 10⁵`, from a
  transition state with `q = 0.71`.
- **What C2.8 does not show.** Its bound is uniform in time, so it does not show the layer decaying.

**(α′) Committors without a global solve.**

*Surrogates.* Start from basin indicators, clamp the cores, and apply `k` sweeps of
`q ← (I + Q/Λ)q` off the cores. This keeps `Σq = 1`, so C2.6–C2.8 apply at every `k`.

| `β = 3` | sweeps | `sup\|q − q*\|` | Ritz rate | Kato–Temple lower | `J′_q` | certified, every start / true |
| --- | --- | --- | --- | --- | --- | --- |
| 12 cores | 0 | 0.93 | ×2.156 | none | 19 | 42 / 1.86 |
| 12 cores | 30 | 1.4·10⁻³ | ×1.0000 | ×1.0000 | 0.062 | 1.39 / 0.138 |
| 4 cores | 300 | 0.59 | ×27 | none | 270 | 259 / 1.71 |
| 4 cores | 3,000 | 0.33 | ×2.06 | none | 52 | 7.6 / 0.68 |

- **With a core in every basin, committors are cheap.** The chain killed on the cores absorbs fast,
  and 30 sparse sweeps match the exact committors to every printed digit.
- **With basins left uncored, convergence crawls.** Relaxation proceeds at those basins' escape
  rate, and the certificates show it plainly: a Ritz rate 2–84 times too fast, and no Kato–Temple
  bracket. So the design rule is one core per metastable basin, and the certificate catches any
  breach of it.

**Lemma C2.9 (committors on fibres).** Let `Q = ⊕_r Q_r` on a fibre (Theorem 3), so `π` factorises.
Suppose the cores are cylinder sets fixed by the coordinates of a set `R` of regions. Then:
- `q_i(x) = q_i^R(x_R)`, the committor of the sub-product chain on `∏_{r∈R} S(r)`;
- `h`, `w`, `M` and `K` reduce to `R` in the same way, so C2.6–C2.8 are computed on that
  sub-product.

*Proof.* `x_R` is itself a Markov chain, with generator `⊕_{r∈R}Q_r`, and every hitting event
depends only on `x_R`. ∎

Cores fixed jointly by every region get no reduction. That is F3's conjunctive first passage again.

*Still open in C2.*
- (γ′) A certificate that decays across the initial layer.
- (δ) Committors for cores that couple many regions.
- A sharper start-free bound. C2.8 is 2–13 times loose for core designs.

*Literature.*
- Hilder and Sharma, *Quantitative coarse-graining of Markov chains* (arXiv:2201.10256), give
  relative-entropy coarse-graining estimates for finite chains from functional inequalities and
  scale separation. C2.3 is in that family. Hilder, Sharma and van Meurs (arXiv:2602.17579) extend
  it to non-reversible chains.
- Legoll and Lelièvre (2010) treat diffusions.
- Sarich, Noé and Schütte, *On the approximation quality of Markov state models* (2010), bound
  long-time propagation error through the projection error of dominant eigenfunctions, which is
  the quantity behind C2.4. Djurdjevac, Sarich and Schütte relax the partition to core sets.

What may be new here: the Dobrushin–Duhamel form with a start-free index computable on fibre
blocks, and the measured failure of energy-basin partitions by recrossing.

**C3 (beyond non-crossing).** Everything in §4 rests on non-crossing. If the state space is
enlarged to allow `i < k < j < l`, `owner` is no longer a function, Lemma 1 is false, and
the fibre is not a product. Is there a *bounded-crossing* relaxation — allow `q` crossings
for fixed small `q` — on which a treewidth-`O(q)` analogue of Lemma 1 and Theorem 3 holds?
This is the mathematical form of the pseudoknot question, and it is plausibly the most
tractable of the thirty-one — and, by E1(iii), the same
problem as the hard case of the coupled model.

**[Rev. 2.34] C3 answered for fixed anchors. Crossings among the anchors cost
nothing, crossings inside a class cost only that class, and the whole coupling is carried by
arcs that cross an anchor.** The checks are in `checks/check_c3.py`. A configuration is now any set
of arcs with disjoint endpoints. The energy is `−0.6` per arc, `−1.5` per stacked pair and `+1.2` per
crossing pair, which is a standard additive pseudoknot penalty.

**Theorem C3.1 (signature classes).** Let `A` be any arc set, crossing allowed. Give each free
position `k` the signature `σ(k) = {α ∈ A : k strictly inside α}`. Then:
- (i) an arc crosses no anchor iff its endpoints have the same signature;
- (ii) two such arcs whose endpoints lie in different classes never cross.

Hence the configurations containing `A` in which no anchor is crossed are exactly the products, over
classes, of per-class configurations. That holds for any per-class rule: non-crossing, at most `q_c`
crossings, or unrestricted. If the energy is additive over classes, the reflecting generator on that
fibre is the Kronecker sum of the class generators, as in Theorem 3. For non-crossing `A` the classes
are the faces of Lemma 1. For crossing `A` they are the cells of the arrangement, and a class can be
non-contiguous.

*Proof.* (i) An arc `(i, j)` crosses an anchor `α` iff exactly one of `i, j` is strictly inside `α`.
(ii) Suppose `e = (i, j)` and `g = (k, l)` cross, with `i < k < j < l`, and `σ(k) ≠ σ(i) = σ(j)`. Then some
anchor `α` separates `k` from `i`. It cannot contain both `i` and `j` while excluding `k`, since
`i < k < j`. So it contains `k` and neither `i` nor `j`, and therefore lies inside `e`. Then `l > j`
lies outside `α`, so `g` crosses `α`, and `g` is not internal. ∎

So C3's guess of "a treewidth-`O(q)` analogue" was too pessimistic in one direction. Crossings
*among the anchors*, a pseudoknotted pair of fixed helices, cost nothing. Crossings *inside a class*
cost only that class's own state space. All of the coupling sits in arcs that cross an anchor.

**Proposition C3.2 (a global crossing budget).** Suppose instead that the budget is shared:
`Σ_c cr(B_c) ≤ q`. Then:
- the fibre is a disjoint union over allocations `(k_c)` with `Σ k_c ≤ q`;
- `Z = e^{−βH(A)} Σ_{k≤q} [x^k] ∏_c Z_c(x)`, where `Z_c(x)` is class `c`'s partition function graded by crossing
  number;
- `π` is a sum of at most `C(q + R, R)` products.

The budget couples the classes, so the dynamics is not a Kronecker sum, and the transient law leaves
rank one. A budget for each class separately keeps everything a product.

**Proposition C3.3 (at most `q` anchor-crossing arcs).** Allow up to `q` arcs that cross anchors. The
fibre is then a disjoint union, over sets `X` of at most `q` such arcs (`n^{O(q)}` of them), of products
over classes, in which each class loses the endpoints of `X`. Its partition function is
`Z = Σ_X e^{−βH(A ∪ X)} ∏_c Z_c^X`. Within a block the generator is the Kronecker sum. Toggling
`x ∈ X` changes the block, and its rate depends only on the classes that `x` cuts. So the
bounded-crossing equilibrium is polynomial for fixed `q`, given per-class partition functions. This
is the T1 analogue C3 asked for. The transient law is a sum over blocks, each block law being of the
F3 conjunctive kind and not a product.

*Measured.* The word is a 26-position word with two crossing anchors, `(2, 13)` and `(8, 21)`. It has
4 signature classes, and the outer class is non-contiguous.
- **C3.1.** All three per-class rules give exact products, with Kronecker-sum generators to 10⁻¹³:

  | rule within classes | class sizes | fibre |
  | --- | --- | --- |
  | non-crossing | 7, 3, 2, 6 | 252 |
  | at most one crossing per class | 9, 4, 2, 9 | 648 |
  | unrestricted | 9, 4, 2, 10 | 720 |

- **C3.2.** With a global budget `q` = 0, 1 and 2 (fibres of 252, 534 and 636), `Z` from the truncated
  product of crossing polynomials matches to 10⁻¹⁰. Starting from the anchors alone:
  - the law's rank across the split "class 0 | the rest" is 1 throughout at `q = 0`;
  - at `q = 1, 2` it is 8–9 during the transient, the full size of class 0;
  - it is 2 at equilibrium, one per possible allocation to class 0.
- **C3.3.** There are 45 candidate anchor-crossing arcs. `q = 1` gives 46 blocks and 5,838
  configurations. `q = 2` gives 893 blocks and 58,174 configurations. In both, the fibre equals the sum of
  class products, and `Z` matches to 10⁻¹⁰.

*Still open in C3.*
- (α) The transient law under C3.2 or C3.3. By F3 it is a conjunctive-type object; the F3.6 bounds and
  the F3.4 renewal apply to it, but no product form does.
- (β) Energy models that are not additive over classes. For example, a loop closed by one of two crossing
  anchors spans two cells, and Lemma 2 fails for it.
- (γ) The off-fibre question: which anchor sets to choose when the true structure is pseudoknotted.

### D. Retirement — what can be deleted

This group exists only because of Corollary 3.1, and it is the only direction on this list
that attacks the cost rather than the representation. It is also where the two facts below
were derived and measured in the course of writing this document, so it is less "open" than
the rest and more "half-done".

**D1 (the retirement certificate).** By Corollary 3.1 a sealed region evolves autonomously
under a fixed `Q^{(a)}` toward its own conditional Gibbs measure `π_a`, which T1 gives in
closed form. So there is a time past which the region's factor may be **replaced by `π_a`
and removed from the integration entirely**, dropping its term from `Σ_a |T_a|` for the rest
of the schedule. The bound required is

```
‖ e^{t·Q^{(a)}} p_a  −  π_a ‖₁  ≤  η_a(t),        η_a computable
```

The obstruction is that `η_a(t) ∼ e^{−λ₂(Q^{(a)})t}` and `λ₂` is exactly the quantity
nobody can compute for a metastable chain. But a region is not the whole chain: it is small,
its `π_a` is known exactly, and its move graph is the Hasse diagram of §1.4 restricted to one
interval. So the question is whether a **computable lower bound on `λ₂(Q^{(a)})`** — by
canonical paths or a conductance argument using the exactly-known `π_a` — is available here
where it is not available globally. A one-sided bound is all that is needed: retiring early
is wrong, retiring late is merely slow.

**[Rev. 2] Corollary D1.1 (computable retirement certificate).** *[Rev. 2.9: valid, but as measured it never fires; Theorem D1.2 below replaces it for the retirement decision.]* The question can be
sidestepped: `λ₂(Q^{(a)})` is not needed. Let the sealed region carry the retained set `T_a`
and computed factor `p_a(t_0)`. Apply Proposition C2.1(b) to the region's own chain, whose
Gibbs measure `π_a` is the conditional measure from T1. Then for `t ≥ t_0`,

```
η_a(t)  =  B_{A1.1}^{(a)}(t − t_0)  +  e^{−λ_{T_a}(t − t_0)} √χ²(p_a(t_0) ‖ π_{a,T_a})  +  2(1 − π_a(T_a))
```

is a valid, computable bound on `‖e^{(t−t_0)Q^{(a)}} p_a(t_0) − π_a‖₁`. Here `λ_{T_a}` is the
gap of an explicit `|T_a| × |T_a|` matrix, which is small because the region is small. Retire
the region once `η_a(t)` falls below its share of the budget; by Lemma 5, the retirement cost
adds to the certificate. The factor `M_a` was the weak point; Theorems A1.4 and A1.7 now localise it. For a sealed region
this is milder than globally, because the region's factor has usually relaxed toward `π_a`
before retirement is even considered, so `M_a` is moderate.

Nothing in the neighbouring literature asks this. A stochastic automata network cannot
retire a component, because the components *are* the model. FSP truncates a state space but
never retires a factor. Dynamical low-rank integration has no growing space and no
closed-form marginal to retire into. The question exists because growth touches exactly one
region and because `Z` is in `P` conditionally — T1 and Corollary 3.1 together, and nothing
else.

**[Rev. 2.9] D1, answered: deciding to retire needs no spectral gap.** The gap is
needed only to *forecast* when retirement will be possible. For a region small enough to
enumerate, one factorisation certifies it.

*Setting.* A sealed region `a` carries a factor `q̂_a(t)` supported on its retained set `T_a`. The
global certificate already pays for that factor's error, a certified `δ_a(t) ≥ ‖p_a(t) − q̂_a(t)‖₁`,
where `p_a` is the exact region law (autonomous by Corollary 3.1). T1 gives `π_a` on `T_a` exactly,
together with `π_a(T_a)`. So the distance

```
R_a(t)  =  ‖q̂_a(t) − π_a‖₁  =  Σ_{S ∈ T_a} |q̂_a(t)(S) − π_a(S)|  +  (1 − π_a(T_a))
```

is computable exactly, in `O(|T_a|)` operations.

**Theorem D1.2 (gap-free retirement).** For every `t`:
- (i) `| ‖p_a(t) − π_a‖₁ − R_a(t) |  ≤  δ_a(t)`.
- (ii) If the factor is replaced by `π_a` at time `t_r`, the region's error at every later time
  is at most `δ_a(t_r) + R_a(t_r)`.

So the rule "retire at the first review time with `R_a(t) ≤ η_a`" is valid, where `η_a` is the
region's share of the budget. It fires no later than the exact retirement time for the threshold
`η_a − δ_a`. Retirement adds `R_a(t_r)` to the certificate (by Lemma 5 the terms add), and it
freezes the region's `δ_a` at `δ_a(t_r)`, since nothing is integrated afterwards.

*Proof.* (i) is the triangle inequality. For (ii), `π_a` is invariant for `Q^{(a)}`, so for
`t ≥ t_r` we have `p_a(t) − π_a = (p_a(t_r) − π_a) e^{(t − t_r)Q^{(a)}}`. A Markov semigroup
contracts signed measures in `L¹`, so `‖p_a(t) − π_a‖₁ ≤ ‖p_a(t_r) − π_a‖₁ ≤ δ_a(t_r) + R_a(t_r)`
by (i). ∎

**Lemma D1.3.** `t ↦ ‖p_a(t) − π_a‖₁` is nonincreasing (by the same contraction). So once a
region is close to `π_a` it stays close, and a single passing review suffices.

**Proposition D1.5 (gap certificate by inertia, for forecasting).** Let `S_a = D^{1/2} Q^{(a)} D^{−1/2}`
with `D = diag(π_a)`. This matrix is symmetric because the chain is reversible. Then

```
λ₂(Q^{(a)}) > σ    ⟺    −S_a − σI has exactly one negative eigenvalue,
```

and Sylvester's law of inertia reads that count off the pivots of one (sparse) `LDLᵀ`
factorisation. Rump (2006) gives a floating-point verification. Given a certified `σ`, from any
`t₀` onward:

```
‖p_a(t) − π_a‖₁  ≤  δ_a(t₀)  +  e^{−σ(t − t₀)} χ(q̂_a(t₀) ‖ π_a).
```

This bound yields a retirement *schedule* without integrating past `t₀`.

*Proof.* The eigenvalues of `−S_a` are `0 = λ₁ < λ₂ ≤ …`. Shifting by `σ > 0` makes exactly the
eigenvalues below `σ` negative, and `λ₁ = 0` is always one of them. For the bound, split
`p_a(t₀) = q̂_a(t₀) + (p_a(t₀) − q̂_a(t₀))`. Contraction bounds the second part's contribution by
`δ_a(t₀)`. The first part satisfies the `L²(1/π_a)` decay `‖μ e^{sQ} − π_a‖₁ ≤ e^{−λ₂ s} χ(μ ‖ π_a)`,
valid for any probability `μ`, and `σ < λ₂`. ∎

Canonical paths and conductance, which D1 proposed, are not needed. They would also be worse:
Cheeger's inequality loses a square, and a metastable region is exactly where that loss is large.
D1.5 requires `S_a` to be enumerable, which a sealed region typically is: its length is the
interval of one anchor.

**[Correction] Corollary D1.1 is valid but, as measured, never fires.** It forecasts from the
retained-set gap `λ_{T_a}` plus A1's truncation certificate over the whole horizon. On regions
started far from equilibrium, that certificate does not go below 0.26–2 at any review time out
to `t = 10⁶`, even with the A1.7 cascade, so the forecast never reaches `10⁻²`. Theorem D1.2
removes the problem from the retirement step, but not from the certificate. The bottleneck is
**the truncation certificate, not the gap**: an A1 certificate plateaus at long horizons, while
the true truncation error converges, to about `2(1 − π_a(T_a))`.

*Measured* (`checks/check_d1.py`). Three region chains (296 and 1,422 states), started unfolded
or from a quench (the Gibbs law at `β₀ = 0.5`). The retained sets hold the top `1 − 10⁻⁴` of
`π_a` and of the start. Retirement times are first passages on a 22-point logarithmic review
grid, so they are resolved only to factors of about 2.

| region | start | gap `λ₂` | exact `ε = 10⁻²` / `10⁻³` | test `R_a ≤ ε` (D1.2) | forecast from `t = 0` (D1.5) | smallest A1.7 cascade `δ_a`, any review time |
| --- | --- | --- | --- | --- | --- | --- |
| `xxbaaaayyababba`, stack −3 | unfolded | 3.2e-3 | 1e3 / 2e3 | 1e3 / 2e3 | 2e3 / 5e3 | 0.26 (2.0 early) |
| `xxbaaaayyababba`, stack −3 | quench | 3.2e-3 | 1e3 / 2e3 | 1e3 / 2e3 | 2e3 / 5e3 | ≈ 0 (`T_a` = 295 of 296) |
| `xxbaaaayyababba`, stack −4 | unfolded | 4.4e-4 | 1e4 / 2e4 | 1e4 / 2e4 | 2e4 / 5e4 | 1.76 |
| `xxbaaaayyababba`, stack −4 | quench | 4.4e-4 | 1e4 / 2e4 | 1e4 / 2e4 | 2e4 / 2e4 | ≈ 0 (`T_a` = 294 of 296) |
| `xxbbbaabbyyababba`, stack −3 | unfolded | 3.8e-3 | 2e3 / 2e3 | 2e3 / 2e3 | 2e3 / 5e3 | 2.0 |

All of the following were checked at every review time (and for D1.2(ii), every pair
`t ≥ t_r`): D1.2(i) and (ii), D1.3's monotonicity, the validity of the D1.5 forecast, and the
inertia test (exactly one negative pivot at `0.98 λ₂` and at least two at `1.02 λ₂`).

Three findings:
- **The D1.2 test retires at exactly the exact time**, to the resolution of the grid.
- **The certified-gap forecast is late by at most 2.5×**, because it uses only `χ` at `t = 0`.
- **The cascade certificate is what makes the retired region's total error large.** It is
  `δ_a(t_r) + R_a(t_r) ≈ 0.3–2` against a true value of about `4 × 10⁻⁴`.

*Still open in D1.*
- (α) **A1‴: truncation certificates that converge as `t → ∞`.** *[Rev. 2.10: Theorem A1.11 gives one from `T`-data alone, converging at rate `t^{−1/2}/λ_T`; on this region it beats the cascade from `t ≈ 10⁶`. A useful rate is still open.]* For an enumerable region
  there is one now: `δ_a(t) ≤ e^{−σt} χ(p_a(0) ‖ π_a) + e^{−λ_{T_a} t} χ(q̂_a(0) ‖ π_{a,T_a}) + 2(1 − π_a(T_a))`,
  with `σ` from D1.5. But such a region could simply be integrated exactly. The open case is a
  region too large to enumerate.
- (β) **Recursion.** A large region is itself an anchored product over its own near-certain
  arcs (T1 again). The natural route to (α) is to apply D1.5 to each enumerable sub-region and
  combine the results by Lemma 5. Whether the sub-anchors' break rates are small enough is the
  same question as A2's, one level down.

**D2 (a priori cost; (i) closed in revision 2.3, (ii) at equilibrium in 2.4).** Define `m_n(ε)` as the size of the smallest
`T ⊆ S_n` with `ε_eq(T) ≤ ε` — the best any retained-set method could possibly do. Sort the
Gibbs probabilities `p₁ ≥ p₂ ≥ ⋯` and put `M_α = Σ_k p_k^α`. For `α ∈ (0,1)`:

```
m·p_m^α ≤ M_α                      ⇒   p_m ≤ (M_α/m)^{1/α}
Σ_{k>m} p_k ≤ p_m^{1−α} M_α         ⇒   tail(m) ≤ M_α^{1/α} · m^{−(1−α)/α}
```

so, with `H_α = (1−α)⁻¹ log M_α` the Rényi entropy of order `α`,

```
log m_n(ε)   ≤   min_{α ∈ (0,1)}  [  H_α  +  (α / (1−α)) · log(1/ε)  ]
```

The derivation is elementary and some form of it is surely known in information theory. The
point is the conjunction with T1:

```
M_α  =  Σ_k p_k^α  =  Z(αβ) / Z(β)^α
```

— **the same `O(n³)` partition function, evaluated with the potential scaled by `α`.** So the
minimum retained-set size for any target certificate is bounded by a quantity computable
before any kinetic computation runs at all, at the cost of a few equilibrium evaluations.

*Measured*, on three 30-position words by exact enumeration (`|S_n|` from `8.98 × 10⁴` to
`7.92 × 10⁵`), exact `m_n(ε)` against the bound:

| `ε`  | exact `m`       | bound                  | ratio        | argmin `α` |
| ---- | --------------- | ---------------------- | ------------ | ---------- |
| 10⁻² | 10 / 14 / 9     | 302 / 546 / 310        | 30 / 39 / 34 | 0.36–0.40  |
| 10⁻³ | 40 / 61 / 32    | 942 / 2,010 / 1,199    | 24 / 33 / 37 | 0.30–0.34  |
| 10⁻⁴ | 104 / 185 / 107 | 2,392 / 5,948 / 3,706  | 23 / 32 / 35 | 0.26–0.32  |
| 10⁻⁵ | 262 / 549 / 324 | 5,208 / 15,111 / 9,673 | 20 / 28 / 30 | 0.24–0.28  |

Loose by 20–40× against a state space that is 10⁵–10⁶ — and the ratio is nearly constant in
`ε`, so the bound carries the right exponent and errs by roughly a constant. That is enough
to be useful for *relative* decisions even if never tightened.

**[Rev. 2] Theorem D2.1 (two-sided Rényi sandwich).** For every probability vector `p` and
every `ε ∈ (0, 1)`,

```
max_{α>1} [ H_α − (α/(α−1)) log(1/(1−ε)) ]   ≤   log m(ε)   ≤   min_{α∈(0,1)} [ H_α + (α/(1−α)) log(1/ε) ],
```

and the left side at `α → ∞` is `H_∞ + log(1 − ε)`, with `H_∞ = −log p_max`. For `p = π_n`,
both sides are computable from `Z(αβ)` by T1, and `H_∞` from one minimum-energy DP together
with `Z(β)`.

*Proof.* The upper bound is the derivation above. For the lower bound, let the `m` largest
entries carry mass `≥ 1 − ε`. Hölder's inequality with exponents `α` and `α/(α−1)` gives
`1 − ε ≤ Σ_{k≤m} p_k ≤ m^{(α−1)/α} M_α^{1/α}`. Take logarithms and use
`H_α = log M_α/(1 − α)`. ∎

`log m(ε)` is the *`ε`-smooth max-entropy* (smooth Rényi entropy of order 0) of Renner and Wolf
(2004), and the upper bound is a sharpened form of their order-`α < 1` estimate. So the
"surely known" remark above is right, and the citation is now in §10. What is specific to this
problem is the computability, through `Z(αβ)`, of both sides.

*Measured* (`checks/check_certificates.py`, one random 14-position word, `|S| = 4,328`):

| `ε`   | lower | exact `m` | upper |
| ----- | ----- | --------- | ----- |
| 10⁻¹  | 44    | 200       | 3,152 |
| 10⁻²  | 84    | 1,127     | 4,356 |
| 10⁻³  | 107   | 2,374     | 4,565 |
| 10⁻⁴  | 112   | 3,279     | 4,785 |

On (i): the looseness of D2.1 comes from the one-moment (Markov/Hölder) step, which uses a
single `M_α` at a time. It is not an artefact of `n`. The *full* Rényi spectrum would determine
the sorted vector, and hence `m(ε)` exactly, since a Dirichlet series determines its
coefficients. The lower bound has a second use, by Proposition 2.1: **it is a certified, a
priori lower bound on the cost of every retained-set method**, which is what makes D3's width
meaningful.

**[Rev. 2.3] D2(i) is closed.** The two theorems below settle it. Theorem D2.2 is
the moment LP proposed above. It answers the experiment negatively: a handful of orders
tightens the sandwich a great deal, but does not bring it near 1. Theorem D2.3 is a different
route through T1. It pins `m(ε)` down to any prescribed precision in polynomial time.

*The exact identity behind both.* Put `D(τ) = Σ_k min(p_k, τ)`. Then

```
m(ε)  =  ⌈ sup_{τ>0} (D(τ) − ε) / τ ⌉.
```

*Proof.* For each `m` the tail `Σ_{k>m} p_k` equals `sup_τ [D(τ) − mτ]`. Indeed,
`D(τ) − mτ = Σ_{k>m} min(p_k, τ) − Σ_{k≤m} (τ − min(p_k, τ)) ≤ Σ_{k>m} p_k`, with equality at
`τ = p_{m+1}`. So the tail is `≤ ε` iff `m ≥ (D(τ) − ε)/τ` for every `τ`. ∎

So bounding `m(ε)` is the same as bounding the single concave function `D`.

**Theorem D2.2 (moment LP).** Suppose the following are known:
- `N = |S_n|`;
- `M_α = Z(αβ)/Z(β)^α` for orders `α ∈ A`, with `0, 1 ∈ A` and `M_0 = N`, `M_1 = 1`;
- `p_min ≤ p_k ≤ p_max`.

For `τ > 0` let

```
U(τ) = min { Σ_{α∈A} y_α M_α  :  Σ_α y_α x^α ≥ min(x, τ)  for all x ∈ [p_min, p_max] },
L(τ) = max { Σ_{α∈A} y_α M_α  :  Σ_α y_α x^α ≤ min(x, τ)  for all x ∈ [p_min, p_max] }.
```

Then `L ≤ D ≤ U`. For any grid `ε/N = τ_0 < τ_1 < ⋯ < τ_K = p_max`,

```
max_i ⌈(L(τ_i) − ε)/τ_i⌉   ≤   m(ε)   ≤   ⌈ max{ (1−ε)/p_max,  max_i (U(τ_{i+1}) − ε)/τ_i } ⌉.
```

*Proof.* `D(τ) = ∫ min(x, τ) dμ`, where `μ = Σ_k δ_{p_k}` is a measure on `[p_min, p_max]` with
`∫ x^α dμ = M_α`. A feasible `y` for `U` gives `D(τ) ≤ ∫ Σ_α y_α x^α dμ = Σ_α y_α M_α`;
similarly for `L`. The lower bound on `m(ε)` is the identity evaluated at each `τ_i`. For the
upper bound, `D` is nondecreasing, so on `[τ_i, τ_{i+1}]` we have
`(D(τ) − ε)/τ ≤ (U(τ_{i+1}) − ε)/τ_i`. Below `τ_0`, `D(τ) ≤ Nτ ≤ ε`. Above `p_max`, `D ≡ 1`. ∎

Every input is an equilibrium computation:
- `N` is T1 with unit weights;
- `M_α` is T1 at `αβ`;
- `p_max` and `p_min` are T1 over the `(min, +)` and `(max, +)` semirings (minimum- and
  maximum-energy DPs), divided by `Z(β)`.

`U` and `L` are semi-infinite LPs with `|A|` unknowns. In the check script, each is solved on a
grid in `x`. The resulting `y` is then certified on the whole interval: a second-order remainder
bound is used on each cell, and any residual violation is paid for by the cheapest
nonnegative combination of basis functions that dominates it (a second small LP). So every
reported bound is rigorous, up to floating point. Adding orders can only help, so bounds from
nested order sets are combined.

**Theorem D2.3 (density of states).** Round every weight factor of the T1 recursion to the grid
`ΔZ`: replace `w` by `w̃ = Δ·round(w/Δ)`. Let `F_n` be the largest number of factors in one
structure's term, and `η = F_n Δ/2`, so that `|E(s) − Ẽ(s)| ≤ η` for every `s`.

(a) *Computation.* Run the recursion of Theorem T1.1 over the semiring `Z[z, z⁻¹]`, with each
factor `e^{−βw}` replaced by `z^{w̃/Δ}`. It returns `Σ_j c_j z^j`, where
`c_j = #{s : Ẽ(s) = jΔ}`. The cost is that of T1.1 times the cost of multiplying polynomials
with `B = (Ẽ_max − Ẽ_min)/Δ + 1` coefficients.

(b) *Bounds.* With `Z = Z(β)` exact, every `s` in bin `j` has
`p(s) ∈ [p⁻_j, p⁺_j] = [e^{−β(jΔ+η)}, e^{−β(jΔ−η)}]/Z`. List the states in increasing `Ẽ`. Let
`m^±(ε)` be the least `j` such that the `p^±`-weights of all states after position `j` sum to
`≤ ε`. Then

```
m(rε)  ≤  m⁻(ε)  ≤  m(ε)  ≤  m⁺(ε)  ≤  m(ε/r),        r = e^{2βη}.
```

*Proof.* (a) The recursion of T1.1 is a sum, over a unique decomposition of each structure
into faces and automaton steps, of products of weight factors. So it is an identity of
generating functions, and it holds verbatim in any commutative semiring. With monomial
weights, a structure contributes `z^{Ẽ(s)/Δ}`.

(b) Let `T(j) = Σ_{k>j} p_(k)` be the smallest possible tail with `j` states kept. Write `ℬ_j`
for the last `N − j` states in `Ẽ`-order. Since `p⁻` and `p⁺` are decreasing in `Ẽ`, `ℬ_j`
minimises both `Σ p⁻` and `Σ p⁺` over sets of size `N − j`.
- *The two middle inequalities.* The true tail of the first `j` states is `≤ Σ_{ℬ_j} p⁺`, so
  `m ≤ m⁺`. Any set of size `N − j` has `p`-mass `≥ Σ_{ℬ_j} p⁻`, so `m⁻ ≤ m`.
- *The two outer inequalities.* `Σ_{ℬ_j} p⁺ ≤ r Σ_{ℬ_j} p⁻ ≤ r T(j)`, and
  `Σ_{ℬ_j} p⁻ ≥ r⁻¹ Σ_{ℬ_j} p ≥ r⁻¹ T(j)`. ∎

The tails matter here. Bounding the *top* mass instead turns the multiplicative uncertainty
`e^{±βη}` into an additive error `≈ 2βη` on `1 − ε`, which would force `Δ ∝ ε`. Bounding
tails keeps it multiplicative: the result is a sandwich in `ε` with factor `r`, whatever `ε`
is.

*Cost.* Each factor is bounded, so `Ẽ_max − Ẽ_min = O(F_n) = O(n)`. Choosing `Δ = ln r/(βF_n)`
gives `B = O(βn²/ln r)`. The total cost is that of T1.1 times `O(B log B)` with FFT, or
`O(B²)` naive: polynomial in `n` and `1/ln r`. In the toy model, `F_n ≤ n + 1` (measured: 9–12).

For RNA, the density-of-states recursion is due to Cupal, Hofacker and Stadler (1996). What is
new here is (b): the rigorous two-sided transfer from a rounded histogram to `m(ε)`, and the
observation that it closes D2(i).

*Measured.* Two scripts produced the numbers below:
- `checks/check_d2_dos.py` runs (a) over the polynomial semiring on four words (`n = 8–14`) at
  `Δ = 0.02` and `0.005`. In all 8 cases it reproduces the enumerated histogram *exactly*, as
  integers.
- `checks/check_d2_lp.py` covers four words, `n = 14–18` and `|S| = 2,719–128,218`. Face weights
  are moved off any grid by a fixed perturbation, so the rounding in (b) is genuinely
  exercised. Every bound brackets the exact `m(ε)`.

The table shows the largest word (`n = 18`, `|S| = 76,140`) and the most concentrated one
(`n = 17`, `β = 1.5`, `|S| = 128,218`):

| word | `ε` | exact `m` | Rényi (D2.1) | LP, 4 orders | LP, 8 orders | DOS `Δ=0.02` | DOS `Δ=0.005` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `n=18` | 10⁻¹ | 70 | 6–8,487 | 17–1,198 | 30–349 | 61–81 | **67–72** |
| `n=18` | 10⁻² | 2,105 | 12–42,201 | 158–11,591 | 818–6,667 | 1,878–2,351 | **2,035–2,151** |
| `n=18` | 10⁻³ | 11,865 | 17–72,873 | 2,173–43,276 | 6,240–29,165 | 11,106–12,646 | **11,622–12,016** |
| `n=17` | 10⁻² | 69 | 8–3,824 | 20–607 | 38–330 | 60–93 | **65–73** |
| `n=17` | 10⁻³ | 384 | 10–13,694 | 33–3,570 | 141–1,951 | 333–452 | **366–393** |
| `n=17` | 10⁻⁴ | 1,635 | 10–34,689 | 210–16,115 | 448–7,325 | 1,526–1,768 | **1,599–1,655** |

At `Δ = 0.005`, `r = 1.05`–`1.09`, and the histogram has 300–1,400 bins.

So the moment LP is a large improvement on D2.1:
- its upper bound is 3–25× better;
- its lower bound is up to about 1,000× better.

But with 8 orders it still leaves a factor 2–5 on each side. The density of states brackets
`m(ε)` within a few per cent, from a few hundred to a few thousand bins.

This answers the question left open above, whether D2.1's 20–40× is an artefact of `n` or
intrinsic: it is intrinsic to one-moment bounds, not to the problem.

What is open:
- (ii) *The per-region version.* **[Rev. 2.4] Formulated exactly, and solved at
  equilibrium up to a search over a set that is computable a priori.** The details follow
  this list.
- (iii) The implementation can evaluate neither `Z(αβ)` nor a polynomial-valued `Z` today. D2.2
  needs the evaluator to scale the potential by `α` at fixed `kT`. D2.3 needs it to run over a
  polynomial semiring. The abstract model allows both by definition; the code exposes neither.

**D2(ii) (a priori cost of anchored representations).** Revision 2.4 makes the question
precise, and answers it at equilibrium. Fix an anchor set `A`. By Theorem 3, `π` restricted to
the fibre is exactly a product, `π(·|Φ_A) = ⊗_a π_a`, where `π_a` is the Gibbs law of region
`a` with energy `H(A ∪ B_a) − H(A)`. An anchored representation keeps a set `T_a ⊆ S[P_a]` in
each region, and stores

```
q  =  π(Φ_A) · ⊗_a π_a 1_{T_a},        storage Σ_a |T_a|.
```

Since `q ≤ π` pointwise, its error is exactly

```
‖π − q‖₁  =  1 − π(Φ_A) · Π_a π_a(T_a).
```

So the least storage over all anchored representations, which plays for them the role
`m(ε)` plays for flat ones, is

```
OPT(ε)  =  min_A OPT_A(ε),     OPT_A(ε) = min { Σ_a m_a  :  π(Φ_A) Π_a F_a(m_a) ≥ 1 − ε },
```

where `F_a(m)` is the mass of the `m` most probable states of region `a`. `OPT_∅ = m(ε)`. This
replaces the `Σ_a m_a(ε/k)` suggested above, which made two mistakes:
- it split `ε` evenly across regions;
- it left out the conditioning cost `1 − π(Φ_A)`.

**Proposition D2.4 (exact allocation for fixed `A`).** `log F_a` is concave in `m`. So
`OPT_A(ε)` is computed exactly by a greedy merge: start with `m_a = 1` in every region, and
repeatedly increment the region whose next state adds the most to `Σ_a log F_a`.

*Proof.* `F_a` is a partial sum of a decreasing sequence, hence concave, and the logarithm of a
positive concave function is concave. Maximising a separable concave function under a
cardinality constraint `Σ_a m_a = M` is solved by the greedy merge, for every `M`. The least
`M` whose maximum reaches `log(1 − ε) − log π(Φ_A)` is `OPT_A(ε)`. ∎

**Corollary D2.7 (fixed `A`, computably).** Three ingredients make `OPT_A` computable:
- `π(Φ_A) = e^{−βH(A)} Π_a Z_a / Z`, by Lemma 2;
- each `Z_a` is a restricted sum of Theorem T1.1, with the arcs of `A` forced and every
  position outside `P_a` forced unpaired;
- the same restricted recursion over the polynomial semiring gives region `a`'s rounded
  density of states (D2.3(a)).

Run the greedy merge of D2.4 twice:
- once with `F̂_a(m) = 1 − (p⁺`-tail after the first `m` states in `Ẽ`-order`)`;
- once with `F̌_a(m) = 1 − (`sum of the smallest `N_a − m` values of `p⁻)`.

Both are concave, and `F̂_a ≤ F_a ≤ F̌_a`, by the argument of D2.3(b). So the first run gives an
upper bound on `OPT_A(ε)`, and the second a lower bound. Both runs cost polynomial time.

**Proposition D2.5 (anchoring floor).** For every `A`,
`OPT_A(ε) ≥ min_{1≤k≤|A|+1} ⌈k · m(ε)^{1/k}⌉`, and so `OPT(ε) ≥ e · ln m(ε)` whenever
`ln m(ε) ≤ n/2 + 1`.

*Proof.* The set `A ∪ Π_a T_a` has `Π_a m_a` elements and `π`-mass `≥ 1 − ε`, so
`Π_a m_a ≥ m(ε)`. Apply AM–GM over the `k = |A| + 1` regions, and minimise `k · m^{1/k}` over
real `k`. ∎

Anchoring can therefore reduce storage at best from `m` to `O(log m)`. That extreme is reached
only by many independent regions of comparable size.

**Theorem D2.6 (where the anchors can be).** Let `ε < 1/2` and `E_ε = {e : π(e) ≥ 1 − ε}`.
(a) Every `A` with `OPT_A(ε) < ∞` satisfies `A ⊆ E_ε`.
(b) `E_ε` is itself non-crossing, i.e. a configuration.

Hence `OPT(ε) = min_{A ⊆ E_ε} OPT_A(ε)`. It is computable to any precision in time
`2^{|E_ε|} · poly(n)`, by Corollary D2.7, and `E_ε` itself comes from the pair marginals of
T1.1. In particular, **if `E_ε = ∅`, then `OPT(ε) = m(ε)`: no anchored representation beats
the flat one**, and this can be checked before any kinetic computation.

*Proof.*
- (a) Feasibility needs `π(Φ_A) ≥ 1 − ε`, and `π(Φ_A) ≤ π(e)` for every `e ∈ A`.
- (b) For `e, e′ ∈ E_ε`, `π(e ∧ e′) ≥ π(e) + π(e′) − 1 > 0`. So some configuration contains
  both, and `e, e′` are compatible. Compatibility is a pairwise condition (§1.1), so `E_ε` is a
  configuration. ∎

The feasible family is down-closed in `E_ε`, so the search can prune on `π(Φ_A) < 1 − ε`.

*Measured* (`checks/check_d2_anchor.py`):
- *Part 1: every anchor set.* On 12 small words (`n = 11–13`), with default and strong
  stacking, D2.6(a) held for all 51,930 (anchor set, `ε`) pairs. The greedy merge agreed with
  exhaustive allocation in 300 cases.
- *Part 2: larger words, searching only subsets of `E_ε`.* On 24 random words with
  `n = 14–16`, stacking `−3` or `−4`, and `β ∈ {1, 1.5}`, there were 72 cases. In all 126
  random cases of parts 1 and 2, **the optimum was `A = ∅`**.

The reason is visible in the output. Whenever `E_ε ≠ ∅`, `m(ε)` was already 1–7, because a
single structure dominates. Whenever `m(ε)` was large, `E_ε = ∅`. On instances this small,
near-certain arcs and diffuse fluctuations do not coexist. This is §7's failure mode, now
stated as a computable test.
- *Part 3: Corollary D2.7.* The fixed-`A` sandwich held in all 1,098 cases.
- *Part 4: designed two-domain words.* Strong `x–y` stems enclose weak `a–b` loops,
  `n = 21–25`, `|S|` up to 204,030. Here anchoring pays. On the 25-position word:

| `β` | `ε` | size of `E_ε` | `m(ε)` | `OPT(ε)` | floor (D2.5) |
| --- | --- | --- | --- | --- | --- |
| 0.7 | 10⁻² | 6 | 90 | **46** (one anchor) | 13 |
| 1.0 | 10⁻² | 7 | 18 | **16** (one anchor) | 8 |
| 1.0 | 10⁻³ | 7 | 59 | **30** (one anchor) | 12 |

Across all designed cases, greedy over `E_ε` (add the anchor that lowers `OPT_A` most, and
stop when none does) found the optimum every time. The optimum always used a single anchor:
it separates one domain's loop from everything else. The gain is at most 2× at these sizes.

How this fits §6: there, at 45 positions, where several domains coexist, the implementation's
state counts drop 2.6–8.7×. Gains of this kind grow with the number of independent domains (up to
`k^d` against `d·k`), not with `n` as such.

*Still open in D2(ii).*
- (α) *Searching `E_ε` in polynomial time.* **[rev. 2.7]** For the untruncated objective this is
  Theorem B2.4. For the truncated objective here it is B2's open item (iv). `E_ε` is a fixed
  forest. Choosing `A ⊆ E_ε` is a tree DP in which a node's cost depends on its set of chosen
  nearest descendants. That is
  the non-regular face weight of B2(iii), but now over a known forest of size `≤ n/2`, not
  over all of `S_n`. It is polynomial when the forest has a bounded number of leaves (helices):
each antichain meets each root-to-leaf path at most once, so there are at most
`(n + 1)^{#leaves}` of them.
- (β) *The transient version.* With `p(t)` in place of `π`, the fibre law is no longer exactly
  a product. The `factorised` term of §5.1 enters, and that is problem B1.

**D3 (is there a kinetic width?).** If regions retire, the quantity that governs whether an
instance is tractable is not `|S_N|` but the **maximum live cost over the whole schedule**,

```
W(c)  =  max_n  Σ_{a live at n} m_n^{(a)}(ε/k)
```

— a width-like functional of the word, in the spirit of pathwidth but defined by the Gibbs
measure rather than by a graph. Is `W(c)` computable, or boundable, in polynomial time? If
so it is a **tractability test that can be run before committing to a computation**: it
predicts, from `O(n³)` equilibrium work alone, whether a given instance is within reach. The
instance of §7 on which the method bought nothing would, on this account, be one of large
`W`, and the prediction is checkable against it. This is the problem that would tie §7's
failure mode to a computable number, and it is the natural capstone of the list.

**[Rev. 2.35] D3: two a-priori upper bounds on the width, both computable from
equilibrium-type data. Neither is tight in the transient.** Checked in `checks/check_b3.py`. Write
`m(p, ε)` for the smallest set carrying `1 − ε` of `p`. At a single length, the flat version of
`W(c)` is `max_t m(p_t, ε)`. The anchored version applies the same bounds region by region, because
sealed regions evolve autonomously (Corollary 3.1).

**Proposition D3.1.**
- (a) *Density ratio.* `m(p_t, ε) ≤ m(π, ε/M)` for every `t`, where `M = ‖p₀/π‖_∞`. The ratio `p/π` is
  an `L^∞` contraction, so `p_t(S^c) ≤ M π(S^c)`. Across a growth step `M` is multiplied by at most
  `max_A π_n(A)/π_{n+1}(ιA)`, a ratio of partition functions times one face's energy change. Sealed
  interior regions do not see growth, so their `M_a` does not change. `m(π, δ)` is computable to any
  precision by Theorem D2.3.
- (b) *Barrier class.* `m(p_t, ε) ≤ |{S : B₂(S) ≤ c, H(S) ≤ c}|` for the least `c = H₀ + Δ` with
  `κt|E|·|{…}|·e^{−βΔ} ≤ ε`. This uses B3.2 with `|∂L| ≤ |E||L|`. The count is a density of states over
  the classes of B3.1, computable like D2.3.

*Measured* (quench from the unfolded state, `β = 3`, `ε = 10⁻³`):

| `t` | 0.1 | 1 | 10 | 100 | 10³ | 10⁴ |
| --- | --- | --- | --- | --- | --- | --- |
| true width | 1 | 1 | 2 | 7 | 12 | 14 |
| certified barrier set (B3.2, exact flux) | 1 | 1 | 133 | 253 | 412 | 596 |
| (b), a priori | 159 | 206 | 424 | 596 | 765 | 872 |
| (a), a priori | 89 | 89 | 89 | 89 | 89 | 89 |

`W` is 14 here, and the best a-priori bound is 89, from (a). That is a factor of 6, from `O(n³)`
work and no kinetic computation, so it is usable as the tractability test D3 asks for. The
transient width, 1–7 for `t ≤ 100`, is overestimated by both bounds by one to two orders of magnitude.
At `β = 1` everything is close to the whole space (the true width reaches 1,032 of 1,422), and so are
the bounds. Bound (a) gives 1,232.

*What this settles.* `W(c)` is boundable above in polynomial time, by D3.1 (a) in the adiabatic
regime, and below at equilibrium by D2.1 and D2.5. No a-priori lower bound on the *transient* width
is available. A transient lower bound needs `p_t` itself (the Rényi sandwich of D2.1). So D3's
"tractability test before committing to a computation" exists as a one-sided test. It can certify
that an instance is cheap. It cannot certify that one is expensive, except at equilibrium.

*Still open in D3.*
- (α) *[Revision 2.37, below: an exact exit certificate on the same sets gains only 15–30%; the loss is in the barrier family.]* A tighter transient bound. The barrier certificate's looseness comes from integrating the
  flux over time and taking a union over the boundary. A Dirichlet-form version of B3.2 might
  remove both.
- (β) Running the test on the §7 instance.

**[Rev. 2.37] D3 (α): an a-posteriori certificate on the same sets helps only modestly;
the loss is in the shape of the family.** Checked in `checks/check_tighten.py`.

**Proposition D3.2.** For any `L` containing the start, `p_t(L^c) ≤ P(exit L by t)`. That
probability is computable on `L` alone, by killing the chain outside `L`; it is the leak of A1.1.
The barrier sets `{B₂ ≤ c}` are nested, so a bisection over `c` finds the least certified one. ∎

*Measured* (`ε = 10⁻³`, quench from the unfolded state):

| `t` | 0.1 | 1 | 10 | 100 | 10³ | 10⁴ |
| --- | --- | --- | --- | --- | --- | --- |
| `β = 3`: true width | 1 | 1 | 2 | 7 | 12 | 14 |
| `β = 3`: flux certificate (B3.2) | 1 | 1 | 133 | 253 | 412 | 596 |
| `β = 3`: exit certificate (D3.2) | 1 | 1 | 97 | 176 | 323 | 508 |
| `β = 1`: true width | 192 | 980 | 1,032 | 796 | 499 | 473 |
| `β = 1`: exit certificate (D3.2) | 466 | 1,096 | 1,309 | 1,355 | 1,395 | 1,412 |

The sharper certificate gains only 15–30%. The remaining factor of 30–50 at `β = 3` comes from the
family. A barrier sublevel set contains every state reachable below the level, however improbable
it is. A family ordered by probability would close the gap, but ordering by probability needs `p_t`.
So the gap between a priori and true width is real. It is the price of not knowing where the mass
is, not an artefact of the certificate. D3's one-sided answer stands.

### E. Coupling — when the potential is itself a state

Everything above assumes `w` is a fixed function of a face's combinatorial data. Drop that.
Suppose the growing object is accompanied by **occupations**: a second ground set whose
elements are intervals `[u,v] ⊆ [n]`, each carrying a type from a finite set, appearing and
disappearing with their own rates, and modifying `w` on the faces they meet. A joint state
is `(A, ξ)` with `A ∈ S_n` a configuration and `ξ` a set of pairwise-disjoint occupations,
and the potential becomes `H(A, ξ)`. Note that the growth front itself is an occupation —
the mechanism that produces positions is an interval sitting at the right end — so this is
not an optional extension, it is the model with one of its own assumptions taken seriously.

This group is the frontier. Its problems are harder than A–D, and E2 and E3 have **no clear
solution path at all**, which is the honest reason to write them down.

**E1 (the laminar generalisation — mostly a theorem, with a sharp open part).** Call a family
of intervals *laminar* if any two are nested or disjoint. The right abstraction is not
"non-crossing matching plus occupations" but a single **laminar family of intervals of two
kinds**: *arcs*, which consume their two endpoints and leave the interior free, and *blocks*,
which consume a whole interval. Lemma 1's proof used only that "contains" is a forest order
with `owner` a total function, which is exactly laminarity; Lemma 2's used only that each
face belongs to one element of that forest. (**[Note]** The short proof of Lemma 1 in §4
makes this transparent. It uses only that a newly admitted element is laminar with every
anchor. For a block, "laminar with every anchor" means "inside one region", so Lemma 1 holds
for blocks with no change at all.) So:

> Lemmas 1 and 2 and Theorem 3 generalise verbatim to a laminar family of arcs and blocks,
> provided `H` is additive over the faces of that family.

The consequence is the opposite of what one would expect, and worth stating plainly:

> **A strong coupling is not an obstruction to the method. It is a better separator.** An
> arc consumes two positions; a block consumes an interval. A block that is near-certain is
> therefore a *cheaper* anchor than any arc, splitting the problem at a lower conditioning
> cost. In this formulation the couplings are the thing the method wants.

Three things are genuinely open. (i) Face additivity across a block: if a block *modifies*
the weight of a face it overlaps rather than consuming it, additivity fails, and the question
is which modification rules preserve Lemma 2. (ii) Whether a block's dynamics can preserve
laminarity: a block created at the growth front and then persisting can come to straddle an
existing anchor, which destroys the forest order. Is there a block dynamics under which
laminarity holds almost surely; and if not, can the method condition on the laminar event
with a certificate? (iii) The non-laminar case is **exactly C3**: a coupling that contacts
two distant intervals is a crossing. So the extended model's hard case and the pseudoknot
hard case are one case, which is a reason to attack C3 first.

**E2 (the endogenous schedule).** Let `N_t` count positions and let its intensity be
`μ(A_t, ξ_t, N_t)` — the growth rate depends on what has formed. Then §1.5 is wrong as
stated. Define `p_n(t) = Law(A_t ∣ N_t = n)`. Conditioning on `N_t = n` is informative about
`A_t`, so the inclusion no longer carries the law:

```
p_{n+1}(t⁺)  ≠  (ι_n)_* p_n(t⁻)        in general
```

and the correction is a size-biasing by `μ`. Write the correct evolution equation for the
conditional law, and determine whether the certificate program survives it. This is
foundational, not a refinement: Problem P is posed in terms of `p_n`, and if `p_n` is a
conditional law then the quantity being certified is not the one §4 certifies. Two further
consequences. The joint process `(A, ξ, N)` is **irreversible by construction** — `N` only
increases — so the whole of Theorem 4 loses its hypothesis; in the present model this is hidden
because a deterministic schedule is not part of the chain at all. And `μ` depending on `A`
is a feedback loop: the configuration sets the rate at which its own state space grows. No
framework in §10 has a state space whose growth rate is a function of the state.

**E3 (what replaces T1 without reversibility).** Every certificate in this document is
ultimately a difference against a `π` that can be interrogated exactly, and `π` is
interrogable because the chain is reversible and `H` is local (T1). If the occupations'
rates do not satisfy detailed balance with respect to `H` — if any of them is driven — then
there is no Gibbs measure, `Z` is not a partition function, and **T1, Theorem 4, §5.1 and
every number this engine reports collapse together.** So:

> For an irreducible, *irreversible* chain whose generator is local with respect to a laminar
> family, does the stationary measure admit an exact representation of polynomial size?

The Markov chain tree theorem writes it as a sum over spanning arborescences — exponentially
many, with no dynamic program in general. The precedent for a positive answer is the matrix
product ansatz, which gives exact stationary measures for driven one-dimensional lattice
models as products of matrix strings. There is, as far as a first search shows, **no general
criterion for when a local irreversible chain admits one**, and finding one for laminar
configuration spaces would be the deepest result on this list. It is also the one with no
visible line of attack.

**[Rev. 2.36] E3: fibres need no reversibility; the face product survives exactly when
a relative flux is divergence-free; generic driving breaks "conditioning = restriction".** The
checks are in `checks/check_e3.py`, on the 1,422-state word.

**Theorem E3.1 (irreversibility costs nothing on a fibre).** Suppose the rates are local: a move's
rate depends only on the faces it changes. Then the reflecting generator on `Φ_A` is the Kronecker
sum of region generators, whether or not detailed balance holds. So:
- the fibre's stationary law is the product of the region stationary laws, each a linear solve of
  size `|T_a|`;
- its transient law from a product start stays a product;
- sealing (Corollary 3.1) holds unchanged.

What irreversibility removes is everything that used `π`. That means T1, the certificates measured
against `π`, Theorem 4, and the identity `π(· | Φ_A) = stationary law of the restricted chain`.

*Proof.* Theorem 3's proof uses only that a move inside region `a` changes `H` and the rate through
region `a`'s data alone (Lemmas 1–2). Detailed balance is never used. The stationary law of
`⊕_a Q_a` is `⊗_a π_a`, because `(⊗_a π_a)(⊕_a Q_a) = Σ_a (⋯ ⊗ π_a Q_a ⊗ ⋯) = 0`. ∎

**Proposition E3.2 (when the face product survives off a fibre).** A positive measure `μ` is
stationary iff the relative flux `J(S, S′) = μ(S)Q(S, S′) − μ(S′)Q(S′, S)` is divergence-free. For
`μ = π`, the face-product Gibbs law, and local rates, `div J(S)/π(S) = Σ_e j_e(S)`, where
`j_e(S) = q(S, S^e) − e^{−βΔ_e} q(S^e, S)` is a local quantity. So the face product is the exact
stationary law, a polynomial-size representation via T1, exactly when these local defects sum to
zero at every configuration.

There is a family that is irreversible but satisfies this. Add a circulation `γπ(S)` around each
square `S → S+e → S+e+f → S+f → S` formed by two additions `e, f` in one face of `S`. The added rate on
an edge `x → y` of such a square is `γπ(S)/π(x)`, which is a ratio of Boltzmann factors of local
moves, so the rates stay local.

*Proof.* Global balance is `div J = 0`. A square circulation contributes `+c` in and `+c` out at each
of its four vertices. ∎

**Proposition E3.3 (what generic driving breaks).** For an irreversible chain, conditioning the
stationary law on an event is not the stationary law of the chain restricted to that event. So the
equilibrium form of Lemma 1, that `π(· | a ∈ S)` is a product over regions, can fail even with
local rates. E3.1 still holds for the reflecting fibre, but the true stationary law given `a` is a
different object.

*Measured.* The anchor is `a = (5, 15)`, with `π(a)` = 0.93. Its fibre has 72 states, in regions of 18
and 4. Four rate families were tested.

| rate family | entropy production | TV(stationary, Gibbs) | `I(inside; outside ∣ a ∈ S)` | TV(conditioned, restricted) |
| --- | --- | --- | --- | --- |
| reversible (Metropolis) | 2·10⁻²² | 2·10⁻¹³ | 0 | 2·10⁻¹⁴ |
| circulation-driven, `γ = 0.5` (E3.2) | 10.8 | 9·10⁻¹² | 0 | 2·10⁻¹² |
| helix-end driven, `φ = 5` | 2·10⁻⁴ | 0.14 | 3.7·10⁻⁹ | 4·10⁻⁵ |
| directional ratchet, `ψ = 3` | 0.026 | 0.20 | 1.6·10⁻⁴ | 0.011 |

The last two families work as follows:
- **Helix-end driving** speeds up an addition that lands at a helix end. Because it uses an
  indicator rather than a count, it is not a potential, but it is nearly conservative.
- **The directional ratchet** speeds up growth outward from an inner partner, and removal next to
  an outer partner. Its affinity around a helix cycle is `2 log ψ`.

For every family, the reflecting fibre generator is a Kronecker sum and its stationary law is the
product of region laws, to 4·10⁻¹⁴. Strong driving with no affinity (the circulation) leaves the
Gibbs face product exact. Weak driving with an affinity (the ratchet) breaks it. The resulting
conditional dependence is small here, because the anchor is stable.

*What this settles of E3.* The question as posed asks whether a local irreversible chain on a
laminar space has a polynomial-size exact stationary law. It has three answers:
- **On fibres, yes, always** (E3.1).
- **Off fibres, yes, exactly when** the local defects `j_e` sum to zero (E3.2). That is a checkable
  criterion, and it covers a family with arbitrarily large entropy production.
- **Generic local driving with nonzero cycle affinities** gives a stationary law whose conditionals
  are not products (E3.3). For that case no exact representation is known.

The matrix product ansatz remains the precedent for the last case. Whether a tree-structured
analogue over the nesting forest exists is the remaining form of E3.

**E4 (the fast-coupling reduction — the tractable one).** Suppose the occupations equilibrate
fast relative to both folding and growth, with scale separation `ε = (occupation timescale) /
(folding timescale)`. Averaging should collapse the joint model to §1 exactly, with an
effective face weight

```
w_eff(F)  =  −β⁻¹ · log Σ_ξ exp(−β H(F, ξ))
```

— itself computable by T1 applied to the occupation space, since occupations on an interval
are a laminar family too. Prove the reduction with an error bound in `ε`, in the manner of
Kurtz-type averaging for continuous-time chains. The value is negative and therefore large:
it says exactly when E1–E3 can be ignored and the problems of groups A–D are the whole story.
This is the companion to C2, it has a clear solution path, and it should be done first in
this group precisely because it might make the rest unnecessary.

**[Rev. 2.29] Group E: E4 and E2 answered, E1 (i)–(ii) settled, E3 untouched at this revision (answered in part in revision 2.36, above).**
Everything is checked on an exact coupled toy in `checks/check_e.py`. Occupations there are blocks
of two consecutive free positions in one face. The joint energy is
`H(A, ξ) = H(A) + Σ_blocks h(face of the block)`, where `h` depends on the face type (exterior,
hairpin, interior, multiloop) and on contact with the face's closing pair. Fold moves are refused
on occupied positions. Occupation moves add or remove a block, Metropolis in the joint energy.

**Proposition E1.1 (exclusion is laminarity).** A block is an interval of consumed positions. An
arc crosses an interval only by having an endpoint strictly inside it. So a block is laminar with
every arc of `A` iff it shares no position with any of them. Any dynamics with hard-core
exclusion between block positions and arc endpoints therefore keeps the family laminar at all
times, with nothing to condition on. This answers E1 (ii): the feared straddle is excluded by
exactly the rule that makes positions consumable.

Under exclusion each block lies in one face, owned by the innermost arc containing it. So E1 (i)
has a clean answer: Lemma 2 holds for any energy `Σ_F w(F, blocks in F)`, including contact
terms with the face's own closing pair and branches. It fails exactly when a block's energy
depends on a face it does not lie in. That is a contact between non-adjacent faces, which is a
crossing, and E1 (iii) = C3.

*Measured.* On a 14-position word with 6,904 joint states, exclusion never produced a crossing.
On the fibre over one arc and one block (regions of 66 and 3 joint states, 198 in all), the fibre
is the product and the joint generator is the Kronecker sum of the region generators, to 10⁻¹³.

**Theorem E4.1 (fast occupations average out, with an a posteriori certificate).** Let the
occupations move at rate `1/ε`, reversibly with respect to the conditional Gibbs law `π(ξ | A)`,
and the folding at rate 1. Put
`Q_eff(A, B) = Σ_ξ π(ξ | A) Q_fold((A, ξ), (B, ξ))`. Then:
- (i) `Q_eff` is reversible with respect to the marginal `π(A) ∝ e^{−βH_eff(A)}`. Here
  `H_eff = Σ_F w_eff(F)` with `w_eff(F) = w(F) − β⁻¹ log Σ_{ξ_F} e^{−β h(F, ξ_F)}`, a per-face occupation sum
  that is face-additive because blocks lie in single faces. The rates of `Q_eff` depend only on the
  faces a move changes, so Lemmas 1–2, Theorem 3 and all of §4 apply to the reduced model. Note
  that `Q_eff` is not Metropolis in `H_eff`. Theorem 3 never needed that, only locality and
  reversibility.
- (ii) Start the joint chain with `ξ` in conditional equilibrium. Then for all `t`

```
‖ marginal of P_t^ε  −  p_t^eff ‖₁  ≤  ε [ ‖ψ(t)‖₁ + ‖ψ(0)‖₁ + ∫₀ᵗ ‖ψ̇‖₁ + ∫₀ᵗ ‖ψ L_fold‖₁ ],
```

  where `ψ(s) = p_s^eff Ψ`. Here `Ψ` solves `ψ(B, ·) L_occ^{(B)} = R(B, ·)` fibre by fibre, for the
  residual `R = (p^eff Q_eff) ⊗ π(· | ·) − (p^eff ⊗ π(· | ·)) L_fold`.

*Proof.* (i) Detailed balance of `Q_fold` with respect to the joint Gibbs law, summed over `ξ`.
(ii) Let `P̃ = p^eff ⊗ π(· | ·)`. It is annihilated by `L_occ`, so the error `e = P − P̃` solves
`ė = eL_ε − R`. Each `R(B, ·)` has zero mass because `Q_eff` is defined as the `ξ`-average. So
`R = ψL_occ = εψ(L_ε − L_fold)`. Integrate by parts in Duhamel's formula and use that `e^{tL_ε}` is an
`L¹` contraction. ∎

The certificate needs only the reduced solution and occupation solves on single fibres. It is
`O(ε(1 + t))`. Making it uniform in `t` would need the joint mixing rate, and is not attempted.

*Measured (E4).*
- **Reduced model.** `Q_eff` is reversible with respect to the marginal, and the marginal equals
  `exp(−βΣ_F w_eff(F))` from per-face sums, both to 10⁻¹³.
- **Averaging error.** Starting unfolded, for `ε` = 0.1, 0.03, 0.01 and 0.003 and `t` = 2–20, the
  error is 2.5·10⁻⁶ to 5.6·10⁻⁴. Error divided by `ε` is constant in `ε` (0.001–0.007), so the
  error is linear in `ε`. The certificate holds everywhere and is 10–45 times the true error.

**Theorem E2.1 (the endogenous schedule).** Let position `n + 1` arrive at rate `μ(A, n)`. Write
`P(n, ·)` for the unnormalised joint law, `m_n` for its mass, and `p_n = P(n, ·)/m_n`.
- (i) The `P(n, ·)` solve a linear system that is block lower-triangular in `n`:
  `Ṗ(n, ·) = P(n, ·)(Q_n − diag μ_n) + ι_*(μ_{n−1}P(n−1, ·))`. Each diagonal block is a Feynman–Kac
  killed generator and is self-adjoint in `L²(π_n)`. The irreversibility that defeats Theorem 4
  lives entirely in the below-diagonal source term.
- (ii) The conditional law obeys the size-biased equation

```
ṗ_n = p_n Q_n − p_n(μ_n − ⟨μ_n⟩_{p_n}) + (m_{n−1}/m_n)[ ι_*(μ_{n−1}p_{n−1}) − ⟨μ_{n−1}⟩_{p_{n−1}} p_n ],
```

  which is nonlinear in `p`. So the right object to certify is the unnormalised `P(n, ·)`. It
  carries every `L¹` contraction and leak argument (A1.1's second bound, Lemma 5, F1.1), because
  the joint generator on `⊔_n S_n` is an honest Markov generator.
- (iii) On a fibre, `Q_n − diag μ_n` is a Kronecker sum iff `μ` is region-additive (F3.1). In
  particular this holds when `μ` sees only the exterior region, which is where the growth front
  is. Then Corollary 3.1, sealing, survives the feedback unchanged.

*Measured (E2).*
- **Size-biased equation.** For lengths 11–15 with `μ = 0.5(1 + 3·[last position paired])`, the
  equation matches finite differences of the exact joint solution to 1.2·10⁻¹², and every diagonal
  block is self-adjoint in `L²(π_n)`.
- **Size of the bias.** The law entering length 14 differs from `p_13` by 0.072 in total variation.
- **Factorisation.** On the 1,232-state fibre, an exterior-only `μ` keeps the Kronecker sum. A `μ`
  that couples two regions is not region-additive; its best additive fit misses by 0.75.

*E3* is untouched here (see revision 2.36 under E3). E2 removes its main motivation for the transient problem: the driven part of
the model (growth) is triangular, and each level keeps a self-adjoint diagonal block. E3 remains
open for occupations whose own rates violate detailed balance.

*Still open in Group E.*
- (α) A time-uniform E4 certificate.
- (β) E4 for occupations that are not confined to one face, which is C3 again.
- (γ) E3. *[Answered in part in revision 2.36, above.]*

### F. The deliverable — what the output is, and what can be done with it

Groups A–E are all about *computing* `p_n(t)` cheaply and certifying it. None of them asks
what `p_n(t)` is **for**. That is a whole axis the list was missing, and it is where the
claim "a dense representation rather than a pile of samples" is actually won or lost.

**F1 (does error accumulate across the schedule? — measured, and the news is good).** The
reported certificate is `slack + Σ_a ε_eq(T_a)` with the truncation term recomputed fresh at
the current length: nothing carries forward the fact that the law *arrived* already carrying
error from earlier truncations. (The per-step integration error is likewise stored on the
solver and never added to anything.) A stochastic semigroup is an `L¹` contraction, so
earlier errors cannot grow and `Σ_n ε_n` is a valid bound — but at `ε = 10⁻³` over a few
hundred steps that bound is `≈ 0.5`, i.e. vacuous. If it were tight, every cost figure in
§6 and D2 would be low by an order of magnitude.

It is not tight. Measured on a 39-position word, 58 integration steps, each tolerance run
against a tighter reference:

| per-step tolerance | states | certificate | `L¹` vs reference | `L¹ / ε` | `L¹ / (Nε)` |
| ------------------ | ------ | ----------- | ----------------- | -------- | ----------- |
| 10⁻²               | 100    | 4.2 × 10⁻³  | 2.84 × 10⁻²       | **2.84** | 0.049       |
| 10⁻³               | 684    | 4.9 × 10⁻⁴  | 2.58 × 10⁻³       | **2.58** | 0.045       |
| 10⁻⁴               | 2,085  | 1.6 × 10⁻⁴  | 2.65 × 10⁻⁴       | **2.65** | 0.046       |

`L¹/ε` is flat at about `2.7` over three decades, against `N = 58`. So the schedule **damps**
earlier errors rather than accumulating them, and the current reporting is right up to a
small constant. (A fourth run at `10⁻⁵` is omitted as uninformative: it and the reference
both stall at a certificate of `1.6 × 10⁻⁴`, so the reference is not in fact tighter than the
run it would be judging.)

The problem is therefore to *prove* it, and to find where it fails. Define the damping

```
d(n, m)  =  ‖ propagator from length n to length m, restricted to
             signed measures of total mass zero ‖₁
```

so the true bound is `Σ_n ε_n · d(n, N)`. Bound `d` computably. And note the mechanism:
damping *is* mixing, so the measurement above was taken on an instance that mixes — two
clean hairpins. The prediction this makes is sharp and falsifiable: **on a metastable
instance the constant should degrade toward `N`**, because an error deposited inside a trap
is not forgotten. Which is to say the error model is expected to be worst exactly where the
method is already weakest (§7). Testing that is cheap and has not been done.

**[Rev. 2] Proposition F1.1 (rigorous accumulation).** Let `E_k` be the certified error
committed on window `k` (Corollary A1.3 and Theorem A2.1, plus pruning and time-integration
error), with windows spanning several lengths. Then
`‖p_N(t) − p̂_N(t)‖₁ ≤ Σ_k E_k`.

*Proof.* Each window's true propagator is a composition of the semigroups `e^{hQ_n}`, which
are `L¹` contractions, and the pushforwards `(ι_n)_*`, which are `L¹` isometries because
`ι_n` is injective. Telescope over windows. ∎

The bound with damping, `Σ_k E_k · d(k, N)`, is what the measurement suggests is tight. Since
`d(k,N) ≤ 1` always, the sum above is valid now. Computing `d` is the open part, and it is a
global mixing quantity, so the same `λ_T`-for-explicit-`T` device as in C2.1(b) is the
natural route. Because `d(k, N)` acts on mass-zero differences, one needs a mass-zero
analogue of A1.1, which the proof of A1.1 essentially already contains (the `ρ̃` term).

**F2 (query complexity — what can actually be read out).** A representation that is cheap to
*maintain* and expensive to *interrogate* is not an ensemble, it is a compressed state. From
the `⊗`-representation:

| query                                     | cost                                   |
| ----------------------------------------- | -------------------------------------- |
| any single marginal                       | `O(Σ_a \|T_a\|)` (one region)            |
| probability of one named configuration    | `O(k)`, one factor each                |
| expectation of a face-additive functional | `O(Σ_a \|T_a\|)` (each face lies in one region) |
| the `k` most probable configurations      | maximisation over a product            |
| basin occupancies                         | the descent map does **not** factorise |

The last two are the trouble. Top-`k` is easy for a rank-one product and is the hard
direction of tensor optimisation for a signed rank-`ρ` one (A5, B1). Basins are worse: the
steepest-descent map is defined by the global move graph, so a partition into basins
respects the region decomposition not at all — meaning the one output that actually gets
rendered has to be computed by expanding the product. **Characterise the functionals of
`p_n` computable in time polynomial in `Σ_a |T_a|` rather than `∏_a |T_a|`.** Until that
class is known, the representation's advantage is real for marginals and unproven for
everything else.

**[Rev. 2.28] F2 answered for product and fixed-rank laws: four classes, with one
correction to the table above.** The setting is a fibre law `p = ⊗_a p_a` (rank one) or a
nonnegative mixture `Σ_{r ≤ ρ} w_r ⊗_a p_a^r`, with region sizes `|T_a|`. The checks are in
`checks/check_f2.py`, on the three-region fibre of F3 (11 × 16 × 7 = 1,232 states, laws taken at
`t = 5` after a quench). Each region-level answer there is compared with the same quantity read off
the expanded fibre law.

**Proposition F2.1 (separable functionals are linear-cost).** The following cost
`O(Σ_a |T_a|)` per rank-one term:
- expectations of face-additive functionals;
- marginals;
- the probability of a named configuration or of a product event `∏_a D_a`;
- moment generating functions `E[e^{λF}]` of a face-additive `F`.

*Proof.* By Lemma 2, a face-additive `F` is `Σ_a F_a + const` on the fibre. Expectations are linear,
and `e^{λF}` is a product over regions. ∎

**Proposition F2.2 (the law of a face-additive functional).** The law of `F = Σ_a F_a` is the
convolution of the region laws of `F_a`. For integer-valued `F` it is computable in time polynomial
in `Σ_a |T_a|` and the range of `F`. Without that restriction, computing `P(F ≤ h)` exactly is
`#P`-hard even at rank one.

*Proof.* Take regions with two configurations each (one possible arc), uniform laws, and
`F = Σ_e w_e 1{e ∈ S}`, which is face-additive. Then `P(F ≤ h) · 2^k` counts the solutions of a
knapsack instance. Counting knapsack solutions does have an FPTAS (Štefankovič, Vempala & Vigoda
2012), so relative approximation remains polynomial. ∎

So "the energy is below a threshold", which F3 placed in tier 3 as a *path* predicate, is a cheap
*marginal* query: pseudo-polynomial and approximable.

**Proposition F2.3 (modes and the `k` most probable configurations).**
- (i) *Rank one.* The mode is the tuple of region modes. The `k` most probable configurations come
  from a frontier heap over the region laws sorted once, in `O(Σ_a |T_a| log |T_a| + k(log k + #regions))`
  (Lawler's `k`-best scheme on a product).
- (ii) *Nonnegative rank `ρ`, fixed.* `log p_r(x) = Σ_a log p_a^r(x_a)`, so the vector `(log p_r(x))_r` ranges
  over a Minkowski sum of region point clouds in `ℝ^ρ`. The mode maximises the convex function
  `Σ_r w_r e^{v_r}` over that set, so it is an extreme point. Extreme points of a Minkowski sum are sums
  of extreme points, so pruning to the hull after each region is exact, and the number of extreme
  points is polynomial for fixed `ρ` (Gritzmann & Sturmfels 1993).
- (iii) *Rank unbounded.* Computing the mode is NP-hard. Take binary regions, one per vertex of a
  digraph, and one mixture component per arc `u → v`, concentrated on `x_u = 1, x_v = 0` (up to `ε`) and
  uniform elsewhere. Then `p(x)` is affine in the number of arcs cut by `x`, and the mode is a maximum
  directed cut.

So the table's "hard direction of tensor optimisation" holds only once the rank grows. For any
fixed nonnegative rank the mode is polynomial. Signed ranks (A5, B1) are not covered.

**Proposition F2.4 (basins factorise while the anchors hold).**
- (i) Steepest descent with the anchors held ends at the tuple of the region descents, with ties
  broken by arc. So each basin is a product of region basins, and basin occupancy is a product of
  region basin masses.
- (ii) If every anchor deletion raises `H` everywhere on the fibre, unrestricted steepest descent
  never deletes an anchor, so it coincides with (i). That condition is checkable in
  `O(Σ_{a ∈ A} |T_a||T_{parent(a)}|)`, because a deletion's `ΔH` involves only the anchor's own face and
  its parent face.

*Proof.* (i) `ΔH` of a move is region-local (Lemma 2). So the globally steepest move is, in its own
region, that region's steepest move. Each region therefore follows its own descent path, and only
the interleaving is global. (ii) Under the condition, an anchor deletion is never a descent move. ∎

This corrects the table's "the descent map does **not** factorise". It fails to factorise only
when descent would remove an anchor, that is, when the anchor set was not a stable choice.

*Measured.*
- **F2.1.** `E[H]` and `E[e^{−0.7H}]` from the regions match the fibre law to 10⁻¹⁰.
- **F2.2.** For an arc-weighted count with integer weights 1–5 on 19 arcs, the convolution (25
  values) matches the fibre law to 10⁻¹².
- **F2.3.**
  - The 25 most probable configurations from the heap match the sorted fibre law.
  - In 5 random mixtures each of rank 2 and rank 3, the hull method finds the exact mode, keeping
    16–67 extreme points against 1,232 configurations.
  - On three random 9-vertex digraphs, the mode of the reduction is a maximum dicut.
- **F2.4.**
  - With anchors held, all 1,232 descents end at the tuple of region descents (6 basins).
  - With single-arc anchors (bare hairpin closures), unrestricted descent deletes an anchor from
    every start. The least anchor-deletion `ΔH` on the fibre is −4.5.
  - With stacked two-arc anchors, it deletes an anchor from no start. The least `ΔH` is +3.0, so
    condition (ii) holds.

*What remains open in F2.*
- (α) Modes and top-`k` for *signed* low-rank laws, which is what B1/A5 produce.
- (β) Top-`k` for fixed nonnegative rank `ρ ≥ 2` (the mode is settled, the `k`-th is not).
- (γ) Basins under a descent that may leave the fibre, when (ii) fails.
- (δ) The same classification off a single fibre, for a law that mixes over anchor sets.

**[Rev. 2.31] F2 (α) and (β): top-`k` at fixed rank is polynomial; signed rank makes
the mode NP-hard.** Both are checked in `checks/check_f2b.py`.

**Proposition F2.5 (top-`k` at fixed nonnegative rank).** The `k` most probable configurations of a
nonnegative rank-`ρ` law on a fibre with `R` regions take at most `1 + (k − 1)R` constrained-mode
computations. Each one is the Minkowski-sum hull computation of F2.3 (ii) on restricted region
supports, so the whole computation is polynomial for fixed `ρ`.

*Proof.* Use Lawler–Murty partitioning. After the `j`-th best configuration `x` is removed from a
subproblem, split the subproblem into `R` children. Child `a` fixes regions `b < a` to `x_b`, removes
`x_a` from region `a`'s support, and leaves the rest as they were. Every child is again a product of
region supports, so F2.3 (ii) computes its mode. ∎

**Proposition F2.6 (signed rank 3: the mode is NP-hard in the strong sense).** The reduction is from
exact cover by 3-sets. Assign distinct primes `P_e` to the `3q` elements, and set `r_a = ∏_{e ∈ a} P_e`
for each triple `a`. Take one binary region per triple. Put `u(x) = ∏_a r_a^{x_a}`,
`R = ∏_e P_e` and `U = ∏_a r_a`. The law

```
p(x)  ∝  U² + 2R·u(x) − u(x)²
```

is a signed combination of three products:
- a uniform component, with weight `U² 2^m`;
- `u/∏(1 + r_a)`, a product of the laws `(1, r_a)/(1 + r_a)`, with positive weight;
- `u²/∏(1 + r_a²)`, a product of the laws `(1, r_a²)/(1 + r_a²)`, with negative weight.

All the numbers have polynomially many bits. `p ≥ 0` because `u ≤ U`. The value `U² + R²` is attained
iff `u(x) = R`. By unique factorisation that holds iff the chosen triples cover every element
exactly once. ∎

So the dichotomy of F2.3 is sharp in the sign as well as in the rank. Nonnegative fixed rank is
polynomial (the objective is convex in log coordinates, so the mode is an extreme point). Signed
rank 3 is not, because the objective has an interior peak. The laws of A5 and B1 have signed
low rank, so for them the mode is a genuinely hard query. What the method returns for them is the
exact law, from which marginals (F2.1) and threshold probabilities (F2.2) remain cheap.

*Measured.*
- **F2.5.** At rank 2 and rank 3, in 3 random mixtures each on the 1,232-state fibre, the top 25
  match the sorted fibre law. That took 39–44 constrained-mode calls, against the bound of 73.
- **F2.6.** 12 exact-cover instances were run in exact rational arithmetic, with ground sets of 9
  and 12 elements and 9–11 triples; 8 have an exact cover and 4 do not. Every law is nonnegative,
  and `max p = U² + R²` exactly when an exact cover exists.

*Still open in F2.*
- (γ) Basins when descent may leave the fibre.
- (δ) Off-fibre laws.
- (α′) Signed rank 2. The objective `e^{v₁} − w e^{v₂}` is monotone in each coordinate, so the mode lies
  on a Pareto frontier of the Minkowski sum. That frontier can be exponentially large, but no
  hardness proof is known.

**F3 (path functionals — the structural concession).** This one is not a gap in the method,
it is a limit of the formulation, and stating it plainly is more useful than working around
it. A trajectory sampler returns path-space quantities for free: first-passage times,
occupation times, the probability of ever visiting a set, the joint law of two event times.
A master-equation solver returns time-marginals and nothing else, and `{p_n(t) : all t}` does
**not** determine the path measure.

> On marginals the dense representation strictly dominates sampling — exact numbers with
> bounds instead of confidence intervals, and it sees mass on configurations no trajectory
> ever visited. On path functionals it currently returns **nothing**, where sampling returns
> everything. So "it replaces sampling" is false as stated. It replaces sampling *for
> marginals*.

Some path functionals reduce to marginals of an augmented chain — first passage to a set by
making it absorbing, occupation time by adjoining a clock. Both enlarge the state space, and
the question is which augmentations preserve Lemmas 1–2 and Theorem 3. A set defined by a
*face-local* predicate should survive; one defined globally should not. **Characterise the
path functionals computable within this framework, with certificates.** This is the problem
that would make the headline claim true rather than nearly true.

**[Rev. 2.26] F3 answered: the path functionals that factorise are exactly the
face-local ones. Two further routes reach part of the rest.** Every statement is on a fibre `Φ_A`
under the reflecting restriction of Theorem 3, the setting in which the `⊗`-representation is
exact. The checks are in `checks/check_f3.py`, on a 23-position word whose fibre has three
regions of 11, 16 and 7 configurations (1,232 states). Each fibre-level object there is built
afresh from the configurations of `Φ_A`, never from the regions, and then compared with the
region assembly.

First, a correction to the framing. Given the generator, `{p_n(t)}` from every initial law
does determine the path measure. So the gap is computational, not informational: the question is
which path functionals keep the cost at `Σ_a |S_n[P_a]|` rather than `∏_a |S_n[P_a]|`. The
answer below has three tiers.

*Tier 1: face-local functionals factorise exactly.* Call a function `V` on configurations
*face-additive* if `V(S) = Σ_{x ∈ S ∪ {⊥}} v(F_x(S))`. Call a jump weight `f(S, S′)` *face-local* if
it depends only on the faces that the move changes. Examples:
- `V`: energy, arc count, the indicator that a named arc is present.
- `f`: the formation of a named arc, the creation of a stack, an uphill step, since `ΔH` is
  region-local by Lemma 2.

**Theorem F3.1 (Feynman–Kac on a fibre).** Let `Q^{V,f}(x, y) = Q(x, y)e^{f(x,y)}` for `x ≠ y`, and
`Q^{V,f}(x, x) = Q(x, x) − V(x)`. Then on `Φ_A`

```
Q^{V,f}|_{Φ_A}  =  ⊕_a Q_a^{V,f}  −  V(A)·I,
E_{p₀}[ e^{−∫₀ᵗ V(X_s) ds} e^{Σ_{jumps ≤ t} f} ]  =  e^{−tV(A)} ∏_a E_{p₀,a}[ e^{−∫₀ᵗ V_a} e^{Σ f_a} ]
```

for product initial laws `p₀ = ⊗_a p₀,a`. Here `V_a(B) = V(A ∪ B) − V(A)` and `f_a` is `f` read on
region `a`.

*Proof.* By Lemma 2 applied to `V` in place of `H` (its proof uses only face-additivity),
`V(S) = Σ_a V_a(B_a) + V(A)`. Every move changes one region (Lemma 1), and by hypothesis its weight
depends only on that region's faces. So the off-diagonal part is the Kronecker sum, and the
diagonal is `Σ_a (Q_a(B_a, B_a) − V_a(B_a)) − V(A)`. Feynman–Kac then gives the expectation as
`p₀ e^{tQ^{V,f}} 1`, and Kronecker sums exponentiate to tensor products. ∎

Killing is the limit `V → ∞·1_D`, so the tier closes under it.

**Corollary F3.2 (first passage to an "∃ a bad face" set).** Let `D = {S : some face of S satisfies ψ}`.
Then `Dᶜ ∩ Φ_A = ∏_a D_aᶜ`, and `P(τ_D > t) = ∏_a P_a(τ_{D_a} > t)`. The same holds jointly at several
times, `P(τ_{D₁} > s, τ_{D₂} > t) = ∏_a(…)`, so joint laws of event times factorise. So does the
time by which *every* region has visited its target at least once, `P(max_a τ_{D_a} ≤ t) = ∏_a P(τ_{D_a} ≤ t)`.

This is Neuts' closure of phase-type laws under minima (Kronecker sum of the sub-generators),
read on a fibre. What is specific here is that face-locality is the condition that makes the
target set a union over regions.

**Proposition F3.3 (competing risks).** For two such sets `A`, `B` whose region pieces are
disjoint, write `s_a(t)` for region `a`'s survival in `(A_a ∪ B_a)ᶜ`. Write `φ_a(t)` for the rate at
which region `a` enters `B_a` before `A_a`. Then

```
P(τ_B < τ_A)  =  ∫₀^∞  Σ_a φ_a(t) ∏_{b≠a} s_b(t)  dt
```

This is a one-dimensional integral of products, with cost linear in the number of regions.
Committors, "which intermediate first" and splitting probabilities between local sets are of
this form.

*Proof.* `τ_A = min_a τ_{A_a}` and `τ_B = min_a τ_{B_a}`, the regions are independent on `Φ_A`, and
two regions never move at the same instant. ∎

*Measured (tier 1).*
- **Theorem F3.1** for four `(V, f)`:
  - energy plus arc count plus a named-arc indicator;
  - formations of arcs in a set;
  - uphill moves together with `V = 0.1H`;
  - stacks created.

  The generators agree to 3–6·10⁻¹⁶ relative. The Feynman–Kac expectations at `t = 0.1–100`, which
  span 3·10⁻⁵¹ to 5·10³, agree to 1–3·10⁻¹⁴.
- **Corollary F3.2** for three sets (a multiloop exists; either of two named arcs is present; an
  interior loop or multiloop exists). The survival probabilities, which go down to 4·10⁻¹⁴⁷,
  agree with the product of three region survivals to 10⁻¹³.
- **Proposition F3.3.** The committor from a 275-state linear solve is 0.7954001126. The integral
  over region problems of sizes 5, 11 and 5 gives 0.7954001027 on a log grid, and an exact sum
  over region eigenpairs reproduces the solve to all digits.

*Tier 2: conjunctive targets, by renewal.* A target that requires *every* region to be in its
set *at the same time*, `D = ∏_a D_a`, is not an "∃" set. It includes "reach this named
configuration", for example the native structure. Killing it destroys the product (F3.5 below),
but first passage to it is still reachable.

**Theorem F3.4 (first passage by renewal on `D`).** Let `G(t)` be the row vector of
`P(τ_D ≤ t, X_{τ_D} = x)` for `x ∈ D`. Let `q(t) = p₀e^{tQ}|_D` and `R(u) = e^{uQ}|_{D×D}`. Then

```
G(t)  =  q(t)  −  ∫₀ᵗ G(s) R′(t − s) ds,          P(τ_D ≤ t) = G(t)·1,
q(t)  =  ⊗_a q_a(t),     R(u)  =  ⊗_a R_a(u)|_{D_a×D_a},     R′ = Σ_a R_1 ⊗ … ⊗ R_a′ ⊗ … ⊗ R_k.
```

This is a second-kind Volterra equation on a space of size `|D| = ∏_a |D_a|`, which is never
`|Φ_A|`. Its data are `Σ_a |D_a|` region solves.

*Proof.* Strong Markov at `τ_D` gives `q(t) = ∫_{[0,t]} dG(s) R(t − s)`, which is Siegert's
first-passage formula. Integrate by parts, using `R(0) = I`. ∎

For one named configuration, `|D| = 1`. Its first-passage law then follows from two
time-marginal solves (from `p₀` and from that configuration) and a scalar Volterra equation. So
the marginals already contain it.

*Measured (tier 2).*
- **One named configuration** (the fibre's minimum). The renewal solution (trapezoid with
  Richardson extrapolation, `h = 0.02` and `0.01`, `t ≤ 40`) matches the killed 1,231-state chain
  to 4·10⁻¹¹.
- **A product of the three lowest configurations per region** (`|D| = 27`). The match is to
  1.5·10⁻⁵, and the error is quadrature drift at long times.

*Tier 3: what does not reduce.*

**Proposition F3.5 (conjunctive killing is not a product).** Let `D = D₁ × D₂` with each `D_a` a
proper nonempty subset, irreducible region chains, and `p₀` positive. Then for every `t > 0` the
killed law `p_t(x₁, x₂) = P(X_t = (x₁, x₂), τ_D > t)` has Schmidt rank at least 2.

*Proof.* `p_t` vanishes on `D₁ × D₂`. If `p_t = u ⊗ v`, then `u|_{D₁} = 0` or `v|_{D₂} = 0`. Take the
first. Then `P(X_t ∈ D₁ × D₂ᶜ, τ_D > t) = 0`. But region 1 can enter `D₁` while region 2 stays in
`D₂ᶜ`, so this probability is positive. The second case is symmetric. ∎

*Measured on a 28 × 16 fibre.*
- **An "∃" target** keeps the killed law at rank one (`s₂/s₁ ≤ 4·10⁻¹⁶`) at every time.
- **The conjunctive target** has `s₂/s₁` = 0.3–0.5. Its numerical rank is 3–5 at 10⁻⁶ and grows from
  5 to 10 at 10⁻¹⁰ between `t = 0.1` and `t = 100`.

So the `⊗`-representation cannot hold a conjunctively killed law. Renewal avoids holding it, at
a cost that grows with `|D|`.

Predicates that are neither "∃ a face" nor a small product include:
- the basin of a configuration under steepest descent;
- "the energy is below a threshold";
- "the path passes through a named sequence of structures".

Their killed laws have no product form, and their targets are not small products. For these,
the framework offers nothing cheaper than a dense or sampled computation on the target or its
complement.

*Certificates.*
- **Lemma 5** applies verbatim to killed laws, which are sub-probability vectors. For tilted
  laws whose mass can exceed 1, it becomes `‖⊗p_a − ⊗q_a‖₁ ≤ Σ_a ε_a ∏_{b≠a} max(‖p_b‖₁, ‖q_b‖₁)`.
- **The leak bound of Theorem A1.1,** `2∫J`, holds for `e^{t(Q−V)}` with `V ≥ 0` and `f ≤ 0`. Its
  proof uses only formula (ii) and the fact that the propagator is an `L¹` contraction, and both
  survive killing.
- **The renewal solution** has no certificate here. It is checked by step-halving only. A
  certified error bound for the second-kind Volterra equation, without a Gronwall factor
  `e^{t·sup‖R′‖}`, is open.

**What this does to the headline claim.** It now reads: the dense representation replaces
sampling for time-marginals; for every face-local path functional (occupation times and counting
statistics of local events, first passage to "∃ a local feature" sets, joint laws of such event
times, competing risks between them); and for first passage to any named configuration. It
does not replace sampling for path functionals defined by global predicates (basins, energy
thresholds, prescribed pathways), nor for conjunctive targets with large `|D|`.

*Still open in F3.*
- (α) A certified renewal solver.
- (β) Whether the rank of a conjunctively killed law stays bounded in time. Measured, it reaches 10
  at 10⁻¹⁰ on 28 × 16; if it stays bounded, a low-rank killed flow would cover tier 3.
- (γ) The same three tiers off a single fibre, where the law is a mixture over anchor sets.

**[Rev. 2.32] F3 (α), partly: rigorous two-sided bounds for a conjunctive target,
with no renewal solve.** Checked in `checks/check_f3b.py`, on the same 1,232-state fibre and the
same two targets as Theorem F3.4.

**Proposition F3.6 (entry-count bounds).** Let `D = ∏_a D_a`, and let
`M_t = 1{X₀ ∈ D} + #(jumps into D in (0, t])`. Then `{τ_D ≤ t} = {M_t ≥ 1}`, so

```
max( max_{s≤t} P(X_s ∈ D),  E[M_t]² / E[M_t²] )   ≤   P(τ_D ≤ t)
                                                   ≤   min( 1,  E[M_t],  inf_u E[M_{t+u}] / min_{d∈D} E_d[M_u] ).
```

Every term is an integral over one or two times of a sum of products of region quantities, so each
time point costs `O(Σ_a |T_a|)`. A jump into `D` moves a single region, so:
- **First moment.** `E[N_t] = ∫₀ᵗ Σ_a ∏_{b≠a} m_b(s) φ_a(s) ds`, where `m_b(s) = P(X^b_s ∈ D_b)` and
  `φ_a` is region `a`'s rate of entering `D_a`.
- **Second moment.** `E[M_t²]` adds twice the expected number of ordered pairs of entries. The pair
  density is `j_s e^{uQ} f`. Here `j_s`, the law of entering flux on `D`, and `f`, the rate of
  entering `D`, are sums over regions of Kronecker products, and `e^{uQ} = ⊗_b e^{uQ_b}`.
- **Renewal upper bound.** After the first entry at time `τ ≤ t`, at least `u` more time remains, and
  the count from the entry state is at least `min_d E_d[M_u]`. That minimum is bounded below by
  products of per-region minima, which keeps it cheap.

*Proof.* The lower bound is the Paley–Zygmund inequality for `M_t`, plus the trivial bound
`P(X_s ∈ D)`. The upper bounds are Markov's inequality and the strong Markov property at `τ`. ∎

*Measured.* All the bounds hold. `E[M_t]` assembled from the regions matches a fibre-level
computation to 10⁻⁵, and the quadrature drift is about 10⁻⁶.

| `t` | 0.1 | 0.3 | 1 | 3 | 10 | 20 |
| --- | --- | --- | --- | --- | --- | --- |
| one configuration: lower | 0.02133 | 0.03124 | 0.0656 | 0.145 | 0.273 | 0.348 |
| one configuration: exact | 0.02136 | 0.03143 | 0.0678 | 0.162 | 0.345 | 0.457 |
| one configuration: upper | 0.02138 | 0.03163 | 0.0703 | 0.189 | 0.528 | 0.697 |
| 27 configurations: lower | 0.1915 | 0.2650 | 0.443 | 0.645 | 0.764 | 0.799 |
| 27 configurations: exact | 0.1924 | 0.2730 | 0.504 | 0.836 | 0.997 | 1.000 |
| 27 configurations: upper | 0.1934 | 0.2818 | 0.597 | 1 | 1 | 1 |

So the bounds certify `P(τ_D ≤ t)` to a few per cent while the expected entry count is at most
about 0.3. At longer times the Paley–Zygmund lower bound stays informative. The upper bound fails
once recrossings dominate. For a single target configuration the renewal bound holds it to 0.53
against 0.35 at `t = 10`. For the 27-element target it does not.

*Still open in F3.*
- (α′) *[Answered by F3.7, revision 2.37, below.]* A rigorous upper bound at long times, that is, a lower bound on survival, for a recrossing
  conjunctive target. The renewal solver of F3.4 still gives the value, but it is checked only by
  step halving.
- (β) The rank of the killed law in time. Unchanged.
- (γ) Off-fibre. Unchanged.

**[Rev. 2.37] F3 (α′) answered: a product upper bound that holds at all times.**
Checked in `checks/check_tighten.py`.

**Proposition F3.7.** On a fibre the regions evolve independently, and reaching `D = ∏_a D_a`
requires every region to have reached its own `D_a`. Hence

```
P(τ_D ≤ t)  ≤  ∏_a P(τ^{(a)}_{D_a} ≤ t),
```

and each factor is a first-passage law of a single region, at cost `|T_a|`. ∎

Together with the Paley–Zygmund lower bound of F3.6, this brackets first passage to a conjunctive
target at every time, using region-level computations only. The renewal solver of F3.4 is no
longer needed for a certificate.

| `t` | 0.1 | 1 | 3 | 10 | 20 | 40 |
| --- | --- | --- | --- | --- | --- | --- |
| one configuration: exact | 0.0214 | 0.0678 | 0.162 | 0.345 | 0.457 | 0.593 |
| one configuration: F3.7 bound | 0.0214 | 0.0700 | 0.174 | 0.382 | 0.508 | 0.662 |
| 27 configurations: exact | 0.192 | 0.504 | 0.836 | 0.997 | 1.000 | 1.000 |
| 27 configurations: F3.7 bound | 0.193 | 0.537 | 0.878 | 0.998 | 1.000 | 1.000 |

The bound is within 12% of the exact value at every time tested. For one target configuration at
`t = 20` the bracket is now [0.348, 0.508] around 0.457, where F3.6 alone gave [0.348, 0.697].

**F4 (identifiability — the mathematical form of "how would we know").** Every certificate
here bounds `‖p̂ − p‖₁` where `p` solves the model's own equation. Nothing asks whether `p`
is determined by anything observable. Let `O` be a linear observation operator — a coarse,
noisy, low-dimensional readout. Characterise the fibre `O⁻¹(Op)`: what is *not* determined.
Dually, choose `O` from an admissible family to minimise that fibre's diameter. Without
this, the extra detail that distinguishes a dense representation from a coarse one is
unfalsifiable: the disagreement in §6 was settled only because an exact *equilibrium* referee
happened to exist, and for the transient law no referee exists at all.

**F5 (the object actually wanted).** If the schedule is endogenous (E2), the deliverable is
not `p_N(t)` for one realisation of the growth process but an average over it — `E[p_{N_t}]`,
or the law of the configuration at the moment production stops, which is a stopped-process
law and a different object again. Write their evolution equations and determine whether the
certificate program applies to them. The quantity of interest is a property of the ensemble
of *produced objects*, not of one schedule, and no equation in §1 is about that object.

**[Rev. 2.33] F4 answered for linear readouts with a known generator. F5 answered
for the law at completion.** The checks are in `checks/check_f4.py` and `checks/check_f5.py`.

*F4.* Take the setting in which the question is sharp. The generator `Q` is known, the initial law
is not, and the readout `y(t) = O p(t)` is exact for every `t ∈ [0, T]`. The part of `p(0)` that is
determined, and with it the part of every `p(t)`, is the observable subspace of the pair `(Qᵀ, O)`.
That is the smallest `Qᵀ`-invariant subspace meeting the rows of `O`. In the coordinates
`u = π^{−1/2} p` it is a Krylov space of the symmetric `S = π^{1/2} Q π^{−1/2}`. Its dimension is
`Σ_c rank(V_cᵀ π^{1/2} Oᵀ)`, summed over the eigenspaces `V_c` of `S`. Everything outside it is the
fibre `O⁻¹(Op)` of the problem statement, and is not determined.

**Theorem F4.1 (the `k`-region filtration).** On a fibre `Φ_A`, `Q = ⊕_a Q_a` acts on
`f_a ⊗ f_b ⊗ 1` as a derivation. So the span of functions depending on at most `k` regions is
`Q`-invariant, for every `k`. A readout spanned by such functions determines at most the `k`-region
marginals of `p(t)`, at every `t`. Correlations among more than `k` regions are invisible to it
forever. In particular:
- **Additive readouts cannot test Theorem 3.** A region-additive readout (arc indicators, the
  energy, any face-additive observable) can never test the product claim. Two initial laws with
  the same region marginals give the same readout at all times.
- **The observed dimension is computable.** If `o_a` is the dimension observed within region `a`,
  a readout of products of pairs of regions observes `1 + Σ_a o_a + Σ_{a<b} o_a o_b` dimensions,
  provided that sums of region eigenvalues are distinct.

*Proof.* `Q(f ⊗ g) = (Q_a f) ⊗ g + f ⊗ (Q_b g)`, so the `k`-region span is invariant and contains the
readout's Krylov space. The count follows because the eigenvectors of a Kronecker sum are tensor
products of region eigenvectors, with eigenvalues the sums of region eigenvalues. ∎

**Corollary F4.2 (readout design separates by region).** For centred readouts that each depend on
one region, such as arc indicators, the observability Gramian `∫₀ᵀ e^{tS} BBᵀ e^{tS} dt` is the direct
sum of the per-region Gramians. Choosing readouts to condition it is therefore a separate problem
for each region. A readout that spans regions, such as the energy, couples the blocks.

So the "dual" half of F4 (choose `O` to minimise the fibre) has a clean form on a fibre. The fibre
of any readout of at most `k` regions contains every law with the same `k`-region marginals.
Shrinking it below that requires readouts of more than `k` regions, which is a statement about
experiments, not computation.

*Measured (F4).*
- **The fibre (1,232 states).** The 19 arc indicators plus the energy observe 31 dimensions, of a
  single-region subspace of 32. The per-region observed dimensions are `o = (9, 15, 6)`, against
  `(10, 15, 6)`. Adding the 118 products of pairs of arc indicators from different regions gives 310,
  exactly `1 + Σ o_a + Σ o_a o_b`, against a two-region subspace of 332.
- **Additive readouts are blind to correlations.** A product initial law and a correlated one with
  the same region marginals give readouts that agree to 7·10⁻¹⁷ at all times. Their total variation
  distance is 0.038, then 0.025 and 0.012, at `t` = 0, 0.5 and 2.
- **Gramian (F4.2).** For centred arc indicators, the Gramian's 30 nonzero eigenvalues equal the union
  of the per-region spectra to 8·10⁻¹⁶. Its condition number is 10⁸.
- **Off a fibre.** On the full state space the obstruction is no longer structural but numerical:
  - with exact data, per-position pairing (the shape of a chemical-probing readout) and arc
    indicators both observe almost everything (27 of 32, 262 of 296, and 1,301 of 1,422 states);
  - only 17–19, 40–57 and 45–71 directions respectively have Gramian eigenvalues above 10⁻⁸ of the
    largest. That threshold corresponds to readout noise of about 10⁻⁴ of the signal.

  So the number of directions a noisy readout determines grows far more slowly than `|S|`.
- **One equilibrium snapshot.** The 38 arc marginals at equilibrium (1,422 states) leave the
  probability of the minimum-free-energy structure anywhere in [0.452, 0.629] (true value 0.546),
  and `E[H]` anywhere in [−3.91, −3.28] (true value −3.84). These ranges come from two linear
  programs each.

*Still open in F4.*
- (α) An unknown generator, that is, joint identification of parameters and law.
- (β) Optimal readout design under noise beyond a single fibre.

*F5.* Revision 2.29 (E2.1) already gives the fixed-time ensemble law. `E[ι_* p_{N_t}] = Σ_n ι_* P(n, ·)(t)`
is a linear image of the joint law. That law solves a Markov master equation on `⊔_n S_n`, so every
transient certificate applies to it as it stands. The new object is the law at the moment of
production.

**Theorem F5.1 (the law at completion).** Let position `n + 1` arrive at rate `μ(A, n) > 0` on levels
`n < L`. Then the law `ν` of the configuration at the time `σ` the chain reaches length `L` is

```
b_{n₀} = p₀,     x_n = b_n (−K_n)⁻¹,     b_{n+1} = ι_*(μ_n · x_n),     ν = b_L,         K_n = Q_n − diag μ_n.
```

- (i) Each level map `b_n ↦ b_{n+1}` is a Markov kernel, because `(−K_n)⁻¹ diag μ_n` is nonnegative with
  unit row sums. So it is an `L¹` contraction on signed vectors.
- (ii) Suppose each level is solved inexactly, with residual `r_n = b̂_n + x̂_n K_n` and
  `b̂_{n+1} = ι_*(μ_n · x̂_n)`. Then `‖ν̂ − ν‖₁ ≤ Σ_n ‖r_n‖₁`.
- (iii) `E[σ] = Σ_n x_n · 1`. The law released after a further maturation time `τ` is `ν e^{τQ_L}`.

*Proof.* (i) `(−K_n)1 = μ_n`, and `(−K_n)⁻¹ = ∫₀^∞ e^{tK_n} dt` is nonnegative. (ii) Write
`e_n = b̂_n − b_n`. Then `x̂_n = (b̂_n − r_n)(−K_n)⁻¹`, so `e_{n+1} = T_n(e_n − r_n)`, and (i) gives
`‖e_{n+1}‖₁ ≤ ‖e_n‖₁ + ‖r_n‖₁`. (iii) `x_n(A)` is the expected time spent at `(n, A)`. ∎

Each `−K_n` is self-adjoint in `L²(1/π_n)` with spectrum at least `min μ_n` (E2.1 (i)), so the level
solves are well-conditioned symmetric problems. On a fibre with exterior-only growth,
`(−K_n)⁻¹ = ∫ ⊗_a e^{tK_{n,a}} dt` is a one-dimensional integral of products, as for the committor
in F3. So the law at completion is a continuous mixture of product laws, not a product.

*Measured (F5).* Two growth rates on lengths 11–15 (296 configurations at length 15): one depending
on the configuration, `μ = 0.5(1 + 3·[last position paired])`, and a constant `μ = 0.5`.
- **The solve.** The level-by-level solve matches the joint chain run to time 200 to 2·10⁻¹⁵. Every
  level map is a Markov kernel.
- **The certificate.** With inexact solves (Jacobi, 5, 20 and 80 sweeps), the certificate bounds the
  error and is essentially tight. The error is 0.15, then 1.3·10⁻⁴ and 1.4·10⁻¹⁶, against
  certificates of 0.15, 1.3·10⁻⁴ and 1.3·10⁻¹⁵.
- **The objects differ.**
  - The law at completion differs from the Gibbs law at length 15 by 0.73–0.74 in total variation.
  - After a maturation time of 5 it still differs by 0.54.
  - From the §1.5 deterministic schedule with the same mean completion time (`E[σ]` = 7.45 and 8.00),
    it differs by only 0.035–0.043. So the single-schedule object of §1 is a close proxy here, and
    Theorem F5.1 says by how much.

*Still open in F5.* Stopping rules that depend on the configuration (release when a target fold
forms). By F3 those are tier 1 or tier 3 path functionals, depending on whether the target is
face-local.

### G. Is the formulation forced?

Groups A–F take §§1–5 as given and ask what is open *within* it. This group asks whether
§§1–5 is the right structure at all. It is the group the document most conspicuously
lacked, because every choice in §1.6's table is a choice and none of them was argued for.

**G1 (which tree decomposition?).** Corollary 1.1 decomposes the state space along the
**nesting forest**. That is one tree decomposition of the constraint structure; it is not the
only one, and the alternative is concrete.

A non-crossing matching is a balanced-parenthesis word over `{(, ), ·}`. Unbounded, that
language is context-free, which is exactly why T1's dynamic program runs over *intervals* and
costs `O(n³)`. **Bounded**, it is regular: for nesting depth at most `D` the word is
recognised by an automaton whose state is the stack, so the Gibbs measure is a Markov measure
on an augmented alphabet and admits an **exact matrix-product representation over positions**,
with bond dimension bounded a priori by the automaton's state count. Two decompositions of
one object:

**[Corrected]** Two caveats change this comparison materially.
1. *Depth is not small here.* Every base pair of a helix is nested inside the previous one, so
   a single 10-pair helix already has depth 10, and realistic structures at `n = 200` have
   depths of tens. The stack automaton's state count is at least `|Σ|^D`, which is
   astronomically large at such depths.
2. *The bond dimension is bounded only for finite-state `w`.* Hairpin and interior weights
   that depend on loop length need a counter, so the state count grows with `n` at every
   level. Across a cut, the exact Schmidt rank is governed by which open positions (not just
   which letters) are pending, and that can be exponential in the number of arcs crossing the
   cut.

The decomposition natural to a context-free structure is a **tree tensor network over the
nesting forest** (the tensor-network form of the inside–outside algorithm), not a matrix
product state over positions. §4's construction is the adaptive, conditional version of
exactly that tree. So G1's real comparison is "adaptive anchored tree" against "fixed tree
tensor network with bounded bond dimension". The open question survives in that form: does a
fixed tree tensor network along a *reference* nesting forest keep bounded rank under the
dynamics?

|     | decomposition                          | cost structure         | bond/width bound            |
| --- | -------------------------------------- | ---------------------- | --------------------------- |
| §4  | nesting forest, refined adaptively     | `Σ_a \|S[P_a]\|`      | measured only               |
| G1  | path order over positions, depth `≤ D` | transfer matrix in `n` | a priori, a function of `D` |

The second has an *a priori* width bound where the first has only a measured one; the first
adapts to the instance where the second is fixed. Nobody has compared them on this problem.
Open: which dominates where; whether an instance-adaptive choice between them (or a hybrid —
positions inside regions) beats both; and, the real question, whether the position-order bond
dimension stays bounded **under the dynamics**, as it provably is at equilibrium. That last is
B1 asked of a different decomposition, and a positive answer would replace the whole adaptive
machinery of §5.1 with a fixed representation and an a priori cost.

**[Rev. 2.8] G1, partly answered.** Revision 2.8 makes the comparison concrete and
measures it under the dynamics.

*Setting.* A configuration is its dot-bracket word over `{(, ), ·}`, so any tensor network over
positions has local dimension 3. A *cut* splits the positions into two parts. The bond
dimension a network needs across a cut, for `L¹` accuracy `ε`, is the `ε`-rank of `p` reshaped as
a matrix: one part's sub-word against the other's.
- A matrix product state over positions uses the prefix cuts `[0, k)`.
- A tree tensor network over the nesting forest of a reference structure `R` uses the interval
  cuts `[i, j]`, one for each arc `(i, j) ∈ R`.

For a tree whose leaves are the positions, the least exact bond dimensions are exactly these cut
ranks (the hierarchical-rank theorem of Hackbusch). With truncation, A5.3 certifies the
error.

**Proposition G1.1 (equilibrium block structure).** Fix a prefix cut. Let `h` be the number of
arcs crossing it, which is the number of unmatched `(` in the prefix. The matrix of `π` is
block-diagonal in `h`, and the block for `h` has rank at most `r^{h+1} ρ_R^h`. Here `r` is the
largest separation rank, between its two sides, of the Boltzmann factor of a face that straddles
the cut, and `ρ_R` is the rank of the letter-compatibility matrix. The same holds for interval
cuts, with `h` counting the arcs that cross either end. For the affine toy weights, `r ≤ 4`.

*Proof.*
- *Block-diagonality.* A prefix with `h` unmatched opens combines only with a suffix with `h`
  unmatched closes, and the stack forces which open pairs with which close.
- *The weight factorises.* A face that does not straddle the cut is determined by one side. The
  `h + 1` straddling faces (from the exterior inwards) each have a Boltzmann factor that depends
  on (left counts, right counts) with separation rank `≤ r`. Each crossing arc contributes a
  compatibility factor of rank `≤ ρ_R`.
- *Rank.* A product of separable sums has rank at most the product of the term counts.
- *The constant for the toy weights.* A straddling face's type depends only on whether either
  side has children or free positions. That gives four separable terms: stack, the affine
  interior part, the affine multiloop part, and an indicator correction. ∎

So exact bond dimensions are bounded a priori, but exponentially in the crossing number. This is
caveat 1 made precise, since a helix crossing the cut contributes its whole length to `h`. The
bound is very loose: measured block ranks peak at `h = 2–3` at no more than 20, then fall to 1,
whereas `4^{h+1}·4^h` grows without limit.

**Proposition G1.2 (an anchor's cut is B1's matrix).** Let `a` be an arc and `F = Φ_{a}` its
fibre. Across the interval cut of `a`, for any law `p`,

```
ρ_{k+j}(p)  ≤  ρ_k(X)  +  ρ_j(p|_{F^c}),        so    ε-rank(p)  ≤  (ε − p(F^c))-rank(X)    if p(F^c) < ε,
```

where `X` is the fibre matrix of B1.

*Proof.* On `F` the two sub-words are exactly the two region configurations, with `a`'s own
brackets fixed at the ends of the interval, so `p|_F` reshapes to `X`. Ranks are subadditive,
and dropping `p|_{F^c}` costs `p(F^c)` in `L¹`. ∎

So at near-certain anchors the tree network's bond dimension is B1's rank `1 + k` (Conjecture
B1.6), up to the broken mass. This is the precise sense in which §4 is "the adaptive,
conditional version" of the tree network.

**Proposition G1.3 (a bound for any law).** `ε-rank ≤ min(m_L(ε), m_R(ε))`, where `m_L(ε)` and
`m_R(ε)` are the top-mass counts (D2) of the two sides' marginal laws.

*Proof.* Keep only the `m_L(ε)` heaviest rows. ∎

*Measured* (`checks/check_g1.py`). Five words: three B1 words and two with three helices on
separate stem alphabets, `|S|` up to 4,713. The reference `R` is the most probable structure.
Two initial laws were used: unfolded (the empty structure) and a quench (the Gibbs law at
`β₀ = 0.3`). Times ran from 0 to `10⁶`. The `ε`-rank reported is the smaller of two valid
upper bounds, SVD truncation (true `L¹` error) and G1.3. The table gives the maximum bond over
cuts, at `ε = 10⁻³`, as `t = 0 / sup over t / equilibrium`, with the full matrix size in
brackets:

| word | initial law | MPS over positions | tree over `R` |
| --- | --- | --- | --- |
| `xxbaaaayyababba` | unfolded | 1 / 21 / 16 (49) | 1 / 19 / 13 (49) |
| `xxbaaaayyababba` | quench | 20 / 24 / 16 | 15 / 22 / 13 |
| `xxbbbaabbyyababba` | unfolded | 1 / 45 / 24 (128) | 1 / 81 / 35 (165) |
| `xxbbbaabbyyababba` | quench | 39 / 57 / 24 | 75 / 94 / 35 |
| `xxbbbaaaaaayyababba` | unfolded | 1 / 57 / 20 (260) | 1 / 50 / 9 (227) |
| `xxbbbaaaaaayyababba` | quench | 41 / 61 / 20 | 35 / 54 / 9 |
| `xxabyyccbaddeeabff` | unfolded | 1 / 10 / 7 (44) | 1 / 9 / 7 (25) |
| `xxabyyccbaddeeabff` | quench | 14 / 22 / 7 | 16 / 25 / 7 |
| `xxabayyccbabddeeabaff` | unfolded | 1 / 20 / 11 (61) | 1 / 29 / 17 (105) |
| `xxabayyccbabddeeabaff` | quench | 23 / 35 / 11 | 35 / 54 / 17 |

Four findings:
- **Neither decomposition dominates.** The tree wins on two words and loses on two, with one
  near-tie. It loses where `R` is a single helix with a long, fluctuating outside. That outside
  is two disconnected pieces coupled by arcs that enclose the helix, and the interval cut pays
  for that coupling.
- **The equilibrium ranks predicted the transient winner.** In 9 of the 10 (word, `ε`) pairs
  (`ε ∈ {10⁻², 10⁻³}`), the decomposition with the smaller equilibrium bond also had the smaller
  transient peak; the tenth was an equilibrium tie. Equilibrium cut ranks need no dynamics: the
  blocks of G1.1 are restricted partition functions. So this is an a priori selection rule. It
  is a measured regularity, not a theorem.
- **The bond dimension stays bounded under the dynamics, but not near its equilibrium value.**
  The transient peak is 1.2–6× the equilibrium bond. It comes at `t ≈ 0.3–1` after a quench and
  at `t ≈ 3–300` from the unfolded state.
- **Compression in the transient is modest at these sizes.** At `ε = 10⁻³` the peak is 25–60% of
  the full matrix dimension. None of these `R` is near-certain (`π(R) = 0.29–0.55`), so the
  G1.2 regime, where the bond would be B1's `1 + k`, is not reached here.

*Still open in G1.*
- (α) A theorem behind the equilibrium-predicts-transient rule. B1.1 gives it at both ends of
  time; the middle is open, as in B1.
- (β) A hybrid that uses position order inside each region of an anchored product. G1.2 says the
  tree is the right choice exactly where anchors are near-certain, and the measurements say
  position order wins where they are not.
- (γ) Larger `n`, beyond exact enumeration. That needs the networks themselves, not dense
  matrices.

**[Rev. 2.14] G1, the selection rule.** Revision 2.14 does two things:
- it rules out the natural explanation of "equilibrium predicts the transient";
- it proves, and checks to within a factor of 2, the one window in which the bond dimension can be
  certified a priori.

**Proposition G1.4 (Hadamard factorisation; a negative result).** For any cut, the cut matrix of
`p(t)` is `Π ∘ F_t`. Here `Π` is the cut matrix of `π`, `F_t` that of `f_t = p(t)/π`, and `∘` is the
entrywise product; entries off the support of `π` are free. So for any `G` of rank `k`,
`‖p(t) − Π ∘ G‖₁ = ‖f_t − G‖_{L¹(π)}`, and

```
bond_ε(p_t)  ≤  rank(Π) · k_ε(t),        k_ε(t) = least rank of a G with ‖f_t − G‖_{L¹(π)} ≤ ε,
```

with `k_ε(t) = 1` once `√χ²(p_0‖π) e^{−λt} ≤ ε`.

*Proof.* The rank of an entrywise product is at most the product of the ranks. ∎

If the density `f_t` were of low rank, this would explain the regularity: the transient bond would
be the equilibrium bond times a dynamic factor that does not depend on the cut. It is not. The fitted
`k_ε(t)` peaks at 12–26, about the size of the bond itself. So the bound, `192–550`, is 10–25× the
true bond. Dividing by `π` does not remove the transient rank. The density is as entangled as the
law.

**Corollary G1.5 (the rank-one window of any cut).** Take a cut whose enclosing face is affine. This
covers every prefix cut, and the interval cut of an outermost arc of `R`. Let `W` be the states with
no arc across the cut, and `Φ_C` the flux from `W` into the rest. Then, from any product start in `W`
(for example the unfolded state),

```
bond_ε(p_t)  =  1      for as long as      2∫_0^t Φ_C(p^{W}(s)) ds  ≤  ε.
```

*Proof.* This is Theorem B1.7(i) and (iii) with `I` the cut. The proof of B1.7 uses only that the
enclosing face is affine, never that an anchor exists. ∎

*Measured* (`checks/check_g1s.py`, `ε = 10⁻³`, unfolded start, every prefix cut of three words). The
certified rank-one time is never later than the true time at which the bond first exceeds 1, and it is
within a factor of 2.0 to 2.5 of it (median). The range is 2.0–2.2, 2.0–2.0 and 2.2–10. The factor 10
is at the two cuts between the helices of `xxabyyccbaddeeabff`, where crossing arcs form and then
dissolve before the rank is visible. The windows end at `t ≈ 2·10⁻³–5·10⁻²` for the B1 words and at
`0.2–0.9` for the three-helix word.

*The selection rule, as it now stands.*
- *Early times.* Choose the cuts with the smallest crossing flux `Φ_C`. The bond is certifiably 1
  there, by G1.5, and the certificate is tight to a factor of 2.
- *Late times.* The equilibrium cut ranks of G1.1 decide, by B1.1's third term.
- *The middle window.* Still heuristic: the equilibrium winner was right in 9 of 10 pairs. G1.4
  shows that any proof must work with the rank of `p_t` itself, not of `p_t/π`.

*Still open in G1 after revision 2.14.* Items (α)–(γ) as before. (α) is narrowed by G1.4.

**G2 (discrete or continuous?).** `S_n` is a finite set and `Q_n` is stiff over eleven orders
of magnitude and metastable. Is there a continuous relaxation — a polytope of occupancies
carrying a gradient flow or a Fokker–Planck equation — that is **neither**, and whose
solution provably tracks `p_n(t)` rather than merely resembling it? The requirement is the
hard part: a relaxation with no theorem relating it to `p_n(t)` is a different model, not an
approximation of this one. Two sub-questions worth separating: does the *equilibrium*
relaxation have a provable relation (likely, by convex duality against `Z`), and does the
*dynamic* one (unclear, and the interesting case).

**[Rev. 2.15] G2, answered for equilibrium, partly for the transient.**
- The equilibrium relaxation is **exact**. It is a concave program on a polynomial-size polytope
  whose maximum is `log Z`.
- In the transient, the natural continuous flow on the same polytope tracks `p_n(t)` to 3–7% in
  `L¹`. That is close to the best any law in the family can do. It is certified tightly only at the
  two ends of time.

*Setting.* Every `S ∈ S_n` has a unique derivation in an unambiguous McCaskill-type grammar, whose
nonterminals are indexed by spans:

| nonterminal | what it covers |
| --- | --- |
| `E(j)` | exterior prefix |
| `P(i, j)` | closed pair |
| `M(a, b)` | one or more multiloop branches |
| `M1(k, b)` | one branch plus trailing unpaired positions |

The rules are:
- exterior unpaired and exterior branch;
- hairpin `(i, j)`, interior or stack `(i, j; k, l)`, and multiloop closing `(i, j; u)`;
- `M → U·M1` and `M → M·M1`;
- `M1 → P·U`.

There are `O(n⁴)` rules, or `O(n³)` with interior loops capped. Let `μ(ρ)` be the expected number of
times rule `ρ` is used. Then `μ` ranges over the **hyperflow polytope** `𝒫_n`: nonnegativity plus
flow conservation at every nonterminal (Martin, Rardin and Campbell 1990). `𝒫_n` is the convex hull
of the derivations' rule-count vectors. Let `E_G` be the set of laws that are *Markov on
derivations*: each nonterminal occurrence expands by a rule drawn from a conditional law that
depends only on that nonterminal. `E_G` is an exponential family in the rule counts, and its mean
parameters fill the relative interior of `𝒫_n`.

**Proposition G2.1 (exact convex form of equilibrium).** `H` is a sum of rule energies `h(ρ)`. So
every Gibbs law, at any `β` and with any face weights, lies in `E_G`, and

```
log Z  =  max_{μ ∈ 𝒫_n}  [ −β⟨h, μ⟩ + S(μ) ],        S(μ)  =  −Σ_ρ μ(ρ) log( μ(ρ) / μ(lhs ρ) ),
```

with the McCaskill rule occupancies as the unique maximiser. `S` is concave, being a sum of
perspectives of `−x log x`.

*Proof.*
- *Energy.* Each face's energy goes to the one rule that creates it. Multiloop: `a` goes to the
  closing rule and `b` to each `M1`. Exterior branch: `c` per branch rule.
- *The law of a flow.* Let `q_μ` be the Markov law with conditionals `μ(ρ)/μ(lhs ρ)`. By
  conservation its occupancies are `μ`, by induction from the root `E(n−1)`, whose occupancy is 1.
  By the chain rule along the derivation, `H(q_μ) = S(μ)`.
- *Conclusion.* So the objective equals `E_{q_μ}[−βH] + H(q_μ) = log Z − KL(q_μ ‖ π) ≤ log Z`,
  with equality exactly when `q_μ = π`. ∎

This answers G2's equilibrium sub-question in the affirmative, and more strongly than asked. The
continuous formulation is not merely related to `Z`; it *is* `Z`, on a polytope with polynomially
many variables.

**Lemma G2.2 (distance to the family).** For any law `p`, the closest member of `E_G` in the sense
of `KL(p ‖ ·)` is `q*_p`, the Markov law built from `p`'s own rule frequencies. Moreover
`KL(p ‖ q*_p) = S(μ_p) − H(p)`.

*Proof.* `E_G` is an exponential family, so the minimiser matches the mean parameters. The identity
is the chain rule again. ∎

**Theorem G2.3 (relative-entropy certificate for any approximating curve).** Let `q_t > 0` be any
differentiable curve of laws, and define its residual `r` by `∂_t q = qQ + q·r`, so that
`E_q[r] = 0`. Then

```
d/dt KL(p_t ‖ q_t)  =  −D_t − E_{p_t − q_t}[r_t],        D_t = Σ_{y≠x} q(y)Q(y,x) h(y) ψ(h(x)/h(y)) ≥ 0,
```

where `h = p/q` and `ψ(u) = u − 1 − log u`. Hence

```
√KL(p_t ‖ q_t)  ≤  √KL(p_0 ‖ q_0)  +  (1/(2√2)) ∫_0^t osc(r_s) ds,        ‖p_t − q_t‖₁ ≤ √(2 KL).
```

*Proof.* Differentiate, and use that rows of `Q` sum to zero. This gives the dissipation `D ≥ 0`
and the residual term. Then `|E_{p−q}[r]| ≤ ‖p − q‖₁ · osc(r)/2`, because `E_q r = 0` lets `r` be
shifted to its mid-range. Pinsker's inequality and integration of `d√KL/dt` finish it. ∎

This is Yau's relative-entropy method (1991), in its plainest form. It needs no reversibility,
and it certifies any curve whatever.

*The dynamic relaxation.* Take `q_t ∈ E_G` and choose `θ̇` to minimise `E_q[r²]`. This is the
Fisher–Rao projection of the master equation onto `E_G`, and for an exponential family it is the
same as moment closure:

```
μ̇  =  E_{q_μ}[Q φ]        on 𝒫_n,        φ = rule counts.
```

It is an ODE on the polytope with `O(n⁴)` coordinates, and `π` is a fixed point. Like other
moment closures it is a Galerkin method on a statistical manifold (Bronstein and Koeppl 2018;
Armstrong and Brigo 2016). New here are the grammar family, which makes the equilibrium exact, and
the certificate G2.3 / G2.4.

**Corollary G2.4.**
`‖p_t − q_t‖₁ ≤ min{ √2 · (G2.3 bound),  ‖q_t − π‖₁ + √χ²(p_0‖π) · e^{−λt} }`. The first term
covers early times, and the second covers late times given a gap certificate (D1.5).
`‖q_t − π‖₁` is between two members of `E_G`.

*Measured* (`checks/check_g2.py`).
- *Setup.* Three cases: `xxbaaaayyab` (32 states, 48 rules), and `xxbaaaayyababba` at `β = 1` and
  `β = 2` (296 states, 134 rules). Each starts from a quench, the Gibbs law at `β₀ = 0.3` or 0.5,
  which lies in `E_G`. Times run from 0 to `10⁶`, with 272 points.
- *G2.1.* Exact to `10⁻⁹`. Two hundred other points of `𝒫_n`, the occupancies of random laws, all
  fall below `log Z`, by 1.7–10.

| | `xxbaaaayyab`, `β = 1` | `xxbaaaayyababba`, `β = 1` | `xxbaaaayyababba`, `β = 2` |
| --- | --- | --- | --- |
| sup over `t` of `‖p − π‖₁` | 1.27 | 1.32 | 1.45 |
| family error, sup over `t` of `‖p − q*_p‖₁` (G2.2) | 0.029 | 0.068 | 0.068 |
| peak family `KL` | 1.2·10⁻³ | 4.2·10⁻³ | 4.8·10⁻³ |
| closure error, sup over `t` of `‖p − q‖₁` | 0.037 | 0.069 | 0.069 |
| G2.4 certificate at `t = 0.01 / 0.1` | 5.0·10⁻³ / 0.051 | 0.015 / 0.14 | 0.018 / 0.17 |
| true closure error at `t = 0.01 / 0.1` | 1.4·10⁻³ / 0.012 | 2.7·10⁻³ / 0.023 | 1.8·10⁻³ / 0.016 |
| sup over `t` of the G2.4 certificate | 3.8 | 6.6 | 373 |

Four findings:
- **`E_G` is not invariant under the dynamics.** From a start inside the family, the law leaves it
  within `t ≈ 10⁻²`. The excursion peaks at `t ≈ 1–10`, and it returns only as `p → π`. This is
  B1's middle window in another form: the derivation-Markov property fails in the same way that
  rank one does.
- **The moment-closure flow is near-optimal at the peak, but it lags afterwards.** At the peak,
  its supremum error is 1.0–1.3× the family's own distance from `p_t`. After the peak, its error
  decays much more slowly than the family's, because the closure lags the true moments. For example,
  at `β = 2` and `t = 9·10⁴` the closure error is `2.2·10⁻²` against `2·10⁻⁴` for the family. It
  reaches `π` in the two `β = 1` cases; at `β = 2` it is still `10⁻⁴` away at `t = 10⁶`.
- **The certificate is tight only at the ends.** At early times it is 3.5–6× the true error. At late
  times the gap term takes over. In between, `osc(r)` stays at order 1–40, and the integral is
  vacuous. The dropped dissipation `D_t` is what a sharper certificate would have to credit.
- **No member of `E_G` reaches 10⁻³.** By G2.2 the family's least `KL` is exact and computable. It
  reaches `4.8·10⁻³` here, with `L¹` counterparts of 3–7%. So a continuous relaxation on `𝒫_n`
  cannot meet the problem's 10⁻³ target in the middle window, however it is evolved. A larger
  family is needed for that, for example one with one extra rank per crossing event, in the sense
  of B1.

*Still open in G2.*
- (α) A dynamic programme for the closure field `E_{q_μ}[Qφ]`, and for `osc(r)`, in polynomial
  time. Each term involves one face and one move, so an inside–outside pass with one marked move
  is the natural candidate. Here they were computed by enumeration.
- (β) A certificate that credits the dissipation `D_t`.
- (γ) An enlarged family (`E_G` times low-rank corrections) whose distance from `p_t` falls below
  10⁻³ in the middle window.

**[Rev. 2.18] G2(γ), enlarged families.** Two ways of enlarging `E_G` were tested:
- *Mixtures* of `r` members of `E_G`, whose components move with time. *[Corrected in revision
  2.19: some of the mixture fits below were not a fair test, because the mixture had at least as
  many parameters as the state space has dimensions. On fair tests, fitted mixtures improve on
  `E_G` 3–8×, but they do not reach 10⁻³ at `r ≤ 6`. See revision 2.19.]*
- *Fixed linear spans*, evolved by Galerkin projection. These do not get close, even though their
  error is certified.

So a fixed span cannot do it, and the components have to move. Revision 2.19 measures how far
moving components get.

**Proposition G2.5 (mixture fitting is closed-form per step).** Minimise `KL(p ‖ Σ_i α_i q_i)` over
mixtures with `q_i ∈ E_G`, using EM. Each M-step is the M-projection of Lemma G2.2 applied to the
weighted law `p·γ_i/α_i`, and each E-step is a ratio of grammar weights. So every EM step costs `r`
inside–outside passes, once `p`'s rule statistics are available.

*Proof.* This is standard EM for a mixture of exponential families, with G2.2 supplying the
closed-form M-step. ∎

**Proposition G2.6 (certified Galerkin on a span of grammar laws).** Let `b_1, …, b_r ∈ E_G`, with
`π` among them. Set `p_r(t) = Σ α_i(t) b_i`, and define `α` by `G α̇ = A α`, where

```
G_ij = ⟨b_i, b_j⟩_{1/π},        A_ij = ⟨b_j Q, b_i⟩_{1/π}.
```

`A` is symmetric and negative semidefinite. Then the following hold:
- mass is conserved;
- `p_r(t) → π`;
- with residual `res = p_r Q − ṗ_r`, the error is bounded by
  `‖p_t − p_r(t)‖₁ ≤ ‖p_t − p_r(t)‖_{L²(1/π)} ≤ e^{−λt}‖e_0‖ + ∫_0^t e^{−λ(t−s)} ‖res_s‖_{L²(1/π)} ds`.
  The bound also holds with `λ = 0`, which needs no gap.

*Proof.* `Q` is self-adjoint and nonpositive in `L²(1/π)` (reversibility), so the Galerkin system
is a symmetric negative semidefinite pencil. Testing against `π ∈ span` conserves mass. The error
solves `ė = eQ + res`. Here `e_0` and `res` have zero mass, so `e^{tQ}` contracts them at rate
`λ`. ∎

*Measured* (`checks/check_g2g.py`). The same three cases as G2, each a quench. For (a), the error is
the supremum over the middle window `t ∈ [0.1, 10³]` of the `L¹` error of the best EM fit to the
exact `p_t`. These are upper bounds, since EM finds local optima. For (b), the error is the
supremum over all `t` of the true `L¹` error, for two choices of basis:
- a *temperature ladder*: Gibbs laws at `r` temperatures from `β₀` to `β` (needs no knowledge of
  `p_t`);
- *snapshots*: `π`, `p_0`, and the M-projections of the true `p_t` at `r − 2` times (an oracle).

(a) Mixtures, worst case over the middle window (median in brackets):

| `r` | `xxbaaaayyab`, `β = 1` | `xxbaaaayyababba`, `β = 1` | `xxbaaaayyababba`, `β = 2` |
| --- | --- | --- | --- |
| 1 (`= E_G`) | 0.029 (6.2·10⁻³) | 0.066 (0.012) | 0.068 (0.053) |
| 2 | 1.6·10⁻³ (8.8·10⁻⁵) † | 0.027 (3.9·10⁻³) | 0.019 (2.0·10⁻⁴) |
| 3 | 2.1·10⁻⁴ (9.1·10⁻⁶) † | 6.5·10⁻³ (1.8·10⁻³) | 3.7·10⁻³ (1.8·10⁻⁴) |
| 4 | 1.6·10⁻⁵ (4.3·10⁻⁷) † | 4.6·10⁻³ (7.8·10⁻⁴) † | 3.4·10⁻³ (1.3·10⁻⁴) † |
| 6 | 2.2·10⁻⁷ † | 2.9·10⁻³ (4.4·10⁻⁴) † | 1.8·10⁻³ (8.4·10⁻⁵) † |

† *[Revision 2.19]* Not a fair test. Here `E_G` has dimension 25 (32 states) or 86 (296
states). An `r`-mixture has `r(dim E_G + 1) − 1` parameters, which reaches the dimension of the
whole simplex, `|S| − 1`, at these `r`. So the fit says nothing about structure.

(b) Fixed spans with Galerkin, worst case over all `t`:

| basis, `r` | `xxbaaaayyab`, `β = 1` | `xxbaaaayyababba`, `β = 1` | `xxbaaaayyababba`, `β = 2` |
| --- | --- | --- | --- |
| ladder, 8 | 0.24 | 0.68 | 0.81 (up to 3.9 at other `r`) |
| snapshots, 8 | 8.6·10⁻³ | 0.071 | 0.25 |

The G2.6 certificate held at every time, but it is vacuous: from 1.2 up to about 100.

Findings:
- **[Superseded by revision 2.19.]** The first two findings of this revision rested partly on
  the † entries. Revision 2.19 replaces them with fair tests on larger words, and with a dynamic.
- **Fixed linear spans are far worse.** Even eight oracle snapshots leave 7–25% in `L¹` on the
  larger word. A temperature ladder is useless (0.68–0.81 at `r = 8`, and up to 3.9 at other `r`,
  since Galerkin weights may be signed). Galerkin in `L²(1/π)` also concentrates its effort on
  states where `π` is small. So the reduction has to be nonlinear: the components must move.
- **So what is missing is a dynamic law for moving mixtures.** A natural candidate is each
  component following the G2 closure, with weights exchanged at rates set by the fit. It has no
  certificate yet. G2.3 applies to any positive curve, so it would certify such a scheme, but
  with the same long-time weakness.

*Still open in G2, updated.* (α) and (β) as before. (γ) is now narrowed to (γ′): a certified
dynamic for moving mixtures of `r ≈ 3–6` grammar laws. The measurements say such a family is rich
enough to approach 10⁻³ on these instances, but a fixed span is not. *[Revision 2.19: only the last
clause stands; see below.]*

**[Rev. 2.19] G2(γ′), a moving-mixture dynamic.** Revision 2.19 projects the master
equation onto the mixture manifold, with every component and weight free to move. The resulting
flow needs no knowledge of the true solution, and the certificate G2.3 / G2.4 applies to it
unchanged. With three components, on the 296-state word at `β = 1`, it tracks `p_t` to
`2.7·10⁻³` at worst and `4.8·10⁻⁴` at the median over the middle window. That is 26× and 60×
better than the single-family closure. At `β = 2` the figures are `2.3·10⁻³` and `8.6·10⁻⁴`. Revision 2.19 also corrects revision 2.18's mixture fits
(the † entries there).

*Fair tests.* `dim E_G = rank[Φ, 1] − 1`. It is 25, 86, 281 and 449 on words with 32, 296, 1,422
and 4,713 states. An `r`-mixture is a real restriction only if `r(dim E_G + 1) − 1 < |S| − 1`.
Fitted by EM to the exact `p_t` over the middle window (quench, `β = 1`), within that limit:

| word, number of states | `r = 1` | `r = 2` | `r = 3` | `r = 4` | `r = 6` |
| --- | --- | --- | --- | --- | --- |
| `xxbaaaayyababba`, 296 | 0.066 (0.012) | 0.026 (3.8·10⁻³) | 7.3·10⁻³ (1.8·10⁻³) | — | — |
| `xxbbbaabbyyababba`, 1,422 | 0.070 (0.025) | 0.025 (7.5·10⁻³) | 0.016 (6.4·10⁻³) | 0.013 (3.3·10⁻³) | — |
| `xxbbbaaaaaayyababba`, 4,713 | 0.093 (0.030) | 0.053 (0.022) | 0.033 (0.011) | 0.019 (8.7·10⁻³) | 0.012 (6.5·10⁻³) |

Each entry is the worst case over the middle window, with the median in brackets. These are upper
bounds, since EM finds local optima. Fitted mixtures improve on `E_G` 3–8× at `r = 4–6`, but they
stay at 1–2% in the worst case.

**Proposition G2.7 (the projected mixture flow).** Parametrise `M_r` by weights `softmax(a)` and
natural parameters `θ_1, …, θ_r`. Let `J` be the tangent map, and choose

```
ż  =  argmin_ż  E_m[ ((J ż − mQ)/m)² ]  +  ε² ‖ż‖²,
```

the Dirac–Frenkel principle in the Fisher metric, with Tikhonov regularisation `ε`. Then mass is
conserved exactly, and `m_t` is a positive curve to which Theorem G2.3 and Corollary G2.4 apply,
with residual `r = (ṁ − mQ)/m`.

*Proof.* Softmax weights conserve mass identically. The rest is G2.3 with `q = m`. ∎

Regularisation is needed. Near coincident components the metric is singular, and the
minimum-norm projection jumps; without it the integrator stalls at `t ≈ 3·10⁻³`. This is the
familiar difficulty of variational multi-configuration methods with unoccupied directions.
`ε = 10⁻³ σ_max(J)` was used. The start is an antithetic split, `θ₀ ± δv` with `δ = 0.05`, which
is within `10⁻³` of the true start.

*Measured* (`checks/check_g2m.py`, `xxbaaaayyababba`, 296 states, quench, times to `10⁴`).
`r = 1` is the closure of revision 2.15. Each entry is the middle-window worst case, with the
median in brackets:

| `β`, `r` | `L¹` error, `t ∈ [0.1, 10³]` | G2.4 certificate at `t = 0.01 / 0.1` |
| --- | --- | --- |
| 1, 1 | 0.069 (0.029) | 0.016 / 0.15 |
| 1, 2 | 0.019 (3.3·10⁻³) | 0.015 / 0.14 |
| 1, 3 | **2.7·10⁻³ (4.8·10⁻⁴)** | 6.3·10⁻³ / 0.038 |
| 2, 1 | 0.069 (0.059) | 0.020 / 0.19 |
| 2, 2 | 0.016 (7.5·10⁻³) | 0.017 / 0.13 |
| 2, 3 | **2.3·10⁻³ (8.6·10⁻⁴)** | 0.012 / 0.10 |

Findings:
- **Moving mixtures track much better than single-family closure.** The improvement is 26–69×
  at `r = 3`, at both temperatures. The flow even beats the EM fits with the same `r` (`7.3·10⁻³` worst case),
  which shows that those fits were stuck at local optima.
- **But the 296-state test is close to saturation.** At `r = 3` the mixture has 260 parameters,
  against a simplex of dimension 295. The tests on larger words above say that the *family's*
  best error at `r = 3–6` is 1–3% there. So 10⁻³ in the middle window is not yet shown to be
  reachable with few components at larger `n`.
- **The certificate is now meaningful at early times.** At `r = 3` the certified `L¹` error is
  `6·10⁻³` at `t = 0.01` and `0.04` at `t = 0.1`. In the middle window it is still vacuous, for the
  reason given under G2.3.
- **Cost.** Each step is a regularised least-squares solve with `r(d + 1)` unknowns, where `d` is
  the number of rules. Here it is enumerated; at scale, `J`'s Gram matrix and the right-hand side
  need the grammar DP of open item (α).

*Still open in G2 after revision 2.19.*
- (α) The grammar DPs for the closure field, now including the mixture Gram matrix.
- (β) A certificate that credits dissipation.
- (γ″) Whether a bounded number of moving components keeps the error below 10⁻³ as `n` grows. On
  the fair tests above, the family's best error at fixed `r` *rises* with `n`. That suggests the
  number of components needed grows with the number of independent crossing events (B1), which
  is itself extensive.

**[Rev. 2.20] The moving-mixture flow on a larger, fair-test word.**
`xxbbbaabbyyababba`: 1,422 states, `dim E_G = 281`, `β = 1`, quench from `β₀ = 0.3`, `t ≤ 10³`. This
needed a faster implementation of G2.7. It works in a basis of `E_G`'s row space, with
regularised normal equations and an explicit RK45 integrator; on the 296-state word it reproduces
the earlier errors in 39 s instead of about 20 min. The G2.4 certificate held at every output time.
The time integral in G2.3 was evaluated by the trapezoid rule over 62 log-spaced points, so it is
a quadrature estimate, not a rigorous bound. The same holds for the certificate values reported in revisions 2.15 and 2.19 (272 and 107
points). A rigorous version needs a bound on `osc(r_s)` between grid points.

| `r` | parameters (fraction of the simplex's 1,421 dimensions) | flow: `L¹` error, `t ∈ [0.1, 10³]`, worst case (median) | best EM fit with the same `r` (rev. 2.19) | certificate at `t = 0.01 / 0.1` |
| --- | --- | --- | --- | --- |
| 1 | 281 (0.20) | 0.146 (0.065) | 0.070 (0.025) | 0.024 / 0.20 |
| 2 | 563 (0.40) | 0.041 (0.024) | 0.025 (7.5·10⁻³) | 0.017 / 0.11 |
| 3 | 845 (0.59) | 0.035 (0.011) | 0.016 (6.4·10⁻³) | 9.6·10⁻³ / 0.075 |
| 4 | 1,127 (0.79) | **5.5·10⁻³ (1.2·10⁻³)** | 0.013 (3.3·10⁻³) | 8.2·10⁻³ / 0.066 |

Each run took 2.5–40 minutes, with 19,000–27,000 field evaluations.

Findings:
- **The flow works at this size, but it is not yet close to optimal for small `r`.** For
  `r ≤ 3` its error is 1.5–2× that of the best fitted mixture with the same `r`. At `r = 4` it beats
  the EM fits, as at 296 states, which again shows that those fits were at local optima.
- **The error seems to depend on the parameter fraction, not on the number of components.** The
  296-state results at fraction 0.88 (`r = 3`) and the 1,422-state results at fraction 0.79
  (`r = 4`) have similar errors: 2.7·10⁻³ and 5.5·10⁻³ in the worst case. At fraction 0.59 the
  error is 6× larger. So these instances cannot tell "few components suffice" apart from "the
  mixture is approaching the full simplex". The EM fits on the 4,713-state word, at fraction
  0.38 with `r = 4`, give 1.9·10⁻². That points to the second reading.
- **So G2(γ″) leans negative.** A bounded number of moving grammar laws does not appear to keep
  the middle-window error below 10⁻³ as `n` grows. The number of components needed seems to grow
  with the instance, as the crossing-event count of B1 suggests. A structured enlargement is
  needed instead, one that grows with the number of independent crossing events rather than a
  free mixture. Examples are products of mixtures over regions separated by B1.7 interval seals,
  or the anchored products of §4 with mixture factors.

*Still open in G2 after revision 2.20.* (α), (β) as before. (γ‴): a *structured* enlargement of
`E_G` whose size grows with the number of crossing events (B1.7). The candidate is a product,
over sealed intervals, of small mixtures. Combined with the projected flow G2.7, it would be
tested on words beyond the reach of enumeration.

**[Rev. 2.21] G2(γ‴), products over sealed intervals.** Revision 2.21 tests the
structured enlargement proposed in revision 2.20 on a word that has two domains. In one version
the domains are exactly sealed; in the other they are weakly coupled.
- *Exact seal.* A product of small moving mixtures, one per domain, matches a free mixture with
  the product of their sizes as its number of components. At equal parameter counts it is 9×
  more accurate.
- *Weak coupling.* A single product stalls at 2%. A sum of two or three products reaches
  2.5–2.8·10⁻³, about 4× better than a free mixture with more parameters.
So the right structure is a short sum of products. Its length is set by the coupling between
domains, and the number of components inside each domain stays small.

**Proposition G2.8 (sealed intervals decouple the projected flow).** Let the state space be
`S_A × S_B`, with `Q = Q_A ⊕ Q_B`. This is the exact case of B1.7: no arc crosses the cut, so
`Φ_C = 0`. Take a product family `m = m_A ⊗ m_B`, with `m_A` and `m_B` in parametrised families
whose tangents conserve mass. Then the Fisher / Dirac–Frenkel projection of G2.7, without
regularisation, splits into the two factor flows: `ż_A` is the projected flow of `Q_A` on the
A-family, and likewise for B. Moreover:
- the residual is additive, `r(x, y) = r_A(x) + r_B(y)`, so `osc r = osc r_A + osc r_B`;
- `KL(p_A ⊗ p_B ‖ m_A ⊗ m_B) = KL(p_A ‖ m_A) + KL(p_B ‖ m_B)`;
- `‖p_A ⊗ p_B − m_A ⊗ m_B‖₁ ≤ ‖p_A − m_A‖₁ + ‖p_B − m_B‖₁`.
With `k` sealed intervals the same holds `k`-fold. The cost and the certificate are both sums
over the intervals, and the product of the `|S_i|` never appears.

*Proof.* The tangent vectors are `δ_A ⊗ m_B` and `m_A ⊗ δ_B`, with `Σ δ = 0`. In the inner product
`⟨u, v⟩ = Σ uv/m`:
- the cross terms vanish, since `⟨δ_A ⊗ m_B, m_A ⊗ δ_B⟩ = (Σ δ_A)(Σ δ_B) = 0`;
- within a block, `⟨δ_A ⊗ m_B, δ'_A ⊗ m_B⟩ = Σ δ_A δ'_A / m_A`, which is the A-family's own
  Fisher form.

The target splits as `Qᵀm = (Q_Aᵀ m_A) ⊗ m_B + m_A ⊗ (Q_Bᵀ m_B)`. Its pairing with `δ_A ⊗ m_B` is
`Σ δ_A (Q_Aᵀ m_A)/m_A + (Σ δ_A)(Σ Q_Bᵀ m_B) = Σ δ_A (Q_Aᵀ m_A)/m_A`. So the normal equations are
block-diagonal, and each block is the corresponding factor's normal equations. The residual is
`(ṁ − Qᵀm)/m = (ṁ_A − Q_Aᵀ m_A)/m_A + (ṁ_B − Q_Bᵀ m_B)/m_B`. KL is additive over products. For the
`L¹` bound, use the triangle inequality through `m_A ⊗ p_B`. ∎

With Tikhonov regularisation the decoupling holds up to the regularisation scale. The check
below measures the gap between the joint and the factor-wise flows: `3.5·10⁻⁶` in `L¹`.

*What a free mixture costs on a sealed word.* On the test word below,
`dim E_G(A + B) = dim E_G(A) + dim E_G(B)` (31 + 31 = 62). The feature spans also coincide:
`[Φ_{A+B}, 1]`, `[Φ_A, Φ_B, 1]` and all of them together each have rank 63. So
`E_G(A + B) = E_G(A) ⊗ E_G(B)` here. A free `K`-mixture of `E_G(A + B)` laws is then
a sum of `K` products of *pure* grammar laws. Expanding the product of an `r_A`-mixture and an
`r_B`-mixture gives `r_A·r_B` such terms, and `r^k` with `k` intervals. Revision 2.21 does not
prove that fewer terms cannot suffice; the measurement below shows that, on this instance, they
do not.

*Measured* (`checks/check_g2p.py`). The domains are `A = xxbabaaayy` and `B = ccdedeeeff`, with
disjoint pairing alphabets (`x–y`, `a–b` and `c–f`, `d–e`). Each domain has 42 states. Quench from
`β₀ = 0.3` to `β = 1`. Errors are worst case over the middle window `t ∈ [0.1, 10³]`, with the
median in brackets.

(a) Exact seal, 1,764 states. The generator was checked to be the Kronecker sum, to `3·10⁻¹⁵`.

| family | parameters | `L¹` error | certificate at `t = 0.01 / 0.1` |
| --- | --- | --- | --- |
| free mixture, `K = 1` (= product, `r = 1`) | 62 | 0.064 (0.026) | 0.011 / 0.11 |
| free mixture, `K = 2` | 125 | 0.039 (0.016) | 0.012 / 0.099 |
| free mixture, `K = 3` | 188 | 0.010 (1.0·10⁻³) | 3.6·10⁻³ / 0.025 |
| free mixture, `K = 4` | 251 | 4.2·10⁻³ (3.4·10⁻⁴) | 3.5·10⁻³ / 0.015 |
| product, `r_A = r_B = 2` | 126 | **4.1·10⁻³ (7.9·10⁻⁴)** | 4.1·10⁻³ / **8.5·10⁻³** |
| product, `r_A = r_B = 3` | 190 | **1.2·10⁻³ (3.2·10⁻⁴)** | 2.3·10⁻³ / **2.5·10⁻³** |

Note that the factor families are saturated: on a 42-state domain, two components already have
more parameters than the domain's simplex has dimensions. The comparison therefore tests the
product *structure*, not the factor families. That is the point here: the true law is a product,
and a free mixture cannot use that.

(b) Approximate seal. Adding the cross pair `b–e` creates 48 crossing states (the set `C`), with
`p₀(C) = 0.021` and `π(C) = 3·10⁻⁴`. On the sealed set `N` the family is a sum of `K` products of
factor mixtures, each factor having `r` components. On `C` it is a Gibbs law with its own inverse
temperature, and a weight `γ` divides the mass between `N` and `C`. The free mixtures use
`E_G` of the crossing word, which has dimension 99 because it includes the cross-arc rules.

| family | parameters | `L¹` error |
| --- | --- | --- |
| product (`K = 1`), `r = 2` | 128 | 0.019 (8.0·10⁻³) |
| product (`K = 1`), `r = 3` | 192 | 0.019 (8.2·10⁻³) |
| sum of `K = 3` products, `r = 1` | 190 | 9.5·10⁻³ (1.2·10⁻³) |
| sum of `K = 2` products, `r = 2` | 255 | **2.8·10⁻³ (6.9·10⁻⁴)** |
| sum of `K = 3` products, `r = 2` | 382 | **2.5·10⁻³ (5.3·10⁻⁴)** |
| free mixture, `K = 3` | 299 | 0.018 (5.5·10⁻³) |
| free mixture, `K = 4` | 399 | 0.010 (4.6·10⁻³) |

The G2.3 / G2.4 certificate held at every output time in every run. As in revision 2.20, its time
integral is a trapezoid estimate.

Findings:
- **On a sealed word the free mixture pays multiplicatively.** It needs `K = 4 = 2 × 2` components
  to match the product of two 2-mixtures, at twice the parameters. At equal parameter counts
  (188 against 190) the product is 9× more accurate. With `k` intervals the gap is `r^k` against
  `k·r`.
- **Products also give a much better certificate.** At `t = 0.1` it is `2.5·10⁻³`, against 0.025
  for the free mixture of the same size. That is because the residual of a product is a sum of
  small residuals, one per factor.
- **Weak coupling breaks the single product.** It stalls at 2%, however large the factor
  mixtures. Splitting the error showed why: almost all of it lies on `N`, and equals the distance
  of `p_t|_N` from a product. Mass that drains out of `C` lands in configurations where the two
  domains are correlated, because a crossing arc has just opened. That distance peaks at
  `1.7·10⁻²`, close to the `p₀(C) = 2.1·10⁻²` that drains away.
- **A short sum of products repairs it.** With two products of 2-mixtures the error is
  `2.8·10⁻³`, 4× better than the best free mixture tested, which has more parameters. A third
  product adds little. The two terms read as "never crossed" and "recently crossed". These are
  the populations of B1, now at the level of the coupling between intervals rather than within
  one.
- **Weakness: the certificate under coupling.** With `C` present, the certificate at `t = 0.1` is
  0.15, set by the residual on the crossing set. There the one-temperature Gibbs law is crude, so
  a better family on `C` is the obvious next step.

This is the probabilistic counterpart of a known hierarchy in quantum dynamics. The single
product is time-dependent Hartree, exact for separable Hamiltonians; the sum of products is
MCTDH; and nesting gives ML-MCTDH. The new ingredients here are the Fisher metric, which makes
G2.3 a certificate, and grammar laws as factors.

*Still open in G2 after revision 2.21.*
- (α), (β) as before.
- (γ⁗) Nesting: products over a *hierarchy* of B1.7 cuts, a tree of sums of products, applied
  to a word with several weakly sealed intervals. The questions are whether the sum length `K`
  stays bounded per cut, and a better law on the crossing set to tighten the certificate.

**[Rev. 2.22] G2(γ⁗), nested products on a chain of cuts.** Revision 2.22 tests words
with three or four domains, a weakly sealed cut between each neighbouring pair. It finds:
- *Weak coupling.* A sum of two products of small mixtures, plus a moving grammar law on the
  crossing set, reaches `1.5·10⁻³` in the worst case. That is 2× better than a free mixture of the
  same size, and 13× better than a smaller free mixture.
- *Stronger coupling.* The number of terms needed grows with the chain length: 2, 3 and more than
  3 for 2, 3 and 4 domains. A chain with one shared two-valued label per cut matches the best flat
  sum. At four domains, though, the limit is the law on the crossing set, not the structure on
  the sealed set.
- *The crossing-set law matters.* Replacing the one-temperature Gibbs law of revision 2.21 by a
  moving 2-mixture of whole-word grammar laws cut the error 15×. It also cut the certificate at
  `t = 0.1` from 0.21 to 0.04.

*Families* (`checks/check_g2t.py`). On the sealed set `N = S_1 × ⋯ × S_L`, each law `q` below is
a moving 2-mixture of grammar laws of its domain:
- product: `q_1 ⊗ ⋯ ⊗ q_L`;
- flat sum of `K` products (CP): `Σ_k w_k q_{1,k} ⊗ ⋯ ⊗ q_{L,k}`;
- chain with ranks 2: one two-valued label `c_i` per cut, shared by the domains on either side,
  `Σ_c W[c] q_{1,c_1} ⊗ q_{2,c_1c_2} ⊗ ⋯ ⊗ q_{L,c_{L−1}}`.

  The chain is a nonnegative tensor train, or a hidden Markov chain along the word. Its middle
  domains carry 4 laws each, so its size grows linearly in `L`. A flat sum, by contrast, needs
  `2^{L−1}` terms to represent independent "crossed / not crossed" events at each cut.

On the crossing set `C` (states with an arc across some cut), the law is a moving 2-mixture of
grammar laws of the whole word, with weight `γ`. The whole family is moved by the projected flow
G2.7 and checked against the exact law, with the G2.3 / G2.4 certificate. Quench from `β₀ = 0.3`
to `β = 1`. Errors are worst case over the middle window `t ∈ [0.1, 10³]`, with the median in
brackets.

(a) Three 12-state domains, `xxbaayy | ccdeeff | ggijjhh`, with cross pairs `b–e` and `e–j`. There
are 1,814 states, 1,728 of them sealed. Without the cross pairs, the generator was checked to be
the Kronecker sum of the three, and `dim E_G = 10 + 10 + 10`. Weak coupling: `p₀(C) = 0.042`,
`π(C) = 1.4·10⁻³`.

| family | parameters | `L¹` error | certificate at `t = 0.01 / 0.1` |
| --- | --- | --- | --- |
| product | 119 | 0.021 (0.011) | 0.012 / 0.070 |
| sum of 2 products | 183 | **1.5·10⁻³ (6.2·10⁻⁴)** | 5.8·10⁻³ / 0.039 |
| sum of 4 products | 311 | 1.2·10⁻³ (5.9·10⁻⁴) | 6.0·10⁻³ / 0.043 |
| chain, ranks 2 | 227 | 1.4·10⁻³ (6.2·10⁻⁴) | 5.6·10⁻³ / 0.042 |
| free mixture, `K = 4` | 151 | 0.020 (5.7·10⁻³) | 7.0·10⁻³ / 0.035 |
| free mixture, `K = 6` | 227 | 2.7·10⁻³ (1.4·10⁻³) | 4.0·10⁻³ / 0.017 |

Before the crossing-set law was changed, every multi-term family stalled at `2.2·10⁻²`. It had
been the one-temperature Gibbs law of revision 2.21, which holds too little mass in `C` at
intermediate times.

(b) Chains of `L` different 6-state domains (`xbabayy`, `cdedeff`, `gijijhh`, `kmnmnll`), with a
cross pair between each neighbouring pair. Coupling grows with `L`:
`p₀(C) = 0.12, 0.22, 0.31` and `π(C) = 0.017, 0.038, 0.058`.

| family | `L = 2` (41 states) | `L = 3` (280 states) | `L = 4` (1,913 states) |
| --- | --- | --- | --- |
| product | 0.055 | 0.052 | 0.069 |
| sum of 2 products | **9.5·10⁻⁴** | 5.5·10⁻³ | 0.043 |
| sum of 3 products | 9.6·10⁻⁴ | **1.2·10⁻³** | 0.010 |
| chain, ranks 2 | 9.5·10⁻⁴ (55) | 1.2·10⁻³ (133) | **8.4·10⁻³** (211) |

The parameter counts are in brackets for the chain. The sums of 3 products have 78, 143 and 206
parameters. At `L = 4`, splitting the chain's error at its peak (`t ≈ 0.8`) puts
`6.3·10⁻³` of `8.3·10⁻³` on the crossing set. That set has 617 states and holds 31% of the mass
at `t = 0`.

The certificate held at every output time in every run. As before, its time integral is a
trapezoid estimate. The domains are small enough that a 2-mixture saturates each one, so these
runs test the structure *between* domains, which is the question here.

Findings:
- **Under weak coupling two products suffice, with two cuts as with one.** The sum length did not
  grow from the two-domain word of revision 2.21 to this three-domain word. A free mixture needs
  6 components to come within 2× of it.
- **Under stronger coupling the sum length grows with the number of cuts.** The best flat sum
  needs 2, 3 and more than 3 terms for `L = 2, 3, 4`. This is consistent with one "crossed / not
  crossed" population per cut. The rank-2 chain, which shares one label per cut, matches the best
  flat sum at `L = 3` and beats it at `L = 4` with fewer parameters. These instances are too small
  to show the `2^{L−1}` against `L` separation clearly.
- **The crossing set needs structure of its own.** Once it holds a large share of the mass (31%
  at `L = 4`), one unstructured law there is the limit. A state that crosses only cut `i` is
  itself a product: the laws of the domains away from cut `i`, times a joint law of the two
  domains joined by the crossing arc. So the natural family is recursive. Each cut gets a sealed
  sector and a crossing sector, and both are products over the rest of the chain.
- **Certificate.** With a moving grammar law on the crossing set, the certificate at `t = 0.1`
  is 0.04 on (a), against 0.15–0.21 with the Gibbs law. It is still 5–10× the true error.

*Still open in G2 after revision 2.22.*
- (α), (β) as before.
- (γ⁵) The recursive family: sealed and crossing sectors per cut, each a product over the rest
  of the chain, with a shared label per cut. It should be tested on chains whose crossing sectors
  carry a large share of the mass, and on longer chains through the factor-wise flows of G2.8,
  where only the per-domain and per-cut pieces are ever formed.

**[Rev. 2.23] G2(γ⁵), the recursive family.** A configuration of a chain of domains
crosses some subset `σ` of the cuts. The crossed cuts merge neighbouring domains into blocks, and
the sealed cuts separate the blocks. By Lemma 1 / B1.7 applied at every sealed cut,

```
S  =  ⊔_σ  Π_{blocks b of σ}  M_b ,      H = Σ_b H_b on each sector,
```

where `M_b` is the set of configurations of block `b` in which every internal cut is crossed. The
check below verifies this decomposition (a bijection, with energy additive over blocks) on every
word tested.

The *recursive family* puts weights `γ_σ` on the sectors. On each sector it puts the
latent-label chain of revision 2.22 over that sector's blocks, with one shared two-valued label
per sealed cut. Each block law is a moving 2-mixture of grammar laws of the block's own word,
restricted to `M_b`. So the crossing sets of revision 2.22 are no longer lumped together: each
crossing pattern gets the same product structure as the sealed set.

*Measured* (`checks/check_g2r.py`, the words of revision 2.22, the same quench and window).
Errors are worst case over the middle window, with the median in brackets:

| word | revision 2.22 chain (sealed set + one law on the crossing set) | recursive, a chain in every sector | certificate at `t = 0.1`, rev. 2.22 → recursive |
| --- | --- | --- | --- |
| `L = 2` (41 states) | 9.5·10⁻⁴ (55 params) | 9.5·10⁻⁴ (55) | 1.5·10⁻³ → 1.5·10⁻³ |
| `L = 3` (280 states) | 1.2·10⁻³ (133) | **9.4·10⁻⁴ (181)** | 7.2·10⁻³ → **2.3·10⁻³** |
| `L = 4` (1,913 states) | 8.4·10⁻³ (211) | **1.3·10⁻³ (511)** | 0.067 → **4.4·10⁻³** |
| three 12-state domains (1,814 states) | 1.4·10⁻³ (227) | 1.35·10⁻³ (287) | 0.042 → **8.2·10⁻³** |

With a single product per sector, the error stays at 2–7% on every word. Two products per sector
work at `L = 2` and on the three-domain word, but give `5.2·10⁻³` at `L = 3` and 0.044 at `L = 4`.
So the shared labels *within* sectors are needed as well as the sectors themselves.

Findings:
- **The error no longer grows with the chain length.** The recursive chain stays at
  0.9–1.3·10⁻³ for `L = 2, 3, 4`, even at `L = 4` where 31% of the initial mass crosses some cut.
  This is the structure the measurements of revisions 2.20–2.22 were pointing to: one product
  over blocks per crossing pattern, and one shared label per sealed cut.
- **The certificate becomes useful past the early transient.** At `t = 0.1` it is
  `2.3·10⁻³`–`8.2·10⁻³`, within 2–6× of the true error at that time, and 5–15× tighter than in
  revision 2.22. It remains loose deeper into the middle window.
- **Cost is the weak point.** There are `2^{L−1}` sectors, and each sector has its own laws, so
  the parameter count grows exponentially: 55, 181 and 511 for `L = 2, 3, 4`. At `L = 4` that is
  27% of the simplex's dimension, so the test is still fair, but the margin will vanish for
  longer chains. Most sectors carry little mass (at `L = 4` the four multi-crossing sectors hold
  3% together). The obvious economy is to *share* the law of a block across sectors that differ
  only far away from it. That would make the cost linear in `L`, if sharing does not cost
  accuracy. It has not been tested.

*Still open in G2 after revision 2.23.*
- (α) The grammar DPs that would compute the flow's moments without enumeration.
- (β) A certificate that credits dissipation in the middle window.
- (γ⁶) Sharing block laws across sectors, to make the recursive family linear in `L`, tested on
  chains long enough that only the factor-wise flows of G2.8 can be formed.

**G3 (truncate, or project?).** S6 commits to representing the law as a vector over an
explicit retained set, controlling error by what the set omits. The other philosophy
restricts the law to a **manifold** — an exponential family, a fixed-rank tensor set — and
controls error by the projection residual. These are not variants of one scheme; they fail
differently and certify differently. Truncation gives a computable bound here *only* because
of T1. Is there a variational scheme for this problem with a genuine certificate — a
computable bound on the distance from the manifold to the true solution, not merely on the
residual? The honest position is that §4's choice was made because the certificate was
available, not because the representation was better.

**[Rev. 2.23] G3, partly answered as a by-product of G2.** Theorem G2.3 is a computable bound
on the distance between the true law and *any* positive curve, built from the curve's own
residual. Corollary G2.4 combines it with the gap. Applied to the projected flows G2.7–G2.8 and to
the recursive family of revision 2.23, it is a genuine certificate for a variational scheme. It is
within 2–6× of the true error up to `t ≈ 0.1`, but vacuous deeper into the middle window, where the
truncation certificates of A1 stay finite. So the two philosophies certify on complementary time
ranges. Whether one certificate can credit dissipation is G2(β).

**G4 (primal or dual?).** A3 asks for goal-oriented certificates inside the forward scheme.
The unasked version is whether the problem should be posed in the dual from the start:
evolve observables backward and never form `p` at all. The adjoint lives on a space of the
same size, but the *support* of a backward-evolved observable is determined by the observable
rather than by the dynamics, and may be far smaller — an observable supported on a few faces
spreads only as far as the move graph carries it in time `t`. **Characterise when the adjoint
support is smaller than the forward support.** If it usually is, Problem P is posed the wrong
way round.

**[Rev. 2.23] G4, partly answered by A3.** For certifying a *truncated primal*, the dual
needs a larger retained set, not a smaller one (Lemma A3.2′). A3.3–A3.4 show that a certificate
depending on the observable only through `Var_π f` and the Dirichlet energy grows slowly. Whether
a scheme that works only in the dual (evolving `φ_t = e^{tQ} f` with a truncation of its own)
beats the primal for local observables has not been measured.

**G5 (Markov, or memory?).** Everything above, G1–G4 included, stays inside "a Markov process
on configurations". The radical alternative is to project onto a small observable space and
accept a **memory kernel** — Mori–Zwanzig, which is exact in principle and collapses the
state space to the observables one actually wants. The cost is that the reduced equation is
non-Markovian and the kernel is as hard as the original problem in general. So: **is the
memory kernel computable, to any useful order, for a face-additive potential on a laminar
configuration space?** The structure that makes `Z` tractable might make a low-order kernel
tractable too. A positive answer would not solve Problems A–F; it would make most of them
moot, and replace them with the problem of approximating a kernel — which is the sort of
exchange worth knowing about before committing years to the current formulation.

**[Rev. 2.23] The route recorded before G5 was worked on (carried out from revision 2.24 on).** For a reversible chain, the Mori
projection onto observables `A = (A_1, …, A_m)` in `L²(π)` has three properties. None of them is
yet a result of this document, and all are to be checked:
1. *Kernel structure.* The memory kernel is a completely monotone matrix function: a sum of
   decaying exponentials with positive semidefinite weights. Its rates are the spectrum of the
   orthogonal dynamics.
2. *Markov embedding and bounds.* Truncating Mori's continued fraction at level `k` is `k` steps
   of block Lanczos from `A`, which is `k`-point Gauss quadrature for the spectral measure.
   Since `λ ↦ e^{−tλ}` has derivatives of alternating sign, the Gauss rule and the Gauss–Radau
   rule (with a node at 0, or at the certified gap of D1.5) bracket every correlation
   `⟨u, e^{tQ}u⟩_π`. By polarization, they also bracket the quench response
   `E_{p_t}[A] = ⟨p₀/π, e^{tQ}A⟩_π`.
3. *Computability.* The inputs are the moments `⟨u, Qʲv⟩_π`. For a local observable, `QʲA` is a
   sum of functions of `O(j)` faces. For a quench from `β₀`, `p₀/π ∝ e^{(β−β₀)H}`, so the moments
   become expectations of local functions under Gibbs laws at shifted temperatures. These are
   face-additive and look computable by the McCaskill recursion with `O(j)` marked positions, in
   time `n^{O(j)}`.

If these hold, G5 has a qualified positive answer: the kernel to any fixed order is computable in
polynomial time, with two-sided certified bounds. The remaining question is the measurable one,
how many levels `k` the observables of interest need. The first step is to measure `k` against
accuracy for energy, arc count and pair marginals on the enumerable words used for G2.

**[Rev. 2.24] G5 answered for the reversible model: computable and certified, but
not low order.** The memory description is computable to any fixed order, with certified
two-sided bounds. On every instance tested, the order needed for uniform accuracy is set by the
spectral ratio `κ = λ_max/λ₂`, growing like `√κ`, and not by the number of states. Metastable
landscapes have `λ₂ ~ e^{−βΔ}`, so the order needed grows like `e^{βΔ/2}`. Any fixed order fails
on a middle time window, the same window where every other method in this document is weakest.
So G5 does not make Problems A–F moot. It turns their common difficulty into a single number, `κ`.

Throughout, `Q` is self-adjoint and negative semidefinite in `L²(π)`. For an observable `A` and a
start `p₀`, write `a = A − E_π A` and `g = p₀/π − 1`. Both have mean zero, so
`E_{p_t}[A] − E_π[A] = ⟨g, e^{tQ} a⟩_π`, and every spectral measure below lives on `[λ₂, λ_max]`.

**Theorem G5.1 (the Mori description, truncated and certified).**
(i) Let `𝒫` be the `L²(π)` projection onto `span(A_1, …, A_m)`, and `𝒬 = I − 𝒫`. The memory
kernel of the Mori–Zwanzig equation for `C(t) = ⟨A, e^{tQ} Aᵀ⟩_π` is completely monotone. It is a
sum `Σ_μ e^{−μt} W_μ` with `W_μ ⪰ 0`, over the spectrum `μ` of the orthogonal dynamics
`−𝒬Q𝒬`.
(ii) Truncating Mori's continued fraction after `k` levels is the same as taking `k` steps of
(block) Lanczos for `−Q` from `A`. That in turn is the `k`-point Gauss rule for the spectral
measure. The truncated description is a Markov system with `k·m` variables.
(iii) Take any `u` with mean zero and any `0 ≤ ν ≤ λ₂`. Let `G_k(t)` be the `k`-point Gauss value and
`R_k(t; ν)` the Gauss–Radau value with a node fixed at `ν`. Then for every `t ≥ 0`,
`G_k(t) ≤ ⟨u, e^{tQ}u⟩_π ≤ R_k(t; ν)`. With `u_± = g ± s·a`, where `s = ‖g‖/‖a‖`, the quench
response is bracketed by `[G_k⁺ − R_k⁻, R_k⁺ − G_k⁻]/(4s)`.

*Proof.* (i) `𝒬Q𝒬` is self-adjoint and negative semidefinite on the range of `𝒬`. The kernel is
`⟨𝒬QA, e^{t𝒬Q𝒬} 𝒬QA⟩`, up to the Gram matrix of `A`, and its spectral resolution gives the stated
form. (ii) This is Mori's continued-fraction construction (1965) read as the Lanczos recursion; the
`k`-th approximant matches the first `2k` moments, which is the Gauss rule. (iii) The Gauss error
for `f` is `f^{(2k)}(η) ∫ Π(λ − θ_i)² dμ / (2k)!`. The Gauss–Radau error is
`f^{(2k+1)}(η) ∫ (λ − ν) Π(λ − θ_i)² dμ / (2k+1)!`. For `f = e^{−tλ}` the derivatives of even order
are nonnegative and those of odd order nonpositive, and `λ − ν ≥ 0` on the support. So Gauss is
below the true value and Gauss–Radau above it (Golub & Meurant, ch. 6). The bracket for the
quench response follows from the polarization identity
`⟨g, e^{tQ}a⟩ = (⟨u₊, e^{tQ}u₊⟩ − ⟨u₋, e^{tQ}u₋⟩)/(4s)`. ∎

D1.5 certifies a lower bound on `λ₂`, which can serve as `ν`. Using it instead of 0 narrows the
bracket by up to 30× (see the table below).

**Proposition G5.2 (an a priori order, from `λ₂` and `λ_max` alone).** Let
`c, h = (λ_max ± λ₂)/2`, and let
`τ_m = sup_{t>0} 2e^{−tc} Σ_{j>m} I_j(th)`, where `I_j` are modified Bessel functions. Then at
every `t`:
- `|G_k(t) − ⟨u, e^{tQ}u⟩_π| ≤ 2‖u‖² τ_{2k−1}`;
- the error of the quench response is at most `2‖g‖‖a‖ τ_{2k−1}`.

`τ_m` is a computable function of `λ₂` and `λ_max` alone; it does not depend on `|S|`. Its decay
rate in `m` is governed by `ρ = (√κ − 1)/(√κ + 1)`, so the order needed for accuracy `ε` uniformly
in time grows like `√κ · log(1/ε)`.

*Proof.* The Chebyshev expansion
`e^{−t(c + hx)} = e^{−tc}[I₀(th) + 2Σ_j (−1)^j I_j(th) T_j(x)]` holds on `[−1, 1]`. So `τ_m` bounds the
best uniform polynomial approximation of degree `m` of `λ ↦ e^{−tλ}` on `[λ₂, λ_max]`. Gauss is
exact for degree `2k − 1`, so its error is at most `∫|f − p| dμ + G_k(|f − p|) ≤ 2‖u‖² τ_{2k−1}`. The
statement for the quench response follows by polarization. On the rate: the Laplace transform of
`e^{−ct} I_j(ht)` is `ρ^j/√(λ₂ λ_max)`. That gives the decay rate; the time-uniform supremum has
not been bounded in closed form, so the `√κ` scaling is stated, not proved. ∎

For a fixed time `t`, the classical Krylov bound (Hochbruck & Lubich) needs only about `√(t λ_max)`
levels. So level `k` is accurate up to `t ≈ k²/λ_max`, and again once only the `λ₂` mode is left.
In between it fails.

**Proposition G5.3 (the moments; proof sketch, not implemented).** The truncation needs only the
moments `⟨u, Qʲ v⟩_π` for `j ≤ 2k`, with `u, v ∈ {g, a}`:
- For a local observable `a` (energy, arc count, a pair marginal), `Qʲa` is a sum, over sequences
  of `j` moves, of products of Metropolis rates. Each rate depends only on the faces adjacent to
  the moved arc.
- `⟨g, Qʲa⟩_π = E_{p₀}[Qʲ a]` is an expectation under the Gibbs law at `β₀`.
- `Qʲ(p₀/π) = (p₀/π)·ψ_j`, with `ψ_j` local in the same sense. So `⟨g, Qʲ g⟩_π` is an expectation of
  `ψ_j` under the Gibbs law at `2β₀ − β`, possibly a negative temperature, which is still face-additive.

Each of these is a constrained partition function with `O(j)` marked arcs. The McCaskill recursion
extended with `O(j)` marks would compute it in time `n^{O(j)}`. Raw moments are ill-conditioned, so
in practice one would use Chebyshev-modified moments with the modified Chebyshev algorithm, which
have the same structure. The recursion has not been implemented.

*Measured* (`checks/check_g5.py`, quench `β₀ = 0.3 → β = 1`, times `0` to `10⁴`). Errors are relative
to `|E_{p₀}A − E_π A|`, taking the supremum over all times. The certified band uses the Radau node
at `λ₂`. The observables are the energy, the arc count, the most probable pair marginal, and the
indicator of the most probable structure (MFE).

| word | states | `κ` | `√κ` | levels for a certified band below 10⁻², all `t`, all four observables | a priori (G5.2), for 10⁻² |
| --- | --- | --- | --- | --- | --- |
| `xxbaaaayyab` | 32 | 127 | 11 | 8 | 14–16 |
| `xxbaaaayyababba` | 296 | 2,708 | 52 | 32 | 65–84 |
| `xxbbbaabbyyababba` | 1,422 | 2,661 | 52 | 32–48 | 73–91 |

The table below gives the time range where the certified band exceeds 10⁻² at level `k`. It is
taken over all four observables on the 1,422-state word.

| `k` | 1 | 4 | 8 | 16 | 24 | 32 | 48 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| band > 10⁻² for `t` in | 0.03–2000 | 1–1000 | 5–1000 | 30–1000 | 60–1000 | 100–800 | none |

At `k = 48`, Radau with node 0 gives bands of 7·10⁻³–2.3·10⁻² on this word, against 6·10⁻⁵–4.5·10⁻⁴
with the node at `λ₂`. The brackets held at every time, for every observable, word and `k`.

Findings:
- **The memory description is exact to any order and certified at every time** (G5.1). This is
  the positive part of the answer. The kernel is completely monotone, its truncation is a small
  Markov system, and Gauss / Gauss–Radau bracket the reduced observables.
- **The order needed does not depend on the size of the state space.** The 296- and 1,422-state
  words have the same `κ` and need the same order, 32–48 levels. Neither the observable nor `|S|`
  matters much; `κ` does. G5.2 predicts this, and is conservative by about 2×.
- **But it grows like `√κ`, so it is not low order on metastable landscapes.** On a slow
  landscape `λ₂ ~ e^{−βΔ}`, so the order needed grows like `e^{βΔ/2}`. The moments of G5.3 then cost
  `n^{O(√κ)}`. Any fixed order fails exactly on `t ∈ [~k²/λ_max, ~1/λ₂]`, the middle window where
  A1 plateaus, B1 has no certificate and G2's families need the most structure.
- **So G5 relocates the difficulty rather than removing it.** A reader with one year should
  know this: Mori–Zwanzig is the right tool for `t ≲ k²/λ_max` and for `t ≳ 1/λ₂` at any size of
  state space, if the moments of G5.3 can be computed. It is not a shortcut through the middle
  window. The two approaches fit together: the recursive family of G2 is accurate in the middle
  window, where Mori is weakest.

*Still open in G5.*
- (α) Implement G5.3: the marked-arc McCaskill recursion for the modified moments. That would make
  Mori–Lanczos the first method here that never enumerates `S_n`.
- (β) A closed-form time-uniform bound behind the `√κ` scaling. A lower bound would show that no
  `k`-level rule does better on spread spectra.
- (γ) Nonlinear projections, onto observables such as the G2 grammar statistics rather than their
  span, where the kernel need not be completely monotone.

**[Rev. 2.25] G5.3 implemented for `j ≤ 1`, and a second obstruction.** The
recursion of G5.3 now exists for moments of order 0 and 1 (`checks/check_g5m.py`). It never
enumerates `S_n`. It agrees exactly with enumeration on the 32-, 296- and 1,422-state words. On a
31-base word with 5.9·10⁶ states it computes everything in 7 seconds. Order 2 is not implemented,
and that limits it to a level-1 bracket. The run also exposed a second obstruction to Mori in
`L²(π)`, separate from `κ`: the quench's `χ²` grows exponentially with `n`.

*The recursion.* At inverse temperature `b`, with the energies of §1.3:
- `Zp(i, j)` is the weight of everything inside a closed pair `(i, j)`.
- `S_c(a, b)` is the weight of the structures on `a..b` with exactly `c` top-level arcs.
- `Z = Σ_c e^{−b·eb·c} S_c(1, n)`.
- The outside weights `Zout(p, q) = ∂Z/∂Zp(p, q)` come from reverse-mode differentiation of the
  same recursion.

The cost is `O(n⁴)` for the interior loops and `O(n³ n/2)` for the counted sequences.

**Lemma G5.4 (frame sums).** For any `φ`, the quantity
`Σ_x e^{−bH(x)} Σ_{e addable to x} φ(H(x+e) − H(x), e)` equals

```
Σ_{P ∈ {ext} ∪ E}  Zout(P)  Σ_{e = (i,j) inside P}  Σ_{c_L, c_in, c_R}
    S_{c_L}(left) · S_{c_in}(i+1, j−1) · S_{c_R}(right) · e^{−b E_F} · φ(E_in + E_out − E_F, e),
```

where `left` and `right` are the parts of `P`'s interval on either side of `e`. When `c_in = 1`, or
when the total count is 1, the single branch is enumerated explicitly. `E_F`, `E_in` and `E_out` are
the energies of the face of `x` containing `e`, and of the two faces it splits into.

*Proof.* `e` is addable exactly when `i` and `j` are free positions of one face `F` of `x`. Then `x`
restricted to `F`'s interval splits at `i` and `j` into three independent pieces. `ΔH` changes only
`F`. The energy of `F` and of its two parts depends on its closing pair, on the branch counts, and
on positions only when a count is 1. That is because the multiloop and exterior energies are
affine in the branch count, and free bases cost nothing in those faces. Every pair `(x, e)` is
counted once, in the face where `i` and `j` are free. ∎

The two moments of `u = g ± s·a` follow:
- `m₀ = ⟨g, g⟩ ± 2s⟨g, a⟩ + s² Var_π A`, with `⟨g, g⟩ = χ²(p₀‖π) = Z_β Z_{2β₀−β}/Z_{β₀}² − 1`. The means and
  variances come from `Z` with a field, or from `Zout` for a pair marginal.
- `m₁ = ⟨u, −Qu⟩_π` is the Dirichlet form, a sum over addition edges of `π(x) min(1, e^{−βΔH})(Δu)²`.
  The `g`-terms are three frame sums, at inverse temperatures `2β₀ − β`, `β₀` and `β`.

With `m₀` and `m₁` alone, and the spectrum in `[ν, Λ]`, there is a two-sided bound:
- below, `m₀ e^{−t m₁/m₀}` (Jensen, which is one-point Gauss);
- above, the chord bound for the convex `e^{−tλ}`.

Polarization combines them into a certified level-1 bracket of the quench response. The
constants are `Λ = 2|E|` (Gershgorin, since `√(Q(x,y)Q(y,x)) ≤ 1`) and `ν = 0`, or a certified
`λ₂`.

*Measured.*
- **Agreement with enumeration** (32, 296 and 1,422 states): `Z` at three temperatures, `Zout`,
  frame sums with a random `φ`, and both moments for energy, arc count and a pair marginal. Each
  agreed to 10⁻⁹ relative for `Z`, `Zout` and the frame sums, and 10⁻⁷ for the moments.
- **The level-1 bracket** held at every time. Its width is below 10% of the response only for
  `t ≤ 0.01–0.1`, and, with `ν = λ₂`, for `t ≥ 80–2,000`.
- **Words too long to enumerate.**
  - With 25 bases (3.0·10⁵ states) the recursion took 2 s; with 31 bases (5.9·10⁶ states), 7 s.
  - The bracket is below 10% only up to `t ≈ 2·10⁻³` at 25 bases. At 31 bases it is wider than 10%
    already at the first time point, `t = 10⁻³`.

**Proposition G5.5 (the quench's `χ²` is extensive).** The amplification
`2‖g‖‖a‖/|⟨g, a⟩|` multiplies every `L²(π)` bound on the quench response: the polarization width,
the a priori bound G5.2, and the `χ²` terms of C0.1 and A4.3. Here `‖g‖² = χ²(p₀‖π)`, which is
computable from three partition functions. For a quench between fixed temperatures it grows
exponentially in `n`. Measured, `χ²` = 17, 39, 418, 1.0·10⁶ and 5.5·10⁶ at `n` = 11, 15, 17, 25 and 31.
The amplification is 1.5–13 at `n ≤ 17` and 110–830 at `n` = 25–31.

In G5.2 this costs only `log(amplification)·√κ/4` extra levels, which is linear in `n`. But the
moments of G5.3 cost `n^{O(j)}`, so linear growth in `j` means super-polynomial cost. For linear
response (`β₀ → β`), `χ² ≈ (β − β₀)² Var_π H` is only linear in `n`, so this second obstruction is
specific to large quenches.

*What G5 now looks like.*
- **Exact.** The description is certified to any order (G5.1), and computable without enumeration
  at orders 0–1 (this revision).
- **Two costs.** The order needed grows like `√κ` (G5.2, measured), and each `L²(π)` bound for a large
  quench carries a factor `√χ²` that is exponential in `n` (G5.5).
- **Where it helps.** Short times, long times, and small quenches, at any `n`. A far-from-equilibrium
  quench of an extensive system at intermediate times is outside its reach.

*Still open in G5, updated.*
- (α′) Order `j = 2` needs two marked moves in one configuration, a recursion with two frames. That
  is the first step to a level-2 bracket, and the cost of each further order is the open
  question.
- (β), (γ) as before.
- (δ) A reference measure other than `π`, such as the Gibbs law at `β₀` or a moving one, to tame the
  extensive `χ²`.

**[Rev. 2.27] Beyond order 1: moments as sums over single moves, and what level 2
buys.** Item (α′) above is resolved, more simply than it expected. The script is
`checks/check_g5o2.py`.

**Lemma G5.6 (only one moment family needs two marked moves).** Let `a` be face-additive. Then
`Qa(x) = Σ_τ r(ΔH_τ)ΔA_τ` is a sum over the toggles `τ` available at `x`. The difference
`Qa(x+e) − Qa(x)` involves only the toggles whose faces change:
- the additions inside the face `F` that `e` splits;
- the deletions of `F`'s branches, of `e`, and of `F`'s closing pair.

Since `⟨f, Qh⟩_π = −𝓔(f, h)` is a sum over edges,

```
⟨a, Q²a⟩ = −𝓔(a, Qa),   ⟨a, (−Q)³a⟩ = 𝓔(Qa, Qa),   ⟨g, Q²a⟩ = −𝓔(g, Qa)
```

are sums over single edges `(x, x+e)` of local quantities, with one marked move rather than two. By
induction, `Q^m a` has local differences of radius `m`. So every `⟨a, Q^m a⟩ = ±𝓔(Q^i a, Q^{m−1−i} a)`
and every `⟨g, Q^m a⟩ = −𝓔(g, Q^{m−1} a)` is such a sum. The one exception is `⟨g, Q^m g⟩` for
`m ≥ 2`. There `Qg = K e^{cH}Γ` has non-local differences (the factor `e^{cH}`), so those moments are
genuine two-point sums. ∎

**Proposition G5.7 (a quench bracket without `⟨g, Q^m g⟩`).** With `γ = ⟨g, a⟩` and
`C(t) = ⟨a, e^{tQ}a⟩`,

```
⟨g, e^{tQ}a⟩  ∈  (γ/μ₀)·C(t)  ±  √(χ² − γ²/μ₀) · √(C(2t) − C(t)²/μ₀),
```

with `C` bracketed by Gauss and Gauss–Radau from the `a`–`a` moments alone. *Proof.* Split `g` along
`a` and its orthogonal complement. Then apply Cauchy–Schwarz, and note that
`‖(I − P_a)e^{tQ}a‖² = C(2t) − C(t)²/μ₀`. ∎

*Implementation.* For each closing pair (or the exterior), the edge sums enumerate the sets of
top-level branches of its face explicitly. Inside a branch and outside the closing pair, the
check_g5m tables do the summing. These are refined in two ways: by each branch's own face type
(hairpin, interior with its child, or a multiloop with its exact count, because exterior
deletions depend on it), and by the closing pair's parent face (exterior; interior; a multiloop
with one named sibling; a larger multiloop). The second moment `𝓔(Qa, Qa)` needs the variance over
those independent types as well as the mean. The cost is the number of top-level branch sets:
550 at `n = 17`, 12,153 at `n = 25`, and 77,350 at `n = 31`, against 1,422, 3.0·10⁵ and 5.9·10⁶
configurations. That is polynomial in practice but not in the worst case. The segment-count
bucketing of order 1 would make it polynomial, and is mechanical.

*Measured.*
- **Moments.** `μ₀–μ₃` of energy, arc count and a pair marginal, and `⟨g, −Qa⟩` and `⟨g, Q²a⟩`, agree
  with enumeration to 10⁻⁸ on the 32-, 296- and 1,422-state words.
- **Equilibrium autocorrelation `C(t)`.** Both levels hold at every time. Taking `ν = λ₂` on the
  enumerable words and `ν = 0` beyond, the band stays within 10% of `C(t)` up to the following times:

  | word | energy (L1 → L2) | arc count (L1 → L2) | pair (L1 → L2) |
  | --- | --- | --- | --- |
  | 296 states | 0.2 → 1 | 0.3 → 2 | 6 → 20 |
  | 1,422 states | 0.3 → 2 | 0.1 → 1 | 1 → 6 |
  | 3.0·10⁵ states (48 s) | 0.2 → 1 | 0.2 → 1 | 0.4 → 3 |
  | 5.9·10⁶ states (8.5 min) | 0.2 → 1 | 0.2 → 1 | 1 → 8 |

  So level 2 lengthens the certified window 5–10 times at every size. This is linear response:
  it carries no `χ²` factor and works at any `n`.
- **The quench response.** G5.7 intersected with the level-1 polarization bracket changes almost
  nothing.
  - At 1,422 states the 10% window stays at `t ≤ 0.01–0.03`.
  - At 25 bases it stays at `t ≤ 2·10⁻³`.
  - At 31 bases there is no window.

  The amplification `√χ²` of G5.5 dominates both brackets.

*What this settles.* The Mori moments split into two kinds:
- **Single-edge sums (local):** the `a`–`a` and `g`–`a` moments. They are computable to any order at
  a cost that grows with the radius, not with `|S|`.
- **Two-point sums:** `⟨g, Q^m g⟩` for `m ≥ 2`.

Equilibrium correlation functions of face-additive observables are therefore certifiable beyond
enumeration, and each extra level pays off. For a large quench, extra levels do not help. The
obstruction is `χ²`, not the order. The next lever is (δ), a reference measure other than `π`.

**[Rev. 2.30] (δ): a quench bracket with no `χ²`, and its price.** Everything is
checked in `checks/check_g5d.py`. The move is to give up on `π` as the only reference. Measure
the response against the starting law, through uniformization, and let the tail be paid for by the
range of the observable instead of by `‖p₀/π‖`.

**Proposition G5.8 (uniformization bracket).** Let `Λ` be at least the largest exit rate. With
Metropolis rates bounded by `κ = 1`, `Λ = |E|` will do. Put `P = I + Q/Λ`, which is a stochastic
matrix. For any observable `A` and any `K`,

```
E_{p_t}A − E_π A  ∈  Σ_{k<K} Pois(k; Λt) (E_{p₀}[P^k A] − E_π A)  +  T_K(Λt) · [min A − E_π A, max A − E_π A],
E_{p₀}[P^k A] = Σ_{j≤k} C(k,j) Λ^{−j} E_{p₀}[Q^j A],       T_K(x) = P(Pois(x) ≥ K).
```

*Proof.* `e^{tQ} = Σ_k Pois(k; Λt) P^k`. Each `E_{p₀}[P^k A]` is an average of `A` under a
probability law, so it lies in `[min A, max A]`. ∎

What the bracket needs:
- **Moments from the start.** `E_{p₀}[QA] = ⟨g, Qa⟩_π = −ν₁` and `E_{p₀}[Q²A] = ν₂`. By Lemma G5.6
  both are single-edge sums, already computed in revision 2.27. So `K = 3` costs nothing new.
- **The range of `A`.** Bound it from recursions. For the energy, use `−β⁻¹ log Z(β)` and
  `β⁻¹ log Z(−β)` at `β = 12`. For the arc count, use `log Σ_S e^{8|S|} / 8`. A pair indicator has
  range `[0, 1]`.

Nothing in the bracket involves `χ²`. Its width is `T_K(Λt) · osc A`. The range of `A` is extensive
for an extensive observable, but it is polynomial, not exponential, in `n`.

*Measured.*
- **Enumerable words, `K = 3`.** The bracket holds. Its 10% window matches the L2 bracket of G5.7:
  - `t ≤ 0.02–0.06` on 32 and 296 states;
  - `t ≤ 0.01–0.03` on 1,422 states.
- **Beyond enumeration, `K = 3`.** At 25 bases, where `χ² = 10⁶` and `Λ = 81`, the window is
  `t ≤ 8·10⁻³` for energy and arc count and `t ≤ 10⁻²` for the pair. That is 4–8 times the L2
  window of `t ≤ 1–2·10⁻³`, because the L2 window is shrinking with `√χ²` and this one is not.
- **The window against `K`.** On 1,422 states, with `E_{p₀}[Q^j A]` taken from enumeration:

  | `K` | 3 | 6 | 12 | 24 | 48 | 96 |
  | --- | --- | --- | --- | --- | --- | --- |
  | window, `t ≤` | 0.02 | 0.063 | 0.16 | 0.4 | 0.8–1 | 2 |
  | `Λt` | 0.8 | 2.4 | 6 | 15 | 30–38 | 76 |

  So the window is `≈ 0.8 K/Λ`, linear in `K`, for both observables.

*What this settles.* G5.8 trades exponential cost in `n` (the `√χ²` of G5.5) for linear cost in
`t`. Certifying a quench to time `t` needs about `Λt` moments `E_{p₀}[Q^j A]`, `j < K`. For a local
`A`, the moment `Q^j A` is a sum over sequences of `j` moves that interact with the support of `A`.
So `E_{p₀}[Q^j A]` is a grammar recursion carrying `j` marked edges, at cost `|E|^{O(j)}` in the
worst case. Two consequences follow.
- **Short times** (`Λt = O(1)`): the quench is now certifiable at any size, at a cost already paid.
- **Times of order `1/λ`, the relaxation time:** the bracket needs `K ≈ Λ/λ` moments. That is
  polynomial in `n` only if both `Λ/λ` and the cost of a `j`-edge cluster are.

So the large quench is no longer blocked by an exponential. It is blocked by the cost of the
cluster recursion in `j`.

*Still open in G5.*
- (ε) A recursion for `E_{p₀}[Q^j A]` whose cost grows polynomially in `j`. A transfer operator on
  `j`-move clusters would do, analogous to the linked-cluster expansions of statistical mechanics.
- (ζ) The middle window, `1/Λ ≪ t ≪ 1/λ`, at sizes beyond enumeration. *[Reduced in revisions 2.38–2.39, below, to (ζ′) and (ζ″).]*

**[Rev. 2.38] G5 (ζ), the middle window: an entropic envelope with no `χ²`; `Λ` is the
lever; the long-time end needs only an entropy-decay rate.** Checked in `checks/check_g5mw.py`, for
the 1,422-state quench from `β₀ = 0.3` to `β = 1`.

**Proposition G5.9 (entropic envelope and tail).** For any law `μ` with `KL(μ‖π) ≤ D`, the
Donsker–Varadhan inequality gives

```
E_μ A − E_π A  ≤  DV_D(A) := inf_{λ>0} [ D + log E_π e^{λ(A − E_π A)} ] / λ.
```

`KL(p_t‖π)` does not increase in `t`. The law `p₀P^k` also has `KL ≤ KL(p₀‖π)`, and so does the
normalised Poisson tail mixture, by convexity. Two consequences follow.
- **(a) A time-uniform envelope.** `E_{p_t}A − E_π A ∈ [−DV_{KL₀}(−A), DV_{KL₀}(A)]` for all `t`.
  For an energy quench between Gibbs laws, `p₀` is itself the extremal tilt. So the upper end is
  exactly the starting response: the response never exceeds its initial value, and it overshoots
  by at most `DV_{KL₀}(−H)`.
- **(b) A sharper tail for G5.8.** In G5.8 the factor `osc A` can be replaced by
  `DV_{KL₀}(A) + DV_{KL₀}(−A)`.

Every input is computable by T1:
- `KL₀ = (β − β₀) E_{p₀}H + log Z(β) − log Z(β₀)`;
- for the energy, the log-moment generating function is `log Z(β − λ) − log Z(β) − λ E_π H`;
- for the arc count, use a fugacity. ∎

*Measured.* `KL₀` = 3.58, where `χ²` is 418. The entropic range is [−1.16, 8.67], width 9.8,
against the range [−1.06, 19.64], width 20.7. The upper end equals the starting response 8.67. The
10% window of the bracket gains 10–45% for `K ≤ 12` and nothing at `K = 48`. The gain is small
because the Poisson tail falls steeply once `Λt < K`.

**Proposition G5.10 (`Λ` is the lever).** At fixed `K` the window scales as `1/Λ`, and any `Λ` at
least the largest exit rate is valid. G5.8 used `Λ = |E|`, which is 38 here. The true largest exit
rate is 8.15. It is attained at high-energy states that have one long hairpin face, inside which
most additions run downhill at rate 1.

| `Λ` | `K = 3` | `K = 12` | `K = 48` |
| --- | --- | --- | --- |
| `\|E\|` = 38 | `t ≤ 0.02` | 0.16 | 0.89 |
| true largest exit rate, 8.15 | 0.09 | 0.79 | 4.5 |

That is a factor of 4.5–5. The usual relaxations do not get close to it:
- the sum over arcs of each arc's largest addition rate is 23.2;
- a split into stacking and non-stacking moves gives 33.6.

The largest exit rate is a maximum over `S` of a sum over the faces of `S`, where each face
contributes a sum over pairs of its free positions. That functional is not face-additive in the
sense T1 uses, so the partition-function recursion does not give its maximum directly. Here it was
computed by enumeration. A recursion for the maximum of such a pair-within-face functional would
buy the factor at every size.

**Proposition G5.11 (the long-time end needs no `χ²`, given an entropy-decay rate).** Suppose
`KL(p_t‖π) ≤ e^{−ρt} KL₀` for some modified log-Sobolev constant `ρ`. Then
`|E_{p_t}A − E_π A| ≤ max ±DV_{e^{−ρt}KL₀}(±A)`. For small `D` this is
`≈ √(2 D Var_π A)`. It replaces the `√χ²` of G5.5–G5.7, which is exponential in `n`, by `√KL₀`,
which is extensive. ∎

*Measured with the true `KL(p_t‖π)`:*

| `t` | response | `KL(p_t‖π)` | entropic range | `χ²(p_t)` | L2 range |
| --- | --- | --- | --- | --- | --- |
| 1 | 6.16 | 2.32 | [−1.12, 6.68] | 26.4 | ±9.98 |
| 10 | 3.92 | 1.46 | [−1.09, 5.01] | 8.3 | ±5.59 |
| 100 | 2.08 | 0.62 | [−1.06, 2.95] | 2.7 | ±3.18 |
| 1000 | 0.066 | 0.001 | [−0.10, 0.10] | 0.0 | ±0.10 |

The entropic range is the tighter of the two at every time. Its input grows like `n` rather than
`e^{n}`.

**A negative result: entropy production.** For a reversible chain,
`|d/dt E_{p_t}A| ≤ √(I(p_t) E_{p_t}Γ(A))` and `∫₀^∞ I(p_t) dt = KL₀`. That gives
`|E_{p_t}A − E_{p₀}A| ≤ √(G t KL₀)` with `G ≥ sup Γ(A)`, which is rigorous and has no `χ²`. With the
exact `I` and `E Γ`, it is within 15–75% of the true change. In its computable form (`G = max Γ =
55`) it is 10–30 times too large, which is worse than uniformization at every time tested.

*What this settles of (ζ), and what it does not.* The middle window splits into two ends.
- **The short end** is certified by uniformization. Its reach is `≈ 0.8K/Λ`, and G5.9 sharpens its
  tail at no cost. G5.10 shows a sharp `Λ` is worth about 5 times, if the maximum of the exit
  rate can be computed.
- **The long end** is certified by G5.11 with extensive inputs, once an entropy-decay rate `ρ` is
  known.

Between the two ends, the response here still holds 24% of its initial value at `t = 100`.
Uniformization would need about `Λ*t/0.8 ≈ 1,000` moments to get there. So the remaining form of
(ζ) is now one of two specific inputs:
- (ζ′) a computable lower bound on the modified log-Sobolev constant of the nested-matching chain.
  A spectral gap would not be enough, since it brings `χ²` back.
  *[Corrected in revision 3.4: through `log(1 + χ²)`, which is extensive, a gap is enough; see G5.16.]*
- (ζ″) the cluster recursion of (ε) at `j` in the hundreds.

**[Rev. 2.39] G5.10's open recursion: the largest exit rate is computable in polynomial
time. It helps 2–2.5 times at 25 bases, and the help fades with length.** Checked in
`checks/check_maxexit.py` (exact) and `checks/check_maxexit2.py` (polynomial).

**Proposition G5.12 (the exit rate splits over faces and parent counts).** Every move from `S` is
either the deletion of an arc of `S` or the addition of an arc whose two ends are free in a single
face of `S`. So

```
exit(S) = Σ_{c ∈ S} δ(face of c, counts of its parent face)  +  Σ_{faces F of S} g(F),
```

where `g(F)` sums the addition rates of the arcs with both ends free in `F`. Because face weights
depend only on the face's counts, each addition rate depends only on how the arc splits `F`. Hence
`max_S exit(S)` is a maximum over faces, taken recursively from inner to outer arcs: for each arc,
the best value of each composition of its face, plus the best values of its kids given this face's
counts. ∎ This exact recursion matches enumeration on all three enumerable words. Its cost is the
number of kid sets per face. That is 550 against 1,422 structures at 17 bases, but it grows
exponentially, taking 122 s at 40 bases.

**Proposition G5.13 (polynomial upper bound).** Assume multiloop and exterior weights are affine in
the number of branches and do not depend on the unpaired count. That holds here, and in the linear
multiloop model without an unpaired penalty. Inside a multiloop or exterior face, split the addable
arcs by the number `kin` of kids they enclose.

| class | where the arc sits | `ΔH` | treatment |
| --- | --- | --- | --- |
| (a) `kin = 0` | within one run of free positions | hairpin(`fin`) + branch increment | exact, one table per run |
| (b) `kin = 1` | across one kid | `w(1 kid, fin)`, with `fin` set by positions | exact, given the previous run's start |
| (c) `kin = m` (multiloop only) | around all kids | `w(1 kid, fout)` | bounded by the mean of a first-run sum and a last-run sum, each of which dominates it |
| (d) otherwise | across 2 or more kids | at least 3.8 (multiloop) or 4.1 (exterior) | rate bound times a count of arcs reaching two or more runs back |

A recursion over runs then has, as its state, the current run, the previous run's start and the
kid count capped at 3. Hairpin and interior faces are enumerated exactly. Deletion rates take the
maximum over any count that is unknown. Every step is exact or an upper bound, so the result is at
least `max exit`, at cost `O(|E| n²)` per face. ∎

*Measured.*

| `n` | 11 | 15 | 17 | 25 | 30 | 35 | 40 | 50 | 60 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `\|E\|` | 12 | 27 | 38 | 81 | 112 | 160 | 215 | 337 | 486 |
| polynomial bound | 3.95 | 7.30 | 8.15 | 33.85 | 33.85 | 118.2 | 132.1 | 269.2 | 413.9 |
| exact maximum | 3.95 | 7.30 | 8.15 | 33.85 | 33.85 | 118.2 | 132.1 | – | – |
| time (s) | 0 | 0 | 0 | 0.4 | 0.9 | 2.5 | 5 | 19 | 47 |

The bound equals the exact maximum wherever both are computed. At 25 bases, `Λ = 33.85` in place of
81 stretches the `K = 3` window of G5.8 from `t ≤ 8·10⁻³` to `t ≤ 2·10⁻²`, for energy, arc count and
the pair indicator alike.

*What this settles.* G5.10's recursion now exists, and it is polynomial. Its value is limited,
though. The ratio `|E|/Λ*` is 4.7 at 17 bases, 2.4 at 25 and 1.17 at 60. The largest exit rate is
set by extreme high-energy states with long hairpin faces, where nearly every pair can be added,
and their count of available moves grows like `|E|`. A single uniformization rate pays for the
worst state the chain could ever visit, not for the states it does visit. So a sharper `Λ` cannot
rescue the middle window at scale, and the remaining forms of (ζ) are still (ζ′) and (ζ″). A
state-dependent clock would avoid the worst case, but its Poisson weights no longer factor; how to
make that rigorous is open.

**[Rev. 3.3] G5 (ζ′): a computable entropy-decay rate, and what it certifies.** Checked in
`checks/check_g5z.py`, on the G5 test: 1,422 states, quench from `β₀ = 0.3` to `β = 1`, `A = H`.

**Proposition G5.14 (entropy decay from a gap, at an extensive loss).** For a reversible chain,

```
ρ₀  ≥  4α  ≥  4λ (1 − 2π*) / log(1/π* − 1),          and always ρ₀ ≤ 2λ.
```

Here `ρ₀` is the best rate in `KL(p_t‖π) ≤ e^{−ρ₀t} KL₀` and `α` is the log-Sobolev constant.

*Proof.*
- `E(h, log h) ≥ 4E(√h, √h)` gives `ρ₀ ≥ 4α` (Bobkov–Tetali).
- The bound on `α` is Diaconis–Saloff-Coste (1996), Corollary A.4.
- `log(1/π*) = β(H_max − H_min) + log Σ_s e^{−β(H_s − H_min)}`. Both terms are grammar recursions,
  one max-plus and one sum-product, and both are linear in `n`.

So converting a gap into an entropy rate costs only an extensive factor. ∎

**Proposition G5.15 (a decomposition bound on the gap).** Take a partition into blocks. Let `λ_B` be
the reflecting gaps, `λ̄` the gap of the lumped chain `Q̄` of C2.2, and `γ` the largest rate out of a
state's own block. Then

```
λ  ≥  min( λ̄/3,  λ_min λ̄ / (λ̄ + 3γ) )                        (the Poincaré form of Jerrum–Son–Tetali–Vigoda),

λ  ≥  1 / min_ε max( max_B [1/λ_B + 2(1 + 1/ε) κ_B/λ̄],  (1 + ε)/λ̄ ),      (G5.15′)

κ_B = sup { Σ_{x∈B} π(x) q_out(x) g(x)²  /  E_B(g)  :  Σ_B π g = 0 }   ≤ γ/λ_B.
```

*Proof.*
1. `Var f = Σ_B π(B) Var_B f + Var_π̄ f̄`.
2. For `x ∈ B`, `y ∈ B′`: `(f̄_B − f̄_{B′})² ≤ (1+ε)(f(x)−f(y))² + 2(1+1/ε)[(f(x)−f̄_B)² + (f(y)−f̄_{B′})²]`.
   Summing with weights `π(x)Q(x,y)` gives
   `Ē(f̄) ≤ (1+ε) E_cross(f) + 2(1+1/ε) Σ_B κ_B E_B(f)`.
3. Apply Poincaré inside each block and on the lumped chain. Taking `ε = 2` and `κ_B ≤ γ/λ_B` gives
   the first form. ∎

*Measured.* The true `λ` is 3.81·10⁻³, `π* = 5.6·10⁻¹⁰` and `log(1/π*) = 21.3`, so G5.14 gives
`ρ ≥ 0.188λ`. The true decay rate of `KL` along the quench ends at 7.611·10⁻³ `= 2λ`.

The response reaches 10% of its initial value at `t = 337`. With the true `KL(p_t)`, G5.11
certifies from `t = 451`. With a certified rate it needs `KL ≤ 0.076`, reached by `t = log(KL₀/0.076)/ρ`.

| gap certificate | certified `λ` (× true) | certified `ρ` | long end certified from `t` (× 337) |
| --- | --- | --- | --- |
| exact `λ` | 1.000 | 7.15·10⁻⁴ | 5,390 (×16) |
| Kato–Temple, 12 cores (C2.7) | 0.994 | 7.10·10⁻⁴ | 5,420 (×16) |
| G5.15′, 2 blocks | 0.49 | 3.5·10⁻⁴ | 10,900 (×32) |
| G5.15′, 7 blocks | 0.32 | 2.3·10⁻⁴ | 17,000 (×50) |
| G5.15′, 12 blocks | 0.26 | 1.9·10⁻⁴ | 20,700 (×61) |
| G5.15, 12 blocks | 0.081 | 5.8·10⁻⁵ | 66,400 (×197) |
| G5.15, 2 blocks | 0.0049 | 3.5·10⁻⁶ | 1.1·10⁶ (×3,300) |

The blocks are steepest-descent basins, merged at barrier levels 0–3.

*What this settles of (ζ′).*
- **A computable lower bound on the entropy-decay rate exists.** The chain is: a gap certificate,
  then G5.14, then G5.11. The resulting long-time certificate has no `χ²`, and its only
  non-extensive input is the gap certificate.
- **Most of the loss is G5.14.** Even with the exact gap, the long end is certified only from 16
  times the true time. That factor is `log(1/π*)` against `2(1 − 2π*)`.
- **The weighted decomposition matters.** G5.15′ is 3–100 times sharper than the
  Jerrum–Son–Tetali–Vigoda form here, because a block's few fast-exit boundary states are weighted
  by their mass rather than by the largest rate.
- **What is computable at scale.**
  - G5.15 needs `λ̄`, a lumped chain on block weights; `λ_B`, which for fibre blocks is the smallest
    region gap (Theorem 3); and `γ ≤ Λ*` (G5.13). All three are computable.
  - G5.15′ also needs `κ_B`, a block eigenproblem with no product formula. Bounding
    `κ_B ≤ γ/λ_B` falls back to G5.15.
- **The middle window does not close.** Uniformization reaches `t ≈ 0.8K/Λ`, and the entropic long
  end starts at 16–60 times the relaxation time. The two still do not meet.

*Still open in G5.*
- (ζ‴) An entropy rate without G5.14's `log(1/π*)` loss. Block factorisation of entropy (approximate
  tensorisation over fibres) is the natural route, since fibres are product chains, where entropy
  tensorises exactly.
- A product-friendly bound on `κ_B`.
- (ε) and (ζ″), as before.

*Literature.* Jerrum, Son, Tetali and Vigoda, *Elementary bounds on Poincaré and log-Sobolev
constants for decomposable Markov chains* (Ann. Appl. Probab. 14, 2004), give the decomposition with
the parameter `γ`. G5.15 is its Poincaré form. The weighted constant `κ_B` of G5.15′ is a direct
refinement; we have not found it stated in this form. Diaconis and Saloff-Coste (1996) give the
gap-to-log-Sobolev comparison, and Bobkov and Tetali (2006) give the modified log-Sobolev link.

**[Rev. 3.4] G5 (ζ‴): factorising entropy over the nesting tree fails here; the gap through
`log(1 + χ²)` succeeds.** Checked in `checks/check_g5f.py`, on the same test as revision 3.3.

**Proposition G5.16 (no entropy rate needed).**

```
KL(p_t‖π)  ≤  log(1 + e^{−2λt} χ²(p₀‖π)),          1 + χ²(p₀‖π) = Z(β) Z(2β₀ − β) / Z(β₀)²   (Gibbs starts).
```

*Proof.*
- `KL ≤ log(1 + χ²)` follows from Jensen's inequality, `E_p log(p/π) ≤ log E_p(p/π)`.
- `χ²` decays at `2λ` for a reversible chain.
- The formula for `χ²` is a sum of Boltzmann weights, so it is three partition functions. ∎

So `X = log(1 + χ²₀)` is extensive and computable by the T1 recursion. Fed into G5.11, it certifies
the long end from

```
t  ≥  (X − log(e^{D*} − 1)) / (2λ),
```

where `D*` is the largest `KL` at which the DV range meets the target. This corrects revision 2.38's
remark that a gap "brings `χ²` back". It does, but only through `log χ²`, which is extensive.

*Measured.* `X = 6.04`, against `log(1/π*) = 21.3` and `KL₀ = 3.58`.

| | true | G5.14 (entropy rate from the gap) | G5.16 (`log(1 + χ²)` from the gap) |
| --- | --- | --- | --- |
| long end, 10% target, certified from | ≈ 330 | 5,390 (×16) | 1,130 (×3.4) |
| `KL` bound at `t = 990` | 1.5·10⁻³ | 1.77 | 0.20 |
| `KL` bound at `t = 3,000` | 3·10⁻¹⁰ | 0.41 | 4.5·10⁻⁸ |

With the same input, the gap, G5.16 is 4.8 times earlier than G5.14. After its onset it decays
twice as fast, at `2λ` against `ρ ≤ 2λ`. Its remaining loss, a factor of 3.4, comes from waiting for
`e^{−2λt}χ²₀` to fall below `D*`.

**Theorem G5.17 (block-factorised log-Sobolev bound).** For blocks with log-Sobolev constants `α_B`,
lumped chain constant `ᾱ`, mean exit rates `q̄_B` and the `κ_B` of G5.15′, set
`κ′_B = κ_B + q̄_B/λ_B`. Then

```
α  ≥  1 / min_ε max( max_B [1/α_B + 4(1 + 1/ε) κ′_B/ᾱ],  (1 + ε)/ᾱ ).
```

*Proof.*
1. Entropy has a chain rule over blocks: `Ent(f²) = Σ_B π(B) Ent_B(f²) + Ent_π̄(F²)`, with
   `F_B = ‖f‖_{L²(π_B)}`.
2. Apply log-Sobolev inside each block and on the lumped chain.
3. For the cross term, use the triangle inequality of G5.15′ with `|f|` in place of `f`, together
   with `(F_B − E_B|f|)² ≤ Var_B|f|`. ∎

**Blocks: top-level arc sets.** Take as blocks the sets `T` of top-level arcs. On `B_T` the reflecting
chain is a Kronecker sum over the regions inside the arcs of `T`, for the same reason as Theorem 3.
Each region's chain is the exact lumping of the block onto that region. So `α_B ≥ min_r α_r`, since
log-Sobolev constants tensorise, and each `α_r` uses Diaconis–Saloff-Coste with the region's own
`π*_r`. This is the factorisation the problem pointed to.

*Measured.* There are 222 top-level blocks.

| ingredient | value | against G5.14's `α = 1.79·10⁻⁴` |
| --- | --- | --- |
| lumped chain: `ᾱ` | 5.6·10⁻⁴ (`λ̄ = 9.1·10⁻³`, smallest block mass 9·10⁻⁸) | ×3.1 |
| blocks, tensorised: `min α_B` | 8.0·10⁻⁴ | ×4.5 |
| coupling: `max κ′_B` | 150 | |
| G5.17 | `α ≥ 9.3·10⁻⁷` | ×0.005 |
| G5.17, light blocks merged (5–187 blocks) | `α ≥ 1.2–3.7·10⁻⁶` | ×0.007–0.021 |

- **The factorisation works.** Both local ingredients beat G5.14 by 3–4.5 times, because each
  region's `π*_r` is far less extreme than the global `π*`.
- **The coupling kills it.** Top-level arc sets are not slow variables. Adding or removing a lone
  top-level arc is a fast move, so `κ′` reaches 150 and costs 200–500 times.
- **The diagnosis.** Entropy factorisation needs blocks that are both products and slow. Fibres of
  long stems are; top-level sets are not. The interval seal of B1.7 (`W_I` against `C_I`) is the
  natural candidate, but `C_I` is not a product.

*What this settles of (ζ‴).* The long end of the quench is now certified at 3.4 times the true time,
from the gap and three partition functions (G5.16). That is the best of the rates tried here. The
middle window is therefore down to:
- (ζ⁗) a gap certificate at scale. G5.15 is computable but loose, and G5.16 inherits its looseness
  linearly in time.
- Blocks that are products and slow, for G5.17.

**[Rev. 3.5] G5 (ζ⁗): a gap certificate that recurses over the nesting structure. The recursion is
sound; its local constants are the obstruction.** Checked in `checks/check_gap.py`, on prefixes of
the G5 word (9–17 bases, 12–1,422 states) at `β` = 1 and 2.

**Lemma G5.18 (star decomposition).** Take a segment `[l..r]` with its context: the exterior face, or
a closed face with `u` unpaired positions and `b ∈ {0, 1, 2+}` branches already to its left. Split
its chain by the status of position `l`:
- `U = {l unpaired}` is the segment chain on `[l+1..r]`, with `u` raised by one.
- `P_k = {(l, k) paired}` is a product: the closed region `(l+1..k−1)` times the segment chain on
  `[k+1..r]`, with `b` raised by one. Its generator is a Kronecker sum, as in Theorem 3, because a
  face weight is fixed by its type and counts.
- The only moves between blocks add or delete `(l, k)`, so the lumped chain is a star with `U` at
  its centre.

Every block is again a segment chain or a product of segment chains. So the family closes, with
`O(n³)` members. Block masses are partition functions, and star fluxes are face-statistics sums of
the kind G5.12 computes. ∎

**Proposition G5.19 (the recursion).** At each star node, apply G5.15′. Use the children's gaps as
`λ_B`, the minimum of the two factors for `P_k`, and optimise over `ε`. Positions that cannot pair
pass through with no loss.

| | `n` = 9 | 11 | 13 | 15 | 17 |
| --- | --- | --- | --- | --- | --- |
| star nodes | 6 | 35 | 52 | 80 | 138 |
| `β = 1`: plain constants (`κ_B ≤ γ/λ_B`), × true gap | 2.6·10⁻² | 8.9·10⁻⁴ | 2.3·10⁻⁵ | 2.0·10⁻⁶ | 7.7·10⁻⁹ |
| `β = 1`: exact weighted constants `κ_B`, × true gap | 0.61 | 0.19 | 0.083 | 0.073 | 0.096 |
| `β = 2`: plain constants, × true gap | 2.7·10⁻² | 2.2·10⁻⁴ | 1.9·10⁻⁷ | 1.1·10⁻⁸ | 9.8·10⁻¹³ |
| `β = 2`: exact weighted constants, × true gap | 0.66 | 0.38 | 6.6·10⁻³ | 6.3·10⁻³ | 2.2·10⁻² |

The median ratio per node, weighted bound over the node's true gap, is 0.64 at `β = 1` and 0.81 at
`β = 2`.

- **With plain constants the loss compounds.** It is a factor of 3–8 at every nontrivial node.
- **With exact constants it does not.** The weighted recursion stays within 10–50 times of the
  true gap, with no trend in `n` over this range. So the star decomposition is not the problem; the
  constants `κ_B` are.
- **Lehmann's method never helps.** Block-indicator trial functions are jump functions, whose
  residual `‖Qu‖²` is of the order of the flux itself, against `λ̂²` for a smooth trial function.
  This is the C2.4 obstruction again, and it matches C2.7: basins give no Kato–Temple bracket.

**Lemma G5.20 (weighted constants on products).** Let `B = A × C` be a product with a Kronecker-sum
generator, and let the weight be `w = w(a)`. Then

```
κ_B(w)  ≤  κ_A(w) + E_{π_A}[w] / λ_C.
```

A weight that depends on both factors is bounded by `max_c w`, or split additively, since `κ` is
subadditive in `w`.

*Proof.* Write `g = ḡ(c) + h` with `h` of mean zero in `a`. Then
`Σπwg² ≤ (1+ε)κ_A E^A(g) + (1+1/ε)(ŵ/λ_C) E^C(g)`, using `E^C(ḡ) ≤ E^C(g)`. Take
`ε = ŵ/(λ_C κ_A)`. ∎

*Measured* on all 131 product blocks: the median of bound over exact is 1.00, and the worst is 2.00.
So product blocks reduce to weighted constants of closed regions, essentially without loss.

**Lemma G5.21 (one step of a weighted-constant recursion).** For a partition into blocks, with block
means `ŵ_B` and `κ̄(ŵ)` the weighted constant of the lumped chain,

```
κ(w)  ≤  min_{ε,δ} max( max_B [(1+ε)κ_B(w) + 2(1+1/ε)(1+1/δ) κ̄(ŵ) κ_B^out],  (1+1/ε)(1+δ) κ̄(ŵ) ).
```

*Proof.* Split `g` within blocks, and apply the lumped weighted inequality to `ḡ`. Then bound
`Ē(ḡ)` as in G5.15′. ∎

*Measured* with `w` set to the total rate, at every node: the median of bound over exact is 2.3–2.8,
and the worst is 8–1,700.

*What this settles of (ζ⁗).*
- **The gap problem is now a problem about weighted constants.** A polynomial recursion over
  segment chains exists (G5.18). With the true weighted constants of its blocks, it certifies the
  gap to within 10–50 times (G5.19), and product blocks reduce to closed regions without loss
  (G5.20).
- **What is missing.** A weighted-constant recursion that does not compound. G5.21 loses about 2.5
  times per level, and that loss compounds exactly as the plain constants do.
- **Fed into G5.16,** a gap certified to within 10–50 times would certify the long end at about
  35–170 times the true time. That is not yet at scale.

*Still open in G5.*
- (ζ⁵) Weighted constants `κ` for the `U` blocks and the closed regions, recursively and without
  compounding.
- A non-jump trial space, such as committors on fibres (C2.9), for a Lehmann bracket at the star
  nodes where exchange is slow.

**[Rev. 3.6] G5 (ζ⁵): weighted constants by recursion. The loss is located and measured, but not
removed.** Checked in `checks/check_kap.py`, on the same prefixes and temperatures as G5.19.

**Proposition G5.22 (a fully recursive certificate).** Every input comes from the star decomposition
(G5.18). Exact eigenproblems are solved only on chains of at most `leaf` states and on the lumped
stars, which have at most `n` blocks.
- **Gaps:** by G5.19, with exit constants `κ_B^out` in place of exact ones.
- **Weighted constants:** by G5.21.
- **Product blocks:** by G5.20, taking the better of the two orders of the factors.

The weights stay in two closed families, closing-face deletion rates and outer addition rates. So at
scale the memo is over segment, context and weight type, which is polynomial. The certificate is
sound at every size tested. Its loss grows geometrically:

| `n` | 9 | 11 | 13 | 15 | 17 |
| --- | --- | --- | --- | --- | --- |
| `β = 1`, × true gap | 0.24 | 6.8·10⁻³ | 6.5·10⁻⁴ | 4.2·10⁻⁵ | 2.9·10⁻⁷ |
| `β = 2`, × true gap | 0.28 | 3.0·10⁻² | 4.5·10⁻⁵ | 1.2·10⁻⁵ | 1.3·10⁻⁸ |

*Where the loss enters.* Compare each recursive exit constant with the exact one.
- **Product blocks** stay near exact up to segment length 9, as G5.20 predicts. Beyond that they
  inherit error from their factors.
- **`U` blocks (first position unpaired)** are where the error starts. Their exit constants are
  over-estimated by about 5× per position from segment length 9 on: 1.7·10⁶ at the root at `β` = 1,
  and 3·10⁷ at `β` = 2.
- **Bigger exact leaves help only slowly.** At `n` = 17 and `β` = 1, the certificate is 2.9·10⁻⁷ of
  the true gap with leaves of 3 states, 9.4·10⁻⁷ with 30, 4.3·10⁻⁵ with 120 and 1.3·10⁻³ with 320.
  The loss is per level above the leaves.

*What a non-compounding recursion needs.* Write the spread of a block's exit weight `w` as
`s_B = κ_B^out λ_B / E_{π_B}[w]`. Measured on all blocks of at least 8 states:

| | `β = 1`: spread `s_B`, median (range) | `β = 1`: `max w / mean w`, median | `β = 2`: spread `s_B`, median (range) | `β = 2`: `max w / mean w`, median |
| --- | --- | --- | --- | --- |
| product blocks | 1 (1–32) | 1 | 1 (1–1.9·10³) | 1 |
| `U` blocks | 2.3 (0.48–61) | 7.8 | 3.3 (0.057–1.2·10⁴) | 94 |

- **A product block's exit weight is essentially constant:** it is the deletion rate of one fixed
  arc. So `κ = w/λ_B` exactly, and G5.20 handles it.
- **A `U` block's exit weight is spiky.** Adding an arc at `l` is fast only where it stacks. But the
  exact constant stays within 2–3× of `mean(w)/λ_B`, because the spikes miss the block's slow modes.
- **The plain constant pays the spike,** 8–94× per level. G5.21 pays about 5× per level, because it
  splits the spikes across the sub-blocks again at every level.

So the missing ingredient is narrow. It is a local certificate that `U`-block exit weights do not
load the block's slow modes: `κ_U^out ≤ s · mean(w)/λ_U` with `s = O(1)`, proved from data on the
first few positions. With that bound, G5.22 would inherit the 10–50× accuracy of G5.19.

*Still open in G5.*
- (ζ⁶) The spread bound for `U`-block exit weights. Two candidate routes:
  - a boundary-local relaxation time in place of `λ_U`;
  - Hölder's inequality with a log-Sobolev constant, which trades the spike for a factor
    `log(max w / mean w)`. This would still compound, but polynomially in `β`. Not tested.

### Where the open problems now stand

The table at the front of this document gives every problem's status and what is open in it,
with the open items ranked. The dependency tiers that ordered the work, and the running counts
kept while it was done, are in Appendix B.3.

### Is this list exhaustive?

No, and the way it failed to be is instructive. Groups A–E were all about *computing* `p`
and *certifying* it; not one of them asked what `p` is for, which is why Group F had to be
added by auditing the **deliverable** rather than the computation — asking what a finished
system would hand someone, and what must be true for that to be usable. That question
produced five problems in one pass, including the only one (`F3`) that falsifies the
headline claim and the only one (`F1`) that turned out to be measurable on the spot.

The same test should be applied again by someone who did not write this, along axes it does
not occur to the author to check. Asking it a second time — whether the *formulation* rather than the computation is forced —
produced Group `G`, which absorbed two of the axes the previous draft listed as deliberately
unposed (the continuous relaxation, now `G2`; the choice of decomposition, now `G1`).

What remains deliberately unposed, and might deserve better: the inverse problem of
recovering `w` from observations; a scaling limit as `n → ∞` and whether the pair-marginal
field has one; concentration of `p_n(t)` in the move-graph metric, which would let the
retained set be a ball and the certificate a tail bound; and anything about finite-precision
arithmetic, which this document treats as exact throughout (S9). That last is not a
formality: the rates span eleven orders of magnitude, `ε_eq` is a difference of partition
functions, and no error analysis in this document distinguishes a mathematical bound from a
floating-point one.

## 9. Dictionary

| Abstract                           | Implementation                                   |
| ---------------------------------- | ------------------------------------------------ |
| `Σ`, `R`, `θ`                      | alphabet, pairing relation, `MoveModel.min_loop` |
| configuration `A ∈ S_n`            | `structures.Structure` — a `frozenset` of pairs  |
| face additivity (§1.3)             | the loop decomposition of the energy evaluator   |
| `Q_n` of §1.4                      | `moves.neighbours` + `generator.build_generator` |
| `ι_n` pushforward                  | `cotrans.transcribe`, `Anchored.grow`            |
| retained set `T`, reflecting       | `fsp.Solver`                                     |
| `ε_eq(T)` (Thm 4, T1)              | `certify.certify` → `certified_outside()`        |
| L-stable integration (§5, 2)       | `integrate.integrate`                            |
| anchor set `A`, regions `P_a`      | `factor.Region`, `factor.decompose`              |
| Corollary 1.1 (product)            | `factor.restrict` / `factor.rejoin`              |
| Theorem 3 (Kronecker sum)          | `anchored.Anchored.advance`                      |
| `conditioned`, `factorised` (§5.1) | `anchored.Promotion`                             |
| Lemma 5 (additivity)               | `Anchored.certificate()`                         |

One implementation note that is really a mathematical one: the regions are stored as sets
of **positions**, not as sets of admissible elements. They have to be, because `ι_n` adds
positions to the exterior region while the process runs, and a region defined by its
elements could not absorb them.

---

## 10. Literature, and what is new

*(This section was cited throughout the original but missing.)* The search for this revision
covered the RNA-kinetics, truncation, tensor-CME, information-theory and complexity
literatures. It was a targeted search, not a systematic review, and the novelty judgements
below should be read in that light.

### 10.1 What each ingredient already is

| Ingredient here | Known as | Key references |
|---|---|---|
| §1.2 counting, `γ = 2.2888` for `θ = 3` | asymptotics of RNA secondary structures | Waterman (1978); Stein & Waterman (1979); Hofacker, Schuster & Stadler, *Discrete Appl. Math.* (1998) |
| face additivity, T1 | loop (nearest-neighbour) decomposition; McCaskill's partition-function algorithm with affine multiloops | Zuker & Stiegler (1981); McCaskill, *Biopolymers* (1990); Turner/Mathews parameter sets |
| §1.1 reframing (independent sets of a conflict graph) | Glauber dynamics for hard-core / independent-set models | standard; e.g. Levin–Peres–Wilmer, *Markov Chains and Mixing Times* |
| `Q_n`: single base-pair insert/delete, Metropolis | Kinfold elementary-step kinetics | Flamm, Fontana, Hofacker & Schuster, *RNA* (2000) |
| schedule / growing state space | cotranscriptional folding | Kinfold co-transcriptional mode; Kinwalker (Geis et al. 2008); BarMap (Hofacker et al., *RNA* 2010); Zhao, Zhang & Chen, *J. Chem. Phys.* 135:245101 (2011) — helix-based master equation during transcription; DrTransformer (Badelt, Lorenz & Hofacker, *Bioinformatics* 2023) |
| coarse-grained master equations | barrier trees, macrostates | Treekin (Wolfinger et al. 2004); Tang et al. (2008, map-based kinetics) |
| Lemma 1, Corollary 1.1 | "a base pair splits the structure into independent inside and outside", the basis of the outside recursion and of stochastic sampling | McCaskill (1990); Ding & Lawrence (2003) |
| Theorem 3 | Kronecker-sum descriptor of a stochastic automata network | Plateau (1985); Plateau & Atif (1991); Buchholz |
| Theorem 4 | Kelly's truncation lemma for reversible processes | Kelly, *Reversibility and Stochastic Networks* (1979) |
| absorbing truncation, its transient bound | Finite State Projection | Munsky & Khammash, *J. Chem. Phys.* (2006) |
| stationary truncation certificates | sFSP; truncation–augmentation | Gupta, Mikelson & Khammash, *J. Chem. Phys.* (2017); Kuntz, Thomas, Stan & Barahona, *SIAM Review* (2021); Glynn & Zheng (2025, a posteriori bounds) |
| adaptive truncation with flux-based error control | adaptive FSP | Dendukuri & Petzold (2025, arXiv 2504.03070); Dendukuri, Chandrasekaran & Petzold (2025, arXiv 2512.17064) |
| tensor / low-rank CME solvers | dynamical low rank; quantised tensor trains; tensor FSP | Jahnke & Huisinga (2008); Kazeev, Khammash, Nip & Schwab, *PLoS Comput. Biol.* (2014); Vo & Sidje (2017); Gelß, Matera & Schütte (2016) |
| uniform-in-time perturbation bounds for chains | stability via convergence rate | Mitrophanov, *J. Appl. Prob.* (2003, 2005) |
| D2 | `ε`-smooth max-entropy (smooth Rényi entropy of order 0) | Renner & Wolf, ISIT (2004) |
| B2 | Maximum `k`-Intersection is NP-hard and hard to approximate | Vinterbo, tech. report (2002); Clifford & Popa, *Inf. Process. Lett.* 111 (2011); Xavier, *Inf. Process. Lett.* 112 (2012) |
| C0 | perturbation bounds for transient laws of CTMCs | Mitrophanov, *J. Appl. Probab.* 40 (2003) |
| A3 | adjoint-weighted a posteriori estimates for the master equation (time integration) | Kormann, arXiv:1610.03232 (2016) |
| D1 | verified positive definiteness / inertia in floating point | Rump, *BIT Numer. Math.* 46 (2006) |
| G1 | hierarchical (tree) tensor rank equals the cut ranks | Hackbusch, *Tensor Spaces and Numerical Tensor Calculus* (2012) |
| G2.8, G2(γ‴) | Dirac–Frenkel on products (time-dependent Hartree) and sums of products (MCTDH, multilayer MCTDH); dynamical low rank for the CME | Meyer, Manthe & Cederbaum, *Chem. Phys. Lett.* 165 (1990); Wang & Thoss, *J. Chem. Phys.* 119 (2003); Lubich, *From Quantum to Classical Molecular Dynamics* (2008); Jahnke & Huisinga, *Bull. Math. Biol.* 70 (2008) |
| G5 | Mori's continued fraction; Gauss / Gauss–Radau bounds for quadratic forms of matrix functions; Krylov approximation of the matrix exponential; modified moments; optimal prediction | Mori, *Prog. Theor. Phys.* 34 (1965); Zwanzig (1961); Golub & Meurant, *Matrices, Moments and Quadrature with Applications* (2010); Hochbruck & Lubich, *SIAM J. Numer. Anal.* 34 (1997); Gautschi, *Orthogonal Polynomials: Computation and Approximation* (2004); Chorin, Hald & Kupferman, *PNAS* 97 (2000) |
| F3 | tilted generators and counting statistics; phase-type minima as Kronecker sums; first passage by renewal; competing risks | Lebowitz & Spohn, *J. Stat. Phys.* 95 (1999); Neuts, *Matrix-Geometric Solutions in Stochastic Models* (1981); Siegert, *Phys. Rev.* 81 (1951); Feller, *An Introduction to Probability Theory*, vol. II (1971) |
| F2 | `k`-best solutions; Minkowski sums of polytopes; counting knapsack; MAX-DICUT | Lawler, *Management Sci.* 18 (1972); Gritzmann & Sturmfels, *SIAM J. Discrete Math.* 6 (1993); Štefankovič, Vempala & Vigoda, *J. ACM* 59 (2012); Papadimitriou & Yannakakis, *J. Comput. Syst. Sci.* 43 (1991) |
| E | averaging for Markov chains with two time scales; Feynman–Kac / killed semigroups; size-biased laws | Kurtz, *J. Funct. Anal.* 12 (1973); Yin & Zhang, *Continuous-Time Markov Chains and Applications: A Two-Time-Scale Approach* (2013); Pavliotis & Stuart, *Multiscale Methods* (2008) |
| C3 | pseudoknot dynamic programming and topological classes of crossing structures | Rivas & Eddy, *J. Mol. Biol.* 285 (1999); Dirks & Pierce, *J. Comput. Chem.* 24 (2003); Reidys et al., *Bioinformatics* 27 (2011) |
| G2 | dynamic programmes as hyperflow polytopes | R. K. Martin, Rardin, Campbell, *Oper. Res.* 38 (1990) |
| G2 | relative-entropy method | Yau, *Lett. Math. Phys.* 22 (1991) |
| A3/A4 | adjoint sensitivity; Fréchet derivative of `e^{tQ}` | Cao, Li, Petzold, Serban, *SIAM J. Sci. Comput.* 24 (2003); Higham, *Functions of Matrices* (2008) |
| G2 | Fisher–Rao projection and moment closure of master equations | Bronstein, Koeppl, arXiv:1709.02963 (2018); Armstrong, Brigo, arXiv:1601.04189 (2016) |
| A5 | correspondence analysis; canonical-correlation (Lancaster) expansion of bivariate laws | Lancaster, *Biometrika* 45 (1958); Greenacre, *Theory and Applications of Correspondence Analysis* (1984) |
| A5 | TT-SVD and rounding error bounds | Oseledets, *SIAM J. Sci. Comput.* 33 (2011) |
| A5 | `ℓ¹` low-rank approximation is NP-hard (why `L¹` is bracketed, not optimised) | Gillis & Vavasis, *Math. Oper. Res.* 43 (2018) |
| D2 | density of states of RNA secondary structures by dynamic programming | Cupal, Hofacker & Stadler, German Conf. Bioinformatics (1996), 184–186 |
| B3, C1 | energy-barrier complexity | Maňuch, Thachuk, Stacho & Condon, *Natural Computing* 10:391–405 (2011) [direct paths, NP-complete]; Thachuk et al., PSB (2010) [exact exponential algorithm]; Bayegan & Clote (2018, arXiv 1802.06328) [move sets with shifts]; Dotu et al., *NAR* (2010) and Mathieson & Condon [temporary arcs lower barriers] |
| A3 | goal-oriented a posteriori estimation | Becker & Rannacher, *Acta Numerica* (2001) |
| C0 | comparison of reversible chains | Diaconis & Saloff-Coste (1993) |
| C2 | (approximate) lumpability | Kemeny & Snell; Deng, Mehta & Meyn (2011); Geiger et al. (2015) |
| G5 | projection with memory | Mori (1965); Zwanzig (1961) |

### 10.2 Assessment of novelty

**The framing.** No prior work was found that combines all of the following:
- (a) a master-equation (not trajectory) solver for single-arc kinetics on the *full*
  secondary-structure space, rather than on macrostates;
- (b) a state space that grows under a schedule;
- (c) Kronecker structure that is *discovered by conditioning on near-certain arcs*, rather
  than declared by the model (as in stochastic automata networks and tensor CME solvers, where
  the factors are species or components);
- (d) certificates whose reference values come from an exact, polynomial-time partition
  function.

The nearest neighbours each have two of the four:
- Vo & Sidje, and Kazeev et al.: (a, d-like) truncation with tensors, but declared factors and
  no growth;
- Zhao–Zhang–Chen, BarMap and DrTransformer: (a-coarse, b), but heuristic coarse-graining and
  no certificates;
- sFSP and Kuntz et al.: (d-like) stationary certificates, but no tensor structure.

The original document's own claim ("what may be new is that the components are discovered at
runtime … and carry a price computed rather than bounded") is consistent with this search.

**The mathematics.** As the original says, Lemmas 1–2 and Theorem 3 are not new as mathematics.
Of the results added in this revision:
- Theorems T1.1 and D2.1 are known results stated precisely for this setting. So is the
  computational half of D2.3 (the density-of-states recursion of Cupal, Hofacker and Stadler);
  its two-sided transfer to `m(ε)`, and the moment LP D2.2, were not found stated.
- Proposition T1.2 is an easy reduction that does not appear to be stated anywhere for face
  weights, but would surprise no specialist.
- **Theorem A1.1** (a reflecting-truncation bound uniform in time, built from `λ_T`, `M` and
  the boundary functional `Γ_T`), its localisation **Theorem A1.4**, and **Proposition A1.2**
  were not found in this form. They
  sit close to Mitrophanov-type perturbation bounds, which use the global convergence rate
  rather than the truncated chain's gap and do not exploit reversibility through the
  inflow/outflow cancellation. They should be checked against that literature before being
  claimed.
- **Theorem B2.1** is elementary, but specific to this objective.
- Theorem A2.1 is the FSP bound applied to a fibre; Proposition A2.2 is the observation that
  makes it cheap.

---

## 11. Notation

Everything used above, in order of introduction. Objects defined once and used once are
omitted.

| symbol                      | meaning                                                        | §       |
| --------------------------- | -------------------------------------------------------------- | ------- |
| `Σ`, `R`, `θ`               | alphabet; symmetric compatibility relation; minimum gap        | 1       |
| `β`, `κ`                    | inverse temperature; rate scale                                | 1       |
| `w`, `H`                    | face weight; the potential, `H = Σ_faces w`                    | 1.3     |
| `c`, `[n]`                  | the word `c : [N] → Σ`; positions `{1,…,n}`                    | 1.1     |
| `E_n`, `S_n`                | admissible elements; non-crossing partial matchings of `[n]`   | 1.1     |
| `A`, `S`                    | a configuration; also an anchor set where both appear          | 1.1, 4  |
| `owner`, `F_a(A)`           | innermost containing arc; the face it defines                  | 1.3     |
| `π`, `Z_n`                  | Gibbs measure; its normaliser, computable in `O(n³)`           | 1.3, T1 |
| `Q_n`, `r`                  | generator; rate function with `r(Δ)/r(−Δ) = e^{−βΔ}`           | 1.4     |
| `ι_n`, `t_n`                | inclusion `S_n ↪ S_{n+1}`; schedule times                      | 1.5     |
| `p_n(t)`, `p̂_n`            | the law at length `n`; the computed approximation              | 1.5, 2  |
| `Φ_A`                       | the fibre `{S : A ⊆ S}`                                        | 4       |
| `P_a`, `k`                  | region owned by `a`; number of regions, `\|A\| + 1`              | 4       |
| `Q^(a)`, `⊕`                | per-region generator; Kronecker sum                            | Thm 3   |
| `T`, `Q^T`                  | retained set; its reflecting restriction                       | Thm 4   |
| `ε_eq(T)`                   | `1 − Z_n(T)/Z_n`, the computed stationary certificate          | Thm 4   |
| `slack`                     | accumulated measured cost of promotions                        | 5.1     |
| `conditioned`, `factorised` | the two exactly-computed prices of a promotion                 | 5.1     |
| `Φ(p)`, `η_a`               | escape flux off a fibre; a region's retirement bound           | A2, D1  |
| `Γ(A)`, `f(A)`              | the gain `∏_a \|S[P_a]\| / Σ_a \|S[P_a]\|`; the storage cost `Σ_a \|S[P_a]\|` | B2 |
| `B(A)`                      | barrier functional; min over paths of max potential            | B3      |
| `m_n(ε)`, `M_α`, `H_α`      | minimum support for `ε`; `Σ p^α = Z(αβ)/Z(β)^α`; Rényi entropy | D2      |
| `h`, `r`, `ρ_R`, `m_L(ε)`, `m_R(ε)` | crossing number of a cut; separation rank of a straddling face; rank of letter compatibility; top-mass counts of the two sides | G1 |
| `U(x)`, `L(x)`, `‖x‖_{1/μ}` | product-weighted upper bound and product-sign lower bound on `‖x‖₁`; `L²` norm with weight `1/μ` | A5 |
| `X(t)`, `Q_FF`, `Y(t)`, `R(t)`, `G_s`, `ρ_k` | fibre law as an inner × outer matrix; sub-generator on the fibre; never-left and re-entered parts; boundary density `p/π`; distance to rank `≤ k` | B1 |
| `OPT_A(ε)`, `OPT(ε)`, `F_a(m)`, `E_ε` | anchored storage for fixed `A`; its minimum over `A`; top-`m` mass of region `a`; near-certain arcs | D2(ii) |
| `D(τ)`, `U`, `L`, `Ẽ`, `Δ`, `η`, `F_n`, `m^±`, `r` | `Σ min(p_k, τ)` and its LP bounds; rounded energy, grid, rounding radius, factors per structure; DOS bounds on `m(ε)`; `e^{2βη}` | D2 |
| `W(c)`                      | maximum live cost over a schedule — a candidate width          | D3      |
| `λ₂`, `α_n`                 | spectral gap of `Q_n`; adiabaticity `(t_{n+1}−t_n)·λ₂`         | C2      |
| `𝒫`                        | a partition of `S_n` that is Markov to within `ε`              | C2      |
| `ξ`, `μ`                    | occupations; growth intensity `μ(A, ξ, n)`                     | E       |
| `w_eff`                     | averaged face weight under fast coupling                       | E4      |
| `d(n,m)`                    | damping of the propagator on mass-zero signed measures         | F1      |
| `O`                         | observation operator                                           | F4      |
| `D`                         | maximum nesting depth                                          | G1      |
| `S1`–`S9`                   | the standing assumptions (S2 split into S2a, S2b)              | 1.6     |
| `G_n`                       | conflict graph on `E_n`; `S_n` = its independent sets          | 1.1     |
| `τ`, `L`, `s`               | hairpin evaluation cost; interior-loop size cap; multiloop automaton states (S2b) | 1.3 |
| `π_T`, `q_out`, `∂T`        | `π\|_T/π(T)`; rate of leaving `T`; inner boundary of `T`       | A1      |
| `λ_T`, `M`, `Γ_T`, `J`      | gap of `Q^T`; `max p(0)/π`; `Σ_{∂T} π q_out²`; computed leak rate | A1   |
| `ℓ_t`, `C_T^{(K)}`, `V_D`    | exit-attempt weight; spectrally localised constant; `Σ p_D²/π − m_D²` | A1′ |
| `F_z^{(K)}`, `C̃_T^{(K)}`, `TV_ν`, `D_{z,ν}`, `C^flux_T`, `C*` | fast-mode `L¹` profile; triangle-route constant; path length; boundary-state spread; flux constant; best possible constant | A1″ |
| `r_k`, `x′_k`, `M_k` | peeled bounded part, carried excess, peeling level in the cascade | A1″ |
| `ρ(e\|A)`                   | marginal reduction of storage cost by adding anchor `e`        | B2      |
| `χ²(p‖π)`                   | `Σ p²/π − 1`                                                   | C2      |
| `P′`, `P_f`, `W_𝓡`          | succinct and functional versions of P; representation width    | 2.2     |

Problems are cited as `A1`–`A5` (with `A1′`, `A1″`, `A1‴`), `B1`–`B3`, `C0`–`C3`, `D1`–`D3`, `E1`–`E4`, `F1`–`F5`,
`G1`–`G5`. Results are `Lemma 1`, `Lemma 2`, `Theorem 3`, `Corollary 3.1`, `Theorem 4`,
`Lemma 5` and `Corollary 1.1`; added in revision 2: `Theorem T1.1`, `Proposition T1.2`,
`Proposition 2.1`, `Theorem A1.1`, `Proposition A1.2`, `Corollary A1.3`, `Theorem A1.4`, `Corollary A1.5`, `Theorems A1.6–A1.8`, `Proposition A1.9`, `Theorem A2.1`,
`Proposition A2.2`, `Corollary A2.3`, `Proposition A4.1`, `Theorem B2.1`,
`Proposition C2.1`, `Theorems C2.2–C2.3`, `Proposition C2.4`, `Theorems C2.5–C2.6`, `Proposition C2.7`, `Theorem C2.8`, `Lemma C2.9`, `Lemma A1.10`, `Theorem A1.11`, `Proposition A1.12`, `Theorems A3.1–A3.2`, `Lemma A3.2′`, `Proposition A3.3`, `Lemma A3.4`, `Theorem C0.1`, `Proposition C0.2`, `Theorem B1.7`, `Proposition G1.4`, `Corollary G1.5`, `Proposition G2.1`, `Lemma G2.2`, `Theorem G2.3`, `Corollary G2.4`, `Theorem A4.2`, `Corollary A4.3`, `Proposition A4.4`, `Theorem A3.5`, `Corollary A3.6`, `Propositions G2.5–G2.8`, `Theorem G5.1`, `Propositions G5.2–G5.3`, `Lemma G5.4`, `Proposition G5.5`, `Lemma G5.6`, `Proposition G5.7`, `Propositions G5.8–G5.15′`, `Proposition G5.16`, `Theorem G5.17`, `Lemma G5.18`, `Proposition G5.19`, `Lemmas G5.20–G5.21`, `Proposition G5.22`, `Theorem B1.8`, `Propositions F2.1–F2.6`, `Proposition E1.1`, `Theorems E2.1, E4.1`, `Theorems F3.1, F3.4, F4.1, F5.1`, `Corollary F4.2`, `Theorem C3.1`, `Propositions C3.2–C3.3`, `Theorems B3.1–B3.2`, `Proposition C1.1`, `Propositions D3.1–D3.2`, `Theorem E3.1`, `Propositions E3.2–E3.3`, `Corollary F3.2`, `Propositions F3.3, F3.5, F3.6, F3.7`, `Corollary D1.1`, `Theorem D1.2`, `Lemma D1.3`, `Proposition D1.5`, `Theorems D2.1–D2.3`, `Propositions D2.4–D2.5`, `Theorem D2.6`, `Corollary D2.7`, `Theorems B1.1, B1.5`, `Propositions B1.2–B1.3`, `Lemma B1.4`, `Theorems A5.1–A5.3`, `Corollary A5.4`, `Proposition A5.5`, `Theorems B2.3–B2.4`, `Propositions G1.1–G1.3`, `Proposition F1.1`. The three structural facts of §3 are `T1` (the normalising
constant is polynomial-time), `T2` (the potential is additive across an arc) and `T3` (an
arc separates the ground set) — lettered `T` for tractability, so that they do not collide
with the problems of Group `G`.


---

## Appendix A. Verification scripts (`checks/`)

All scripts are self-contained Python (NumPy, SciPy) and use exact enumeration on small
instances. They test the statements; they do not replace the proofs.

| Script | What it checks | Result |
|---|---|---|
| `counting.py` | §1.2 table; growth constant | table reproduced; `γ = 2.28880` |
| `model.py` | toy face-additive model (stack / hairpin / interior / multiloop / exterior weights), enumeration, Metropolis generator, faces, regions | test bed |
| `check_structure.py` | Lemma 1, Corollary 1.1 (both directions), Lemma 2, Theorem 3, exhaustively over all words of length 2–9 on `{a, b}`, `θ ∈ {0, 1}`, every anchor set | 320,874 fibres, no failure (about 4 min) |
| `check_certificates.py` | Theorem A1.1 on random instances; Proposition A1.2 (both counterexamples); Theorem A2.1 and Proposition A2.2; Theorem 4 in `L¹`; Theorem D2.1 | all bounds hold; ratios as reported in §8 |
| `check_b2.py` | Theorem B2.1 (monotone, diminishing returns) | no violation in 16,167+ comparisons |
| `check_a1_local.py` | Theorem A1.4 on a 41-state trap chain (single window, two windows, DP-optimal windows) and on 216 toy-model cases | bound held in every case; numbers as in §8, A1′ |
| `diag_a1.py` | per-window breakdown of the windowed A1.4 certificate | locates the A1″ slack in the escape transient |
| `a1lib.py` | library: A1.1, A1.4, A1.6, A1.8 constants, `ℓ_t`, `B_χ`, DP windows, cascade (A1.7) | — |
| `check_a1_cascade.py` | A1.6 profiles monotone; cascade A1.7 vs A1.1 and windowed A1.4 on the trap chain; 96 toy-model cascades | all valid; ratio 5.0–7.6 with A1.6 |
| `check_a1_flux.py` | A1.8 profiles monotone; cascade with A1.8; 48 toy-model cases | all valid; ratio 3.3–5.1 |
| `check_a1_cstar.py` | lower bound on `C*` (Proposition A1.9) by alternating maximisation | `C* ≥ 2δ`; constants are 7.2× / 4.9× / 2.9× of it |
| `d2_cache.py` | enumerates the four D2 test words (`n = 14–18`) once, with per-structure weight factors; writes an `.npz` | `F_n ≤ n + 1` checked |
| `check_d2_lp.py <cache>` | Theorem D2.2 (moment LP, 1–8 orders) and Theorem D2.3(b) (DOS bounds, `Δ = 0.02, 0.005`) against exact `m(ε)`, with off-grid weights | every bound brackets the exact `m(ε)` |
| `check_d2_dos.py` | Theorem D2.3(a): the T1 recursion over `Z[z, z⁻¹]` reproduces the rounded-energy histogram | exact integer equality, 8 cases |
| `check_b1m.py` | B1.7: exact rank one with no crossing arcs (2 words); the crossing-flux certificate against B1.1 and the rank of the re-entry forcing on B1's words (3 cases, up to 5,549 states) | all hold; `σ₂/σ₁ < 2·10⁻¹³`; the certificate is 10–110× tighter than B1.1 for `t ≤ 1`; the forcing has relative rank-2 error ≤ `2.4·10⁻³` |
| `check_g1s.py` | G1.4: the rank of the density `p_t/π` across MPS and tree cuts (2 words, 2 starts); G1.5: the certified rank-one window of every prefix cut against the true one (3 words) | both hold; the density's rank is about the bond itself, so G1.4 is 10–25× loose; G1.5 is within 2–2.5× of the truth (median) |
| `check_g2.py` | G2.1 (exact, and above 200 other points of the polytope), G2.2, G2.3 and G2.4 on the moment-closure flow, three cases from quench starts | all hold; family error 3–7% in `L¹`; closure error 1.0–1.3× the family's at the peak; certificate 3.5–6× the truth early, vacuous in the middle |
| `check_a4t.py` | A4.2 and A4.3 on four parameter shifts of the toy model × three starts; A4.4 on tilted trees up to depth 10 | all hold; transient ≈ stationary sensitivity (≤ 1.5×), except a multiloop shift at 35×; trees reach 0.28 with `‖π − π′‖₁ ≤ 1.8·10⁻⁷` |
| `check_a3s.py` | A3.5: adjoint sensitivity against finite differences for 8 parameters × 2 starts × 2 observables; its limit is `−β Cov_π`; linear range at `η = 0.1` | all hold (worst relative error `1.4·10⁻⁵`); transient/equilibrium ratio up to 270×; one sign reversal; hairpin and exterior branch collinear |
| `check_g2g.py` | G2(γ): EM mixtures of `r` grammar laws fitted to `p_t` over the middle window; G2.6 Galerkin on temperature-ladder and snapshot spans | the certificate holds; fixed spans stay at 7–80%; the mixture fits include unfair tests (too many parameters), corrected in rev. 2.19 |
| `check_g2m.py` | G2(γ′): fair-test EM mixtures on words with 296, 1,422 and 4,713 states; the G2.7 projected mixture flow, `r = 1–3`, `β = 1, 2` | the certificate holds; fitted mixtures reach 1–2% worst case at `r ≤ 6`; the flow reaches 2.3–2.7·10⁻³ worst case and 4.8–8.6·10⁻⁴ median at `r = 3` (296 states) |
| `check_g2m.py` (part c) | G2.7, the fast flow on 1,422 states, `r = 1–4` | the certificate holds; worst-case error 0.146 / 0.041 / 0.035 / 5.5·10⁻³ for `r` = 1 / 2 / 3 / 4 |
| `check_g2p.py` | G2.8 and G2(γ‴): Kronecker-sum and dimension checks on a sealed two-domain word (1,764 states); free mixtures against products; decoupling of the joint flow; with a cross pair added (1,812 states), products and sums of products against free mixtures | the certificate holds; on the sealed word a product of 2-mixtures (126 params) matches a free 4-mixture (251), and a product of 3-mixtures is 9× better than a free mixture of equal size; with the cross pair, a sum of two products reaches 2.8·10⁻³ against 0.010 for the best free mixture tested |
| `check_g2t.py` | G2(γ⁗): Kronecker-sum check for three domains; product, flat sums of products, latent-label chain and free mixtures on a weakly coupled 3-domain word (1,814 states); a chain-length series `L = 2, 3, 4` (up to 1,913 states) | the certificate holds; on the 3-domain word a sum of 2 products reaches 1.5·10⁻³ against 2.7·10⁻³ for a free 6-mixture of larger size; in the series the needed sum length grows with `L`, and at `L = 4` the crossing set limits accuracy |
| `check_g2r.py` | G2(γ⁵): the sector decomposition (bijection; energy additive over blocks) on chains of 2–4 domains and the 3-domain word; the recursive family with products, sums of products and label chains per sector | the certificate holds; with a chain per sector the error is 0.9–1.3·10⁻³ for `L = 2, 3, 4` and 1.35·10⁻³ on the 3-domain word; certificate at `t = 0.1` of 2.3–8.2·10⁻³ |
| `check_g5.py` | G5: Gauss / Gauss–Radau brackets for the quench response of four observables on words with 32, 296 and 1,422 states, `k = 1–48` levels; the a priori order of G5.2 | the brackets hold at every time; a certified band below 10⁻² at all times needs 8, 32 and 32–48 levels, tracking `√κ` = 11, 52, 52 and not the number of states; G5.2 is conservative by about 2× |
| `check_g5m.py` | G5.3 for orders 0–1: the McCaskill-type recursion with outside weights by reverse differentiation; frame sums (G5.4); `m₀`, `m₁` for energy, arc count and a pair marginal; the level-1 certified bracket; words of 25 and 31 bases | everything agrees with enumeration (32–1,422 states) to 10⁻⁹–10⁻⁷; the bracket holds; 5.9·10⁶ states in 7 s; the quench `χ²` grows from 17 to 5.5·10⁶ over `n = 11–31` |
| `check_f3.py` | F3 on a three-region fibre (11 × 16 × 7 = 1,232 states) built afresh from its configurations: tilted generators against Kronecker sums (F3.1); survival for three "∃ a bad face" sets (F3.2); a committor by solve, region eigen-sum and time integral (F3.3); renewal first passage to a named configuration and to a 27-element product target (F3.4); singular values of killed laws on a 28 × 16 fibre (F3.5) | generators to 6·10⁻¹⁶; Feynman–Kac and survivals to 10⁻¹³; committor to 10⁻⁸; renewal to 4·10⁻¹¹ (one-element target) and 1.5·10⁻⁵ (27-element target); conjunctive killing has rank 3–10, "∃" killing rank 1 |
| `check_g5o2.py` | Lemma G5.6 and Proposition G5.7: `μ₂ = −𝓔(a, Qa)`, `μ₃ = 𝓔(Qa, Qa)` and `⟨g, Q²a⟩ = −𝓔(g, Qa)` as edge sums over explicit top-level branch sets, with branch types and parent faces summed by refined inside/outside tables; level-1 and level-2 brackets for `C(t)` and for the quench response; words of 25 and 31 bases | moments agree with enumeration to 10⁻⁸ (32–1,422 states); brackets hold; level 2 certifies `C(t)` to 10% 5–10 times longer at every size, including 5.9·10⁶ states (8.5 min); the quench window does not move |
| `check_f2.py` | F2 on the 1,232-state three-region fibre: separable expectations and MGFs (F2.1); the law of an integer arc-weighted count by convolution (F2.2); top-25 by frontier heap, modes of rank-2 and rank-3 mixtures by Minkowski-sum hulls, MAX-DICUT as a mode (F2.3); steepest descent with held anchors against region descents, and unrestricted descent on hairpin-anchored and stack-anchored fibres (F2.4) | all match the expanded fibre law; 16–67 hull points against 1,232 states; held-anchor basins factorise on every start; unrestricted descent leaves the fibre from every start with hairpin anchors and from none with stacked anchors |
| `check_e.py` | Group E on an exact coupled toy (blocks of two free positions with face-local energies): exclusion and laminarity, Theorem 3 on a fibre anchored by an arc and a block (E1.1); averaged generator, face-additive effective weight, error against `ε` and the a posteriori certificate (E4.1); endogenous growth, the size-biased conditional equation, self-adjoint diagonal blocks, and fibre factorisation with exterior-only growth (E2.1) | Kronecker sum to 10⁻¹³; averaging error linear in `ε` (error/`ε` = 0.001–0.007) and below a certificate 10–45 times larger; conditional equation to 1.2·10⁻¹²; size bias 0.072 in total variation |
| `check_g5d.py` | G5.8, the uniformization bracket: on 32, 296 and 1,422 states against the exact response and against the L2 bracket of G5.7; the window against `K` up to 96; at 25 bases with recursion-only moments and range bounds | the bracket holds everywhere; the window is `≈ 0.8K/Λ`; at 25 bases (`χ² = 10⁶`) it is `t ≤ 8·10⁻³–10⁻²` against L2's `t ≤ 1–2·10⁻³` |
| `check_f2b.py` | F2.5: Lawler–Murty top-25 at rank 2 and 3 against the sorted fibre law (1,232 states); F2.6: the signed rank-3 exact-cover reduction in exact rational arithmetic on 12 instances | all match; 39–44 constrained-mode calls against the bound of 73; `max p = U² + R²` exactly when an exact cover exists |
| `check_f3b.py` | F3.6: entry-count bounds (first moment, second moment by a two-time quadrature, renewal ratio) for the singleton and 27-element conjunctive targets on the 1,232-state fibre, against the killed fibre chain | all bounds hold; `E[M_t]` matches the fibre to 10⁻⁵; to within a few per cent for `t ≤ 1`; at `t = 20` the singleton is bracketed in [0.35, 0.70] around 0.46 |
| `check_f4.py` | F4.1: observable dimensions of single- and two-region readouts on the 1,232-state fibre against `1 + Σo_a + Σo_a o_b`; identical readouts from laws with equal marginals; F4.2: the Gramian as a direct sum of region Gramians; observable dimensions with exact data and with noise for arc and per-position readouts on 32, 296 and 1,422 states; linear-programming ranges from one equilibrium snapshot | 31 and 310 exactly as predicted; readouts agree to 7·10⁻¹⁷; spectra agree to 8·10⁻¹⁶; 1,301 of 1,422 directions observed with exact data, 45–71 above 10⁻⁸ |
| `check_f5.py` | F5.1: the law at completion by level solves against the long-time joint chain; Markov-kernel property; the residual certificate under inexact solves; comparison with the deterministic schedule and with Gibbs | 2·10⁻¹⁵; certificate tight (error 0.15, 1.3·10⁻⁴, 10⁻¹⁶); TV 0.035–0.043 from the deterministic schedule, 0.73 from Gibbs |
| `check_c3.py` | C3.1: signature classes on a word with two crossing anchors; products and Kronecker sums under three per-class rules; C3.2: global budget, `Z` by crossing polynomials and the transient rank; C3.3: up to 2 anchor-crossing arcs as blocks of products | exact products (252, 648, 720); generators to 10⁻¹³; `Z` to 10⁻¹⁰; rank 8–9 in the transient and 2 at equilibrium; 893 blocks covering 58,174 configurations |
| `check_b3.py` | B3.1: class-lattice and level-set lower bounds against exact barriers (union-find) from the unfolded state and from 11 local minima, 17,064 pairs; B3.2: flux certificate for barrier sets and their supersets at `β` = 1 and 3; D3.1: a-priori width bounds against the true width | `B₂` exact in 95%; local minimum to native gap 0.73 against 3.22; all leaks within certificate; width 14 against an a-priori 89 |
| `check_e3.py` | E3.1–E3.3: four rate families (reversible, circulation-driven, helix-end driven, directional ratchet); entropy production; Kronecker sum and product stationary law on the reflecting fibre; conditional mutual information and the gap between conditioning and restriction | Kronecker sum and product for all four (4·10⁻¹⁴); circulation keeps Gibbs to 10⁻¹¹ at entropy production 10.8; ratchet: `I` = 1.6·10⁻⁴, gap 0.011 |
| `check_tighten.py` | F3.7: product of region first-passage laws against the exact conjunctive first passage for both targets, `t ≤ 40`; D3.2: least barrier set with exit probability at most `ε`, by bisection, at `β` = 3 and 1 | bound within 12% at all times; certified sets 15–30% smaller than B3.2's, still 30–50 times the true width at `β = 3` |
| `check_g5mw.py` | G5.9–G5.11: computable and sharp `Λ` and the window at `K` = 3, 12, 48; the entropy-production bound with exact and computable inputs; the Donsker–Varadhan envelope from two partition functions and the window with the entropic tail; entropic against L2 ranges given `KL(p_t‖π)` | `Λ` 8.15 against `\|E\|` = 38 stretches the `K = 48` window from 0.89 to 4.5; the entropic tail halves the width; the entropic range beats L2 at every time; entropy production is 10–30 times too large in computable form |
| `check_maxexit.py`, `check_maxexit2.py` | G5.12: the exact face recursion for the largest exit rate against enumeration on 11, 15 and 17 bases; G5.13: the polynomial run recursion against the exact one up to 35 bases, timings to 60 bases, and the `K = 3` window at 25 bases with the sharp `Λ` | exact match on all words; bound = exact up to 35 bases; 47 s at 60 bases; window `8·10⁻³` → `2·10⁻²` |
| `check_kap.py` | G5.22: the fully recursive certificate on prefixes of the G5 word (9–17 bases) at `β` = 1 and 2; recursive against exact exit constants by block kind and segment length; spread of exit weights; leaf-size sweep | sound at every size; 0.24 → 2.9·10⁻⁷ (`β` = 1) and 0.28 → 1.3·10⁻⁸ (`β` = 2); `U`-block exit constants over by about 5× per position; spread median 2.3–3.3 against spikes 8–94 |
| `check_gap.py` | G5.18–G5.21: the star recursion over segment chains on prefixes of the G5 word (9–17 bases) at `β` = 1 and 2, with plain and exact weighted constants and a Lehmann alternative; G5.20 on every product block; G5.21 at every node | all bounds hold; plain recursion 10⁻²–10⁻¹² of the true gap, compounding; weighted 0.006–0.66, not compounding; G5.20 within 2× (median 1.00); G5.21 median 2.3–2.8× per step |
| `check_g5f.py` | G5.16: `log(1 + χ²)` from three partition functions, the `KL` envelope against the true `KL(p_t)` and G5.14, the certified start of the long end; G5.17 on top-level arc blocks with region-tensorised constants, and with light blocks merged | G5.16 certifies at 3.4× the true time (G5.14: 16×); G5.17's local constants 3–4.5× better, coupling 200–500× worse |
| `check_b1o.py` | B1.8 on B1's nine one-sided cases: explicit rank-1 (`v`) and rank-2 (`v`, `π_out`) approximants against their certificates, the exact inner factors by variation of constants, SVD errors, and B1.5's `∫ω` | every certificate holds (quadrature slack `10⁻⁷`); rank 2 certified to 2.6·10⁻⁵–6.7·10⁻³, flat in region size |
| `check_c2c.py` | C2.8: the corrector certificate against the exact worst case over all starts (point masses) for basins and 12, 4 and 2 cores at `β` = 2 and 3; where the worst case arises in time and space; surrogate committors by relaxation sweeps, with C2.6–C2.8 at each sweep count | certificate holds for every start, 2.3–13× loose for cores; two cores certified to 3% at `β = 3`; 30 sweeps reproduce the 12-core committors; uncored basins detected |
| `check_g5z.py` | G5.14–G5.15′: entropy decay from the gap against the true `KL(p_t)`; the plain and weighted decomposition gap bounds for basins merged at four barrier levels; Kato–Temple gap from 12 cores; the certified start of the long end against the true one | all bounds hold; weighted decomposition 0.26–0.49 of the true gap (plain form 0.005–0.08); long end certified at 16–61× the true time |
| `check_c2b.py` | C2.5–C2.7: committors for 12, 4 and 2 cores at depths 0 and 1 against basin lumping, at `β` = 2 and 3; Ritz rate and Kato–Temple bracket against the true `λ₂`; crude and mode-resolved indices; certificate against the exact milestoning observable from core and quench starts | Ritz rate exact to 4–5 digits for 12 cores; Kato–Temple lower bound within 0.3%; errors from improbable starts 0.002–0.03 (basins 0.5–0.7); certificate holds everywhere, ≤ 1.7·10⁻³ from probable starts |
| `check_c2.py` | C2.2–C2.4: the Duhamel lumping certificate (`L²` and entropy forms) against the exact aggregate for steepest-descent basins at `β` = 2 and 3, from local-equilibrium starts in every block and from a quench, with restarts; true against lumped slowest rate; greedy agglomeration by the index | certificate holds everywhere, 30–60× loose from probable starts; lumped slow rate 2.16–2.48× too fast; worst error 0.6–0.8 at every block count |
| `check_c0.py` | C0: C0.1 on a two-state chain (tightness), on the binary-choice cascade (C0.2), and on Metropolis against Glauber for four toy instances and three starts | all hold; ratio 0.49–0.74 on two states; the cascade reaches 1.15 at depth 8; toy-model discrepancy 0.5–5% raw, ≤ 3% after one global rescaling |
| `check_a3.py` | A3: the exact dual-weighted identity (A3.1), the identity A3.2′, the A3.2 enclosure for two dual shells, and the gradient certificate A3.3 with A3.4, for arc and open-chain observables, from unfolded and relaxed starts | all hold; the corrected value is accurate to `10⁻⁷`–`3×10⁻²` with a disconnected `T`; A3.3 on `T*_2` stays at 0.19–1.7 to `t = 10⁶` against 540–8×10⁵ for the `L¹` cascade |
| `check_a1t.py` | A1‴: true truncation error against the cascade, the energy certificate A1.11 (to `t = 10¹²`) and the shell certificate A1.12, from unfolded and relaxed starts; Lemma A1.11(a) at every time | all hold; the cascade plateaus 50–1,000× above the running maximum; the shell is 10–20× below the cascade; only A1.11 converges, to `2δ` from relaxed starts, at rate `t^{−1/2}` |
| `check_d1.py` | D1: the D1.2 sandwich and retirement cap (all pairs `t ≥ t_r`), D1.3 monotonicity, the D1.5 inertia certificate and forecast, and the A1.7 cascade as `δ_a`, from unfolded and quenched starts | all hold; the D1.2 test retires at the exact time; the forecast is ≤ 2.5× late; the cascade `δ_a` stays at 0.26–2 |
| `check_g1.py` | G1: block-diagonality of the equilibrium prefix-cut matrix in the crossing number, with exact block ranks (G1.1); the G1.3 construction; `ε`-rank over time across MPS and tree cuts, from unfolded and quenched starts | all hold; transient peak 1.2–6× equilibrium; the equilibrium winner was the transient winner in 9 of 10 pairs (one tie) |
| `check_b2iii.py` | B2(iii): the B2.3 gadget, where `f` equals the anchor count plus the Motzkin number of the free positions (part 1); face additivity of `f` and `log π(Φ_A)` on every subset of `E_ε`, and Pareto DP against brute force (part 2) | all hold: 64 gadget sets; 30,834 subsets; DP = brute force in 33 cases |
| `check_a5.py` | A5: bracket A5.1 on random signed tensors (part 1); A5.1, A5.3 and the term-by-term bound on 576 weighted-SVD truncations of B1 fibre laws (part 2); cascade A5.2 with and without decay (part 3) | all hold; `U` within 1.16× of the true error; cascades 2–479× with decay |
| `check_b1.py` | B1: Theorem B1.1, Propositions B1.2–B1.3 at 33 times on 18 (word, anchor) cases; one-sidedness (Lemma B1.4); `∫ω` of Theorem B1.5; SVD ranks 1–3 | all bounds hold (594 points); worst rank-1 error `2.5·10⁻³` (one-sided) and `3·10⁻²` (two-sided); rank `1 + k` within `2·10⁻⁵` |
| `check_d2_anchor.py` | D2(ii): D2.6 over every anchor set (part 1); optimum over subsets of `E_ε` and greedy (parts 2, 4); D2.7 sandwich (part 3); D2.4 against exhaustive allocation | all hold; optimum `A = ∅` on all 126 random cases; up to 2× on designed two-domain words; greedy always optimal |

Not tested numerically: Theorem T1.1 (it is the standard recursion), Proposition T1.2 (a
reduction), and Propositions A4.1, C2.1 and F1.1 (one-line consequences of contraction
inequalities).

## Appendix B. Revision history

Revision 3 moved the following out of the main text. It is kept verbatim apart from ordering.

### B.1 Revision notes, in order

*Revision 2.1* adds Theorem A1.4 and Corollary A1.5, which localise the A1 certificate (problem A1′).

*Revision 2.2* adds Theorems A1.6–A1.8 and Proposition A1.9, which tighten its constants (problem A1″).

*Revision 2.3* adds Theorems D2.2 (moment LP) and D2.3 (density of states), which close D2(i).

*Revision 2.4* adds Propositions D2.4–D2.5, Theorem D2.6 and Corollary D2.7, which make D2(ii) exact at equilibrium.

*Revision 2.5* adds Theorems B1.1 and B1.5, Propositions B1.2–B1.3, Lemma B1.4 and Conjecture B1.6, on the rank of the law across a separator event (B1).

*Revision 2.6* adds Theorems A5.1–A5.3, Corollary A5.4 and Proposition A5.5, which give certificates for signed low-rank laws (A5).

*Revision 2.7* adds Theorems B2.3 (hardness for explicit laws) and B2.4 (exact selection at equilibrium), which answer B2(iii).

*Revision 2.8* adds Propositions G1.1–G1.3 and measurements of bond dimensions under the dynamics (G1).

*Revision 2.9* adds Theorem D1.2 (gap-free retirement), Lemma D1.3 and Proposition D1.5 (gap certificate by inertia), and corrects the practical status of Corollary D1.1 (D1).

*Revision 2.10* adds Lemma A1.10 (monotone certificates cannot converge), Theorem A1.11 (a converging energy certificate from `T`-data) and Proposition A1.12 (the one-shell certificate), for A1‴ at long horizons.

*Revision 2.11* adds Theorem A3.1, Lemma A3.2′, Theorem A3.2, Proposition A3.3 and Lemma A3.4 (goal-oriented certificates, A3).

*Revision 2.12* adds Theorem C0.1 (uniform-in-time rate comparison) and Proposition C0.2 (C0).

*Revision 2.13* adds Theorem B1.7 (interval seal) and the crossing-flux account of B1's middle window (B1).

*Revision 2.14* adds Proposition G1.4 (a negative result) and Corollary G1.5 (the certified rank-one window of a cut) (G1).

*Revision 2.15* adds Proposition G2.1 (exact convex form of equilibrium on the hyperflow polytope), Lemma G2.2, Theorem G2.3 and Corollary G2.4 (relative-entropy tracking certificate) (G2).

*Revision 2.16* adds Theorem A4.2, Corollary A4.3 and Proposition A4.4 (transient sensitivity to the energy parameters, A4).

*Revision 2.17* adds Theorem A3.5 (adjoint parameter sensitivity of observables) and Corollary A3.6 (A3, A4).

*Revision 2.18* adds Propositions G2.5–G2.6 and measurements of enlarged families (G2(γ)).

*Revision 2.19* adds Proposition G2.7 (the projected moving-mixture flow), fair tests of mixture families, and corrects revision 2.18's mixture fits (G2(γ′)).

*Revision 2.20* runs the G2.7 flow on a 1,422-state fair-test word, and finds that its accuracy tracks the parameter fraction (G2(γ″)).

*Revision 2.21* adds Proposition G2.8 (sealed intervals decouple the projected flow) and tests products and sums of products of moving mixtures on a two-domain word (G2(γ‴)).

*Revision 2.22* tests nested products (flat sums of products and a latent-label chain) on words with three and four domains, and a moving grammar law on the crossing set (G2(γ⁗)).

*Revision 2.23* adds the recursive (sector) family over a chain of cuts (G2(γ⁵)), status notes on G3, G4 and G5 (G5 untouched; a route is recorded), and an overall status paragraph in §8.

*Revision 2.24* answers G5 for the reversible model: Theorem G5.1 (certified Mori–Lanczos truncation), Proposition G5.2 (an a priori order from `λ₂` and `λ_max`) and Proposition G5.3 (the moments, sketch). The order needed grows like `√κ`, independent of `|S|`.

*Revision 2.25* implements the moment recursion of G5.3 for orders 0–1 (Lemma G5.4, frame sums), checked exactly against enumeration and run on a 5.9·10⁶-state word, and records a second obstruction, the extensive `χ²` of a quench (Proposition G5.5).

*Revision 2.26* answers F3. Path functionals factorise on a fibre exactly when they are face-local (Feynman–Kac, Theorem F3.1; first passage to "∃ a bad face" sets and competing risks, F3.2–F3.3). First passage to a conjunctive target, including any named configuration, reduces to a Volterra equation on the target alone (renewal, F3.4). Conjunctive killing cannot be held as a product (F3.5). The headline claim is restated accordingly.

*Revision 2.27* takes G5 past order 1. Every equilibrium (`a`–`a`) and mixed (`g`–`a`) Mori moment is a sum over single moves (Lemma G5.6); only `⟨g, Q^m g⟩`, `m ≥ 2`, is two-point. Order-2 and order-3 moments are checked exactly and run at 5.9·10⁶ states. Level 2 lengthens the certified window for equilibrium autocorrelations 5–10 times at every size, but does not help a large quench, where `χ²` dominates (G5.7).

*Revision 2.28* answers F2 for product and fixed-rank laws (F2.1–F2.4): separable functionals cost `O(Σ_a |T_a|)`; the law of a face-additive functional is a convolution (pseudo-polynomial; `#P`-hard in general); the mode is polynomial at fixed nonnegative rank and NP-hard as the rank grows; basins factorise while the anchors hold, which corrects the F2 table.

*Revision 2.29* opens Group E. Under exclusion, blocks are automatically laminar with arcs (E1.1), and face-local block energies keep Lemma 2. Fast occupations average to a reduced model to which all of §4 applies, with an `O(ε(1+t))` certificate computed from the reduced solution (Theorem E4.1). An endogenous schedule gives a block-triangular linear system with self-adjoint diagonal blocks, a size-biased conditional law, and sealing intact when the growth rate sees only the exterior (Theorem E2.1).

*Revision 2.30* removes `χ²` from the quench bracket. Uniformization against the starting law, with the tail paid for by the range of the observable, gives a bracket whose width is `P(Pois(Λt) ≥ K)·osc A` (G5.8). `K = 3` needs only the moments of revision 2.27. At 25 bases it certifies 4–8 times further than the L2 bracket. The window grows as `≈ 0.8K/Λ`, so the obstruction moves from exponential cost in `n` to linear cost in `t`.

*Revision 2.31* closes two F2 items. Top-`k` at fixed nonnegative rank is polynomial, by Lawler–Murty partitioning over product supports (F2.5). At signed rank 3 the mode is NP-hard in the strong sense, by a prime-product reduction from exact cover (F2.6), which shows that the laws of A5 and B1 make the mode a genuinely hard query.

*Revision 2.32* bounds first passage to a conjunctive target from both sides without a renewal solve. Paley–Zygmund on the entry count gives the lower bound; Markov's inequality and a renewal ratio give the upper (F3.6). Both cost `Σ_a |T_a|` per time point. They certify to a few per cent while the expected entry count is at most about 0.3, and the lower bound stays informative after that.

*Revision 2.33* answers F4 and F5. On a fibre, readouts of at most `k` regions observe at most the `k`-region marginals at every time, so additive readouts can never test the product claim (F4.1), and readout design separates by region (F4.2). Off a fibre the obstruction is numerical: with readout noise around 10⁻⁴, arc readouts determine 45–71 of 1,422 directions. The law at completion of synthesis is a chain of Markov kernels with an additive residual certificate (F5.1).

*Revision 2.34* answers C3 for fixed anchors. Grouping positions by the set of anchors containing them generalises Lemma 1 verbatim to crossing anchors and to any rule inside a class (C3.1). A global crossing budget gives `C(q+R, R)` products at equilibrium but couples the dynamics (C3.2). Up to `q` anchor-crossing arcs give `n^{O(q)}` blocks of products, which is the T1 analogue for bounded crossing (C3.3).

*Revision 2.35* answers B3, C1 and D3. The bottleneck over the lattice of distance classes to the start and the target is a polynomial-time lower bound on the barrier. It is exact in about 95% of pairs and cuts the local-minimum-to-native gap from 3.2 to 0.7 (B3.1). A flux certificate covers any retained set built from it (B3.2). So barrier hardness does not transfer to P along the natural route; what remains is the width (C1.1). The width has computable a-priori upper bounds, 89 against a true 14 on the test case, but no a-priori transient lower bound (D3.1).

*Revision 2.36* answers E3 as far as a criterion goes. On a fibre, local rates give a Kronecker sum and a product stationary law with no reversibility needed (E3.1). Off a fibre, the Gibbs face product is stationary exactly when a local relative flux is divergence-free, which admits strongly driven examples (E3.2). Driving with a cycle affinity breaks the equality of conditioning and restriction, so conditionals given an anchor stop being products (E3.3).

*Revision 2.37* tightens two items. First passage to a conjunctive target is at most the product of the region first-passage laws (F3.7). That bound is within 12% at all times, and with F3.6 it closes F3's long-time gap. An a-posteriori exit certificate on barrier sets gains only 15–30% (D3.2), which locates D3's remaining gap in the shape of the barrier family rather than in the certificate.

*Revision 2.38* works on G5's middle window. A Donsker–Varadhan envelope, with every input from T1, bounds the quench response at all times with no `χ²`, and halves the width of the uniformization tail (G5.9). The uniformization rate is the main lever: the true largest exit rate is 4.7 times below `|E|` and stretches the window by the same factor, but computing it needs the maximum of a functional that is not face-additive (G5.10). The long-time end needs only an entropy-decay rate, because relative entropy is extensive where `χ²` is exponential (G5.11).

*Revision 2.39* makes the largest exit rate computable. The exit rate splits over faces and parent counts, so its maximum is an exact recursion over faces (G5.12). Treating multiloop runs class by class makes it a polynomial upper bound, which matched the exact value on every word where both were computed (G5.13). At 25 bases it stretches the uniformization window 2–2.5 times, but `|E|/Λ*` falls to 1.17 at 60 bases, because the worst state sets the rate.

### B.2 Results by revision

**New results.**

| Result | Problem | Status |
|---|---|---|
| Theorem T1.1 / Proposition T1.2: exact scope of T1 | T1 | closed |
| Lemma 1, two-line proof; converse of Corollary 1.1 proved | §4 | closed |
| Proposition 2.1: lower bound on output size; P is infeasible as posed | P, C1 | closed, and P reframed |
| **Theorem A1.1**: a uniform-in-time, fully computable bound for the reflecting truncation; **Proposition A1.2**: two counterexamples showing that neither the global gap nor the concentration of the initial law can be dropped; Corollary A1.3: windowed hybrid certificate | A1 | **largely resolved** |
| **Theorem A1.4** (rev. 2.1): localised certificate. Excess density is charged by the computed exit-attempt count `ℓ_t`; slow modes of the reflecting chain cost only their oscillation on `∂T`; a `χ²` branch is added. Corollary A1.5: the literal graph-distance form | A1′ | **resolved** |
| **Theorems A1.6–A1.8** (rev. 2.2): a triangle-route constant, the cascade certificate (bounded-density mass is peeled off once and never recharged), and flux integration by parts; **Proposition A1.9**: the benchmark `C*` for any constant | A1″ | **largely resolved**: on the trap benchmark the gap to the true error falls from ≈ 400× to 3–5×; two factors of 2–3 remain (A1‴) |
| **Theorem A2.1**: the frozen-separator defect is bounded by `2∫Φ(p^A)`, computable at two-region cost (Proposition A2.2); Corollary A2.3 gives a uniform-in-time version | A2 | **resolved** (the conjecture holds, with a factor 2) |
| Proposition A4.1: stationary sensitivity to `w` grows with `n` | A4 | half resolved |
| **Theorem B2.1**: storage cost has diminishing returns (supermodular) and is monotone | B2(ii) | resolved; the greedy guarantee still does not follow, and the reason is given |
| Proposition C2.1 and Corollary D1.1: computable adiabaticity and retirement tests built from A1.1 | C2, D1 | resolved up to A1's factor `M` |
| **Theorem D2.1**: a two-sided Rényi sandwich for `m_n(ε)`, both sides computable from `Z(αβ)`; identified with smooth Rényi entropy | D2(i) | resolved (the constant is explained) |
| **Theorem D2.2** (rev. 2.3): moment-LP bounds on `m(ε)` from a few `Z(αβ)`; **Theorem D2.3**: T1 over a polynomial semiring gives the rounded density of states, and with it `m(rε) ≤ m⁻ ≤ m(ε) ≤ m⁺ ≤ m(ε/r)` for any `r > 1`, in time polynomial in `n` and `1/ln r` | D2(i) | **closed**: a handful of orders leaves 2–5× (LP); the density of states brackets `m(ε)` within a few per cent |
| **D2(ii)** (rev. 2.4): exact equilibrium cost `OPT(ε)` of anchored representations; exact allocation by greedy merge (D2.4); floor `e·ln m(ε)` (D2.5); every feasible anchor lies in the non-crossing set `E_ε = {π(e) ≥ 1−ε}` (D2.6), so `E_ε = ∅` ⇒ anchoring cannot help | D2(ii) | **solved at equilibrium up to a search over subsets of `E_ε`**; polynomial search over the forest `E_ε` open |
| **B1** (rev. 2.5): rank one is certified at both ends of time (B1.1). Mass that never left stays rank one unless the break rate is non-additive (B1.2). Re-entry is the only other channel, with explicit flux `π r G` (B1.3). Rank 2 for one-sided rates up to local equilibrium (B1.5); measured `ε`-rank `1 + k`, independent of region size (Conjecture B1.6) | B1 | **partly answered**: no certificate for the middle window |
| **A5** (rev. 2.6): product bracket `L ≤ ‖x‖₁ ≤ U` for signed low-rank tensors, exact on rank one, computable at low-rank cost (A5.1); cascade with `L¹`-contraction plus gap decay (A5.2); weighted truncation with discarded-`σ` certificate (A5.3); the §5.1 factorised term is bounded by `m·√χ²` (A5.4); the sum of absolute coefficients arises only from factor-wise propagation (A5.5) | A5 | **resolved**; summing over a trajectory still loses cancellation between steps |
| **B2(iii)** (rev. 2.7): exact separator selection is NP-hard, and hard to approximate within `2^{n^{1−δ}}`, for explicit sparse laws, even for `ε < 1/2` (B2.3). At equilibrium, `f` and `log π(Φ_A)` are face-additive over the forest `E_ε`, and a Pareto DP is exact, polynomial for a bounded number of helices (B2.4) | B2(iii) | **answered**: no for transient laws, yes (FPT in leaves) at equilibrium |
| **G1** (rev. 2.8): at equilibrium the cut matrix is block-diagonal in the crossing number, with block rank `≤ r^{h+1}ρ_R^h` (G1.1); an anchor's tree cut is B1's fibre matrix up to the broken mass (G1.2); `ε`-rank `≤ min(m_L, m_R)` (G1.3). Measured: neither MPS nor tree dominates; the transient peak is 1.2–6× equilibrium; the equilibrium winner predicted the transient winner | G1 | **partly answered** |
| **D1** (rev. 2.9): retire when the exactly computable `‖q̂_a − π_a‖₁` is small; the error is capped at `δ_a(t_r) + R_a(t_r)` forever (D1.2), no gap needed; for forecasting, `λ₂` is certified by the inertia of one `LDLᵀ` factorisation (D1.5). Measured: the test retires at the exact time; the bottleneck is A1's long-horizon truncation certificate | D1 | **answered** (bottleneck moved to A1‴) |
| **A1‴** (rev. 2.10): every certificate nondecreasing in `t` is at least the running maximum of the true error, so none converges after a transient peak (A1.10); an energy certificate from `T`-data alone converges, to `2P̄(∞)` (= `2δ` from relaxed starts), at rate `t^{−1/2}/λ_T` (A1.11), and certifies full-chain relaxation to a floor; a one-shell certificate credits returns exactly (A1.12). Measured: shell 10–20× below cascade; energy alone converges | A1‴, D1 | **partly answered** (rate open) |
| **A3** (rev. 2.11): the functional error is the primal boundary flux weighted by the adjoint's edge differences (A3.1); the dual-weighted estimate equals the primal on the larger set `T*` (A3.2′), so the adjoint's retained set is larger, not smaller; certified second-order remainder (A3.2); a gradient certificate depending on `f` only through `Var_π f` and `E(f)`, growing only like `√(δ′t)` via certified observable relaxation (A3.3, A3.4) | A3 | **answered** (negative on cost; positive on certificates) |
| **C0** (rev. 2.12): `sup_t ‖p_t − p′_t‖₁ ≤ (σ−1)/(2√σ) · √χ²(p_0‖π)` for any two reversible rate rules with edge ratio in `[1/σ, σ]` (C0.1); no bound free of the initial law (C0.2); Metropolis vs Glauber has `σ = √2` after a free global rescaling. Measured: 0.5–5% on the toy model | C0 | **answered** |
| **B1** (rev. 2.13): an interval with no crossing arcs is autonomous, anchor or not; then the law is exactly rank one at all times (B1.7(ii)). In general the crossing flux replaces the break flux in B1.1's certificate (10–110× tighter early). The middle-window rank is a crossover into the crossing set | B1 | **partly answered** (B1.6 open) |
| **G1** (rev. 2.14): from a product start, any cut with an affine enclosing face has bond 1 while `2∫Φ_C ≤ ε` (G1.5), within 2× of the truth. Factoring out `π` does not reduce the transient rank (G1.4) | G1 | **partly answered** |
| **G2** (rev. 2.15): equilibrium is exactly a concave program on the `O(n⁴)` hyperflow polytope (G2.1). The moment-closure flow on it tracks `p(t)` to 3–7% in `L¹`, near the family's best; a relative-entropy certificate (G2.3/G2.4) holds but is tight only at the ends of time | G2 | **equilibrium answered; transient partly** |
| **A4 transient** (rev. 2.16): transient sensitivity to the energy is not controlled by stationary sensitivity (A4.4: a factor of `10⁶` on tilted trees; 35× for a multiloop parameter on the toy model). Gap-free a priori bound `2(σ−1) min{N(t), √(q*Γt)}` (A4.2) | A4 | **answered** (uniform-in-`t` form open) |
| **Sensitivity** (rev. 2.17): exact adjoint formula for every parameter's effect on an observable along the trajectory, at the cost of one forward and one backward solve (A3.5), certifiable on truncations (A3.6). Kinetic sensitivities can reverse the sign of thermodynamic ones and reorder the parameters | A3, A4 | **new** |
| **G2(γ)** (rev. 2.18): mixtures of moving grammar laws improve on `E_G` [corrected in rev. 2.19]; fixed linear spans with certified Galerkin (G2.6) do not. What remains is a certified dynamic for moving mixtures | G2 | **narrowed** |
| **G2(γ′)** (rev. 2.19): Fisher-projected flow of a moving `r`-mixture of grammar laws (G2.7), needing no knowledge of the true solution and certified by G2.3/G2.4. At `r = 3` it reaches `2.7·10⁻³` worst case and `4.8·10⁻⁴` median (296 states), 26–69× better than single-family closure. Whether few components suffice as `n` grows is open | G2 | **partly answered** |
| **G2(γ″)** (rev. 2.20): on 1,422 states the flow reaches 5.5·10⁻³ worst case at `r = 4`. Its accuracy tracks the fraction of the simplex the mixture spans, not `r`, so a bounded number of free components probably does not suffice as `n` grows; a structured product over sealed intervals is proposed | G2 | **leans negative** |
| **G2(γ‴)** (rev. 2.21): on a sealed interval the projected flow decouples exactly (G2.8), so products of per-domain mixtures cost `k·r` where free mixtures cost `r^k`; measured 9× better at equal size. Under weak coupling a short sum of products ("never crossed / recently crossed") reaches 2.8·10⁻³, 4× better than larger free mixtures | G2 | **answered on this instance** |
| **G2(γ⁗)** (rev. 2.22): on a weakly coupled 3-domain word two products still suffice (1.5·10⁻³); under stronger coupling the sum length grows with the number of cuts, and a rank-2 latent chain matches the best flat sum; the crossing set needs its own product structure once it holds much mass | G2 | **partly answered** |
| **G2(γ⁵)** (rev. 2.23): the state space is a disjoint union over crossing patterns of products over blocks; a family with a label chain in every sector keeps the error at 0.9–1.3·10⁻³ for chains of 2–4 domains (against 8.4·10⁻³ at `L = 4` before), and its certificate at `t = 0.1` is 5–15× tighter. Its parameter count still grows like `2^{L−1}` | G2 | **partly answered** |
| **G5** (rev. 2.24): the Mori–Zwanzig kernel for observables of the reversible model is completely monotone; truncation at `k` levels is Lanczos / Gauss quadrature, with certified Gauss–Radau brackets at every time (G5.1), and an a priori order from `λ₂, λ_max` alone (G5.2). Measured: the order for 10⁻² grows like `√κ` (8, 32, 32–48 levels for `√κ` = 11, 52, 52), independent of the number of states; any fixed order fails on the middle window. Moments are face-additive expectations, sketched at `n^{O(j)}` (G5.3) | G5 | **answered** (positive on certification and size independence; negative on low order) |
| **G5.3** (rev. 2.25): the Mori moments of orders 0–1 by a recursion that never enumerates `S_n` (frame sums, G5.4), exact against enumeration and run at 5.9·10⁶ states in 7 s; certified level-1 brackets. Second obstruction: the quench `χ²` is extensive (G5.5), multiplying every `L²(π)` bound by 10²–10³ at `n` = 25–31 | G5 | **implemented for orders 0–1** |
| **G5.6–G5.7** (rev. 2.27): all `a`–`a` and `g`–`a` Mori moments are sums over single moves; only `⟨g, Q^m g⟩` (`m ≥ 2`) is two-point. Orders 2–3 implemented and exact; level-2 brackets certify equilibrium autocorrelations 5–10 times longer at up to 5.9·10⁶ states; a quench bracket that needs no `⟨g, Q^m g⟩` gains nothing, because `χ²` dominates | G5 | **(α′) resolved**; large quenches still blocked by `χ²` |
| **G5.8** (rev. 2.30): a quench bracket with no `χ²`, by uniformization, whose width is `P(Pois(Λt) ≥ K)·osc A`; `K = 3` is free given G5.6; the window is `≈ 0.8K/Λ` | G5 (δ) | **answered for short times**; the middle window needs `j`-move cluster recursions |
| **G5.9–G5.11** (rev. 2.38): entropic envelope and tail from T1 with no `χ²`; the true largest exit rate as the main lever (about 5 times); the long-time end needs only an entropy-decay rate | G5 (ζ) | **reduced** to (ζ′) a modified log-Sobolev lower bound or (ζ″) the cluster recursion at large `j` |
| **G5.12–G5.13** (rev. 2.39): the largest exit rate by an exact face recursion, and a polynomial upper bound that matched it on all words tested; the uniformization window gains 2–2.5 times at 25 bases, less at larger sizes | G5 (ζ), from G5.10 | **answered** (the recursion); its gain fades with `n` |
| **F3** (rev. 2.26): path functionals on a fibre. Face-local ones (Feynman–Kac with face-additive `V` and face-local jump weights; first passage to "∃ a bad face" sets; joint event times; competing risks) factorise exactly (F3.1–F3.3). First passage to a conjunctive target, including a named configuration, is a Volterra equation on the target alone (F3.4). Conjunctive killing has Schmidt rank ≥ 2 (F3.5). Global predicates (basins, thresholds) do not reduce | F3 | **answered** (three tiers; renewal not yet certified) |
| **F3.6** (rev. 2.32): two-sided entry-count bounds for first passage to a conjunctive target, costing `Σ_a \|T_a\|` per time point | F3 (α) | **partly answered**: tight at short times; long-time upper bound open |
| **F3.7** (rev. 2.37): first passage to a conjunctive target is at most the product of region first-passage laws, within 12% at all times | F3 (α′) | **answered**: with F3.6, brackets at all times |
| **F4.1–F4.2, F5.1** (rev. 2.33): on a fibre a readout of at most `k` regions determines only `k`-region marginals at every time, and design separates by region; off a fibre a noisy readout determines few directions; the law at completion is a chain of Markov kernels with an additive residual certificate | F4, F5 | **answered** (unknown generator and configuration-dependent stopping open) |
| **C3.1–C3.3** (rev. 2.34): signature classes make crossing anchors free and crossings inside a class local; a global budget gives `C(q+R, R)` products at equilibrium but couples the dynamics; `q` anchor-crossing arcs give `n^{O(q)}` blocks of products | C3 | **answered for fixed anchors** (transient law and non-additive energies open) |
| **B3.1–B3.2, C1.1, D3.1** (rev. 2.35): class-lattice barrier lower bounds; a flux certificate for retained sets; barrier hardness does not transfer to P along the natural route; a-priori upper bounds on the width | B3, C1, D3 | **answered** (transient width lower bound and a sharper certificate open) |
| **E3.1–E3.3** (rev. 2.36): fibres need no reversibility; the face product survives off a fibre exactly when the local relative flux is divergence-free; driving with a cycle affinity breaks the equality of conditioning and restriction | E3 | **answered in part** (exact representation under generic driving open) |
| **F2** (rev. 2.28): readout from a product or fixed-rank law. Separable functionals are linear-cost; the law of a face-additive functional is a convolution (`#P`-hard exactly, pseudo-polynomial for integers); the mode is polynomial at fixed nonnegative rank (Minkowski-sum hull) and NP-hard as the rank grows (MAX-DICUT); top-`k` at rank one by a frontier heap; basins factorise while the anchors hold, with a checkable condition for unrestricted descent | F2 | **answered** (signed ranks open) |
| **F2.5–F2.6** (rev. 2.31): top-`k` at fixed nonnegative rank in `1 + (k−1)R` polynomial mode calls; signed rank 3 makes the mode strongly NP-hard | F2 (α), (β) | **answered** (signed rank 2 open) |
| **E1.1, E4.1, E2.1** (rev. 2.29): exclusion makes blocks laminar with arcs, and face-local block energies keep Lemma 2; fast occupations average to a local reversible reduced model with an `O(ε(1+t))` a posteriori certificate; an endogenous schedule is a block-triangular linear system with self-adjoint diagonal blocks, a size-biased conditional law, and sealing intact for exterior-only growth | E1, E2, E4 | **answered** (E3 open; E1 (iii) = C3) |
| Proposition F1.1: rigorous accumulation across the schedule, combined with A1.3 | F1 | the bound is proved; the damping constant is still open |

### B.3 The planning tiers, as kept during revision 2

Twenty-nine problems is not a plan. The dependency structure is what matters, and it falls
into tiers: nothing in a later tier is worth much until the earlier ones hold.

**[Status, revision 2]** Tier 0 is now largely discharged. `A2` is a theorem (A2.1, A2.3).
`A1` has a computable bound (A1.1, A1.3), now localised (A1.4, rev. 2.1) and tightened to
within 3–5× of the truth on a deep-trap benchmark (A1.6–A1.8, rev. 2.2; residual: A1‴). At long horizons every
monotone certificate plateaus at the transient peak; A1.11 converges, slowly (rev. 2.10).
`F1` has a rigorous summed bound (F1.1); the damping constant is open. Also from Tier 1: `D1`
has a computable certificate (D1.1), `B2(ii)` is answered (B2.1), and `D2(i)` is closed
(D2.1–D2.3). The highest-value open items are now **B1** (rank after a separator event: the ends are
certified and the middle is measured at rank `1 + k` (B1.1–B1.6), but there is no certificate
for the middle yet), and **G1** (now measured: neither decomposition dominates, and the
equilibrium ranks predict the transient winner, G1.1–G1.3; the open part is a theorem behind
that rule). B2(iii) was answered in
revision 2.7: it is NP-hard for explicit laws (B2.3), and exact at equilibrium by a forest DP (B2.4).

**Tier 0 — soundness.** `A1`, `A2`, `F1`. Until these, no number this engine reports is an
error bound on the thing it claims to bound. `F1` now has evidence in its favour and needs a
proof and a stress test; `A2` looks closable with the data structures that exist; `A1` is the
one that most needs an answer and is least likely to yield, and **a negative answer there
forces a different boundary or a different certificate**, which would redirect everything
else. This tier is not optional: a dense representation whose error bar is a heuristic is a
dense representation with no advantage over a sample mean.

**Tier 1 — cost.** `D1` (retirement; answered in revision 2.9 for the decision, which needs no gap, and the bottleneck moved to A1's long-horizon truncation certificate), `B2(iii)`/`D2(ii)` (exact separator selection from a
computable objective; answered at equilibrium in revisions 2.4 and 2.7, NP-hard for explicit laws), `A3` (goal-oriented certificates; answered in revision 2.11: the adjoint correction is a larger primal, and the gain is in certificates). These decide whether the method
reaches interesting sizes at all. `D1` is the only item that deletes work; `A3` is the only
one that could change the algorithm's asymptotics rather than its constants.

**Tier 2 — usability.** `F2`, `F3`. These decide whether the output is an *ensemble* or
merely a compressed state that is cheap to hold. `F3` in particular is what the headline
claim rests on, and it is currently false as stated.

**Tier 3 — the model.** `E4` first, because a positive answer confines the coupled model to a
regime the existing machinery already covers; then `E1`, then `C3` — and `E1(iii)` says `C3`
is the same problem as the coupled model's hard case, so `C3` buys twice.

**Tier 4 — open-ended.** `C1`, `C2`, `E2`, `E3`, `F4`, `F5`, `B1` (`A5` resolved in revision 2.6; `C0` answered in revision 2.12). Each would be
a result in its own right. `C2` and `E3` are the two whose answers would reshape the rest —
`C2` by making most of the list unnecessary, `E3` by removing the foundation it stands on.

**Tier −1 — before committing.** Group `G` sits outside the tiers because it questions the
formulation the tiers assume. `G1` is cheap to settle and could replace §5.1 wholesale with a
fixed representation and an a priori cost bound; `G4` asks whether Problem P is posed the
wrong way round; `G5` asks whether the whole state space is the wrong object. A reader with
one week should spend it on `G1`, and a reader with one year should settle `G5` before
spending it on anything else here.

**[Status, revision 2.23] Overall position.** Of the 31 problems, 14 have substantive results:
A1–A5, B1, B2, C0, C2 (in part), D1, D2, F1, G1 and G2. The rest are untouched: B3, C1, C3, D3,
E1–E4, F2–F5, G3, G4 and G5.
- *Tier 0 (soundness).* A1, A2 and F1 hold as computable bounds. A1's long-horizon constant and
  F1's damping constant are still open.
- *Tier 1 (cost).* D1, B2(iii)/D2(ii) and A3 are answered. A3's answer was negative on cost and
  positive on certificates.
- *Tier 2 (usability).* F2 and F3 were untouched; F3 is the item on which the headline claim rests. *[Revision 2.26: F3 is answered. Face-local path functionals factorise; first passage to a named configuration reduces to renewal on the target; global predicates do not reduce.]* *[Revision 2.28: F2 is answered for product and fixed-rank laws. Tier 2 is now closed except for signed ranks, and the count of problems with substantive results is 17 of 31.]*
- *Tier 3 (the coupled model).* E1–E4 were untouched. *[Revision 2.29: E4 and E2 are answered and E1 (i)–(ii) settled; E1 (iii) is C3, and E3 is open. The count is 19 of 31.]*
- *Tier 4.* C0 is answered, B1 is answered except for a certificate for the middle window, and
  A5 is resolved. C1, C2, E2, E3, F4 and F5 are open. *[Revision 2.33: F4 and F5 are answered (E2 in revision 2.29). The count is 21 of 31; untouched are B3, C1, C3, D3 and E3, plus G3/G4, which have only by-product notes.]* *[Revisions 2.34–2.35: C3, B3, C1 and D3 are answered. The count is 25 of 31. Of the lettered problems, E3 was then the only one untouched (answered in part in revision 2.36); G3 and G4 still have only by-product notes.]*
- *Tier −1.* G1 is partly answered. G2 has become the main constructive thread (revisions
  2.15–2.23). It now has a projected flow with a certificate, and a recursive product family
  whose error does not grow with the number of weakly sealed cuts on the instances tested.

  Two of the untouched G items are partly settled as by-products. G3 asks for a projection
  scheme with a certificate on the distance to the true solution; that is G2.3/G2.4, applied
  through G2.7–G2.8. G4 asks whether the dual is smaller; A3.2′ says that, for certifying a
  truncation, it is larger.

  **G5 is untouched,** and by this document's own ranking it is the item to settle before
  committing to the rest. A concrete route is recorded under G5. *[Revision 2.24: G5 is now
  answered for the reversible model. The Mori description is certified to any order, but the
  order needed grows like `√κ`, so it relocates the middle-window difficulty rather than removing
  it.]*

  *[Revisions 2.30–2.32. G5 (δ): a uniformization bracket certifies the quench with no `χ²`
  dependence. Its window grows linearly with the number of moments used, so the obstruction is now
  the cost of `j`-move cluster recursions, not an exponential in `n` (G5.8). F2 (α) and (β): top-`k`
  at fixed nonnegative rank is polynomial (F2.5), and at signed rank 3 the mode is strongly NP-hard
  (F2.6). F3 (α): two-sided entry-count bounds for a conjunctive target hold at short times
  (F3.6). The count stays at 19 of 31. These revisions close sub-items, not new problems.]*
