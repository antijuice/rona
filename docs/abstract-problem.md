# The problem with the biology removed

*A restatement of what `rona/master` is actually computing, in terms that mention no
molecule, and a reconstruction of the method from that statement.*

---

## Abstract

Let `Σ` be a finite alphabet, `R ⊆ Σ × Σ` symmetric, `θ ∈ ℕ`, and `c : [N] → Σ` a word. For
each `n ≤ N` let `S_n` be the set of **non-crossing partial matchings** of `[n]` whose
elements `{i,j}` satisfy `j − i − 1 ≥ θ` and `(c(i), c(j)) ∈ R`; `|S_n|` grows exponentially
(base `≈ 2.27` for `θ = 3`). Let `H : S_n → ℝ` be **additive over the faces of the nesting
forest**, let `π ∝ e^{−βH}`, and let `Q_n` be the generator of the reversible chain whose
moves insert or delete one element. The spaces are nested, `S_n ⊂ S_{n+1}`, and a schedule
advances `n` in time.

**Problem P.** Compute `p_n(t)`, the law at each length, to `‖·‖₁ ≤ ε`, *with a computable
a-posteriori bound*, in time sub-exponential in `N`.

Three structural facts make this more than a generic master equation, and all three are
consequences of the definitions alone. **(T1)** `Z_n = Σ e^{−βH}` is computable in `O(n³)`
without enumeration, conditionally as well as unconditionally, so `π` can be interrogated
exactly while `p_n(t)` cannot. **(T2)** `H` is additive across any element of the matching.
**(T3)** Non-crossing means a present element *separates the remaining admissible elements*,
so conditioning on it yields an exact Cartesian product.

From these: conditional on a set of elements, the generator is a **Kronecker sum** and the
semigroup a **tensor product** (Theorem 3), so a rank-one law is propagated exactly on a
fibre at cost `Σ_a |S[P_a]|` in place of `∏_a |S[P_a]|`; an anchored interior region's
generator is **independent of `n`** (Corollary 3.1), so it is sealed against the schedule;
and the minimum support for a given `ε` is bounded by Rényi entropies computable from
`Z(αβ)` (D2). The method is therefore an *adaptive, certified, conditionally-Kronecker*
integrator. Measured: 3.1× over a flat solver at 82 positions, growing with `n`; nothing at
all on instances whose equilibrium marginals are diffuse, which §7 predicts from the
statement alone.

None of the three theorems is new (§10): Lemmas 1–2 are the standard non-crossing recursion
and loop decomposition, and Theorem 3 is the local term of a stochastic automata network.
What may be new is that the components are **not declared by the model** but discovered at
runtime from the state space's combinatorics, change while the computation runs, and carry a
price computed rather than bounded.

**Status.** Two of the facts the method reports a certificate from are not theorems (A1, A2).
§8 states **twenty-nine open problems in seven groups** — what the number means, what to
store, how hard the problem is, what can be deleted, what happens when the potential is
itself a state, what the output is for, and whether the formulation is forced at all — with
a dependency structure and an explicit account of how the list fails to be exhaustive.

---

## 0. Why restate it

The engine in `src/rona/master/` was built downward from chemistry: a nearest-neighbour
energy model, a transcription schedule, a Markov chain on base-pair sets. Every design
decision was justified by a physical argument, and the result is that it is hard to tell
which parts of the method are *about RNA* and which are about a structure that RNA merely
happens to have.

That distinction matters for three reasons.

1. **It says where the method generalises.** If the leverage comes from the nearest-neighbour
   parameters, it is an RNA tool. If it comes from planarity and a locally-additive
   potential, it is a tool for a class of combinatorial Markov chains that RNA is one
   instance of.
2. **It says where the method must fail.** Section 7 below identifies the failure regime
   from the abstract statement alone, and it is exactly the regime that was measured to
   fail (an AU-rich 316-nt sequence on which the factorised representation bought nothing).
   A biology-level description could not have predicted that; the abstract one does.
3. **It separates the solved from the unsolved.** Three of the facts the engine relies on
   are theorems, provable in a paragraph each — and, as §10 records, none of the three is
   new. Two of the facts it relies on are *not* theorems, are folded into a reported
   certificate anyway, and are the honest soft spots of the whole program. Restating things
   abstractly is what makes those visible; §8 poses them, and ten further questions, so that
   each has an answer.

The sharpest thing the restatement buys is this one line, which is §3 and §8 compressed:

> For this chain, **computing the equilibrium measure's normalising constant is in P**,
> and **computing the law at a finite time appears not to be**. The difficulty is
> therefore not a counting difficulty. It is a metastability difficulty.

Everything below is an attempt to take that seriously.

---

## 1. The objects

Fix once and for all:

- a finite **alphabet** `Σ`;
- a symmetric **compatibility relation** `R ⊆ Σ × Σ`;
- a **gap** `θ ∈ ℕ`;
- an inverse temperature `β > 0` and a rate scale `κ > 0`;
- a **face weight** `w`, defined in §1.3.

These five are the entire biological input. Nothing else in this document depends on them.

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

### 1.2 Counting

`|S_n|` grows exponentially. With `Σ` a single letter and `R` total (so `E_n` is every
pair at distance `> θ`), `|S_n|` satisfies

```
f(0) = 1,    f(n) = f(n−1) + Σ_{j = θ+2}^{n} f(j−2) · f(n−j)
```

— condition on whether position 1 is free, and if not, on its partner `j`, which splits
`[n]` into an interior `{2, …, j−1}` and an exterior `{j+1, …, n}` that are independent
and mutually non-crossing. (That splitting argument is the whole of §4 in embryo.) For
`θ = 0` this is the Motzkin numbers, `f(n+1)/f(n) → 3`. For `θ = 3`:

| `n` | `|S_n|` | `f(n)/f(n−1)` |
|---|---|---|
| 10 | 6.5 × 10¹ | 2.031 |
| 20 | 1.07 × 10⁵ | 2.137 |
| 30 | 2.41 × 10⁸ | 2.183 |
| 50 | 1.81 × 10¹⁵ | 2.223 |
| 100 | 6.32 × 10³² | 2.255 |
| 200 | 2.07 × 10⁶⁸ | 2.272 |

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
the law at `t_{n+1}` is supported on a set of measure-zero relative to `S_{n+1}`, and the
subsequent evolution has to carry it out into the larger space. This is the entire reason
the problem is not just "solve for `π_N`".

---

### 1.6 The standing assumptions, and where each is questioned

Nine choices have been made. Each buys something specific, and each is challenged by a
numbered problem in §8 — which is the short answer to whether the structure above is forced.
It is not.

| | Assumption | What it buys | Questioned by |
|---|---|---|---|
| **S1** | configurations are **non-crossing** | Lemma 1, hence T3 and the product | C3, E1(iii) |
| **S2** | `H` is **additive over faces** | Lemma 2, hence T1 and T2 | E1(i) |
| **S3** | rates satisfy **detailed balance** | Theorem 4, T1, every certificate in the document | E3 |
| **S4** | moves insert or delete **one element** | a self-inverse move graph; the product in Theorem 3 | C0 |
| **S5** | the schedule is **exogenous and deterministic** | `ι_n` carries the law exactly (§1.5) | E2 |
| **S6** | the law is a **vector over an explicit retained set** | truncation, and `ε_eq` as a computable bound | G3 |
| **S7** | the decomposition follows the **nesting forest** | Corollary 1.1, Corollary 3.1 | G1 |
| **S8** | the deliverable is a **time-marginal** | Problem P as posed | F3, F5 |
| **S9** | arithmetic is **exact** | everything, silently | *deliberately unposed* |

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

Hence every certificate in §4.4 and §5 is ultimately a difference between something
computed about `p` and something computed exactly about `π`.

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

**Proof.** Adjoin a formal outermost arc `⊥ = {0, n+1}` containing every position, so that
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
  all lie in `P_a`, where `S` and `A ∪ B_a` agree; and if `x = a` the elements `a` owns are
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

*Let `Q_n^A` be `Q_n` restricted to `Φ_A` with reflecting boundary (§4.4), i.e. with all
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
`t → ∞` limit, and it is the quantity the engine reports.

### Lemma 5 (certificates add across a product)

*If `p_a, q_a` are probability vectors with `‖p_a − q_a‖₁ ≤ ε_a`, then*

```
‖ ⊗_a p_a  −  ⊗_a q_a ‖₁  ≤  Σ_a ε_a
```

**Proof.** Telescope: replace factors one at a time. The `k`-th difference is
`(⊗_{a<k} q_a) ⊗ (p_k − q_k) ⊗ (⊗_{a>k} p_a)`, whose `L¹` norm is `‖p_k − q_k‖₁` because
the other factors are probability vectors and `‖x ⊗ y‖₁ = ‖x‖₁‖y‖₁`. Triangle inequality. ∎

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

The step is taken only if `conditioned + factorised` is within budget, and the accepted
cost is added to a running `slack`. The reported certificate is

```
slack  +  Σ_a ε_eq(T_a)
```

which is valid by Lemma 5. Three honest notes:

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

| | states stored | states represented | wall time |
|---|---|---|---|
| flat vector | 820 | 820 | 156.7 s |
| ⊗-representation | 1,292 | 973,824 | 50.8 s |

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
currently does not account for and reports a certificate anyway.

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

**A5 (certificates for signed low-rank).** Lemma 5 gives additivity of `L¹` errors across a
*product*. For a rank-`ρ` representation `Σ_{i≤ρ} λ_i ⊗_a p_a^{(i)}` the analogous
statement carries `Σ_i |λ_i|`, which is not `1` once the `λ_i` are signed — as they are
after any orthogonalisation. Whether a numerically usable certificate exists for signed
low-rank representations is open, and determines whether B1's answer could ever be used.

### B. Representation — what to store, and how to choose it

**B1 (rank across a separator event).** Theorem 3 holds on a fixed fibre. The schedule and
the dynamics both destroy fibres: an anchor's arc breaks and two regions merge. Starting
from a rank-one law on `Φ_A`, what is the rank of the law on `Φ_{A'}` after a merge, as a
function of elapsed time? A bound of the form “rank `≤ ρ(βΔ)`, independent of region size”
would turn the adaptive heuristic of §5.1 into an algorithm with a complexity statement.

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

**B3 (characterising the kinetic support).** The retained set must contain, to within `ε`,
the support of `p_n(t)`, which is neither a sublevel set of `H` nor a ball in the move-graph
metric. Freidlin–Wentzell asymptotics say mass at time `t` sits where the **barrier
functional**

```
B(A)  =  min over move-graph paths A_0 → A  of  max_{A' on the path} H(A')
```

satisfies `B(A) − H(A_0) ≲ β⁻¹ log(κ t)`. So: is `B` computable? **No, modulo P ≠ NP.**
The minimum-barrier problem on this state space, with exactly the single-element move set
of §1.4, is NP-hard already for a simplified `w` (see §10). That is the point at which the
seeding heuristic of §5 stops being laziness and becomes necessary.

But the algorithm does not need `B`. It needs a *superset* of a sublevel set of `B`, so a
**poly-time lower bound** `B̃ ≤ B` suffices: its sublevel sets contain the true ones, and a
retained set built from `B̃` is safe by construction. Find a non-trivial poly-time
`B̃ ≤ B`, or show that even approximating `B` from below within an additive constant is
hard. This is the reformulation that turns a known hardness result into a usable question.

### C. Structure and complexity — how hard, and is it even well posed

**C0 (is the answer an artefact of the move set?).** `p_n(t)` depends on the move graph and
the rate function, both modelling choices. The move graph has a defence: the single-element
graph is the Hasse diagram of inclusion restricted to `S_n`, so it is canonical given the
ground set, and any coarser move set is a composition of its edges. The *rates* have none.
Every `r` with `r(Δ)/r(−Δ) = e^{−βΔ}` is admissible — Metropolis, Glauber, heat-bath —
and they agree only at `t = ∞`. Two such rate functions differ by an edge-dependent
symmetric factor `s(A,B) ∈ [1/σ, σ]`, which is an edge-wise time reparametrisation and not
a global one. Bound `‖p(t) − p'(t)‖₁` in terms of `σ`. Comparison theory
(Diaconis–Saloff-Coste) does this for spectral gaps and mixing times; the transient law is
what is wanted here. Until there is such a bound, “compute `p_n(t)` to `10⁻³`” names a
quantity that is only defined relative to a choice made for convenience, and A4's question
about `w` has a twin about `r`.

**C1 (the complexity of Problem P).** Is there an algorithm for P with runtime polynomial
in `N` and `1/ε`? Note what the answer cannot be. It cannot be blocked by `#P`-hardness of
counting, because `Z_n` is in `P` (T1). And one adjacent functional is already known hard:
the minimum-barrier problem of B3 is NP-hard on this state space and move set. So the gap
between the statics and the kinetics is not conjectural *for that functional*. What is open
is whether it **transfers**: does `ε`-approximating `p_n(t)` at a fixed `t` inherit the
hardness of a min-max optimisation over paths? The reduction is not immediate — P fixes `t`
and `ε` and asks for a distribution, while the barrier problem is an optimisation — and
settling it either way would be the first real complexity statement about this problem
rather than about its equilibrium shadow.

**C2 (the adiabatic–quench crossover, and approximate lumpability).** Define

```
α_n  =  (t_{n+1} − t_n) · λ₂(Q_n)
```

As `α_n → ∞` the schedule is adiabatic, `p_n(t_{n+1}) → π_n`, and P collapses to `N`
applications of T1 — i.e. **into P**. As `α_n → 0` it is a pure quench and the answer is the
pushforward of the initial law. Bound `‖p_n(t_{n+1}) − π_n‖₁` as a function of `α_n`, to get
a computable test for when the expensive computation is unnecessary at all.

The companion question is what to do when the test fails. In the metastable regime
`λ₂(Q_n)` is exponentially small, yet the quantities actually reported are *basin*
occupancies, which equilibrate far faster than the slowest mode. So: characterise the
finest partition `𝒫` of `S_n` on which the induced process is Markov to within `ε`.
Exact lumpability is classical (Kemeny–Snell); approximate lumpability *with a computable
certificate* is open. If such a `𝒫` were computable, the problem could be posed on `𝒫`
from the start, and the explosion would be in `|𝒫|` rather than `|S_n|`. This is the one
problem on the list whose answer would make the others moot.

**C3 (beyond non-crossing).** Everything in §4 rests on non-crossing. If the state space is
enlarged to allow `i < k < j < l`, `owner` is no longer a function, Lemma 1 is false, and
the fibre is not a product. Is there a *bounded-crossing* relaxation — allow `q` crossings
for fixed small `q` — on which a treewidth-`O(q)` analogue of Lemma 1 and Theorem 3 holds?
This is the mathematical form of the pseudoknot question, and it is plausibly the most
tractable of the twenty-nine — and, by E1(iii), the same
problem as the hard case of the coupled model.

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

Nothing in the neighbouring literature asks this. A stochastic automata network cannot
retire a component, because the components *are* the model. FSP truncates a state space but
never retires a factor. Dynamical low-rank integration has no growing space and no
closed-form marginal to retire into. The question exists because growth touches exactly one
region and because `Z` is in `P` conditionally — T1 and Corollary 3.1 together, and nothing
else.

**D2 (a priori cost, which is half solved).** Define `m_n(ε)` as the size of the smallest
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

| `ε` | exact `m` | bound | ratio | argmin `α` |
|---|---|---|---|---|
| 10⁻² | 10 / 14 / 9 | 302 / 546 / 310 | 30 / 39 / 34 | 0.36–0.40 |
| 10⁻³ | 40 / 61 / 32 | 942 / 2,010 / 1,199 | 24 / 33 / 37 | 0.30–0.34 |
| 10⁻⁴ | 104 / 185 / 107 | 2,392 / 5,948 / 3,706 | 23 / 32 / 35 | 0.26–0.32 |
| 10⁻⁵ | 262 / 549 / 324 | 5,208 / 15,111 / 9,673 | 20 / 28 / 30 | 0.24–0.28 |

Loose by 20–40× against a state space that is 10⁵–10⁶ — and the ratio is nearly constant in
`ε`, so the bound carries the right exponent and errs by roughly a constant. That is enough
to be useful for *relative* decisions even if never tightened.

What is open: (i) is the constant an artefact of `n = 30`, or intrinsic? (ii) the per-region
version. Applying the same bound to each `S_n[P_a]` under the conditional measure turns B2
from "greedy on marginals" into **minimise `Σ_a exp(bound_a(ε/k))` over anchor sets `A`** —
an objective computable in `O(n³)` without enumerating anything, which is a far better posed
problem than the one B2 currently states. (iii) The implementation cannot evaluate `Z(αβ)`
today; it needs the evaluator to scale the potential by `α` at fixed `kT`, which the abstract
model does by definition and the code does not yet expose.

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
face belongs to one element of that forest. So:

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
increases — so the whole of §4.4 loses its hypothesis; in the present model this is hidden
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
it says exactly when E1–E3 can be ignored and the fifteen problems above are the whole story.
This is the companion to C2, it has a clear solution path, and it should be done first in
this group precisely because it might make the rest unnecessary.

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
|---|---|---|---|---|---|
| 10⁻² | 100 | 4.2 × 10⁻³ | 2.84 × 10⁻² | **2.84** | 0.049 |
| 10⁻³ | 684 | 4.9 × 10⁻⁴ | 2.58 × 10⁻³ | **2.58** | 0.045 |
| 10⁻⁴ | 2,085 | 1.6 × 10⁻⁴ | 2.65 × 10⁻⁴ | **2.65** | 0.046 |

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

**F2 (query complexity — what can actually be read out).** A representation that is cheap to
*maintain* and expensive to *interrogate* is not an ensemble, it is a compressed state. From
the `⊗`-representation:

| query | cost |
|---|---|
| any single marginal | `O(Σ_a |T_a|)` |
| probability of one named configuration | `O(k)`, one factor each |
| expectation of a face-additive functional | `O(Σ_a |T_a|)`, by Lemma 2 |
| the `k` most probable configurations | maximisation over a product |
| basin occupancies | the descent map does **not** factorise |

The last two are the trouble. Top-`k` is easy for a rank-one product and is the hard
direction of tensor optimisation for a signed rank-`ρ` one (A5, B1). Basins are worse: the
steepest-descent map is defined by the global move graph, so a partition into basins
respects the region decomposition not at all — meaning the one output that actually gets
rendered has to be computed by expanding the product. **Characterise the functionals of
`p_n` computable in time polynomial in `Σ_a |T_a|` rather than `∏_a |T_a|`.** Until that
class is known, the representation's advantage is real for marginals and unproven for
everything else.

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

| | decomposition | cost structure | bond/width bound |
|---|---|---|---|
| §4 | nesting forest, refined adaptively | `Σ_a |S[P_a]|` | none a priori — measured per instance |
| G1 | path order over positions, depth `≤ D` | transfer matrix in `n` | a priori, a function of `D` |

The second has an *a priori* width bound where the first has only a measured one; the first
adapts to the instance where the second is fixed. Nobody has compared them on this problem.
Open: which dominates where; whether an instance-adaptive choice between them (or a hybrid —
positions inside regions) beats both; and, the real question, whether the position-order bond
dimension stays bounded **under the dynamics**, as it provably is at equilibrium. That last is
B1 asked of a different decomposition, and a positive answer would replace the whole adaptive
machinery of §5.1 with a fixed representation and an a priori cost.

**G2 (discrete or continuous?).** `S_n` is a finite set and `Q_n` is stiff over eleven orders
of magnitude and metastable. Is there a continuous relaxation — a polytope of occupancies
carrying a gradient flow or a Fokker–Planck equation — that is **neither**, and whose
solution provably tracks `p_n(t)` rather than merely resembling it? The requirement is the
hard part: a relaxation with no theorem relating it to `p_n(t)` is a different model, not an
approximation of this one. Two sub-questions worth separating: does the *equilibrium*
relaxation have a provable relation (likely, by convex duality against `Z`), and does the
*dynamic* one (unclear, and the interesting case).

**G3 (truncate, or project?).** S6 commits to representing the law as a vector over an
explicit retained set, controlling error by what the set omits. The other philosophy
restricts the law to a **manifold** — an exponential family, a fixed-rank tensor set — and
controls error by the projection residual. These are not variants of one scheme; they fail
differently and certify differently. Truncation gives a computable bound here *only* because
of T1. Is there a variational scheme for this problem with a genuine certificate — a
computable bound on the distance from the manifold to the true solution, not merely on the
residual? The honest position is that §4's choice was made because the certificate was
available, not because the representation was better.

**G4 (primal or dual?).** A3 asks for goal-oriented certificates inside the forward scheme.
The unasked version is whether the problem should be posed in the dual from the start:
evolve observables backward and never form `p` at all. The adjoint lives on a space of the
same size, but the *support* of a backward-evolved observable is determined by the observable
rather than by the dynamics, and may be far smaller — an observable supported on a few faces
spreads only as far as the move graph carries it in time `t`. **Characterise when the adjoint
support is smaller than the forward support.** If it usually is, Problem P is posed the wrong
way round.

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

### What order to do them in

Twenty-four problems is not a plan. The dependency structure is what matters, and it falls
into tiers: nothing in a later tier is worth much until the earlier ones hold.

**Tier 0 — soundness.** `A1`, `A2`, `F1`. Until these, no number this engine reports is an
error bound on the thing it claims to bound. `F1` now has evidence in its favour and needs a
proof and a stress test; `A2` looks closable with the data structures that exist; `A1` is the
one that most needs an answer and is least likely to yield, and **a negative answer there
forces a different boundary or a different certificate**, which would redirect everything
else. This tier is not optional: a dense representation whose error bar is a heuristic is a
dense representation with no advantage over a sample mean.

**Tier 1 — cost.** `D1` (retirement), `B2(iii)`/`D2(ii)` (exact separator selection from a
computable objective), `A3` (goal-oriented certificates). These decide whether the method
reaches interesting sizes at all. `D1` is the only item that deletes work; `A3` is the only
one that could change the algorithm's asymptotics rather than its constants.

**Tier 2 — usability.** `F2`, `F3`. These decide whether the output is an *ensemble* or
merely a compressed state that is cheap to hold. `F3` in particular is what the headline
claim rests on, and it is currently false as stated.

**Tier 3 — the model.** `E4` first, because a positive answer confines the coupled model to a
regime the existing machinery already covers; then `E1`, then `C3` — and `E1(iii)` says `C3`
is the same problem as the coupled model's hard case, so `C3` buys twice.

**Tier 4 — open-ended.** `C1`, `C2`, `E2`, `E3`, `F4`, `F5`, `A5`, `B1`, `C0`. Each would be
a result in its own right. `C2` and `E3` are the two whose answers would reshape the rest —
`C2` by making most of the list unnecessary, `E3` by removing the foundation it stands on.

**Tier −1 — before committing.** Group `G` sits outside the tiers because it questions the
formulation the tiers assume. `G1` is cheap to settle and could replace §5.1 wholesale with a
fixed representation and an a priori cost bound; `G4` asks whether Problem P is posed the
wrong way round; `G5` asks whether the whole state space is the wrong object. A reader with
one week should spend it on `G1`, and a reader with one year should settle `G5` before
spending it on anything else here.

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

| Abstract | Implementation |
|---|---|
| `Σ`, `R`, `θ` | alphabet, pairing relation, `MoveModel.min_loop` |
| configuration `A ∈ S_n` | `structures.Structure` — a `frozenset` of pairs |
| face additivity (§1.3) | the loop decomposition of the energy evaluator |
| `Q_n` of §1.4 | `moves.neighbours` + `generator.build_generator` |
| `ι_n` pushforward | `cotrans.transcribe`, `Anchored.grow` |
| retained set `T`, reflecting | `fsp.Solver` |
| `ε_eq(T)` (Thm 4, T1) | `certify.certify` → `certified_outside()` |
| L-stable integration (§5, 2) | `integrate.integrate` |
| anchor set `A`, regions `P_a` | `factor.Region`, `factor.decompose` |
| Corollary 1.1 (product) | `factor.restrict` / `factor.rejoin` |
| Theorem 3 (Kronecker sum) | `anchored.Anchored.advance` |
| `conditioned`, `factorised` (§5.1) | `anchored.Promotion` |
| Lemma 5 (additivity) | `Anchored.certificate()` |

One implementation note that is really a mathematical one: the regions are stored as sets
of **positions**, not as sets of admissible elements. They have to be, because `ι_n` adds
positions to the exterior region while the process runs, and a region defined by its
elements could not absorb them.

---

## 10. What is standard, and what is left

Posed this way, the problem's neighbours are not the RNA folding tools. They are:

- **Stochastic automata networks** (Plateau 1984; Fourneau, Plateau & Stewart) and the
  broader Kronecker-descriptor literature for Markov chains. In that formalism the
  generator of a system of components is written as a sum of Kronecker products, and the
  *local* part — the part with no synchronisation between components — is precisely a
  Kronecker sum of the components' own generators. **Theorem 3 is an instance of this.**
  See the [SAN survey](https://graal.ens-lyon.fr/~abenoit/edinburgh/research/papers/pmeopds03-san.pdf)
  and [product-form conditions](https://eudl.eu/pdf/10.4108/valuetools.2007.1980).
- **Finite State Projection** (Munsky & Khammash) for the retained-set-plus-certificate
  shape, and the reflecting variant (Cao, Terebus & Liang) for the boundary choice — with
  the caveat of A1, that the certificate theorem belongs to the absorbing variant.
- **Junction trees and separator conditioning** (Lauritzen & Spiegelhalter) for T1 and
  Corollary 1.1. The interval dynamic program of T1 *is* message passing on the nesting
  forest; nothing about it is RNA-specific. Lemmas 1 and 2 are the standard non-crossing
  recursion and loop decomposition and are not new in any sense.
- **Tensor-train / QTT solvers for the chemical master equation** (Dolgov, Khoromskij,
  Kazeev), **dynamical low-rank integration** (Koch & Lubich; Lubich & Oseledets), and
  [low-rank tensor methods for Markov chains](https://arxiv.org/pdf/2006.08135) for what B1
  is asking.
- **Barrier complexity.** The minimum-barrier problem between two configurations of this
  state space is NP-hard, for the single-element move set of §1.4 and a simplified `w`
  ([Maňuch et al. 2009](https://www.cs.ubc.ca/~condon/papers/manuch-et-al-2009-nat-comp.pdf);
  [Bayegan & Clote](https://arxiv.org/pdf/1802.06328.pdf), who prove it for both the
  single-pair and the shift move sets). This is what anchors B3 and C1, and it is the one
  place where the statics/kinetics gap of §0 is a theorem rather than an observation.
- **Metastability and quasi-stationary distributions** for A1; **comparison theory**
  (Diaconis & Saloff-Coste) for C0; **lumping** (Kemeny & Snell) for C2.

### The honest residue

An earlier draft of this document claimed Theorem 3 “appears not to be in any of them”. That
was wrong, and the SAN literature is where it has been for forty years. What survives as
plausibly new is narrower, and worth stating in exactly the words it deserves:

> In a stochastic automata network the components are **declared** — they are part of how
> the model is written down. Here nothing declares them. They are **discovered at runtime
> from the state space's own combinatorics** (Lemma 1), they **change while the computation
> runs** (promotion, demotion, and the schedule's growth), and the price of treating them as
> independent is **computed exactly rather than bounded** (§5.1), against a partition
> function that is in `P` (T1).

So the contribution, if there is one, is not Theorem 3 but the *adaptivity plus the exact
price*: a Kronecker decomposition that is a function of the current law rather than of the
model, with a measured defect.

That claim has now had one search rather than none, and it survived it. The closest hit is
[simultaneous state-time tensor approximation of the CME](https://arxiv.org/pdf/1311.3143),
which does build its tensor manifold adaptively "without prior knowledge of the system" —
but in a tensor-train format, with the mode structure fixed by the species list rather than
discovered from the state space, and with no state-dependent decomposition. Nothing turned
up for a Kronecker decomposition whose factor structure is chosen at runtime from the current
law. **One empty search is not a proof of novelty**, and the terminology in this area is
fragmented enough ("Kronecker descriptor", "stochastic automata network", "hierarchical
Markovian descriptor") that a real claim needs a proper review.

### What the coupled model of Group E would be entering

Group E was prompted by an observation from outside this document: that during production
the couplings along the growing object shift the potential itself. Mathematically that is
the move from a fixed `w` to a joint chain on configurations *and* occupations, and it is
worth recording what a first search says about that joint object.

Transient ensemble methods for growing configuration spaces are an active and unsettled area
— a [2025 review](https://pmc.ncbi.nlm.nih.gov/articles/PMC12212151/) surveys the heuristics
and the multiscale reductions, and 2025 contributions include a
[coarse-grained continuous-time Markov simulation over a structure ensemble](https://academic.oup.com/nargab/article/7/4/lqaf160/8332369)
and a helix-level rate model that already admits coupling strength, growth speed and
pausing as parameters. So the *ingredients* of E1 are being modelled.

What does not appear to have been formulated is the **joint state space**. The state-space
machinery for coupled translocating agents exists but carries no configuration variable
([Li & Chou](https://ar5iv.labs.arxiv.org/html/2207.04568)); the models that couple pausing
to structure take the structure from an external simulator rather than evolving both in one
chain; and a review in this area states outright that a quantitative treatment of the
coupled problem "requires a detailed kinetic description … a rather complex problem which,
to our knowledge, has not yet been" carried out. If that is still true, then E1 and E2 are
not refinements of a known formulation — there is no known formulation — and E2's specific
observation, that a state-dependent growth intensity makes `p_n` a conditional law and
breaks the pushforward identity of §1.5, is a defect in the standard setup that nobody has
had to confront because nobody has written the joint chain down.

And the twenty-nine problems of §8 are, as far as this document is concerned, the more useful
output. Two of them (A1, A2) are defects in what is currently reported. One of them (B2iii)
is a concrete algorithm that may already be within reach of the code that exists. One of
them (C2) would, if answered, make most of the rest unnecessary. None of them mentions a
molecule.

---

## 11. Notation

Everything used above, in order of introduction. Objects defined once and used once are
omitted.

| symbol | meaning | §|
|---|---|---|
| `Σ`, `R`, `θ` | alphabet; symmetric compatibility relation; minimum gap | 1 |
| `β`, `κ` | inverse temperature; rate scale | 1 |
| `w`, `H` | face weight; the potential, `H = Σ_faces w` | 1.3 |
| `c`, `[n]` | the word `c : [N] → Σ`; positions `{1,…,n}` | 1.1 |
| `E_n`, `S_n` | admissible elements; non-crossing partial matchings of `[n]` | 1.1 |
| `A`, `S` | a configuration; also an anchor set where both appear | 1.1, 4 |
| `owner`, `F_a(A)` | innermost containing arc; the face it defines | 1.3 |
| `π`, `Z_n` | Gibbs measure; its normaliser, computable in `O(n³)` | 1.3, T1 |
| `Q_n`, `r` | generator; rate function with `r(Δ)/r(−Δ) = e^{−βΔ}` | 1.4 |
| `ι_n`, `t_n` | inclusion `S_n ↪ S_{n+1}`; schedule times | 1.5 |
| `p_n(t)`, `p̂_n` | the law at length `n`; the computed approximation | 1.5, 2 |
| `Φ_A` | the fibre `{S : A ⊆ S}` | 4 |
| `P_a`, `k` | region owned by `a`; number of regions, `|A| + 1` | 4 |
| `Q^(a)`, `⊕` | per-region generator; Kronecker sum | Thm 3 |
| `T`, `Q^T` | retained set; its reflecting restriction | Thm 4 |
| `ε_eq(T)` | `1 − Z_n(T)/Z_n`, the computed stationary certificate | Thm 4 |
| `slack` | accumulated measured cost of promotions | 5.1 |
| `conditioned`, `factorised` | the two exactly-computed prices of a promotion | 5.1 |
| `Φ(p)`, `η_a` | escape flux off a fibre; a region's retirement bound | A2, D1 |
| `Γ(A)` | the gain `∏_a|S[P_a]| / Σ_a|S[P_a]|` of an anchor set | B2 |
| `B(A)` | barrier functional; min over paths of max potential | B3 |
| `m_n(ε)`, `M_α`, `H_α` | minimum support for `ε`; `Σ p^α = Z(αβ)/Z(β)^α`; Rényi entropy | D2 |
| `W(c)` | maximum live cost over a schedule — a candidate width | D3 |
| `λ₂`, `α_n` | spectral gap of `Q_n`; adiabaticity `(t_{n+1}−t_n)·λ₂` | C2 |
| `𝒫` | a partition of `S_n` that is Markov to within `ε` | C2 |
| `ξ`, `μ` | occupations; growth intensity `μ(A, ξ, n)` | E |
| `w_eff` | averaged face weight under fast coupling | E4 |
| `d(n,m)` | damping of the propagator on mass-zero signed measures | F1 |
| `O` | observation operator | F4 |
| `D` | maximum nesting depth | G1 |
| `S1`–`S9` | the standing assumptions | 1.6 |

Problems are cited as `A1`–`A5`, `B1`–`B3`, `C0`–`C3`, `D1`–`D3`, `E1`–`E4`, `F1`–`F5`,
`G1`–`G5`. Results are `Lemma 1`, `Lemma 2`, `Theorem 3`, `Corollary 3.1`, `Theorem 4`,
`Lemma 5` and `Corollary 1.1`. The three structural facts of §3 are `T1` (the normalising
constant is polynomial-time), `T2` (the potential is additive across an arc) and `T3` (an
arc separates the ground set) — lettered `T` for tractability, so that they do not collide
with the problems of Group `G`.
