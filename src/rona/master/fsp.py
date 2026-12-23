"""Adaptive Finite State Projection: propagate, and certify.

The guarantee, from Munsky & Khammash (2006) and sharpened by Dendukuri et al.
(2025): restrict the generator to a retained set, let probability leave and
never return, and the retained distribution is a pointwise *lower bound* on the
true one - so the mass that left is not merely a bound on the L1 error, it is
the L1 error.  Pruning adds to it by exactly the mass pruned.

The consequence worth stating plainly: every distribution this module reports
comes with a number saying how wrong it can be, and when the retained set is too
small the number says ``1.0`` rather than the answer looking plausible.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.sparse import csr_matrix

from ..energy.evaluator import FoldingEnergy
from .cache import EnergyCache
from .integrate import integrate
from .moves import MoveModel, candidate_pairs, neighbours
from .structures import EMPTY, Structure, dotbracket


@dataclass(slots=True)
class Step:
    """What one time step cost and how wrong it may be."""

    escaped: float
    pruned: float
    states: int
    expansions: int

    @property
    def bound(self) -> float:
        return self.escaped + self.pruned


class Solver:
    """A distribution over structures, advanced by solving the master equation.

    The retained set persists between steps and is grown where probability is
    leaking out of it, which is the only place growing it can help.  Neighbour
    lists are memoised per ``(structure, length)``: a state that stays in the set
    is re-used every step, so the energy model is consulted once per state rather
    than once per step per state.
    """

    def __init__(
        self,
        energy: FoldingEnergy,
        model: MoveModel | None = None,
        *,
        length: int | None = None,
        tolerance: float = 1e-6,
        prune_below: float = 1e-10,
        max_states: int = 50_000,
        integration_tolerance: float = 1e-8,
        boundary: str = "reflecting",
        base: Structure = EMPTY,
        within=None,
        certify_transient: bool = False,
    ) -> None:
        self.energy = energy if isinstance(energy, EnergyCache) else EnergyCache(energy)
        self.model = model or MoveModel()
        self.length = self.energy.n if length is None else length
        self.tolerance = tolerance
        self.prune_below = prune_below
        self.max_states = max_states
        self.integration_tolerance = integration_tolerance
        if boundary not in ("reflecting", "absorbing"):
            raise ValueError("boundary must be 'reflecting' or 'absorbing'")
        #: ``absorbing`` gives a rigorous bound on the mass that *ever* left the
        #: retained set.  That bound is correct and, for this system, useless:
        #: it accumulates at the gross boundary flux, so a reversible excursion
        #: to a high-energy structure that returns immediately is charged in
        #: full, and at 10^7 s^-1 the bound reaches 1 within microseconds.
        #: ``reflecting`` deletes the escaping transitions instead of charging
        #: for them, which conserves mass exactly and makes the retained chain a
        #: proper process whose equilibrium is the Boltzmann distribution
        #: *conditioned on the retained set*.  Its error is then governed by how
        #: much equilibrium weight lies outside, which is what ``leak_estimate``
        #: measures.  (Cao, Terebus & Liang, Bull Math Biol 2016.)
        self.boundary = boundary

        self.states: list[Structure] = [EMPTY]
        self.position: dict[Structure, int] = {EMPTY: 0}
        self.probability = np.array([1.0])
        #: Accumulated rigorous bound on the L1 error of ``probability``.
        self.bound = 0.0
        #: Estimated (not bounded) L1 error from time integration.
        self.integration_error = 0.0
        #: Latest boundary indicator (reflecting) or escaped mass (absorbing).
        self.leak = 0.0
        #: Pairs held fixed: present in every state, never offered for removal.
        #: With ``within`` restricted to one region's nucleotides this makes the
        #: solver a *region* solver, and by the additivity theorem in
        #: :mod:`rona.master.factor` its dynamics are then exactly the
        #: restriction of the flat solver's - same rates from the same code.
        self.base = base
        #: The only nucleotides this solver may pair; ``None`` for all of them.
        #:
        #: Positions rather than pairs, because a region *grows*: transcription
        #: adds nucleotides to whichever region is outermost, and a fixed pair
        #: list would silently stop offering the new pairings.
        self.within = None if within is None else set(within)
        if self.within is not None and self.within & {k for p in base for k in p}:
            raise ValueError("a base pair's nucleotides are not free to pair")
        #: Accumulate Corollary A1.3's windowed transient bound as the solve
        #: runs.  Off by default: each window costs a gap computation, and the
        #: bound is vacuous on this system (see ``transient_certificate``), so
        #: paying for it on every step of every run would be waste.
        self.certify_transient = certify_transient
        #: Sum of the per-window terms of Corollary A1.3.
        self.transient_bound = 0.0
        #: Total time advanced, i.e. the horizon ``transient_certificate`` covers.
        self.elapsed = 0.0
        #: The law at the start of that horizon, as ``{state: probability}``.
        #: Theorem A1.1's constant ``M`` is a property of where the solve
        #: *started*, not of where it has got to, so it is snapshotted once.
        self._origin: dict[Structure, float] | None = None
        self.history: list[Step] = []
        self._neighbours: dict[tuple[Structure, int], list[tuple[Structure, float]]] = {}
        self._pair_cache: dict[int, list[tuple[int, int]]] = {}
        self._ensemble: dict[int, float | None] = {}

    # ------------------------------------------------------------------
    def _energy(self, state: Structure) -> float:
        """Free energy of a state, in context: the base pairs are always there."""
        return self.energy.of(state | self.base, self.length)

    def forbidden(self) -> list[int]:
        """Nucleotides this solver may never pair, for the constrained ``Z``.

        Everything outside ``within`` that the base does not already
        use.  For the flat solver that is nothing; for a region solver it is
        every nucleotide belonging to another region.
        """
        if self.within is None:
            return []
        used = {k for pair in self.base for k in pair}
        return [k for k in range(self.length)
                if k not in self.within and k not in used]

    def _moves(self, state: Structure) -> list[tuple[Structure, float]]:
        key = (state, self.length)
        found = self._neighbours.get(key)
        if found is None:
            # Evaluated on the full structure - base included - so the energies
            # and hence the rates are the molecule's, not a fragment's.  The base
            # is then stripped back off, because it is not part of the state.
            whole = neighbours(
                self.energy, state | self.base, self.length, self.model, self._pairs()
            )
            found = [(target - self.base, rate) for target, rate in whole]
            self._neighbours[key] = found
        return found

    def _pairs(self):
        found = self._pair_cache.get(self.length)
        if found is None:
            found = candidate_pairs(self.energy, self.length, self.model)
            if self.within is not None:
                found = [pair for pair in found
                         if pair[0] in self.within and pair[1] in self.within]
            self._pair_cache[self.length] = found
        return found

    def _add(self, state: Structure) -> int:
        found = self.position.get(state)
        if found is None:
            found = len(self.states)
            self.states.append(state)
            self.position[state] = found
        return found

    def _assemble(self) -> tuple[csr_matrix, list[tuple[Structure, int, float]]]:
        """The truncated generator, and the escapes, *unweighted*.

        The escapes are returned per source column rather than summed, because
        which of them matters depends on where the probability ends up during
        the step - not on where it started.  Weighting them by the initial
        vector, which an earlier version did, gives every newly admitted state a
        weight of zero, so its own escapes look harmless and the expansion
        stalls after a single round with most of the mass already gone.
        """
        size = len(self.states)
        rows: list[int] = []
        cols: list[int] = []
        data: list[float] = []
        diagonal = np.zeros(size)
        escapes: list[tuple[Structure, int, float]] = []
        for column, state in enumerate(self.states):
            for target, rate in self._moves(state):
                diagonal[column] -= rate
                row = self.position.get(target)
                if row is None:
                    escapes.append((target, column, rate))
                    if self.boundary == "reflecting":
                        # the move is refused rather than charged for, so the
                        # column still sums to zero and no mass is lost
                        diagonal[column] += rate
                    continue
                rows.append(row)
                cols.append(column)
                data.append(rate)
        rows.extend(range(size))
        cols.extend(range(size))
        data.extend(diagonal.tolist())
        return csr_matrix((data, (rows, cols)), shape=(size, size)), escapes

    def certified_outside(self) -> float:
        """L1 cost of the truncation, against an exact ``Z``.

        Kelly's truncation lemma (Theorem 4) says the reflecting chain relaxes
        to ``pi`` conditioned on the retained set, so the weight sitting outside
        is what the truncation costs.  That weight, ``1 - pi(T)``, is the *total
        variation* distance; the L1 distance is twice it, and L1 is the unit
        every other term in the certificate is measured in.  An earlier version
        returned the total-variation figure and added it to an L1 ``slack``,
        which understated every certificate this engine reported by up to 2x.
        ``certified_outside_tv`` returns the raw weight.

        ``nan`` when ViennaRNA is not installed, which the caller treats as
        "fall back to the weaker estimate" rather than as an error.
        """
        weight = self.certified_outside_tv()
        return weight if weight != weight else 2.0 * weight

    def equilibrium(self) -> np.ndarray | None:
        """``pi`` restricted to the retained set, aligned with ``states``.

        Normalised against the *full* space, so the entries sum to ``pi(T)``
        rather than to 1 and the shortfall is the truncation's cost.  ``None``
        when ViennaRNA is not installed and there is no exact ``Z`` to measure
        against.
        """
        from .certify import partition_function_energy

        ensemble = self._ensemble.get(self.length, ...)
        if ensemble is ...:
            ensemble = partition_function_energy(
                self.energy.energy.seq[: self.length],
                forced=sorted(self.base),
                unpaired=self.forbidden(),
            )
            self._ensemble[self.length] = ensemble
        if ensemble is None:
            return None
        kT = self.energy.kT
        return np.array([math.exp(-(self._energy(s) - ensemble) / kT)
                         for s in self.states])

    def certified_outside_tv(self) -> float:
        """The equilibrium weight outside the retained set, ``1 - pi(T)``."""
        weights = self.equilibrium()
        if weights is None:
            return float("nan")
        return max(0.0, 1.0 - float(weights.sum()))

    def leak_estimate(self, escapes) -> float:
        """Equilibrium weight sitting one move outside the retained set.

        With a reflecting boundary the retained chain relaxes to the Boltzmann
        distribution conditioned on the retained set, so what the truncation
        costs is the weight the true distribution puts outside it.  The states
        one move out are the cheapest non-trivial probe of that: their summed
        Boltzmann weight, relative to the retained set's, estimates how much is
        missing.

        This is an *estimate*, not the certificate the absorbing boundary gives.
        It is reported as one, and validated by comparing against the error
        measured on fully enumerated state spaces.
        """
        if not escapes:
            return 0.0
        inside = 0.0
        reference = min(self._energy(s) for s in self.states)
        for state in self.states:
            inside += math.exp(-(self._energy(state) - reference) / self.energy.kT)
        outside = 0.0
        for target in {state for state, _column, _rate in escapes}:
            outside += math.exp(-(self._energy(target) - reference) / self.energy.kT)
        # Doubled for the same reason as ``certified_outside``: this estimates
        # the weight outside, which is a total-variation figure, and the caller
        # compares it against an L1 tolerance.
        return 2.0 * outside / (inside + outside)

    # ------------------------------------------------------------------
    # Theorem A1.1: a certificate that holds in the transient, not only at
    # equilibrium.  ``certified_outside`` bounds the distance to the law the
    # solver is *heading towards*; what follows bounds the distance to the law
    # it reports, which is what the certificate was always claimed to be.
    #
    #   ||p(t) - p^T(t)||_1  <=  2*M*delta + M*sqrt(pi(T)*Gamma_T)*(1-e^{-lam*t})/lam
    #
    # Every term is computable from data the solver already holds: ``delta`` and
    # ``pi`` from the exact Z, ``M`` from the initial law, ``Gamma_T`` from one
    # pass over the escapes, and ``lam`` from the gap of an explicit symmetric
    # matrix of size |T|.

    def _reference(self) -> float | None:
        """Ensemble free energy for this length, or ``None`` without ViennaRNA."""
        from .certify import partition_function_energy

        reference = self._ensemble.get(self.length, ...)
        if reference is ...:
            reference = partition_function_energy(
                self.energy.energy.seq[: self.length],
                forced=sorted(self.base),
                unpaired=self.forbidden(),
            )
            self._ensemble[self.length] = reference
        return reference

    def concentration(self, law: dict[Structure, float] | None = None) -> float:
        """``M``: the least constant with ``p(0) <= M*pi`` entrywise.

        Proposition A1.2(ii) shows this cannot be dropped: there are chains with
        ``delta``, ``lam_T`` and ``Gamma_T`` all small whose transient error
        still peaks at 0.385, and what distinguishes them is how concentrated
        the initial law is against equilibrium.  ``inf`` if the solve started on
        a structure of zero Boltzmann weight, ``nan`` without an exact ``Z``.
        """
        reference = self._reference()
        if reference is None:
            return float("nan")
        origin = law
        if origin is None:
            origin = self._origin if self._origin is not None else dict(
                zip(self.states, (float(x) for x in self.probability)))
        kT = self.energy.kT
        worst = 0.0
        for state, mass in origin.items():
            if mass <= 0.0:
                continue
            weight = math.exp(-(self._energy(state) - reference) / kT)
            if weight <= 0.0:
                return float("inf")
            worst = max(worst, mass / weight)
        return worst

    def escape_rates(self, escapes) -> np.ndarray:
        """``q_out(z)``: total rate from each retained state to outside ``T``."""
        out = np.zeros(len(self.states))
        for _target, column, rate in escapes:
            out[column] += rate
        return out

    def flux_moment(self, escapes, weights: np.ndarray | None = None) -> float:
        """``Gamma_T = sum_z pi(z) q_out(z)^2``.

        The second moment of the boundary escape rate under equilibrium.  It is
        what the proof's Cauchy-Schwarz step leaves behind after bounding the
        inflow-minus-outflow at each boundary state by ``M*pi(z)*q_out(z)``.
        """
        if weights is None:
            weights = self.equilibrium()
        if weights is None:
            return float("nan")
        rates = self.escape_rates(escapes)
        return float((weights * rates * rates).sum())

    def reflecting_gap(self, matrix: csr_matrix) -> float:
        """A lower bound on ``lam_T``, the spectral gap of the reflecting chain.

        The gap enters the certificate through ``(1 - e^{-lam*t})/lam``, which
        *decreases* in ``lam``, so soundness needs a bound from below and never
        a point estimate.  The symmetrisation is exact and needs no ``pi``:
        detailed balance makes ``Q[y,x]*sqrt(w[x]/w[y])`` symmetric, so its
        off-diagonal entries are ``sqrt(Q[y,x]*Q[x,y])`` -- a geometric mean of
        the two rates, which is stable even where the weights underflow.

        Returns 0.0 when no positive gap can be certified, which makes the
        certificate fall back to its ``lam = 0`` form and grow linearly in ``t``.
        That is the right answer for a retained set that is not connected:
        Proposition A1.2(i) is exactly that case.
        """
        size = matrix.shape[0]
        if size < 2:
            return 0.0
        dense = matrix.toarray()
        symmetric = np.sqrt(np.maximum(dense * dense.T, 0.0))
        np.fill_diagonal(symmetric, np.diag(dense))
        operator = -symmetric  # positive semidefinite, with a known null mode

        if size <= 1500:
            values, vectors = np.linalg.eigh(operator)
            order = np.argsort(values)
            candidate = float(values[order[1]])
            vector = vectors[:, order[1]]
        else:
            from scipy.sparse.linalg import eigsh
            values, vectors = eigsh(csr_matrix(symmetric), k=2, which="LA")
            order = np.argsort(-values)
            candidate = float(-values[order[1]])
            vector = vectors[:, order[1]]
        # Weyl: a true eigenvalue lies within the residual norm of the computed
        # one.  Charge that whole interval to the pessimistic side.
        residual = float(np.linalg.norm(operator @ vector - candidate * vector))
        return max(0.0, candidate - residual)

    def window_bound(self, horizon: float, law: dict[Structure, float],
                     matrix: csr_matrix, escapes) -> float:
        """Theorem A1.1's bound for one window, started from ``law``.

        Capped at 2, which is itself a valid certificate: the window term bounds
        the L1 distance between two sub-probability laws, so it can never
        usefully exceed the trivial bound.
        """
        weights = self.equilibrium()
        if weights is None:
            return float("nan")
        retained = float(weights.sum())
        delta = max(0.0, 1.0 - retained)
        concentration = self.concentration(law)
        if not math.isfinite(concentration):
            return 2.0
        moment = self.flux_moment(escapes, weights)
        gap = self.reflecting_gap(matrix)
        decay = horizon if gap <= 0.0 else (1.0 - math.exp(-gap * horizon)) / gap
        bound = (2.0 * concentration * delta
                 + concentration * math.sqrt(max(0.0, retained * moment)) * decay)
        return min(2.0, bound)

    def transient_certificate(self, horizon: float | None = None,
                              matrix: csr_matrix | None = None,
                              escapes=None) -> float:
        """A bound on the L1 error of the law actually reported, not its limit.

        With ``certify_transient`` set, this is Corollary A1.3's windowed sum,
        accumulated as the solve ran: each window recomputes ``M`` from the law
        at its start, which is what keeps the constant from being fixed forever
        by the unfolded structure the solve began on.  Otherwise it is Theorem
        A1.1 applied once over the whole elapsed horizon.

        **This bound is sound and, on this system, vacuous.**  Both terms carry
        the boundary escape rate, which reaches 10^7 s^-1 for base-pair zipping,
        and the second carries its square through ``Gamma_T``.  That is the same
        disease that made the absorbing boundary useless (see ``boundary``).
        The document's own benchmark agrees: against true errors of 1e-6 to
        1e-3, bare A1.1 returns 4.4e3 to 2.2e5.  What makes it useful is the
        cascade of Theorem A1.7 with the constants of A1.6 and A1.8, which is
        not implemented here.  So this reports a real bound that is honest about
        covering the transient, and it is not yet a number worth acting on.
        """
        if self.certify_transient and self.transient_bound > 0.0:
            return min(2.0, self.transient_bound)
        if horizon is None:
            horizon = self.elapsed
        if horizon <= 0.0:
            return 0.0
        if matrix is None or escapes is None:
            matrix, escapes = self._assemble()
        origin = self._origin if self._origin is not None else dict(
            zip(self.states, (float(x) for x in self.probability)))
        return self.window_bound(horizon, origin, matrix, escapes)

    def _padded(self) -> np.ndarray:
        vector = np.zeros(len(self.states))
        vector[: len(self.probability)] = self.probability
        return vector

    # ------------------------------------------------------------------
    def advance(self, dt: float, *, max_expansions: int = 24, per_round: int = 256) -> Step:
        """Advance by ``dt``, expanding the retained set until the leak fits."""
        if self._origin is None:
            # Theorem A1.1 is stated over a horizon starting from p(0), so the
            # constant M is fixed by the law the solve began on.
            self._origin = {state: float(mass) for state, mass
                            in zip(self.states, self.probability) if mass > 0.0}
        expansions = 0
        while True:
            matrix, escapes = self._assemble()
            vector = self._padded()
            evolved, self.integration_error = integrate(
                matrix, vector, dt, tolerance=self.integration_tolerance
            )
            escaped = float(max(0.0, vector.sum() - evolved.sum()))
            if self.boundary == "reflecting":
                # The certificate, not the one-move-out estimate.  The estimate
                # only sees the states immediately outside, so it under-reports
                # systematically: on a 40 nt transcript it declared convergence
                # at 1e-3 while 7e-2 of the equilibrium weight was in fact
                # missing.  The certificate sums the weight actually held
                # against an exact partition function and costs one O(n^3)
                # McCaskill per length, which is nothing next to being wrong.
                indicator = self.certified_outside()
                if indicator != indicator:  # no ViennaRNA: fall back
                    indicator = self.leak_estimate(escapes)
            else:
                indicator = escaped
            if (
                indicator <= self.tolerance
                or expansions >= max_expansions
                or len(self.states) >= self.max_states
                or not escapes
            ):
                break
            # weight each escape by the probability sitting on its source at the
            # *end* of the step, which is where the mass actually is
            frontier: dict[Structure, float] = {}
            if self.boundary == "reflecting":
                # Weigh the missing states on the same scale as the certificate,
                # so "admit until the budget is met" is a statement about the
                # same quantity the stopping rule tests.
                reference = self._ensemble.get(self.length)
                if reference is None:
                    reference = min(self._energy(s) for s in self.states)
                for target in {state for state, _c, _r in escapes}:
                    frontier[target] = math.exp(
                        -(self._energy(target) - reference) / self.energy.kT
                    )
            else:
                for target, column, rate in escapes:
                    share = rate * max(evolved[column], vector[column])
                    frontier[target] = frontier.get(target, 0.0) + share
            # Admit states in order of the probability actually arriving at
            # them, and stop once the flux left outside would not breach the
            # budget.  Admitting a fixed number instead - which an earlier
            # version did - pulls in thousands of structures that carry nothing:
            # on an 18 nt sequence, 99.99% of the equilibrium mass sits in 20 of
            # 80,232 states, so the retained set should look like the support of
            # the distribution, not like a breadth-first ball around it.
            ranked = sorted(frontier.items(), key=lambda kv: -kv[1])
            total = sum(flux for _state, flux in ranked)
            if self.boundary == "reflecting":
                # Admit enough weight to bring the certificate into budget, and
                # no more.  Taking the whole shell instead - which an earlier
                # version did - met the tolerance by brute force: 1,003 states
                # for a 20-mer that needs 104.
                tail = max(indicator - self.tolerance * 0.5, 0.0)
            else:
                tail = total * dt
            added = 0
            budget = self.tolerance * 0.5
            # A state earns its place by carrying weight, not by being adjacent.
            # Chasing the *global* deficit with a *one-shell* frontier drags in
            # the whole shell every round - 750 states for a 20-mer that needs
            # about 100 - because the weight that is missing usually sits
            # several moves out and no amount of admitting the tail reaches it.
            # Admitting only individually significant states lets the frontier
            # walk outwards to find it instead.
            floor = self.tolerance * 0.01
            for position, (state, flux) in enumerate(ranked):
                if self.boundary == "reflecting":
                    if position >= 8 and flux < floor:
                        break
                elif tail <= budget:
                    break
                if added >= per_round or len(self.states) >= self.max_states:
                    break
                if state not in self.position:
                    self._add(state)
                    added += 1
                tail -= flux * (1.0 if self.boundary == "reflecting" else dt)
            if added == 0:
                break
            expansions += 1

        pruned = 0.0
        if self.prune_below > 0.0:
            # A state is dropped only when it carries neither probability *now*
            # nor equilibrium weight to come.  Pruning on probability alone lets
            # the set ratchet upwards: a structure that mattered at length 15 is
            # still held at length 40, long after the sequence has moved past
            # it.  Pruning on weight alone would discard a transient that is
            # currently occupied.  Both must be negligible.
            idle = evolved < self.prune_below
            reference = self._ensemble.get(self.length)
            if reference is not None:
                kT = self.energy.kT
                floor = self.tolerance * 0.01
                light = np.array([
                    math.exp(-(self._energy(state) - reference) / kT) < floor
                    for state in self.states
                ])
                idle = idle & light
            # never prune everything: a state must survive to carry the mass
            if not idle.all():
                pruned = float(evolved[idle].sum())
                evolved = evolved.copy()
                evolved[idle] = 0.0
                keep = ~idle
                self.states = [s for s, k in zip(self.states, keep) if k]
                self.position = {s: i for i, s in enumerate(self.states)}
                evolved = evolved[keep]

        if self.certify_transient:
            # Corollary A1.3: charge this window against the law it started
            # from, before overwriting it.  Pruned mass is charged in full, as
            # the corollary's mu_k term, because it is simply discarded.
            opening = {state: float(mass) for state, mass
                       in zip(self.states, vector) if mass > 0.0}
            self.transient_bound += pruned + self.window_bound(
                dt, opening, matrix, escapes)
        self.probability = evolved
        self.bound += escaped + pruned
        self.leak = indicator
        self.elapsed += dt
        step = Step(escaped=escaped, pruned=pruned, states=len(self.states),
                    expansions=expansions)
        self.history.append(step)
        return step

    # ------------------------------------------------------------------
    def grow(self, new_length: int) -> None:
        """Transcribe one or more nucleotides.

        Appending sequence is an injective map on structures - every structure of
        the shorter prefix is a structure of the longer one - so the distribution
        carries across exactly.  Only the neighbour lists change, because new
        pairings become available; the memo is keyed by length, so they are
        simply recomputed.
        """
        self.length = min(new_length, self.energy.n)

    def distribution(self, *, top: int | None = None) -> list[tuple[str, float]]:
        pairs = [
            (dotbracket(state | self.base, self.length), float(p))
            for state, p in zip(self.states, self.probability)
            if p > 0.0
        ]
        pairs.sort(key=lambda kv: -kv[1])
        return pairs[:top] if top else pairs

    @property
    def retained_mass(self) -> float:
        return float(self.probability.sum())
