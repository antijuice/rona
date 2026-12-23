"""Audit the certificate against the true error on a space small enough to enumerate.

This is the check behind the "FSP certificate" row of ``docs/v2-design.md``.  It
solves the full master equation densely and compares the exact answer against a
truncated solve, reporting the true L1 error beside the two numbers the solver
reports: the truncation certificate and the integration-error estimate.

Two things it establishes, both of which the table used to get wrong:

1.  ``certified_outside`` has to be an L1 figure.  The equilibrium weight outside
    the retained set, ``1 - pi(T)``, is a total-variation distance; the L1
    distance is twice it.  At ``tol = 1e-2``, ``t = 1`` the true error is
    3.59e-4 against a certificate of 5.15e-4 -- but against the bare weight,
    2.58e-4, the bound is *violated*, by a factor of 1.39.

2.  The certificate bounds the error only once the retained set has equilibrated.
    At short times the true error runs 5x to 363x above truncation and
    integration error combined.  That gap is problem A1 of
    ``docs/abstract-problem.md``: the reflecting-truncation bound is derived from
    the stationary law and says nothing about the transient one.  Theorem A1.1
    gives a transient bound; it is not implemented here.

Run with no arguments.  Takes a couple of minutes: the dense matrix exponential
is what makes the reference exact at stiff times, where ``expm_multiply`` stalls.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from rona.energy.evaluator import FoldingEnergy
from rona.master.cache import EnergyCache
from rona.master.fsp import Solver
from rona.master.moves import MoveModel, candidate_pairs, neighbours
from rona.master.structures import EMPTY

SEQUENCE = "GGGAAACCCAAAGGGAAACCC"
TOLERANCES = (1e-1, 1e-2, 1e-3)
TIMES = (1e-4, 1e-2, 1.0, 1e3)


def exact_generator(sequence: str):
    """Enumerate the reachable space and build its generator, as a dense column."""
    model = MoveModel()
    cache = EnergyCache(FoldingEnergy(sequence))
    n = len(sequence)
    pairs = candidate_pairs(cache, n, model)
    index, order, stack = {EMPTY: 0}, [EMPTY], [EMPTY]
    while stack:
        state = stack.pop()
        for target, _rate in neighbours(cache, state, n, model, pairs):
            if target not in index:
                index[target] = len(order)
                order.append(target)
                stack.append(target)
    rows: list[int] = []
    cols: list[int] = []
    data: list[float] = []
    diagonal = np.zeros(len(order))
    for column, state in enumerate(order):
        for target, rate in neighbours(cache, state, n, model, pairs):
            diagonal[column] -= rate
            rows.append(index[target])
            cols.append(column)
            data.append(rate)
    rows.extend(range(len(order)))
    cols.extend(range(len(order)))
    data.extend(diagonal.tolist())
    matrix = csr_matrix((data, (rows, cols)), shape=(len(order),) * 2)
    return index, order, matrix


def main() -> None:
    index, order, matrix = exact_generator(SEQUENCE)
    print("%s   |S| = %d\n" % (SEQUENCE, len(order)))
    header = ("tol", "t", "states", "true L1", "truncation", "integration",
              "sum", "true/sum")
    print("%-8s %-8s %-7s %-12s %-12s %-12s %-12s %-9s" % header)
    for tolerance in TOLERANCES:
        for t in TIMES:
            start = np.zeros(len(order))
            start[0] = 1.0
            reference = expm(matrix.toarray() * t) @ start

            solver = Solver(EnergyCache(FoldingEnergy(SEQUENCE)), MoveModel(),
                            length=len(SEQUENCE), tolerance=tolerance)
            solver.advance(t)
            got = np.zeros(len(order))
            for state, p in zip(solver.states, solver.probability):
                got[index[state]] += float(p)

            true = float(np.abs(got - reference).sum())
            truncation = solver.certified_outside()
            integration = float(solver.integration_error)
            total = truncation + integration
            ratio = ("%.2f" % (true / total)) if total > 0 else "-"
            print("%-8.0e %-8.0e %-7d %-12.4e %-12.4e %-12.4e %-12.4e %-9s" % (
                tolerance, t, len(solver.states), true, truncation,
                integration, total, ratio))


if __name__ == "__main__":
    main()
