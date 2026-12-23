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
              "sum", "true/sum", "A1.1", "true/A1.1")
    print("%-8s %-8s %-7s %-12s %-12s %-12s %-12s %-9s %-12s %-10s" % header)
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
            a11 = solver.transient_certificate()
            held = ("%.3f" % (true / a11)) if a11 > 0 else "-"
            print("%-8.0e %-8.0e %-7d %-12.4e %-12.4e %-12.4e %-12.4e %-9s %-12.4e %-10s" % (
                tolerance, t, len(solver.states), true, truncation,
                integration, total, ratio, a11, held))


def diagnose() -> None:
    """Why Theorem A1.1's bound is sound but vacuous here.

    The bound is ``2*M*delta + M*sqrt(pi(T)*Gamma_T)*(1-e^{-lam*t})/lam``.  M is
    not the problem: it decays from ~9e3 to 1.00 as the law relaxes, so the
    first term falls to 7e-4.  Gamma_T is the problem.  It is the second moment
    of the boundary escape rate, and base-pair zipping runs at 10^7 s^-1, so the
    L2 route pays sqrt(pi(T)*Gamma_T) ~ 4e4 against a quantity that can never
    exceed 2.  A1.6 and A1.8 replace that square root by the boundary sum itself
    times a decay profile; the sum alone is 22x smaller, and the profile -- which
    the fast modes make far smaller than 1/lam_T -- is what would close the rest.
    """
    import math

    print("\nWhere the A1.1 constant goes (tol = 1e-2, t = 1):")
    solver = Solver(EnergyCache(FoldingEnergy(SEQUENCE)), MoveModel(),
                    length=len(SEQUENCE), tolerance=1e-2)
    solver.advance(1.0)
    matrix, escapes = solver._assemble()
    weights = solver.equilibrium()
    retained = float(weights.sum())
    rates = solver.escape_rates(escapes)
    moment = solver.flux_moment(escapes, weights)
    gap = solver.reflecting_gap(matrix)
    concentration = solver.concentration()
    delta = max(0.0, 1.0 - retained)
    l2 = math.sqrt(retained * moment)
    boundary_sum = float((weights * rates).sum())
    print("  M                       = %.4e" % concentration)
    print("  delta                   = %.4e" % delta)
    print("  Gamma_T                 = %.4e" % moment)
    print("  lam_T                   = %.4e" % gap)
    print("  max q_out               = %.4e" % rates.max())
    print("  term 1: 2*M*delta       = %.4e" % (2.0 * concentration * delta))
    print("  L2 route:  sqrt(pi(T)*Gamma_T) = %.4e" % l2)
    print("  A1.6/A1.8: sum pi(z)q_out(z)   = %.4e  (%.0fx smaller)"
          % (boundary_sum, l2 / boundary_sum))
    print("  trivial bound on any L1 distance here = 2")


if __name__ == "__main__":
    main()
    diagnose()
