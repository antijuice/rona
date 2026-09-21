"""The renderer adapter: exact quantities, and no invented trajectories.

A movie is the most persuasive thing this package produces, so the numbers behind
it have to be the ones the solver computed.  v1's renderer reads populations as
counts over sampled trajectories; v2 has a distribution instead, and these tests
pin that the adapter reports it exactly rather than resampling it into the old
shape.
"""

from __future__ import annotations

import numpy as np
import pytest

from rona.energy.evaluator import FoldingEnergy
from rona.master.cache import EnergyCache
from rona.master.film import Reel, reel
from rona.master.structures import from_dotbracket

SEQ = "GGCGCAAAAGCGCCAAAGGGAAACCC"


class Fake:
    """A frame of the shape both transcribe generators yield."""

    def __init__(self, time, available, distribution, certificate=None):
        self.time = time
        self.available = available
        self.transcript = available
        self.distribution = distribution
        self.certificate = certificate


def frames():
    return [
        Fake(0.0, 14, [("." * 14, 1.0)], 1e-4),
        Fake(0.1, 14, [(".((((....))))." , 0.7), ("." * 14, 0.3)], 2e-4),
        Fake(0.2, 14, [("(((((....)))))", 0.9), (".((((....))))." , 0.1)], 3e-4),
    ]


def test_populations_are_probabilities_not_counts():
    it = reel(SEQ, frames())
    labels, matrix = it.occupancy()
    assert matrix.shape == (3, 3)
    assert matrix.sum(axis=0) == pytest.approx([1.0, 1.0, 1.0])
    # ordered by when each structure first appears, so a stacked plot reads as a pathway
    assert labels[0] == "." * len(SEQ)
    assert it.dominant()[1] == (".((((....))))." , 0.7)


def test_pair_probabilities_are_summed_exactly():
    it = reel(SEQ, frames())
    matrix = it.pair_probabilities()
    assert matrix.shape == (3, len(SEQ), len(SEQ))
    # (1,12) is the inner pair of both helices, so at t=2 it is in everything
    assert matrix[1][1][12] == pytest.approx(0.7)
    assert matrix[2][1][12] == pytest.approx(1.0)
    # (0,13) closes only the longer helix, so it tracks that structure alone
    assert matrix[2][0][13] == pytest.approx(0.9)
    assert matrix[1][0][13] == pytest.approx(0.0)
    # nothing outside the transcribed prefix
    assert matrix[0].sum() == pytest.approx(0.0)


def test_the_energy_moments_are_the_distribution_not_a_sample():
    energy = EnergyCache(FoldingEnergy(SEQ))
    rows = frames()
    it = reel(SEQ, rows, energy)
    for t, row in enumerate(rows):
        expected = sum(
            p * energy.of(from_dotbracket(db), row.available)
            for db, p in row.distribution
        )
        assert it.mean_energy()[t] == pytest.approx(expected)
    # a single-structure frame has no spread; a split one does
    assert it.energy_spread()[0] == pytest.approx(0.0)
    assert it.energy_spread()[1] > 0.0


def test_trajectory_mode_is_refused_rather_than_faked():
    """A solved master equation has no realisations, so do not pretend otherwise."""
    from rona.render.movie import MovieOptions, _series_structures

    it = reel(SEQ, frames())
    with pytest.raises(ValueError, match="no sampled trajectories"):
        _series_structures(it, MovieOptions(mode="trajectory", trajectory=5))


def test_top_truncation_keeps_the_most_probable():
    it = reel(SEQ, frames(), top=1)
    assert [len(f) for f in it.frames] == [1, 1, 1]
    assert it.dominant()[1][0] == ".((((....))))."


def test_a_certificate_object_is_unwrapped_and_a_bare_float_is_kept():
    class Cert:
        outside = 5e-4

    rows = [Fake(0.0, 14, [("." * 14, 1.0)], Cert()),
            Fake(0.1, 14, [("." * 14, 1.0)], 7e-4),
            Fake(0.2, 14, [("." * 14, 1.0)], None)]
    it = reel(SEQ, rows)
    assert it.certificates[0] == pytest.approx(5e-4)
    assert it.certificates[1] == pytest.approx(7e-4)
    assert np.isnan(it.certificates[2])


def growing():
    """One fold held while the chain grows: a new dot-bracket string each time.

    The 5 bp helix and the 4 bp one that breathes off its end are both real folds
    of this sequence - GGCGC pairs with GCGCC - which matters, because a
    chemically impossible structure is its own local minimum for want of any move
    out of it, and would make the basin test pass for the wrong reason.
    """
    return [
        Fake(0.1, 14, [("(((((....)))))", 0.97), (".((((....)))).", 0.03)]),
        Fake(0.2, 15, [("(((((....))))).", 0.97), (".((((....))))..", 0.03)]),
        Fake(0.3, 16, [("(((((....)))))..", 0.97), (".((((....))))...", 0.03)]),
    ]


def test_a_fold_held_while_the_chain_grows_is_one_band_not_six():
    """Regression: unpadded labels made the population panels useless.

    A dot-bracket grows with the transcript, so one persistent fold is a
    different string at every length.  Unpadded, these three frames give six
    labels for two structures; the stacked plot then has hundreds of one-frame
    bands, `top_bands` drops them all into the remainder, and the gallery of
    competing structures renders empty - which is exactly what the first movie
    did.
    """
    it = reel(SEQ, growing())
    labels, matrix = it.occupancy(min_population=0.02)
    assert len(labels) == 2
    assert matrix[:, 2] == pytest.approx([0.97, 0.03])
    assert all(len(label) == len(SEQ) for label in labels)
    # every column still sums to the frame's mass
    assert matrix.sum(axis=0) == pytest.approx([1.0, 1.0, 1.0])


def test_basin_grouping_merges_a_breathing_helix():
    """The two structures differ by one terminal pair, so they are one basin."""
    energy = EnergyCache(FoldingEnergy(SEQ))
    plain = reel(SEQ, growing(), energy)
    grouped = reel(SEQ, growing(), energy, grouping="basin")
    assert len(plain.occupancy()[0]) == 2
    labels, matrix = grouped.occupancy()
    assert len(labels) == 1
    assert matrix[:, 2] == pytest.approx([1.0])


def test_grouping_changes_only_the_population_keys():
    """Pair probabilities, energies and the drawn structure stay exact."""
    energy = EnergyCache(FoldingEnergy(SEQ))
    plain = reel(SEQ, growing(), energy)
    grouped = reel(SEQ, growing(), energy, grouping="basin")
    assert np.array_equal(plain.pair_probabilities(), grouped.pair_probabilities())
    assert plain.mean_energy() == pytest.approx(grouped.mean_energy())
    assert plain.dominant() == grouped.dominant()


def test_an_unknown_grouping_is_refused():
    with pytest.raises(ValueError, match="grouping must be"):
        reel(SEQ, growing(), grouping="clusters")
