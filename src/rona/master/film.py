"""Presenting a v2 time course to the renderer, without inventing trajectories.

The renderer in :mod:`rona.render` was written against v1's ``Ensemble``, which
is a bundle of sampled trajectories: every quantity it draws - a structure's
population, a pair's probability, the mean energy and its spread - is a count
over those samples divided by how many there are.

v2 has no samples.  It has the distribution itself, so each of those quantities
is available exactly rather than estimated, and this adapter computes them that
way:

    population of a structure   = its probability
    P(i paired to j) at time t  = sum of p over states containing (i,j)
    mean energy                 = sum of p * G
    spread                      = sqrt(sum p * G^2 - mean^2)

Nothing is resampled and no pseudo-trajectories are fabricated to fill the old
shape, which matters because a movie is the most persuasive artefact this package
produces and it should not be persuasive about numbers it did not compute.

The one thing that does not carry over is ``mode="trajectory"``: a single
realisation of the process is exactly what solving the master equation does not
give you.  Asking for it raises rather than quietly showing the dominant path
under a misleading label.

Two things have to be done to the *labels* before the population panels mean
anything, and both are about identity rather than about numbers.

**Pad to the full sequence.**  A dot-bracket string grows with the transcript, so
one persistent fold is a different string at every length - ``((((....))))`` at
12 nt and ``((((....)))).`` at 13 nt.  Measured on a fold held across three
nucleotides, that is six labels for two structures.  The stacked population plot
then has hundreds of bands each alive for one frame, the "keep the longest-lived
eleven" rule collapses all of them into the remainder band, and the gallery of
competing structures comes out empty.  Padding with dots makes a fold one label
for as long as it lasts.

**Group into basins, optionally.**  Even padded, a microstate distribution
shimmers: a helix breathing at its end is a dozen labels carrying a few percent
each.  ``grouping="basin"`` runs the same steepest-descent coarse-graining that
:mod:`rona.master.coarse` uses for the DrTransformer comparison, so the bands
become the macrostates other tools report.  It changes only what the population
panel and the gallery are keyed by - the pair probabilities, the energies and the
drawn structure stay the exact microstate ensemble.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from ..struct import iter_pairs, parse_dotbracket
from .cache import EnergyCache
from .structures import dotbracket as _dotbracket, from_dotbracket


@dataclass(slots=True)
class Reel:
    """A v2 time course in the shape the renderer expects."""

    seq: str
    times: list[float]
    #: Transcript length at each time point.
    lengths: list[int]
    #: The distribution at each time point: ``{dot-bracket: probability}``.
    frames: list[dict[str, float]]
    #: Exact mean free energy and its standard deviation, per time point.
    energies: np.ndarray = field(default_factory=lambda: np.zeros((0, 2)))
    #: Certified equilibrium weight outside the retained set, per time point.
    certificates: list[float] = field(default_factory=list)
    #: ``"none"`` keys the population panels by structure, ``"basin"`` by the
    #: local minimum each structure descends to.
    grouping: str = "none"
    #: Kept so basin grouping can evaluate energies; ``None`` disables it.
    energy: EnergyCache | None = None

    # -- the parts of v1's Ensemble that the renderer actually reads ---------
    @property
    def n_times(self) -> int:
        return len(self.times)

    @property
    def n_trajectories(self) -> int:
        """There are none.  Reported as 1 so callers that divide do not blow up.

        Kept deliberately unhelpful: anything that wants a trajectory count from
        a solved master equation is asking the wrong object.
        """
        return 1

    @property
    def structures(self) -> list[list[str]]:
        """Structures ranked by probability at each time, most probable first."""
        return [
            [db for db, _p in sorted(frame.items(), key=lambda kv: -kv[1])]
            for frame in self.frames
        ]

    def _label(self, db: str) -> str:
        """A structure's identity across the whole movie: padded to full length."""
        return db.ljust(len(self.seq), ".")

    def _grouped(self):
        """The per-time distributions keyed the way the population panels want."""
        if self.grouping != "basin":
            return [
                {self._label(db): p for db, p in frame.items()}
                for frame in self.frames
            ]
        if self.energy is None:
            raise ValueError("basin grouping needs the energy model")
        from .coarse import local_minimum

        memo: dict = {}
        out = []
        for frame, length in zip(self.frames, self.lengths):
            grouped: dict[str, float] = {}
            for db, p in frame.items():
                bottom = local_minimum(
                    self.energy, from_dotbracket(db), length, memo=memo
                )
                label = self._label(_dotbracket(bottom, length))
                grouped[label] = grouped.get(label, 0.0) + p
            out.append(grouped)
        return out

    def dominant(self) -> list[tuple[str, float]]:
        out = []
        for frame, length in zip(self.frames, self.lengths):
            if not frame:
                out.append(("." * length, 1.0))
                continue
            out.append(max(frame.items(), key=lambda kv: kv[1]))
        return out

    def occupancy(self, *, min_population: float = 0.0):
        """``(labels, matrix)`` with ``matrix[s, t]`` the exact probability.

        Ordered by when each structure first becomes populated, so a stacked plot
        reads left to right as a folding pathway - the same convention v1 used, so
        the panels mean the same thing.
        """
        grouped = self._grouped()
        first_seen: dict[str, int] = {}
        peak: dict[str, float] = {}
        for t, frame in enumerate(grouped):
            for label, p in frame.items():
                first_seen.setdefault(label, t)
                peak[label] = max(peak.get(label, 0.0), p)
        labels = [
            label
            for label in sorted(first_seen, key=lambda s: (first_seen[s], s))
            if peak[label] >= min_population
        ]
        index = {label: k for k, label in enumerate(labels)}
        matrix = np.zeros((len(labels), self.n_times))
        for t, frame in enumerate(grouped):
            for label, p in frame.items():
                k = index.get(label)
                if k is not None:
                    matrix[k, t] = p
        return labels, matrix

    def pair_probabilities(self) -> np.ndarray:
        size = len(self.seq)
        out = np.zeros((self.n_times, size, size))
        for t, frame in enumerate(self.frames):
            for db, p in frame.items():
                for i, j in iter_pairs(parse_dotbracket(db)):
                    if j < size:
                        out[t, i, j] += p
        return out

    def unpaired_probability(self) -> np.ndarray:
        size = len(self.seq)
        out = np.zeros((self.n_times, size))
        for t, frame in enumerate(self.frames):
            for db, p in frame.items():
                for i, character in enumerate(db):
                    if character == "." and i < size:
                        out[t, i] += p
        return out

    def mean_energy(self) -> np.ndarray:
        return self.energies[:, 0] if len(self.energies) else np.zeros(self.n_times)

    def energy_spread(self) -> np.ndarray:
        return self.energies[:, 1] if len(self.energies) else np.zeros(self.n_times)


def _moments(energy: EnergyCache, frame: dict[str, float], length: int):
    """Exact mean and standard deviation of the free energy at one time point."""
    mass = sum(frame.values())
    if mass <= 0.0:
        return 0.0, 0.0
    first = second = 0.0
    for db, p in frame.items():
        g = energy.of(from_dotbracket(db), length)
        first += p * g
        second += p * g * g
    first /= mass
    second /= mass
    return first, math.sqrt(max(0.0, second - first * first))


def reel(
    sequence: str,
    frames,
    energy=None,
    *,
    top: int | None = None,
    grouping: str = "none",
) -> Reel:
    """Build a :class:`Reel` from the frames a ``transcribe`` generator yielded.

    Takes either kind of frame - :class:`rona.master.cotrans.Frame` from the flat
    solver or :class:`rona.master.anchored.AnchoredFrame` - since both carry a
    time, a transcript length and a distribution.
    """
    if energy is None:
        from ..energy.evaluator import FoldingEnergy

        energy = FoldingEnergy(sequence)
    if not isinstance(energy, EnergyCache):
        energy = EnergyCache(energy)

    times: list[float] = []
    lengths: list[int] = []
    distributions: list[dict[str, float]] = []
    moments: list[tuple[float, float]] = []
    certificates: list[float] = []
    for item in frames:
        rows = item.distribution
        if top is not None:
            rows = sorted(rows, key=lambda kv: -kv[1])[:top]
        distribution = {db: float(p) for db, p in rows}
        length = min(item.available, len(sequence))
        times.append(float(item.time))
        lengths.append(length)
        distributions.append(distribution)
        moments.append(_moments(energy, distribution, length))
        certificate = getattr(item, "certificate", None)
        if hasattr(certificate, "outside"):
            certificate = certificate.outside
        certificates.append(
            float("nan") if certificate is None else float(certificate)
        )
    if grouping not in ("none", "basin"):
        raise ValueError("grouping must be 'none' or 'basin'")
    return Reel(
        seq=sequence,
        times=times,
        lengths=lengths,
        frames=distributions,
        energies=np.array(moments) if moments else np.zeros((0, 2)),
        certificates=certificates,
        grouping=grouping,
        energy=energy,
    )
