#!/usr/bin/env python3
"""
Note from SG, 7/13/26:  The below script was written by ChatGPT5.6 Sol model and manually reviewed by SG.  Output was verified using inspection by hand.
"""
"""
design_gc_controls.py

Generate two composition-matched negative-control sequences from one input FASTA:

1. GC-mask-preserving, motif-depleted redesign
   - At every position, G/C remains G/C and A/T remains A/T.
   - Therefore GC content is preserved exactly in every possible window.
   - Candidate sequences must satisfy a user-defined Hamming-distance range.
   - Within that feasible range, continuous PWM motif burden is minimized.
   - The deterministic A<->T / C<->G exact complement is explicitly excluded.

2. Exact overlapping-dinucleotide-preserving shuffle
   - Preserves all 16 directed overlapping dinucleotide counts exactly.
   - A large pool of randomized Eulerian-trail shuffles is generated.
   - Candidates are prescreened for local-GC similarity and sequence divergence,
     then ranked by motif burden.

Motifs must be supplied in MEME-format DNA PWM form. The scorer uses continuous
PWM log-odds scores on both strands. It is intentionally not limited to called
FIMO hits, so subthreshold/latent motif burden contributes to the objective.

Dependencies:
    Python >= 3.9
    numpy

Example:
    python design_gc_controls.py \
        --fasta active_sequence.fa \
        --motifs JASPAR2026_CORE_vertebrates_non-redundant_pfms_meme.txt \
        --out-prefix gc_controls \
        --gc-candidates 250 \
        --gc-rounds 3 \
        --gc-beam 10 \
        --gc-children 8 \
        --gc-min-hamming 0.50 \
        --gc-max-hamming 0.90 \
        --dinuc-pool 20000 \
        --dinuc-prescreen 300 \
        --gc-windows 10,20,50 \
        --seed 7

Outputs:
    <prefix>.fasta
    <prefix>.ranked_candidates.tsv
    <prefix>.summary.txt

Notes:
- The optimization is stochastic. Run several seeds and compare the top designs.
- For genomic replacement experiments, provide the actual flanking sequences
  with --left-flank and --right-flank so junction-spanning motifs are scored.
- This script creates "motif-depleted" controls, not truly motif-free sequences.
"""

from __future__ import annotations

import argparse
import csv
import heapq
import math
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np


DNA = "ACGT"
BASE_TO_INT = np.full(256, -1, dtype=np.int8)
for _i, _b in enumerate(DNA):
    BASE_TO_INT[ord(_b)] = _i

GC_ALTERNATIVE = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
}


@dataclass(frozen=True)
class Motif:
    name: str
    pwm: np.ndarray       # shape (width, 4), columns A,C,G,T
    log_odds: np.ndarray  # shape (width, 4)
    min_score: float
    max_score: float

    @property
    def width(self) -> int:
        return int(self.pwm.shape[0])


@dataclass
class CandidateMetrics:
    construct_type: str
    rank: int
    sequence: str
    objective: float
    motif_burden: float
    max_norm_motif_score: float
    soft_norm_motif_score: float
    hamming_fraction: float
    longest_unchanged_run: int
    local_gc_rms: float
    local_gc_max_abs: float
    homopolymer_excess: float
    exact_gc_mask: bool
    exact_dinucleotide_counts: bool


def read_single_fasta(path: Path) -> Tuple[str, str]:
    """Read exactly one FASTA record."""
    name: Optional[str] = None
    chunks: List[str] = []
    records = 0

    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                records += 1
                if records > 1:
                    raise ValueError(
                        f"{path} contains more than one FASTA record. "
                        "Provide exactly one sequence."
                    )
                name = line[1:].strip() or "input_sequence"
            else:
                if name is None:
                    raise ValueError(f"{path} does not begin with a FASTA header.")
                chunks.append(re.sub(r"\s+", "", line).upper())

    if name is None or not chunks:
        raise ValueError(f"No FASTA sequence found in {path}.")

    seq = "".join(chunks)
    invalid = sorted(set(seq) - set(DNA))
    if invalid:
        raise ValueError(
            "Only unambiguous A/C/G/T sequences are supported. "
            f"Invalid characters: {invalid}"
        )
    if len(seq) < 2:
        raise ValueError("Sequence must be at least 2 nt long.")
    return name, seq


def parse_meme_background(lines: Sequence[str]) -> Optional[np.ndarray]:
    """
    Parse a MEME 'Background letter frequencies' block if present.
    Returns frequencies in A,C,G,T order.
    """
    for i, line in enumerate(lines):
        if line.strip().lower().startswith("background letter frequencies"):
            tokens: List[str] = []
            for j in range(i + 1, min(i + 4, len(lines))):
                tokens.extend(lines[j].replace("=", " ").split())
                if all(base in tokens for base in DNA):
                    break
            values: Dict[str, float] = {}
            k = 0
            while k + 1 < len(tokens):
                if tokens[k] in DNA:
                    try:
                        values[tokens[k]] = float(tokens[k + 1])
                    except ValueError:
                        pass
                    k += 2
                else:
                    k += 1
            if all(base in values for base in DNA):
                arr = np.array([values[b] for b in DNA], dtype=float)
                arr /= arr.sum()
                return arr
    return None


def parse_meme_motifs(
    path: Path,
    background: np.ndarray,
    pseudocount: float = 1e-6,
    include_regex: Optional[str] = None,
    exclude_regex: Optional[str] = None,
    max_motifs: Optional[int] = None,
) -> List[Motif]:
    """
    Parse DNA PWMs from a MEME-format motif file.

    Expected matrix column order is A C G T, as in standard MEME DNA files.
    """
    lines = path.read_text().splitlines()
    include = re.compile(include_regex, re.I) if include_regex else None
    exclude = re.compile(exclude_regex, re.I) if exclude_regex else None

    motifs: List[Motif] = []
    i = 0
    current_name: Optional[str] = None

    while i < len(lines):
        line = lines[i].strip()

        if line.startswith("MOTIF "):
            parts = line.split(maxsplit=2)
            current_name = parts[1] if len(parts) >= 2 else f"motif_{len(motifs)+1}"
            i += 1
            continue

        if current_name and line.startswith("letter-probability matrix:"):
            match = re.search(r"\bw\s*=\s*(\d+)", line)
            if not match:
                raise ValueError(
                    f"Could not parse motif width for {current_name!r} in {path}."
                )
            width = int(match.group(1))
            matrix_rows: List[List[float]] = []
            for j in range(width):
                i += 1
                if i >= len(lines):
                    raise ValueError(f"Unexpected end of file in motif {current_name!r}.")
                fields = lines[i].strip().split()
                if len(fields) < 4:
                    raise ValueError(
                        f"Expected 4 PWM values in motif {current_name!r}, "
                        f"row {j+1}; got: {lines[i]!r}"
                    )
                matrix_rows.append([float(x) for x in fields[:4]])

            name_ok = True
            if include and not include.search(current_name):
                name_ok = False
            if exclude and exclude.search(current_name):
                name_ok = False

            if name_ok:
                pwm = np.asarray(matrix_rows, dtype=float)
                pwm = np.clip(pwm, pseudocount, None)
                pwm /= pwm.sum(axis=1, keepdims=True)

                log_odds = np.log2(pwm / background[None, :])
                min_score = float(np.min(log_odds, axis=1).sum())
                max_score = float(np.max(log_odds, axis=1).sum())

                motifs.append(
                    Motif(
                        name=current_name,
                        pwm=pwm,
                        log_odds=log_odds,
                        min_score=min_score,
                        max_score=max_score,
                    )
                )

                if max_motifs is not None and len(motifs) >= max_motifs:
                    break

            current_name = None
            i += 1
            continue

        i += 1

    if not motifs:
        raise ValueError(
            f"No motifs were parsed from {path}. "
            "Check that the file is a MEME-format DNA motif file and that any "
            "include/exclude regular expressions are not too restrictive."
        )
    return motifs


def sequence_background(seq: str, pseudocount: float = 1.0) -> np.ndarray:
    counts = np.array([seq.count(base) for base in DNA], dtype=float) + pseudocount
    return counts / counts.sum()


def encode_dna(seq: str) -> np.ndarray:
    raw = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    encoded = BASE_TO_INT[raw]
    if np.any(encoded < 0):
        raise ValueError("Sequence contains a non-ACGT character.")
    return encoded.astype(np.int8, copy=False)


def reverse_complement_encoded(encoded: np.ndarray) -> np.ndarray:
    # A(0)<->T(3), C(1)<->G(2)
    return (3 - encoded[::-1]).astype(np.int8, copy=False)


def motif_burden(
    seq: str,
    motifs: Sequence[Motif],
    beta: float = 8.0,       # Retained for command-line compatibility
    max_weight: float = 0.80,
    site_threshold: float = 0.60,
    site_power: float = 3.0,
    top_sites_per_motif: int = 3,
    top_motifs: int = 20,
) -> Tuple[float, float, float]:
    """
    Penalize the upper tail of motif scores rather than averaging over
    all motif-position combinations.

    Scores below site_threshold contribute nothing. Scores above the
    threshold are rescaled to 0-1 and raised to site_power, strongly
    penalizing high-affinity and near-high-affinity sites.
    """
    encoded = encode_dna(seq)
    rc = reverse_complement_encoded(encoded)

    per_motif_losses = []
    strongest_site_excess = 0.0

    for motif in motifs:
        width = motif.width
        if width > len(seq):
            continue

        denominator = motif.max_score - motif.min_score
        if denominator <= 1e-12:
            continue

        position_indices = np.arange(width)
        motif_site_scores = []

        for strand in (encoded, rc):
            windows = np.lib.stride_tricks.sliding_window_view(
                strand, width
            )

            raw_scores = motif.log_odds[
                position_indices[None, :],
                windows,
            ].sum(axis=1)

            normalized_scores = np.clip(
                (raw_scores - motif.min_score) / denominator,
                0.0,
                1.0,
            )

            motif_site_scores.append(normalized_scores)

        all_scores = np.concatenate(motif_site_scores)

        # Sites below the threshold contribute zero.
        excess = np.clip(
            (all_scores - site_threshold) /
            (1.0 - site_threshold),
            0.0,
            1.0,
        )

        powered_excess = excess ** site_power

        motif_max = float(np.max(powered_excess))
        strongest_site_excess = max(
            strongest_site_excess,
            motif_max,
        )

        number_to_keep = min(
            top_sites_per_motif,
            len(powered_excess),
        )

        if number_to_keep > 0:
            top_site_losses = np.partition(
                powered_excess,
                -number_to_keep,
            )[-number_to_keep:]

            top_site_mean = float(np.mean(top_site_losses))
        else:
            top_site_mean = 0.0

        # Emphasize the strongest site while also penalizing several
        # moderately strong sites for the same motif.
        per_motif_loss = (
            0.70 * motif_max
            + 0.30 * top_site_mean
        )

        per_motif_losses.append(per_motif_loss)

    if not per_motif_losses:
        return 0.0, 0.0, 0.0

    per_motif_losses_array = np.asarray(
        per_motif_losses,
        dtype=float,
    )

    number_of_top_motifs = min(
        top_motifs,
        len(per_motif_losses_array),
    )

    top_motif_losses = np.partition(
        per_motif_losses_array,
        -number_of_top_motifs,
    )[-number_of_top_motifs:]

    upper_tail_mean = float(np.mean(top_motif_losses))

    burden = (
        max_weight * strongest_site_excess
        + (1.0 - max_weight) * upper_tail_mean
    )

    return burden, strongest_site_excess, upper_tail_mean


def gc_mask(seq: str) -> np.ndarray:
    return np.fromiter((1 if base in "GC" else 0 for base in seq), dtype=np.int8)


def preserves_exact_gc_mask(reference: str, candidate: str) -> bool:
    return bool(np.array_equal(gc_mask(reference), gc_mask(candidate)))


def dinucleotide_counts(seq: str) -> Counter:
    return Counter(seq[i : i + 2] for i in range(len(seq) - 1))


def preserves_exact_dinucleotides(reference: str, candidate: str) -> bool:
    return dinucleotide_counts(reference) == dinucleotide_counts(candidate)


def hamming_fraction(reference: str, candidate: str) -> float:
    return sum(a != b for a, b in zip(reference, candidate)) / len(reference)


def longest_unchanged_run(reference: str, candidate: str) -> int:
    best = 0
    current = 0
    for a, b in zip(reference, candidate):
        if a == b:
            current += 1
            best = max(best, current)
        else:
            current = 0
    return best


def homopolymer_excess(seq: str, allowed_run: int = 5) -> float:
    """
    Penalize only bases beyond an allowed homopolymer run length.
    Returns excess bases divided by sequence length.
    """
    if not seq:
        return 0.0
    excess = 0
    run = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            run += 1
        else:
            if run > allowed_run:
                excess += run - allowed_run
            run = 1
    if run > allowed_run:
        excess += run - allowed_run
    return excess / len(seq)


def gc_profile(seq: str, window: int) -> np.ndarray:
    if window <= 0:
        raise ValueError("GC window sizes must be positive.")
    if window > len(seq):
        return np.array([sum(base in "GC" for base in seq) / len(seq)], dtype=float)
    arr = gc_mask(seq).astype(np.int32)
    csum = np.concatenate(([0], np.cumsum(arr)))
    counts = csum[window:] - csum[:-window]
    return counts / float(window)


def local_gc_difference(
    reference: str,
    candidate: str,
    windows: Sequence[int],
) -> Tuple[float, float]:
    rms_values: List[float] = []
    max_values: List[float] = []
    for window in windows:
        ref_profile = gc_profile(reference, window)
        cand_profile = gc_profile(candidate, window)
        diff = cand_profile - ref_profile
        rms_values.append(float(np.sqrt(np.mean(diff * diff))))
        max_values.append(float(np.max(np.abs(diff))))
    return float(np.mean(rms_values)), float(np.max(max_values))


def objective_score(
    reference: str,
    candidate: str,
    motif_score: float,
    local_gc_rms: float,
    longest_run: int,
    homopolymer_penalty: float,
    motif_weight: float,
    local_gc_weight: float,
    same_base_weight: float,
    unchanged_run_weight: float,
    homopolymer_weight: float,
) -> float:
    same_fraction = 1.0 - hamming_fraction(reference, candidate)
    return (
        motif_weight * motif_score
        + local_gc_weight * local_gc_rms
        + same_base_weight * same_fraction
        + unchanged_run_weight * (longest_run / len(reference))
        + homopolymer_weight * homopolymer_penalty
    )


def random_gc_mask_candidate(
    reference: str,
    rng: np.random.Generator,
    flip_probability: Optional[float] = None,
) -> str:
    """
    At each position choose either the reference base or its same-GC-class
    alternative.

    The default flip probability is 0.5, which samples the two allowed bases
    without bias toward the deterministic exact complement.
    """
    if flip_probability is None:
        flip_probability = 0.5
    chars = []
    for base in reference:
        if rng.random() < flip_probability:
            chars.append(GC_ALTERNATIVE[base])
        else:
            chars.append(base)
    return "".join(chars)


def exact_gc_mask_complement(reference: str) -> str:
    """Return the deterministic A<->T and C<->G complement under the GC mask."""
    return "".join(GC_ALTERNATIVE[base] for base in reference)


def valid_gc_mask_candidate(
    reference: str,
    candidate: str,
    min_hamming_fraction: float,
    max_hamming_fraction: float,
) -> bool:
    """
    Apply hard feasibility constraints for the GC-mask design.

    Divergence is a constraint, not a rewarded component of the objective.
    The exact deterministic GC-mask complement is excluded even when it falls
    inside the allowed Hamming-distance interval.
    """
    if not preserves_exact_gc_mask(reference, candidate):
        return False
    if candidate == exact_gc_mask_complement(reference):
        return False
    distance = hamming_fraction(reference, candidate)
    return min_hamming_fraction <= distance <= max_hamming_fraction


def mutate_gc_mask_candidate(
    seq: str,
    rng: np.random.Generator,
    n_changes: int,
) -> str:
    chars = list(seq)
    n_changes = max(1, min(n_changes, len(chars)))
    positions = rng.choice(len(chars), size=n_changes, replace=False)
    for idx in positions:
        chars[int(idx)] = GC_ALTERNATIVE[chars[int(idx)]]
    return "".join(chars)


def dinucleotide_shuffle(seq: str, rng: np.random.Generator) -> str:
    """
    Generate an exact overlapping-dinucleotide-preserving shuffle using a
    randomized Eulerian trail through a directed nucleotide multigraph.

    Each adjacent pair x->y in the original sequence is an edge. Any Eulerian
    trail using every edge once has exactly the same directed dinucleotide
    multiset.
    """
    adjacency: Dict[str, List[str]] = {base: [] for base in DNA}
    for a, b in zip(seq[:-1], seq[1:]):
        adjacency[a].append(b)

    for base in DNA:
        rng.shuffle(adjacency[base])

    stack = [seq[0]]
    path: List[str] = []

    while stack:
        current = stack[-1]
        if adjacency[current]:
            stack.append(adjacency[current].pop())
        else:
            path.append(stack.pop())

    shuffled = "".join(reversed(path))
    if len(shuffled) != len(seq):
        raise RuntimeError("Eulerian shuffling failed to preserve sequence length.")
    if not preserves_exact_dinucleotides(seq, shuffled):
        raise RuntimeError("Eulerian shuffling failed to preserve dinucleotide counts.")
    return shuffled


def score_full_sequence(
    core: str,
    left_flank: str,
    right_flank: str,
    motifs: Sequence[Motif],
    beta: float,
    max_weight: float,
) -> Tuple[float, float, float]:
    return motif_burden(
        left_flank + core + right_flank,
        motifs,
        beta=beta,
        max_weight=max_weight,
    )


def design_gc_mask_construct(
    reference: str,
    motifs: Sequence[Motif],
    rng: np.random.Generator,
    left_flank: str,
    right_flank: str,
    initial_candidates: int,
    rounds: int,
    beam_size: int,
    children_per_parent: int,
    beta: float,
    max_weight: float,
    motif_weight: float,
    homopolymer_weight: float,
    allowed_homopolymer: int,
    min_hamming_fraction: float,
    max_hamming_fraction: float,
    report_top: int,
) -> List[CandidateMetrics]:
    """
    Beam-search optimization under an exact per-position GC/AT mask.

    The Hamming-distance interval is enforced as a hard constraint. Once a
    candidate is sufficiently different from WT, additional divergence receives
    no reward. The optimization objective therefore contains only motif burden
    and the optional homopolymer penalty.
    """
    candidate_set: set[str] = set()
    attempts = 0
    max_attempts = max(initial_candidates * 100, 10_000)

    while len(candidate_set) < initial_candidates and attempts < max_attempts:
        attempts += 1
        candidate = random_gc_mask_candidate(reference, rng, flip_probability=0.5)
        if valid_gc_mask_candidate(
            reference,
            candidate,
            min_hamming_fraction,
            max_hamming_fraction,
        ):
            candidate_set.add(candidate)

    if not candidate_set:
        raise RuntimeError(
            "Could not generate any GC-mask candidates satisfying the Hamming "
            "constraints. For very short sequences, widen --gc-min-hamming and "
            "--gc-max-hamming."
        )

    if len(candidate_set) < initial_candidates:
        print(
            f"WARNING: generated {len(candidate_set)} distinct GC-mask "
            f"candidates rather than the requested {initial_candidates} under "
            "the current Hamming constraints.",
            file=sys.stderr,
        )

    def evaluate(candidate: str) -> CandidateMetrics:
        motif_score, max_site, soft_site = score_full_sequence(
            candidate, left_flank, right_flank, motifs, beta, max_weight
        )
        longest = longest_unchanged_run(reference, candidate)
        hp = homopolymer_excess(candidate, allowed_homopolymer)

        # Divergence is deliberately absent from this objective. It has already
        # been enforced by valid_gc_mask_candidate().
        objective = (
            motif_weight * motif_score
            + homopolymer_weight * hp
        )

        return CandidateMetrics(
            construct_type="GC_MASK",
            rank=0,
            sequence=candidate,
            objective=objective,
            motif_burden=motif_score,
            max_norm_motif_score=max_site,
            soft_norm_motif_score=soft_site,
            hamming_fraction=hamming_fraction(reference, candidate),
            longest_unchanged_run=longest,
            local_gc_rms=0.0,
            local_gc_max_abs=0.0,
            homopolymer_excess=hp,
            exact_gc_mask=preserves_exact_gc_mask(reference, candidate),
            exact_dinucleotide_counts=preserves_exact_dinucleotides(reference, candidate),
        )

    evaluated: Dict[str, CandidateMetrics] = {
        seq: evaluate(seq) for seq in candidate_set
    }

    for round_index in range(rounds):
        beam = sorted(evaluated.values(), key=lambda x: x.objective)[:beam_size]
        children: set[str] = set()

        # Decrease mutation radius over successive rounds.
        max_radius = max(1, int(round(len(reference) * (0.08 / (round_index + 1)))))
        child_attempts = 0
        target_children = max(beam_size * children_per_parent, children_per_parent)
        max_child_attempts = max(target_children * 50, 1000)

        while len(children) < target_children and child_attempts < max_child_attempts:
            child_attempts += 1
            parent = beam[int(rng.integers(0, len(beam)))]
            radius = int(rng.integers(1, max_radius + 1))
            child = mutate_gc_mask_candidate(parent.sequence, rng, radius)
            if child in evaluated or child in children:
                continue
            if valid_gc_mask_candidate(
                reference,
                child,
                min_hamming_fraction,
                max_hamming_fraction,
            ):
                children.add(child)

        for seq in children:
            evaluated[seq] = evaluate(seq)

        # Keep memory and later rounds bounded.
        keep_n = max(beam_size * max(children_per_parent, 4), report_top * 4)
        evaluated = {
            item.sequence: item
            for item in sorted(evaluated.values(), key=lambda x: x.objective)[:keep_n]
        }

    ranked = sorted(evaluated.values(), key=lambda x: x.objective)[:report_top]
    for rank, item in enumerate(ranked, start=1):
        item.rank = rank
    return ranked

def design_dinucleotide_construct(
    reference: str,
    motifs: Sequence[Motif],
    rng: np.random.Generator,
    left_flank: str,
    right_flank: str,
    pool_size: int,
    prescreen_n: int,
    gc_windows: Sequence[int],
    beta: float,
    max_weight: float,
    motif_weight: float,
    local_gc_weight: float,
    same_base_weight: float,
    unchanged_run_weight: float,
    homopolymer_weight: float,
    allowed_homopolymer: int,
    report_top: int,
) -> List[CandidateMetrics]:
    """
    Generate a large exact-dinucleotide shuffle pool, cheaply prescreen it for
    local-GC similarity and sequence divergence, then motif-score only the best.
    """
    # heap stores (-cheap_objective, sequence, rms, max_abs, longest, hp)
    heap: List[Tuple[float, str, float, float, int, float]] = []
    seen = {reference}
    attempts = 0
    max_attempts = max(pool_size * 20, 1000)

    while attempts < max_attempts and len(seen) - 1 < pool_size:
        attempts += 1
        candidate = dinucleotide_shuffle(reference, rng)
        if candidate in seen:
            continue
        seen.add(candidate)

        rms, max_abs = local_gc_difference(reference, candidate, gc_windows)
        longest = longest_unchanged_run(reference, candidate)
        hp = homopolymer_excess(candidate, allowed_homopolymer)
        same_fraction = 1.0 - hamming_fraction(reference, candidate)

        cheap = (
            local_gc_weight * rms
            + same_base_weight * same_fraction
            + unchanged_run_weight * (longest / len(reference))
            + homopolymer_weight * hp
        )

        entry = (-cheap, candidate, rms, max_abs, longest, hp)
        if len(heap) < prescreen_n:
            heapq.heappush(heap, entry)
        elif entry[0] > heap[0][0]:
            heapq.heapreplace(heap, entry)

    if not heap:
        raise RuntimeError(
            "Could not generate a distinct exact dinucleotide shuffle. "
            "The sequence may be too short or too compositionally constrained."
        )

    prescreened = sorted(
        [(-neg, seq, rms, max_abs, longest, hp)
         for neg, seq, rms, max_abs, longest, hp in heap],
        key=lambda x: x[0],
    )

    evaluated: List[CandidateMetrics] = []
    for _, candidate, rms, max_abs, longest, hp in prescreened:
        motif_score, max_site, soft_site = score_full_sequence(
            candidate, left_flank, right_flank, motifs, beta, max_weight
        )
        objective = objective_score(
            reference=reference,
            candidate=candidate,
            motif_score=motif_score,
            local_gc_rms=rms,
            longest_run=longest,
            homopolymer_penalty=hp,
            motif_weight=motif_weight,
            local_gc_weight=local_gc_weight,
            same_base_weight=same_base_weight,
            unchanged_run_weight=unchanged_run_weight,
            homopolymer_weight=homopolymer_weight,
        )
        evaluated.append(
            CandidateMetrics(
                construct_type="DINUC",
                rank=0,
                sequence=candidate,
                objective=objective,
                motif_burden=motif_score,
                max_norm_motif_score=max_site,
                soft_norm_motif_score=soft_site,
                hamming_fraction=hamming_fraction(reference, candidate),
                longest_unchanged_run=longest,
                local_gc_rms=rms,
                local_gc_max_abs=max_abs,
                homopolymer_excess=hp,
                exact_gc_mask=preserves_exact_gc_mask(reference, candidate),
                exact_dinucleotide_counts=preserves_exact_dinucleotides(
                    reference, candidate
                ),
            )
        )

    ranked = sorted(evaluated, key=lambda x: x.objective)[:report_top]
    for rank, item in enumerate(ranked, start=1):
        item.rank = rank
    return ranked


def wrap_fasta(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def write_outputs(
    prefix: Path,
    input_name: str,
    reference: str,
    gc_ranked: Sequence[CandidateMetrics],
    dinuc_ranked: Sequence[CandidateMetrics],
    motifs: Sequence[Motif],
    gc_windows: Sequence[int],
    args: argparse.Namespace,
) -> None:
    fasta_path = Path(f"{prefix}.fasta")
    tsv_path = Path(f"{prefix}.ranked_candidates.tsv")
    summary_path = Path(f"{prefix}.summary.txt")

    wt_motif, wt_max_site, wt_soft_site = score_full_sequence(
        reference,
        args.left_flank,
        args.right_flank,
        motifs,
        args.motif_beta,
        args.motif_max_weight,
    )
    wt_metrics = CandidateMetrics(
        construct_type="WT",
        rank=1,
        sequence=reference,
        objective=wt_motif,
        motif_burden=wt_motif,
        max_norm_motif_score=wt_max_site,
        soft_norm_motif_score=wt_soft_site,
        hamming_fraction=0.0,
        longest_unchanged_run=len(reference),
        local_gc_rms=0.0,
        local_gc_max_abs=0.0,
        homopolymer_excess=homopolymer_excess(
            reference, args.allowed_homopolymer
        ),
        exact_gc_mask=True,
        exact_dinucleotide_counts=True,
    )

    with fasta_path.open("w") as handle:
        handle.write(f">{input_name}|WT\n{wrap_fasta(reference)}\n")
        handle.write(
            ">GC_MASK_MOTIF_DEPLETED|rank=1|"
            f"objective={gc_ranked[0].objective:.6f}\n"
            f"{wrap_fasta(gc_ranked[0].sequence)}\n"
        )
        handle.write(
            ">DINUC_PRESERVED_MOTIF_DEPLETED|rank=1|"
            f"objective={dinuc_ranked[0].objective:.6f}\n"
            f"{wrap_fasta(dinuc_ranked[0].sequence)}\n"
        )

    fieldnames = [
        "construct_type",
        "rank",
        "objective",
        "motif_burden",
        "max_norm_motif_score",
        "soft_norm_motif_score",
        "hamming_fraction",
        "longest_unchanged_run",
        "local_gc_rms",
        "local_gc_max_abs",
        "homopolymer_excess",
        "exact_gc_mask",
        "exact_dinucleotide_counts",
        "sequence",
    ]
    with tsv_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for item in [wt_metrics] + list(gc_ranked) + list(dinuc_ranked):
            writer.writerow({field: getattr(item, field) for field in fieldnames})

    ref_gc = sum(base in "GC" for base in reference) / len(reference)
    ref_dinuc = dinucleotide_counts(reference)

    with summary_path.open("w") as handle:
        handle.write("Composition-matched sequence-control design summary\n")
        handle.write("=" * 54 + "\n\n")
        handle.write(f"Input FASTA name: {input_name}\n")
        handle.write(f"Sequence length: {len(reference)} nt\n")
        handle.write(f"GC fraction: {ref_gc:.6f}\n")
        handle.write(f"Motifs scored: {len(motifs)}\n")
        handle.write(f"Local-GC windows: {','.join(map(str, gc_windows))}\n")
        handle.write(f"Random seed: {args.seed}\n")
        handle.write(f"Left flank scored: {len(args.left_flank)} nt\n")
        handle.write(f"Right flank scored: {len(args.right_flank)} nt\n")
        handle.write(f"WT motif burden: {wt_motif:.6f}\n")
        handle.write(f"WT maximum normalized motif score: {wt_max_site:.6f}\n")
        handle.write(f"WT soft aggregate motif score: {wt_soft_site:.6f}\n\n")

        handle.write("WT dinucleotide counts:\n")
        for dinuc in (a + b for a in DNA for b in DNA):
            handle.write(f"  {dinuc}: {ref_dinuc.get(dinuc, 0)}\n")

        for title, item in (
            ("GC-mask-preserving motif-depleted construct", gc_ranked[0]),
            ("Exact-dinucleotide-preserving construct", dinuc_ranked[0]),
        ):
            handle.write(f"\n{title}\n")
            handle.write("-" * len(title) + "\n")
            handle.write(f"Objective: {item.objective:.6f}\n")
            handle.write(f"Motif burden: {item.motif_burden:.6f}\n")
            if wt_motif > 0:
                handle.write(
                    f"Motif burden / WT: {item.motif_burden / wt_motif:.6f}\n"
                )
            handle.write(
                f"Maximum normalized motif score: "
                f"{item.max_norm_motif_score:.6f}\n"
            )
            handle.write(
                f"Soft aggregate motif score: "
                f"{item.soft_norm_motif_score:.6f}\n"
            )
            handle.write(f"Hamming fraction: {item.hamming_fraction:.6f}\n")
            handle.write(
                f"Longest unchanged run: {item.longest_unchanged_run} nt\n"
            )
            handle.write(f"Local-GC RMS difference: {item.local_gc_rms:.6f}\n")
            handle.write(
                f"Local-GC maximum absolute difference: "
                f"{item.local_gc_max_abs:.6f}\n"
            )
            handle.write(f"Exact GC mask: {item.exact_gc_mask}\n")
            handle.write(
                f"Exact overlapping dinucleotide counts: "
                f"{item.exact_dinucleotide_counts}\n"
            )
            handle.write(f"Sequence:\n{wrap_fasta(item.sequence)}\n")

        handle.write("\nInterpretive caution\n")
        handle.write("--------------------\n")
        handle.write(
            "These are motif-depleted, composition-matched constructs. "
            "They cannot establish the absence of all possible protein-DNA "
            "recognition, and final candidates should be rechecked with FIMO "
            "or an independent motif scanner and, ideally, a sequence-to-"
            "activity model relevant to the experimental cell state.\n"
        )

    print(f"Wrote: {fasta_path}")
    print(f"Wrote: {tsv_path}")
    print(f"Wrote: {summary_path}")


def clean_flank(text: str, label: str) -> str:
    cleaned = re.sub(r"\s+", "", text).upper()
    invalid = sorted(set(cleaned) - set(DNA))
    if invalid:
        raise ValueError(f"{label} contains invalid characters: {invalid}")
    return cleaned


def parse_gc_windows(text: str, seq_len: int) -> List[int]:
    windows = []
    for token in text.split(","):
        token = token.strip()
        if not token:
            continue
        value = int(token)
        if value <= 0:
            raise ValueError("GC windows must be positive integers.")
        windows.append(min(value, seq_len))
    if not windows:
        raise ValueError("At least one GC window must be supplied.")
    return sorted(set(windows))


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Generate a GC-mask-preserving motif-depleted sequence and an exact "
            "overlapping-dinucleotide-preserving shuffle selected for local-GC "
            "similarity and motif depletion."
        )
    )
    parser.add_argument("--fasta", required=True, type=Path)
    parser.add_argument(
        "--motifs",
        required=True,
        type=Path,
        help="MEME-format DNA PWM file.",
    )
    parser.add_argument("--out-prefix", required=True, type=Path)
    parser.add_argument("--seed", type=int, default=1)

    parser.add_argument(
        "--background",
        choices=("sequence", "meme", "uniform"),
        default="sequence",
        help=(
            "PWM log-odds background. 'sequence' is recommended because both "
            "construct classes preserve mononucleotide composition."
        ),
    )
    parser.add_argument("--motif-pseudocount", type=float, default=1e-6)
    parser.add_argument(
        "--motif-include-regex",
        default=None,
        help="Optional regular expression selecting motif names.",
    )
    parser.add_argument(
        "--motif-exclude-regex",
        default=None,
        help="Optional regular expression excluding motif names.",
    )
    parser.add_argument(
        "--max-motifs",
        type=int,
        default=None,
        help="Optional cap for testing/runtime benchmarking.",
    )

    parser.add_argument(
        "--left-flank",
        default="",
        help="Optional genomic left flank included only in motif scoring.",
    )
    parser.add_argument(
        "--right-flank",
        default="",
        help="Optional genomic right flank included only in motif scoring.",
    )

    parser.add_argument("--gc-candidates", type=int, default=250)
    parser.add_argument("--gc-rounds", type=int, default=3)
    parser.add_argument("--gc-beam", type=int, default=10)
    parser.add_argument("--gc-children", type=int, default=8)
    parser.add_argument(
        "--gc-min-hamming",
        type=float,
        default=0.50,
        help=(
            "Minimum fraction of positions changed in the GC-mask construct. "
            "This is a hard constraint, not an objective reward."
        ),
    )
    parser.add_argument(
        "--gc-max-hamming",
        type=float,
        default=0.90,
        help=(
            "Maximum fraction of positions changed in the GC-mask construct. "
            "The exact A<->T/C<->G complement is excluded regardless."
        ),
    )

    parser.add_argument("--dinuc-pool", type=int, default=20000)
    parser.add_argument("--dinuc-prescreen", type=int, default=300)
    parser.add_argument(
        "--gc-windows",
        default="10,20,50",
        help="Comma-separated sliding-window sizes for local-GC matching.",
    )

    parser.add_argument("--report-top", type=int, default=10)
    parser.add_argument("--allowed-homopolymer", type=int, default=5)

    parser.add_argument(
        "--motif-beta",
        type=float,
        default=8.0,
        help="Higher values make aggregate motif burden more max-like.",
    )
    parser.add_argument(
        "--motif-max-weight",
        type=float,
        default=0.60,
        help="Weight on the single strongest normalized motif site.",
    )

    parser.add_argument("--motif-weight", type=float, default=1.0)
    parser.add_argument("--local-gc-weight", type=float, default=2.0)
    parser.add_argument(
        "--same-base-weight",
        type=float,
        default=0.20,
        help="Used only for ranking dinucleotide-preserving shuffles.",
    )
    parser.add_argument(
        "--unchanged-run-weight",
        type=float,
        default=0.10,
        help="Used only for ranking dinucleotide-preserving shuffles.",
    )
    parser.add_argument("--homopolymer-weight", type=float, default=0.10)

    return parser


def validate_args(args: argparse.Namespace) -> None:
    positive_int_fields = [
        "gc_candidates",
        "gc_beam",
        "gc_children",
        "dinuc_pool",
        "dinuc_prescreen",
        "report_top",
        "allowed_homopolymer",
    ]
    nonnegative_int_fields = ["gc_rounds"]

    for field in positive_int_fields:
        if getattr(args, field) <= 0:
            raise ValueError(f"--{field.replace('_', '-')} must be > 0.")
    for field in nonnegative_int_fields:
        if getattr(args, field) < 0:
            raise ValueError(f"--{field.replace('_', '-')} must be >= 0.")

    if not 0.0 <= args.motif_max_weight <= 1.0:
        raise ValueError("--motif-max-weight must be between 0 and 1.")
    if args.motif_beta <= 0:
        raise ValueError("--motif-beta must be > 0.")
    if args.dinuc_prescreen > args.dinuc_pool:
        raise ValueError("--dinuc-prescreen cannot exceed --dinuc-pool.")
    if not 0.0 <= args.gc_min_hamming <= 1.0:
        raise ValueError("--gc-min-hamming must be between 0 and 1.")
    if not 0.0 <= args.gc_max_hamming <= 1.0:
        raise ValueError("--gc-max-hamming must be between 0 and 1.")
    if args.gc_min_hamming > args.gc_max_hamming:
        raise ValueError("--gc-min-hamming cannot exceed --gc-max-hamming.")


def main() -> int:
    parser = build_arg_parser()
    args = parser.parse_args()

    try:
        validate_args(args)
        input_name, reference = read_single_fasta(args.fasta)
        args.left_flank = clean_flank(args.left_flank, "Left flank")
        args.right_flank = clean_flank(args.right_flank, "Right flank")
        windows = parse_gc_windows(args.gc_windows, len(reference))

        motif_lines = args.motifs.read_text().splitlines()
        meme_bg = parse_meme_background(motif_lines)

        if args.background == "sequence":
            background = sequence_background(reference)
        elif args.background == "meme":
            if meme_bg is None:
                raise ValueError(
                    "--background meme was requested, but no MEME background "
                    "frequency block was found."
                )
            background = meme_bg
        else:
            background = np.full(4, 0.25, dtype=float)

        motifs = parse_meme_motifs(
            path=args.motifs,
            background=background,
            pseudocount=args.motif_pseudocount,
            include_regex=args.motif_include_regex,
            exclude_regex=args.motif_exclude_regex,
            max_motifs=args.max_motifs,
        )

        rng = np.random.default_rng(args.seed)

        print(
            f"Loaded {len(reference)}-nt sequence and {len(motifs)} motifs. "
            "Designing GC-mask construct...",
            file=sys.stderr,
        )
        gc_ranked = design_gc_mask_construct(
            reference=reference,
            motifs=motifs,
            rng=rng,
            left_flank=args.left_flank,
            right_flank=args.right_flank,
            initial_candidates=args.gc_candidates,
            rounds=args.gc_rounds,
            beam_size=args.gc_beam,
            children_per_parent=args.gc_children,
            beta=args.motif_beta,
            max_weight=args.motif_max_weight,
            motif_weight=args.motif_weight,
            homopolymer_weight=args.homopolymer_weight,
            allowed_homopolymer=args.allowed_homopolymer,
            min_hamming_fraction=args.gc_min_hamming,
            max_hamming_fraction=args.gc_max_hamming,
            report_top=args.report_top,
        )

        print(
            "Designing exact dinucleotide-preserving construct...",
            file=sys.stderr,
        )
        dinuc_ranked = design_dinucleotide_construct(
            reference=reference,
            motifs=motifs,
            rng=rng,
            left_flank=args.left_flank,
            right_flank=args.right_flank,
            pool_size=args.dinuc_pool,
            prescreen_n=args.dinuc_prescreen,
            gc_windows=windows,
            beta=args.motif_beta,
            max_weight=args.motif_max_weight,
            motif_weight=args.motif_weight,
            local_gc_weight=args.local_gc_weight,
            same_base_weight=args.same_base_weight,
            unchanged_run_weight=args.unchanged_run_weight,
            homopolymer_weight=args.homopolymer_weight,
            allowed_homopolymer=args.allowed_homopolymer,
            report_top=args.report_top,
        )

        wt_motif_score, _, _ = score_full_sequence(
            reference,
            args.left_flank,
            args.right_flank,
            motifs,
            args.motif_beta,
            args.motif_max_weight,
        )
        if gc_ranked[0].motif_burden >= wt_motif_score:
            print(
                "WARNING: the best GC-mask candidate did not reduce the "
                "aggregate motif-burden metric below WT. Inspect the ranked "
                "alternatives, increase search depth, or use a more relevant "
                "motif subset.",
                file=sys.stderr,
            )
        if dinuc_ranked[0].motif_burden >= wt_motif_score:
            print(
                "WARNING: the best dinucleotide-preserving candidate did not "
                "reduce the aggregate motif-burden metric below WT. Inspect "
                "the ranked alternatives or increase --dinuc-pool and "
                "--dinuc-prescreen.",
                file=sys.stderr,
            )

        write_outputs(
            prefix=args.out_prefix,
            input_name=input_name,
            reference=reference,
            gc_ranked=gc_ranked,
            dinuc_ranked=dinuc_ranked,
            motifs=motifs,
            gc_windows=windows,
            args=args,
        )
        return 0

    except Exception as exc:
        parser.error(str(exc))
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
