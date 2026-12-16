#! /usr/bin/env python
import argparse
import functools
import itertools
import json
import math
import os
from dataclasses import dataclass
from typing import Optional, Union

import pandas as pd
from Bio import Align
from tqdm.contrib.concurrent import process_map


RESULT_COLUMNS = [
    "Files",
    "Tetrad count",
    "Molecule",
    "Tract distance",
    "Bulges",
    "Linker distance",
    "Viability",
    "Viability explanation",
    "Loop lengths",
    "Topology",
    "Input sequence",
    "QRS",
]


VIABILITY_RANK = {
    "viable": 0,
    "marginal": 1,
    "unknown": 2,
    "n/a": 2,
    "not_viable": 3,
}

_PARALLEL = frozenset({"parallel"})
_CHAIR = frozenset({"chair"})
_BASKET = frozenset({"basket"})
_BASKET2 = frozenset({"basket2"})
_BASKET_BOTH = frozenset({"basket", "basket2"})
_HYBRID1 = frozenset({"hybrid1"})
_HYBRID3 = frozenset({"hybrid3"})
_HYBRID_BOTH = frozenset({"hybrid2", "hybrid3"})


def _clamp(length):
    return min(length, 4)


def parse_loop_types(topology):
    """Parse a topology string like ``"-ld+l"`` into ``["-l", "d", "+l"]``."""
    loops = []
    i = 0
    while i < len(topology):
        ch = topology[i]
        if ch == "d":
            loops.append("d")
            i += 1
        elif ch in "+-" and i + 1 < len(topology) and topology[i + 1] in "lp":
            loops.append(topology[i : i + 2])
            i += 2
        else:
            raise ValueError(f"Cannot parse topology at position {i}: {topology!r}")
    return loops


def loop_type_pattern(topology):
    """Return the (t1, t2, t3) type pattern, e.g. ``("p", "d", "l")``."""
    parsed = parse_loop_types(topology)
    return tuple("d" if t == "d" else t[1] for t in parsed)


def classify_topology(topology):
    """Map a loop progression to the set of topology classes it may belong to.

    Based on the canonical G4 topology classification (Silva et al.):
    8 groups, 26 topologies. Some patterns are ambiguous between two classes
    (e.g. (l,d,l) can be basket or basket2); in that case both are returned.
    Patterns not observed experimentally (e.g. (d,p,l)) return an empty set.
    """
    pattern = loop_type_pattern(topology)
    mapping = {
        ("p", "p", "p"): _PARALLEL,
        ("l", "l", "l"): _CHAIR,
        ("l", "d", "l"): _BASKET_BOTH,
        ("d", "p", "d"): _BASKET_BOTH,
        ("l", "p", "l"): _BASKET_BOTH,
        ("p", "l", "p"): _BASKET_BOTH,
        ("p", "d", "p"): _BASKET_BOTH,
        ("p", "l", "l"): _HYBRID1,
        ("p", "d", "l"): _HYBRID_BOTH,
        ("l", "d", "p"): _HYBRID_BOTH,
        ("p", "p", "l"): _HYBRID_BOTH,
        ("l", "l", "p"): _HYBRID_BOTH,
        ("l", "p", "p"): frozenset({"hybrid4"}),
    }
    return mapping.get(pattern, set())


@dataclass(frozen=True)
class _Rule:
    l1: Optional[int]
    l2: Optional[int]
    l3: Optional[int]
    cls: Optional[frozenset]
    n_tetrads: Optional[Union[int, tuple]]
    decision: str

    def matches(self, a, b, c, classes, n):
        if not _match(self.l1, a):
            return False
        if not _match(self.l2, b):
            return False
        if not _match(self.l3, c):
            return False
        if self.cls is not None:
            if not (self.cls & classes):
                return False
        else:
            if not classes:
                return False
        if not _match(self.n_tetrads, n):
            return False
        return True


def _match(condition, value):
    if condition is None:
        return True
    if isinstance(condition, tuple):
        op, val = condition
        if op == "ge":
            return value >= val
        if op == "ne":
            return value != val
        return False
    return value == condition


_RULES = [
    # --- Section A: Table 3 entries (l1 == l3) ---
    # (1, any, 1)
    _Rule(1, None, 1, _PARALLEL, ("ge", 3), "viable"),
    _Rule(1, None, 1, _PARALLEL, 2, "marginal"),
    _Rule(1, None, 1, None, None, "not_viable"),
    # (2, 1, 2)
    _Rule(2, 1, 2, _PARALLEL, ("ge", 3), "viable"),
    _Rule(2, 1, 2, _PARALLEL, 2, "marginal"),
    _Rule(2, 1, 2, None, None, "not_viable"),
    # (2, 2, 2)
    _Rule(2, 2, 2, _PARALLEL, ("ge", 3), "viable"),
    _Rule(2, 2, 2, _PARALLEL, 2, "marginal"),
    _Rule(2, 2, 2, _CHAIR, None, "marginal"),
    _Rule(2, 2, 2, None, None, "not_viable"),
    # (2, 3, 2)
    _Rule(2, 3, 2, _CHAIR, ("ne", 3), "viable"),
    _Rule(2, 3, 2, _CHAIR, 3, "marginal"),
    _Rule(2, 3, 2, None, None, "not_viable"),
    # (2, 4, 2)
    _Rule(2, 4, 2, _BASKET, ("ne", 3), "viable"),
    _Rule(2, 4, 2, _BASKET, 3, "marginal"),
    _Rule(2, 4, 2, None, None, "not_viable"),
    # (3, 1, 3)
    _Rule(3, 1, 3, _PARALLEL, ("ge", 3), "viable"),
    _Rule(3, 1, 3, _PARALLEL, 2, "marginal"),
    _Rule(3, 1, 3, None, None, "not_viable"),
    # (3, 2, 3)
    _Rule(3, 2, 3, _HYBRID3, ("ge", 3), "viable"),
    _Rule(3, 2, 3, _HYBRID3, 2, "marginal"),
    _Rule(3, 2, 3, None, None, "not_viable"),
    # (3, 3, 3)
    _Rule(3, 3, 3, _HYBRID1, ("ge", 3), "viable"),
    _Rule(3, 3, 3, _HYBRID1, 2, "marginal"),
    _Rule(3, 3, 3, _HYBRID3, None, "marginal"),
    _Rule(3, 3, 3, _CHAIR, None, "marginal"),
    _Rule(3, 3, 3, _BASKET2, None, "marginal"),
    _Rule(3, 3, 3, None, None, "not_viable"),
    # (3, 4, 3)
    _Rule(3, 4, 3, _BASKET, ("ne", 3), "viable"),
    _Rule(3, 4, 3, _BASKET, 3, "marginal"),
    _Rule(3, 4, 3, _BASKET2, None, "marginal"),
    _Rule(3, 4, 3, None, None, "not_viable"),
    # (4, 1, 4)
    _Rule(4, 1, 4, _BASKET, None, "marginal"),
    _Rule(4, 1, 4, None, None, "not_viable"),
    # (4, 4, 4)
    _Rule(4, 4, 4, _BASKET, None, "marginal"),
    _Rule(4, 4, 4, _CHAIR, None, "marginal"),
    _Rule(4, 4, 4, None, None, "not_viable"),
    # --- Section B: Two-tetrad rules (l1 != l3, n_tetrads=2) ---
    _Rule(4, 4, 4, _BASKET_BOTH, 2, "marginal"),
    _Rule(("ge", 3), 4, ("ge", 2), _BASKET_BOTH, 2, "viable"),
    _Rule(2, 4, ("ge", 2), _BASKET_BOTH, 2, "marginal"),
    _Rule(None, None, None, _BASKET_BOTH, 2, "not_viable"),
    _Rule(4, 2, 4, _CHAIR, 2, "not_viable"),
    _Rule(("ge", 3), 2, ("ge", 3), _CHAIR, 2, "marginal"),
    _Rule(None, None, None, _CHAIR, 2, "not_viable"),
    # --- Section C: Propeller fallback ---
    _Rule(("ge", 2), ("ge", 2), ("ge", 2), _PARALLEL, 2, "marginal"),
    _Rule(("ge", 2), ("ge", 2), ("ge", 2), _PARALLEL, ("ne", 2), "viable"),
    _Rule(None, None, None, _PARALLEL, None, "not_viable"),
    # --- Section D: Non-propeller fallback ---
    _Rule(("ge", 2), ("ge", 2), ("ge", 2), None, None, "marginal"),
]


@dataclass(frozen=True)
class ViabilityAssessment:
    label: str
    code: str
    explanation: str


def viability_assessment(l1, l2, l3, topology, n_tetrads):
    """Score a query fold and retain the reason for the decision."""
    if n_tetrads < 2:
        return ViabilityAssessment(
            "n/a",
            "too_few_tetrads",
            f"The match has {n_tetrads} tetrad(s); viability rules need at least two.",
        )

    a, b, c = _clamp(l1), _clamp(l2), _clamp(l3)
    types = loop_type_pattern(topology)
    classes = classify_topology(topology)
    loop_lengths = f"{l1}-{l2}-{l3}"

    # --- Hard constraints (geometric impossibilities) ---
    violations = []
    for index, (length, loop_type) in enumerate(
        zip((l1, l2, l3), types, strict=True), 1
    ):
        if length <= 1 and loop_type != "p":
            violations.append(
                f"loop {index} is non-propeller and only {length} nt long; "
                "0-1 nt loops must be propeller"
            )
        if loop_type == "d" and length < 4:
            violations.append(
                f"loop {index} is diagonal and {length} nt long; "
                "diagonal loops require at least 4 nt"
            )
    if n_tetrads >= 4:
        for index, length in enumerate((l1, l2, l3), 1):
            if length <= 1:
                violations.append(
                    f"loop {index} has {length} nt; four-tetrad stems require "
                    "propeller loops of at least 2 nt"
                )
    if violations:
        return ViabilityAssessment(
            "not_viable", "hard_constraint", "; ".join(violations) + "."
        )

    # --- Two-1-nt-loops rule: topology must be parallel ---
    short_count = sum(1 for length in (l1, l2, l3) if length <= 1)
    if short_count >= 2:
        if "parallel" in classes:
            return ViabilityAssessment(
                "viable",
                "two_short_loops_parallel",
                f"With loop lengths {loop_lengths}, at least two loops are 0-1 nt; "
                "the all-parallel topology permits this.",
            )
        return ViabilityAssessment(
            "not_viable",
            "two_short_loops_not_parallel",
            f"With loop lengths {loop_lengths}, at least two loops are 0-1 nt; "
            f"such folds must be parallel, but {topology or 'this topology'} is not.",
        )

    # --- d+pd / d-pd explicit rule ---
    if topology in ("d+pd", "d-pd"):
        if a == 4 and c == 4:
            return ViabilityAssessment(
                "viable",
                "dpd_rule",
                "The two-tetrad d+pd/d-pd rule accepts outer loop lengths of 4 nt.",
            )
        return ViabilityAssessment(
            "not_viable",
            "dpd_rule",
            f"For {topology}, the two-tetrad rule requires outer loops of 4 nt "
            f"(observed {loop_lengths}).",
        )

    # --- Unrecognized topology (e.g. dpl — not observed) ---
    if not classes:
        return ViabilityAssessment(
            "unknown",
            "unrecognised_topology",
            f"The topology {topology or '(not determined)'} is not covered by the "
            "published folding rules.",
        )

    # --- Rules table (first-match-wins) ---
    class_names = ", ".join(sorted(classes))
    for rule in _RULES:
        if rule.matches(a, b, c, classes, n_tetrads):
            if rule.decision == "viable":
                explanation = (
                    f"For {n_tetrads} tetrads, loop lengths {loop_lengths} and "
                    f"topology {topology} ({class_names}) fall in a preferred "
                    "region of the published rules."
                )
            elif rule.decision == "marginal":
                explanation = (
                    f"For {n_tetrads} tetrads, loop lengths {loop_lengths} and "
                    f"topology {topology} ({class_names}) fall in an equilibrium/mix "
                    "or less-favoured region rather than the preferred region."
                )
            else:
                explanation = (
                    f"For {n_tetrads} tetrads, loop lengths {loop_lengths} and "
                    f"topology {topology} ({class_names}) do not match a region "
                    "permitted by the published rules."
                )
            return ViabilityAssessment(rule.decision, "rule_table", explanation)

    return ViabilityAssessment(
        "unknown",
        "no_rule",
        f"No rule covers loop lengths {loop_lengths} with topology "
        f"{topology} and {n_tetrads} tetrads.",
    )


def viability(l1, l2, l3, topology, n_tetrads):
    """Return only the viability label (see viability_assessment for reasons)."""
    return viability_assessment(l1, l2, l3, topology, n_tetrads).label


def compute_query_loops(combination, gaps):
    """Return (l1, l2, l3) query loop lengths from the matched combination."""
    lengths = []
    for i, gap in enumerate(gaps):
        if gap + 1 >= len(combination):
            return None
        lengths.append(combination[gap + 1] - combination[gap] - 1)
    return tuple(lengths)


def infer_gaps_from_qrs(qrs):
    """Last-resort inference of the 3 gap indices from QRS codes.

    Only used when neither the g4composer path (missing or inconsistent with
    the QRS) nor ElTetrado loop annotations are available. Follows each tract
    by tracking the QRS direction (increasing or decreasing) and detecting
    where the pattern breaks. Assumes the canonical 3-loop fold and cannot
    see 0-nt or same-tract-discontinuity connectors, so it misreads
    non-canonical topologies (e.g. 8psi's twice-visited tract).
    """
    n_tetrads = max(qrs)
    gaps = []
    i = 0
    while i < len(qrs) - 1 and len(gaps) < 3:
        if qrs[i + 1] == qrs[i] + 1:
            direction = 1
        elif qrs[i + 1] == qrs[i] - 1:
            direction = -1
        elif qrs[i + 1] == qrs[i]:
            gaps.append(i)
            i += 1
            continue
        else:
            gaps.append(i)
            i += 1
            continue
        while i + 1 < len(qrs):
            expected = qrs[i] + direction
            if qrs[i + 1] == expected and 1 <= expected <= n_tetrads:
                i += 1
            else:
                gaps.append(i)
                i += 1
                break
        else:
            break
    return gaps


def parse_g4composer_path(path):
    """Parse a g4composer path like ``"A1;B1;B2"`` into (letters, columns).

    Each entry is a tetrad label (``A``, ``B``, ...) — tetrads are labelled
    alphabetically by 5'-most nucleotide — followed by a 1-based tract
    (column) index. Columns are numbered clockwise with column 1 anchored at
    the 5'-most nucleotide of tetrad A, so ``path[0] == "A1"``.
    """
    letters = []
    columns = []
    for entry in path.split(";"):
        letters.append("".join(ch for ch in entry if ch.isalpha()))
        columns.append(int("".join(ch for ch in entry if ch.isdigit())))
    return letters, columns


def path_is_consistent(letters, columns, qrs):
    """Check that a g4composer path describes the entry's own QRS pattern.

    A consistent path maps every tetrad letter to exactly one tetrad code
    (bijectively) and gives every column exactly one nucleotide per tetrad
    layer. Assemblies containing more than one single-chain quadruplex share
    one ``.inp`` file, whose path can then match only one of the extracted
    patterns — the others fail this check and must not use the path.
    """
    if len(letters) != len(qrs):
        return False
    letter_to_code = {}
    for letter, code in zip(letters, qrs):
        if letter_to_code.setdefault(letter, code) != code:
            return False
    if len(set(letter_to_code.values())) != len(letter_to_code):
        return False
    n_tetrads = len(qrs) // 4
    column_codes = {}
    for column, code in zip(columns, qrs):
        column_codes.setdefault(column, set()).add(code)
    return all(codes == set(range(1, n_tetrads + 1)) for codes in column_codes.values())


def topology_path(obj):
    """Classic tract-numbered path used for topology, if stored separately."""
    g4c = obj.get("g4c") or {}
    return g4c.get("classic_path") or g4c.get("path")


def gaps_from_path(obj):
    """Chain-discontinuity positions (loop gaps) from the g4composer path.

    Consecutive template guanines are chain-continuous (stacked within one
    tract) when they share the path column and occupy adjacent tetrad layers.
    Every other connector is a discontinuity: either a jump between tracts (a
    loop, possibly 0 nt long — ElTetrado does not annotate those) or a
    snapback (a re-entry into the same tract at a non-adjacent layer).
    Returns None when the path is unavailable or inconsistent with the
    entry's QRS.
    """
    g4c = obj.get("g4c")
    if not g4c:
        return None
    letters, columns = parse_g4composer_path(topology_path(obj))
    qrs = obj["qrs"]
    if not path_is_consistent(letters, columns, qrs):
        return None
    return [
        i
        for i in range(len(columns) - 1)
        if columns[i] != columns[i + 1] or abs(qrs[i + 1] - qrs[i]) != 1
    ]


def path_orientation_rank(obj):
    """Prefer the ascending-tract representation of an equivalent fold.

    ElTetrado exports columns 2 and 4 swapped relative to its internal
    anticlockwise numbering. Undo that swap and rank transitions so that the
    variant visiting 1->2->3->4 comes first when two copies otherwise tie.
    """
    g4c = obj.get("g4c")
    if not g4c:
        return ()
    internal_columns = []
    for entry in topology_path(obj).split(";"):
        column = int("".join(ch for ch in entry if ch.isdigit()))
        internal_columns.append({1: 1, 4: 2, 3: 3, 2: 4}[column])
    ranks = []
    for first, second in zip(internal_columns, internal_columns[1:]):
        if first == second:
            continue
        delta = (second - first) % 4
        ranks.append(0 if delta == 1 else 1 if delta == 3 else 2)
    return tuple(ranks)


def derive_topology(obj, gaps):
    """Derive the loop-type topology string (e.g. ``"+l-p-d"``) from the path.

    Mirrors ElTetrado's ``__detect_loop_type`` on the exported (clockwise)
    path numbering: opposite columns -> diagonal; flanking nucleotides in
    the same tetrad (letter) -> lateral; in different tetrads -> propeller.
    The d/l/p letters are validated exact on 729/729 annotated loops. The
    sign of every non-diagonal loop is a pure function of the column delta:
    the loop is ``+`` when the 3'-flanking column is the clockwise-next of
    the 5'-flanking one (exported delta 3) and ``-`` when it is the
    anticlockwise-next (exported delta 1). ElTetrado derives the column
    order in 3D from the helix axis (column 1 anchored at the first-ever
    tetrad G), so only the axis handedness matters. The current corpus
    annotations deviate for 20 entries whose older JSONs used the opposite
    handedness (58 propeller + 6 lateral signs, always all-or-nothing per
    entry); they follow the new convention after the next JSON rebuild.

    Only non-empty template connectors (required loops) are typed, in gap
    order; returns None when the required loops are not exactly three
    typable cross-tract loops (snapbacks — same-tract re-entries — are
    untypable, as in ElTetrado).
    """
    g4c = obj.get("g4c")
    if not g4c:
        return None
    description = obj["description"]
    required = [gap for gap in gaps if description[gap + 1] != ""]
    if len(required) != 3:
        return None
    letters, columns = parse_g4composer_path(topology_path(obj))
    types = []
    for gap in required:
        if columns[gap] == columns[gap + 1]:
            return None
        delta = (columns[gap + 1] - columns[gap]) % 4
        if delta == 2:
            types.append("d")
        else:
            sign = "+" if delta == 1 else "-"
            kind = "l" if letters[gap] == letters[gap + 1] else "p"
            types.append(f"{sign}{kind}")
    return "".join(types)


def template_sequence(obj):
    """Reconstruct the full template sequence from description and QRS."""
    parts = []
    for i, segment in enumerate(obj["description"]):
        parts.append(segment)
        if i < len(obj["qrs"]):
            parts.append("G")
    return "".join(parts)


def is_template_sequence(obj, sequence):
    def canonical(text):
        return text.upper().replace("U", "T")

    return canonical(sequence) == canonical(template_sequence(obj))


def assess_viability_detailed(obj, combination, n_tetrads, sequence=None):
    """Return viability values plus the assessment explaining the label."""
    loops = obj.get("loops")
    topology = loops["topology"] if loops else ""
    description = obj["description"]

    gaps = gaps_from_path(obj)
    if gaps is None and loops:
        gaps = loops["gaps"]
    if gaps is None:
        gaps = infer_gaps_from_qrs(obj["qrs"])
        if len(gaps) != 3:
            assessment = ViabilityAssessment(
                "n/a",
                "gaps_unavailable",
                "Loop positions could not be determined from the template path "
                "or footprint.",
            )
            return "n/a", "", "", 0, assessment

    lengths = compute_query_loops(combination, gaps)
    if lengths is None:
        assessment = ViabilityAssessment(
            "not_viable",
            "loop_lengths_unavailable",
            "Loop lengths could not be computed from the selected G positions.",
        )
        return "not_viable", "", topology, 0, assessment
    lengths_str = "-".join(str(length) for length in lengths)

    # A 0-nt query connector violates the fold only where the template's own
    # connector carries nucleotides (a loop the query failed to supply).
    # Faithfully reproducing a template's native 0-nt connector (snapback)
    # is allowed and does not count as a zero-length loop.
    zero_count = sum(
        1
        for gap, length in zip(gaps, lengths)
        if length == 0 and description[gap + 1] != ""
    )
    if zero_count:
        assessment = ViabilityAssessment(
            "not_viable",
            "missing_required_loop",
            "The query gives 0 nt for at least one loop at which the template "
            "requires nucleotides.",
        )
        return "not_viable", lengths_str, topology, zero_count, assessment

    # An observed template reproduced with its exact sequence is viable by
    # construction; heuristic loop-length preferences do not override a fold
    # that exists experimentally (e.g. a 3-nt diagonal loop or 3x3x3 parallel).
    if sequence is not None and is_template_sequence(obj, sequence):
        if not topology:
            topology = derive_topology(obj, gaps) or ""
        assessment = ViabilityAssessment(
            "viable",
            "exact_template",
            "The query sequence is identical to the matched template sequence, "
            "so this fold is observed experimentally. Heuristic loop-length "
            "rules were not applied.",
        )
        return "viable", lengths_str, topology, zero_count, assessment

    # The 3-loop viability rules need a canonical fold: exactly three
    # required (non-empty template) loops, and every native 0-nt template
    # connector reproduced faithfully (0 nt in the query too).
    required_lengths = [
        length for gap, length in zip(gaps, lengths) if description[gap + 1] != ""
    ]
    faithful = all(
        length == 0 for gap, length in zip(gaps, lengths) if description[gap + 1] == ""
    )
    if len(required_lengths) == 3 and faithful:
        if not topology:
            topology = derive_topology(obj, gaps) or ""
        if topology:
            assessment = viability_assessment(*required_lengths, topology, n_tetrads)
            return (
                assessment.label,
                lengths_str,
                topology,
                zero_count,
                assessment,
            )
    assessment = ViabilityAssessment(
        "unknown",
        "noncanonical",
        "Viability rules require a canonical fold with exactly three required "
        "loops; this match has a different connector structure.",
    )
    return "unknown", lengths_str, topology, zero_count, assessment


def assess_viability(obj, combination, n_tetrads, sequence=None):
    """Return (viability_label, loop_lengths_str, topology_str, zero_count)."""
    return assess_viability_detailed(obj, combination, n_tetrads, sequence)[:4]


@functools.cache
def combinations(iterable, r):
    return list(itertools.combinations(iterable, r))


@functools.cache
def positions_with_virtual_start(g_indices):
    """Prepend a virtual "-1" position (before the sequence start) to the
    tuple of G indices, used as the initial state for the DP search below."""
    return (-1,) + tuple(g_indices)


@functools.cache
def describe(sequence, quadruplex_qrs, combination):
    qrs = [0] * len(sequence)

    for code, i in zip(quadruplex_qrs, combination):
        qrs[i] = code

    current = []
    description = []
    for i, _ in enumerate(qrs):
        if qrs[i] == 0:
            current.append(sequence[i])
        else:
            description.append(current.copy())
            current = []
    description.append(current.copy())
    return tuple(["".join(d) for d in description])


_ALIGNER = Align.PairwiseAligner(mode="global")
_ALIGNER.match_score = 0
_ALIGNER.mismatch_score = -1
_ALIGNER.open_gap_score = -1
_ALIGNER.extend_gap_score = -1


@functools.cache
def align(q, c):
    return _ALIGNER.align(
        q.upper().replace("U", "T"),
        c.upper().replace("U", "T"),
    )


@functools.cache
def score_description(quadruplex, candidate):
    assert len(quadruplex) == len(candidate)

    score_tract = 0
    for i in range(1, len(quadruplex) - 1):
        if len(quadruplex[i]) == 0:
            score_tract += len(candidate[i])

    linker_distance = 0
    alignments = []
    for q, c in zip(quadruplex, candidate):
        if q and c:
            alignment = align(q, c)[0]
            linker_distance += -int(alignment.score)
            _, a1, _, a2, _ = alignment.format("fasta").split("\n")
            alignments.append((a1, a2))
        elif q and not c:
            linker_distance += len(q)
            alignments.append((q, "-" * len(q)))
        elif not q and c:
            linker_distance += len(c)
            alignments.append(("-" * len(c), c))
        else:
            alignments.append(("", ""))

    return score_tract, linker_distance, alignments


@functools.cache
def segment_cost(candidate_segment, template_segment, interior):
    """Cost of matching one candidate segment against one template segment.

    Mirrors the per-segment logic inside ``score_description``/``describe``:
    a tract-distance contribution (only for interior segments whose template
    is an empty tract) and a linker-distance contribution (alignment-based,
    or the raw length when one side is empty).
    """
    tract = len(candidate_segment) if (template_segment == "" and interior) else 0

    if template_segment and candidate_segment:
        linker = -int(align(template_segment, candidate_segment)[0].score)
    elif template_segment and not candidate_segment:
        linker = len(template_segment)
    elif candidate_segment and not template_segment:
        linker = len(candidate_segment)
    else:
        linker = 0

    return tract, linker


def find_best_combination_dp(sequence, template, k, g_indices):
    """Find the best-scoring combination of ``k`` G indices via dynamic
    programming instead of enumerating every ``C(len(g_indices), k)``
    combination.

    The score decomposes additively over the segments defined by the chosen
    cut points (G indices), independently of which specific tetrad "code" is
    assigned to each one. This lets us search for the optimal cut points
    with a DP over (segment index, last cut position) in
    O(k * len(g_indices)**2) instead of combinatorial time, while producing
    results identical to the brute-force search.

    Returns ``(score_tract, linker_distance, combination)`` or ``None`` if
    there are fewer than ``k`` available G indices.
    """
    positions = positions_with_virtual_start(tuple(g_indices))
    m = len(g_indices)
    if k > m:
        return None

    inf = math.inf
    # dp[idx] = best (tract, linker) cost to have placed j cuts, last one at
    # positions[idx] (idx == 0 is the virtual "before sequence start" state).
    dp_prev = [(inf, inf)] * (m + 1)
    dp_prev[0] = (0, 0)
    back = [[None] * (m + 1) for _ in range(k + 1)]

    for j in range(1, k + 1):
        dp_cur = [(inf, inf)] * (m + 1)
        interior = 1 <= (j - 1) <= (k - 1)
        template_segment = template[j - 1]

        for idx_b in range(1, m + 1):
            pos_b = positions[idx_b]
            best = (inf, inf)
            best_a = None

            for idx_a in range(idx_b):
                prev_tract, prev_linker = dp_prev[idx_a]
                if prev_tract == inf:
                    continue
                pos_a = positions[idx_a]
                candidate_segment = sequence[pos_a + 1 : pos_b]
                tract, linker = segment_cost(
                    candidate_segment, template_segment, interior
                )
                candidate = (prev_tract + tract, prev_linker + linker)
                if candidate < best:
                    best = candidate
                    best_a = idx_a

            dp_cur[idx_b] = best
            back[j][idx_b] = best_a

        dp_prev = dp_cur

    best_total = (inf, inf)
    best_idx = None
    for idx_b in range(1, m + 1):
        prev_tract, prev_linker = dp_prev[idx_b]
        if prev_tract == inf:
            continue
        pos_b = positions[idx_b]
        candidate_segment = sequence[pos_b + 1 :]
        tract, linker = segment_cost(candidate_segment, template[k], False)
        candidate = (prev_tract + tract, prev_linker + linker)
        if candidate < best_total:
            best_total = candidate
            best_idx = idx_b

    if best_idx is None:
        return None

    combo_idx = [None] * k
    idx = best_idx
    for j in range(k, 0, -1):
        combo_idx[j - 1] = idx
        idx = back[j][idx]
    combination = tuple(positions[i] for i in combo_idx)

    score_tract, linker_distance = best_total
    return score_tract, linker_distance, combination


def qrs_line(sequence_length, combination, qrs_chars):
    line = ["."] * sequence_length
    for i, char in zip(combination, qrs_chars):
        line[i] = char
    return "".join(line)


def _aligned_position_pairs(template, query):
    """Position pairs (query_index, template_index) from the segment aligner."""
    if not template or not query:
        return []
    alignment = align(template, query)[0]
    pairs = []
    for (t_start, t_end), (q_start, q_end) in zip(
        alignment.aligned[0], alignment.aligned[1]
    ):
        length = t_end - t_start
        assert length == q_end - q_start
        for offset in range(length):
            pairs.append((int(q_start + offset), int(t_start + offset)))
    return pairs


def template_annotations(sequence, combination, obj):
    """Transfer template chi/sugar values onto query positions.

    Tetrad Gs map in chain order. Each non-tetrad segment uses the same
    pairwise alignment as match scoring. Query insertions and template
    deletions stay unannotated ('.').
    """
    dots = "." * len(sequence)
    g4c = obj.get("g4c") or {}
    template_sequence = g4c.get("sequence")
    template_chi = g4c.get("chi")
    template_sugar = g4c.get("sugar")
    if not (template_sequence and template_chi and template_sugar):
        return dots, dots

    description = obj["description"]
    qrs = obj["qrs"]
    parts = []
    g_positions = []
    position = 0
    for i, segment in enumerate(description):
        parts.append(segment)
        position += len(segment)
        if i < len(qrs):
            g_positions.append(position)
            parts.append("G")
            position += 1
    reconstructed = "".join(parts)
    if len(g_positions) != len(combination):
        return dots, dots

    def canonical(text):
        return text.upper().replace("U", "T")

    if canonical(reconstructed) != canonical(template_sequence):
        return dots, dots
    if len(template_chi) != len(reconstructed) or len(template_sugar) != len(
        reconstructed
    ):
        return dots, dots

    mapping = {q: t for q, t in zip(combination, g_positions)}
    previous_query = -1
    previous_template = -1
    for i, segment in enumerate(description):
        next_template = g_positions[i] if i < len(g_positions) else len(reconstructed)
        next_query = combination[i] if i < len(combination) else len(sequence)
        template_segment = reconstructed[previous_template + 1 : next_template]
        query_segment = sequence[previous_query + 1 : next_query]
        for local_query, local_template in _aligned_position_pairs(
            template_segment, query_segment
        ):
            mapping[previous_query + 1 + local_query] = (
                previous_template + 1 + local_template
            )
        previous_query = next_query
        previous_template = next_template

    chi = ["."] * len(sequence)
    sugar = ["."] * len(sequence)
    for query_position, template_position in mapping.items():
        chi[query_position] = template_chi[template_position]
        sugar[query_position] = template_sugar[template_position]
    return "".join(chi), "".join(sugar)


def serialize_g4composer_entry(
    name, sequence, structure, chi, sugar, orient, rise, twist, path, score_line=None
):
    fields = [
        ("name", name),
        ("sequence", sequence),
        ("structure", structure),
        ("chi", chi),
        ("sugar", sugar),
        ("orient", orient),
        ("rise", rise),
        ("twist", twist),
        ("path", path),
    ]
    body = "\n".join(f"{key:<11} {value}" for key, value in fields) + "\n"
    if score_line:
        return f"{score_line}\n{body}"
    return body


def write_g4composer_outputs(result, output_dir):
    os.makedirs(output_dir, exist_ok=True)

    selected = []
    written = set()
    for row in result:
        g4c = row.get("g4c")
        if not g4c:
            continue
        base = row["template"]
        if base in written:
            continue
        written.add(base)
        selected.append(row)

    if not selected:
        return

    width = max(len(str(len(selected) - 1)), 1)

    for index, row in enumerate(selected):
        base = row["template"]
        g4c = row["g4c"]
        padded_score = str(index).zfill(width)

        sequence = row["Input sequence"]
        if row["Molecule"] == "RNA":
            seq = sequence.upper()
        else:
            seq = sequence.lower()

        structure = ["."] * len(sequence)
        for i in row["_combination"]:
            structure[i] = "^"
        structure = "".join(structure)

        score_line = (
            f"# tract_distance={row['Tract distance']} "
            f"bulges={row['Bulges']} "
            f"linker_distance={row['Linker distance']} "
            f"viability={row['Viability']}"
        )
        if row["Loop lengths"]:
            score_line += f" loop_lengths={row['Loop lengths']}"
        if row["Topology"]:
            score_line += f" topology={row['Topology']}"
        score_line += f" template={base}"
        content = serialize_g4composer_entry(
            base,
            seq,
            structure,
            row.get("_chi") or "." * len(sequence),
            row.get("_sugar") or "." * len(sequence),
            g4c["orient"],
            g4c["rise"],
            g4c["twist"],
            g4c["path"],
            score_line,
        )
        with open(os.path.join(output_dir, f"{padded_score}-{base}.inp"), "w") as f:
            f.write(content)


def process_single_item(args):
    """Process a single data item and return candidate results."""
    obj, sequence, g_indices, tetrad_count, list_all_quadruplex, brute_force = args

    candidates = []
    files = " ".join(obj["filenames"]) if list_all_quadruplex else obj["filenames"][0]

    for n in tetrad_count:
        if len(obj["qrs"]) // 4 != n:
            continue

        key = (files, n)

        if brute_force:
            for combination in combinations(tuple(g_indices), n * 4):
                description = describe(sequence, tuple(obj["qrs"]), combination)
                score_tract, linker_distance, alignments = score_description(
                    tuple(obj["description"]), description
                )
                candidates.append(
                    (
                        key,
                        (
                            score_tract,
                            linker_distance,
                            obj,
                            combination,
                        ),
                    )
                )
        else:
            best = find_best_combination_dp(
                sequence, tuple(obj["description"]), n * 4, tuple(g_indices)
            )
            if best is None:
                continue
            score_tract, linker_distance, combination = best
            candidates.append(
                (
                    key,
                    (
                        score_tract,
                        linker_distance,
                        obj,
                        combination,
                    ),
                )
            )

    return candidates


def match_quadruplexes(
    data,
    sequence,
    g_indices,
    tetrad_count,
    list_all_quadruplex,
    parallel=True,
    brute_force=False,
):
    # Prepare arguments for parallel processing
    args_list = [
        (obj, sequence, g_indices, tetrad_count, list_all_quadruplex, brute_force)
        for obj in data
    ]

    if parallel:
        # Determine chunksize for better performance with large datasets
        chunksize = max(1, len(args_list) // (os.cpu_count() * 4))

        # Process in parallel with progress bar (uses all CPUs by default)
        all_candidates_lists = process_map(
            process_single_item,
            args_list,
            max_workers=os.cpu_count(),
            chunksize=chunksize,
            desc="Processing quadruplexes",
        )
    else:
        all_candidates_lists = [process_single_item(args) for args in args_list]

    # Merge results — both metrics lower-is-better
    best = {}
    for candidates in all_candidates_lists:
        for key, value in candidates:
            score_tract, linker_distance, obj, combination = value
            current = best.get(key, (math.inf, math.inf, obj, []))
            candidate_rank = (
                score_tract,
                linker_distance,
                path_orientation_rank(obj),
            )
            current_rank = (
                current[0],
                current[1],
                path_orientation_rank(current[2]),
            )

            if candidate_rank < current_rank:
                best[key] = (score_tract, linker_distance, obj, combination)

    result = []

    for (files, n), (score_tract, linker_distance, obj, combination) in best.items():
        rendered_qrs = qrs_line(len(sequence), combination, tuple(obj["qrs_chars"]))
        v_label, v_lengths, v_topology, zero_count, v_assessment = (
            assess_viability_detailed(obj, combination, n, sequence)
        )
        bulges = obj.get("bulges") or [0, 0, 0, 0]
        query_chi, query_sugar = template_annotations(sequence, combination, obj)

        result.append(
            {
                "Files": files,
                "Tetrad count": n,
                "Molecule": obj["molecule"],
                "Tract distance": score_tract,
                "Bulges": "-".join(str(count) for count in bulges),
                "bulge_sum": sum(bulges),
                "Linker distance": linker_distance,
                "Viability": v_label,
                "Viability explanation": v_assessment.explanation,
                "Loop lengths": v_lengths,
                "Topology": v_topology,
                "zero_count": zero_count,
                "Input sequence": sequence,
                "QRS": rendered_qrs,
                "g4c": obj.get("g4c"),
                "template": os.path.splitext(obj["filenames"][0])[0],
                "_combination": combination,
                "_chi": query_chi,
                "_sugar": query_sugar,
            }
        )

    return result


def print_results(result, explain=False):
    if not result:
        print("No matches found.")
        return

    printed_qrs = set()
    print(result[0]["Input sequence"])
    for row in result:
        if row["QRS"] in printed_qrs:
            continue
        printed_qrs.add(row["QRS"])
        print(row["QRS"])
        if explain:
            print(
                f"  {row['Viability']}: {row['Viability explanation']} "
                f"[{row['template']}]"
            )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        help="Input JSON file with preprocessed data",
        default="onquadro-aligner.json",
    )
    parser.add_argument(
        "--molecule",
        help="The quadruplex type to be analyzed against (default: any, choices: DNA, RNA, Other)",
    )
    parser.add_argument(
        "--tetrad-count",
        help=(
            "The number of tetrads to look for (default: try every tetrad "
            "count present in the database, from the smallest up to the "
            "maximum the query's G count could support, and keep the best "
            "match overall)"
        ),
        type=int,
    )
    parser.add_argument(
        "--list-all-quadruplex",
        help="Change the default behaviour of outputing only one non-redundant quadruplex ID",
        action="store_true",
    )
    parser.add_argument(
        "--output-csv",
        help="Write CSV results to this file",
    )
    parser.add_argument(
        "--g4composer-output-dir",
        help="Directory where g4composer .inp files are written (one per matched template)",
    )
    parser.add_argument(
        "--explain",
        action="store_true",
        help="Print the reason for each match's viability rating",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=os.cpu_count(),
        help=f"Number of parallel workers (default: {os.cpu_count()} - all CPUs)",
    )
    parser.add_argument(
        "--brute-force",
        help=(
            "Use the exhaustive combinatorial search instead of the default "
            "dynamic-programming search. Both produce identical results; "
            "this is kept for debugging/verification and is much slower on "
            "sequences with many G's."
        ),
        action="store_true",
    )
    parser.add_argument("sequence", help="The sequence to be analyzed")
    args = parser.parse_args()
    sequence = args.sequence.upper()

    with open(args.input) as f:
        data = json.load(f)

    if args.molecule:
        data = [d for d in data if d["molecule"] == args.molecule]

    g_indices = [i for i, c in enumerate(sequence) if c == "G"]
    max_tetrad_count = len(g_indices) // 4

    if args.tetrad_count:
        tetrad_count = [args.tetrad_count]
    else:
        # Search every tetrad count the database actually contains, up to
        # the maximum the query's G count could support. This lets shorter
        # (fewer-tetrad) templates win even when the query has extra,
        # non-quadruplex G's that would otherwise only be tried against the
        # largest possible tetrad count.
        min_tetrad_count = min(
            (len(d["qrs"]) // 4 for d in data), default=max_tetrad_count
        )
        if max_tetrad_count >= min_tetrad_count:
            tetrad_count = list(range(min_tetrad_count, max_tetrad_count + 1))
        else:
            tetrad_count = [max_tetrad_count]

    result = match_quadruplexes(
        data,
        sequence,
        g_indices,
        tetrad_count,
        args.list_all_quadruplex,
        brute_force=args.brute_force,
    )
    result.sort(
        key=lambda row: (
            0 if row["Tract distance"] == 0 and row["Linker distance"] == 0 else 1,
            VIABILITY_RANK.get(row["Viability"], 2),
            row["Tract distance"],
            row["bulge_sum"],
            row["Linker distance"],
        )
    )
    print_results(result, explain=args.explain)

    if args.output_csv:
        pd.DataFrame(result, columns=RESULT_COLUMNS).to_csv(
            args.output_csv, index=False
        )

    if args.g4composer_output_dir:
        write_g4composer_outputs(result, args.g4composer_output_dir)


if __name__ == "__main__":
    main()
