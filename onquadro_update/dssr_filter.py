"""Cheap, conservative prefilter for DSSR JSON files.

The prefilter only avoids work.  "none" means the DSSR result contains no
structural evidence from which a G-tetrad could be assembled.  Anything the
reader does not understand is "unknown", which is treated like a candidate by
the updater: ElTetrado remains the authority on whether a structure contains
a quadruplex.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class FilterResult:
    # "none" (safe to skip), "candidate" (likely), or "unknown" (process anyway)
    decision: str
    reason: str


def _nts_short(record):
    value = record.get("nts_short") if isinstance(record, dict) else None
    return value.upper() if isinstance(value, str) else ""


def _g_only_tetrad(record):
    """Whether a DSSR tetrad-like record is made exclusively of guanines."""
    if not isinstance(record, dict):
        return False
    if "nts_short" in record:
        short = _nts_short(record)
        return bool(short) and set(short) == {"G"} and len(short) >= 4
    return True


def _has_four_g_cycle(pairs):
    """Look for the smallest G-tetrad pair graph: four Gs in a cycle.

    The check is deliberately generous: a component with at least four Gs and
    at least four G-G pairs, with every participating G having degree >= 2,
    is enough to retain the structure.  DSSR does not always annotate a
    complete G-tetrad, so rejecting on a missing annotation would be unsafe.
    """
    graph = {}
    for pair in pairs:
        if not isinstance(pair, dict):
            continue
        nt1, nt2 = pair.get("nt1"), pair.get("nt2")
        bp = pair.get("bp")
        if not isinstance(nt1, str) or not isinstance(nt2, str):
            continue
        if bp != "G+G":
            continue
        graph.setdefault(nt1, set()).add(nt2)
        graph.setdefault(nt2, set()).add(nt1)

    if len(graph) < 4:
        return False
    # Follow only vertices taking part in at least two G-G pairs.  A genuine
    # tetrad gives a 4-cycle; longer cycles are kept too (conservative).
    active = {
        nt for nt, neighbours in graph.items() if len(neighbours & set(graph)) >= 2
    }
    if len(active) < 4:
        return False

    def search(start, current, visited):
        for nxt in graph[current] & active:
            if nxt == start and len(visited) >= 4:
                return True
            if (
                nxt not in visited
                and len(visited) < 4
                and search(start, nxt, visited | {nxt})
            ):
                return True
        return False

    for start in active:
        if search(start, start, {start}):
            return True
    return False


def _classify_model(parameters):
    """Return (decision, reason) for one DSSR model, or None if unrecognised."""
    if not isinstance(parameters, dict):
        return None

    # DSSR's own G-tetrad annotation is the strongest signal.
    gtetrads = parameters.get("Gtetrads")
    if (
        isinstance(parameters.get("num_Gtetrads"), int)
        and parameters["num_Gtetrads"] > 0
    ):
        return "candidate", "DSSR G-tetrad count"
    if isinstance(gtetrads, list) and any(_g_only_tetrad(t) for t in gtetrads):
        return "candidate", "DSSR G-tetrad annotation"

    # Some DSSR versions/configurations report tetrads only as multiplets.
    # Mixed tetrads (e.g. G:C:G:C) still matter: ElTetrado may find a quadruplex
    # containing them, even though only all-G folds enter the aligner DB.
    multiplets = parameters.get("multiplets", [])
    if isinstance(multiplets, list):
        for multiplet in multiplets:
            short = _nts_short(multiplet)
            if len(short) >= 4 and "G" in short:
                return "candidate", "G-containing multiplet"

    loops = parameters.get("G4extraLoops")
    if isinstance(loops, list) and loops:
        return "candidate", "DSSR G4 loop annotation"

    # A G-G pair network that could contain a four-G cycle is enough to keep
    # the structure even if DSSR failed to annotate the complete tetrad.
    pairs = parameters.get("pairs")
    if isinstance(pairs, list) and _has_four_g_cycle(pairs):
        return "candidate", "possible cycle of G-G pairs"

    # The model is recognised and has none of the structural evidence above.
    # A truncated/unfamiliar model without a nucleotide list is not safe to
    # reject; a complete one without any tetrad evidence is.
    nts = parameters.get("nts")
    if not isinstance(nts, list):
        return "unknown", "DSSR model has no nucleotide list"
    return "none", "no G-tetrad, G-containing multiplet, or four-G pair cycle"


def classify_dssr(data):
    """Classify a decoded DSSR JSON document.

    Raises ValueError for a document that is not recognisably DSSR JSON;
    malformed input is an input error, not a reason to skip a structure.
    """
    if not isinstance(data, dict) or not isinstance(data.get("models"), list):
        raise TypeError("not a DSSR JSON document: missing models list")

    models = data["models"]
    if not models:
        return FilterResult("unknown", "DSSR document has no models")

    decisions = []
    for model in models:
        if not isinstance(model, dict) or not isinstance(model.get("parameters"), dict):
            return FilterResult("unknown", "unrecognised DSSR model structure")
        result = _classify_model(model["parameters"])
        if result is None:
            return FilterResult("unknown", "unrecognised DSSR parameters")
        if result[0] == "candidate":
            return FilterResult(*result)
        decisions.append(result)

    # One model alone can safely reject only if every model agrees.
    if decisions and all(decision == "none" for decision, _ in decisions):
        return FilterResult("none", decisions[0][1])
    return FilterResult("unknown", "no model contains a recognised G-tetrad")
