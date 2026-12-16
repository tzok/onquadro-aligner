#! /usr/bin/env python
import argparse
import glob
import json
import os
from collections import Counter, defaultdict

import pandas as pd
from tqdm import tqdm


QRS_LETTERS = "QRSTUVWXYZABCDEFGHIJKLMNOP"


def chain_id(full_name):
    return full_name.split(".")[0]


def normalize_qrs_chars(qrs, qrs_chars):
    """Use canonical tetrad letters, assigned in first-appearance order.

    The original letters only label tetrads (already identified by ``qrs``),
    while their case carries orientation information. Map every distinct
    tetrad code to the next canonical letter and retain per-position case.
    """
    letters_by_code = {}
    normalized = []
    for code, char in zip(qrs, qrs_chars):
        if code not in letters_by_code:
            index = len(letters_by_code)
            if index >= len(QRS_LETTERS):
                raise ValueError(f"Too many tetrads for QRS notation: {index + 1}")
            letters_by_code[code] = QRS_LETTERS[index]
        letter = letters_by_code[code]
        normalized.append(letter.lower() if char.islower() else letter)
    return tuple(normalized)


def map_qrs_characters(data):
    """Map nucleotide fullNames to QRS display characters from dot-bracket.

    Newer ElTetrado dot-brackets include '?' gap placeholders, so raw string
    indices no longer correspond to data["nucleotides"]. When there is one
    dot-bracket segment per chain, walk the modelled nucleotides of each chain
    through its segment, skipping gaps. Older multi-copy dot-brackets have no
    gaps; their '-' separators can simply be removed.
    """
    bracket = data["quadruplexDotBracket"]
    sequences = bracket["sequence"].split("-")
    structures = bracket["structure"].split("-")
    chains = {}
    for nt in data["nucleotides"]:
        chains.setdefault(nt["chain"], []).append(nt)
    if len(sequences) == len(chains):
        mapping = {}
        for chain, sequence, structure in zip(chains, sequences, structures):
            nts = chains[chain]
            index = 0
            for position, residue in enumerate(sequence):
                if residue == "?":
                    continue
                if index >= len(nts):
                    raise ValueError(f"Too many sequence positions for chain {chain}")
                mapping[nts[index]["fullName"]] = structure[position]
                index += 1
            if index != len(nts):
                raise ValueError(
                    f"Not enough sequence positions for chain {chain}: "
                    f"{index} of {len(nts)}"
                )
        return mapping
    structure = bracket["structure"].replace("-", "")
    if "?" not in structure and len(structure) == len(data["nucleotides"]):
        return {
            nt["fullName"]: structure[index]
            for index, nt in enumerate(data["nucleotides"])
        }
    raise ValueError("Cannot align quadruplex dot-bracket with nucleotides")


def describe(sequence, qrs):
    current = []
    description = []

    for nt, code in zip(sequence, qrs):
        if code == 0:
            current.append(nt)
        else:
            description.append("".join(current))
            current = []

    description.append("".join(current))
    return tuple(description)


def parse_g4composer_inp(path):
    """Read all g4composer entries from a .inp file.

    An assembly with several eligible quadruplexes is exported as one file
    with multiple concatenated entries (each starting at its own ``name``
    line). Every entry carries its own orient/rise/twist/path, so a dict of
    fields is returned per entry; entries missing required fields are
    skipped. Returns an empty list when nothing usable is found.
    """
    entries = []
    fields = {}
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split(maxsplit=1)
            if len(parts) != 2:
                continue
            key, value = parts
            if key == "name" and fields:
                if {"orient", "rise", "twist", "path"}.issubset(fields):
                    entries.append(fields)
                fields = {}
            if key in ("orient", "rise", "twist", "path", "sequence", "chi", "sugar"):
                fields[key] = value
    if {"orient", "rise", "twist", "path"}.issubset(fields):
        entries.append(fields)
    return entries


def exported_g4composer_path(internal_path):
    """Remap ElTetrado's internal (anticlockwise) path columns to the
    g4composer clockwise numbering (columns 2 and 4 swapped, 1 and 3 kept)."""
    if not isinstance(internal_path, str):
        internal_path = ";".join(internal_path)
    swapped = {"1": "1", "2": "4", "3": "3", "4": "2"}
    out = []
    for entry in internal_path.split(";"):
        label = "".join(ch for ch in entry if ch.isalpha())
        column = "".join(ch for ch in entry if ch.isdigit())
        if column not in swapped:
            raise ValueError(f"Unsupported g4composer path column: {entry}")
        out.append(label + swapped[column])
    return ";".join(out)


def select_g4c_entry(entries, quadruplex_path, sequence=None, qrs_length=None):
    """Pick the .inp entry describing this quadruplex.

    Consistent-mode g4composer paths depend on 3D geometry and cannot be
    derived from ElTetrado's internal path, so match the full chain sequence
    (and entry length when a chain contains multiple quadruplexes) first.
    The internal-path remap remains as a fallback for classic-format entries.
    """
    if sequence is not None:
        wanted = sequence.upper().replace("U", "T")
        matches = []
        for entry in entries:
            entry_sequence = entry.get("sequence")
            if not entry_sequence:
                continue
            if entry_sequence.upper().replace("U", "T") != wanted:
                continue
            if qrs_length is not None and len(entry["path"].split(";")) != qrs_length:
                continue
            matches.append(entry)
        if len(matches) == 1:
            return matches[0]

    try:
        if not isinstance(quadruplex_path, str):
            quadruplex_path = ";".join(quadruplex_path)
        exported = exported_g4composer_path(quadruplex_path)
    except ValueError:
        return None
    for entry in entries:
        if entry["path"] == exported:
            return entry
    return None


LOOP_TYPE_MAP = {
    "lateral+": "+l",
    "lateral-": "-l",
    "diagonal": "d",
    "propeller+": "+p",
    "propeller-": "-p",
}


def path_matches_qrs(path, qrs):
    """Check that a g4composer path describes this quadruplex's QRS pattern.

    Path letters are tetrad labels and columns are tracts. A matching path
    maps every letter to exactly one tetrad code (bijectively) and gives
    every column exactly one nucleotide per tetrad layer. Assemblies with
    more than one single-chain quadruplex share one .inp file whose path can
    describe at most one of the extracted patterns; the others must not
    inherit its geometry (orient/rise/twist/path).
    """
    entries = path.split(";")
    if len(entries) != len(qrs):
        return False
    letter_to_code = {}
    column_codes = {}
    for entry, code in zip(entries, qrs):
        label = "".join(ch for ch in entry if ch.isalpha())
        column = "".join(ch for ch in entry if ch.isdigit())
        if letter_to_code.setdefault(label, code) != code:
            return False
        column_codes.setdefault(column, set()).add(code)
    if len(set(letter_to_code.values())) != len(letter_to_code):
        return False
    n_tetrads = len(qrs) // 4
    return all(codes == set(range(1, n_tetrads + 1)) for codes in column_codes.values())


def compute_loops_info(quadruplex, chain_positions, chain):
    """Reconstruct loop topology and gap indices from ElTetrado JSON data.

    Returns ``{"topology": str, "gaps": [k1, k2, k3]}`` or ``None``. The gap
    index ki is the position, in the chain-sorted list of all tetrad
    nucleotides, of the tetrad G immediately 5' of loop i. The query loop
    length is then ``combination[gaps[i]+1] - combination[gaps[i]] - 1``.
    """
    loops = quadruplex.get("loops") or []
    if len(loops) != 3 or any(loop.get("type") is None for loop in loops):
        return None
    # A 0-nt loop (empty nucleotide list; emitted by newer ElTetrado) cannot
    # be located from the JSON alone — leave loop info unset and let the
    # search derive the gaps from the g4composer path instead.
    if any(not loop.get("nucleotides") for loop in loops):
        return None

    try:
        topology = "".join(LOOP_TYPE_MAP[loop["type"]] for loop in loops)
    except KeyError:
        return None

    tetrad_nts = []
    for tetrad in quadruplex["tetrads"]:
        for k in range(1, 5):
            tetrad_nts.append(tetrad[f"nt{k}"])
    sorted_tetrad = sorted(tetrad_nts, key=lambda nt: chain_positions[chain][nt])

    gaps = []
    for loop in loops:
        first_nt = loop["nucleotides"][0]
        loop_pos = chain_positions[chain][first_nt]
        gap_idx = None
        for j, tn in enumerate(sorted_tetrad):
            if chain_positions[chain][tn] < loop_pos:
                gap_idx = j
            else:
                break
        if gap_idx is None:
            return None
        gaps.append(gap_idx)

    return {"topology": topology, "gaps": gaps}


def bulges_per_column(path, qrs, description):
    """Bulged-nucleotide counts per tract column.

    A stack connector (same tract column, adjacent tetrad codes — i.e. not a
    loop or snapback gap) whose description segment is non-empty carries
    bulged nucleotides; they are attributed to the connector's column. The
    returned list has one count per tract column, so summing it gives the
    template's total bulged nucleotides."""
    numbers = [int(entry[1:]) for entry in path.split(";")]
    bulges = [0] * 4
    for i in range(len(numbers) - 1):
        stacked = numbers[i] == numbers[i + 1] and abs(qrs[i + 1] - qrs[i]) == 1
        if stacked and description[i + 1]:
            bulges[numbers[i] - 1] += len(description[i + 1])
    return bulges


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "directory",
        help="Directory containing JSON files from ElTetrado",
    )
    parser.add_argument(
        "--g4composer-dir",
        required=True,
        help="Directory containing g4composer .inp files paired (by base name) "
        "with the ElTetrado JSON files",
    )
    parser.add_argument(
        "--output", help="Output file for results", default="onquadro-aligner.json"
    )
    args = parser.parse_args()
    result = defaultdict(set)
    g4c_by_key = {}
    bulges_by_key = {}
    loops_by_key = {}

    inp_paths = sorted(glob.glob(f"{args.g4composer_dir}/*.inp"))
    for inp_path in tqdm(inp_paths, desc="Preprocessing"):
        base = os.path.splitext(os.path.basename(inp_path))[0]
        json_path = os.path.join(args.directory, f"{base}.json")
        if not os.path.exists(json_path):
            continue

        g4c_entries = parse_g4composer_inp(inp_path)
        if not g4c_entries:
            continue

        with open(json_path) as f:
            data = json.load(f)

        if len(data["helices"]) == 0:
            continue

        nts = {nt["fullName"]: i for i, nt in enumerate(data["nucleotides"])}
        qrs_chars_by_name = map_qrs_characters(data)

        chains = defaultdict(list)
        for i, nucleotide in enumerate(data["nucleotides"]):
            chains[chain_id(nucleotide["fullName"])].append(i)

        chain_sequences = {}
        chain_positions = {}
        chain_molecules = {}
        for chain, indices in chains.items():
            chain_sequences[chain] = [
                data["nucleotides"][i]["shortName"] for i in indices
            ]
            chain_positions[chain] = {
                data["nucleotides"][i]["fullName"]: j for j, i in enumerate(indices)
            }
            chain_molecules[chain] = Counter(
                data["nucleotides"][i]["molecule"] for i in indices
            ).most_common(1)[0][0]

        for helix in data["helices"]:
            for quadruplex in helix["quadruplexes"]:
                tetrads = quadruplex["tetrads"]
                if len(tetrads) == 0:
                    continue

                quadruplex_nts = [
                    nt
                    for tetrad in tetrads
                    for nt in [
                        tetrad["nt1"],
                        tetrad["nt2"],
                        tetrad["nt3"],
                        tetrad["nt4"],
                    ]
                ]
                quadruplex_chains = {chain_id(nt) for nt in quadruplex_nts}
                if len(quadruplex_chains) != 1:
                    continue

                chain = next(iter(quadruplex_chains))
                qrs = [0] * len(chain_sequences[chain])
                qrs_chars = ["."] * len(chain_sequences[chain])
                valid = True

                for i, tetrad in enumerate(tetrads, 1):
                    for nt in [
                        tetrad["nt1"],
                        tetrad["nt2"],
                        tetrad["nt3"],
                        tetrad["nt4"],
                    ]:
                        index = nts[nt]
                        if data["nucleotides"][index]["shortName"] != "G":
                            valid = False
                            break

                        local_index = chain_positions[chain][nt]
                        qrs[local_index] = i
                        qrs_chars[local_index] = qrs_chars_by_name[nt]
                        assert qrs_chars[local_index].isalpha(), (
                            os.path.basename(json_path),
                            nt,
                            qrs_chars[local_index],
                        )

                    if not valid:
                        break

                if not valid:
                    continue

                description = describe(chain_sequences[chain], qrs)
                qrs = tuple(code for code in qrs if code != 0)
                qrs_chars = tuple(char for char in qrs_chars if char != ".")
                assert len(qrs) == len(tetrads) * 4
                assert len(qrs_chars) == len(tetrads) * 4
                qrs_chars = normalize_qrs_chars(qrs, qrs_chars)

                key = (
                    chain_molecules[chain],
                    qrs,
                    qrs_chars,
                    description,
                )
                result[key].add(os.path.basename(json_path))
                if key not in g4c_by_key:
                    entry = None
                    quadruplex_path = quadruplex.get("path")
                    if quadruplex_path:
                        entry = select_g4c_entry(
                            g4c_entries,
                            quadruplex_path,
                            "".join(chain_sequences[chain]),
                            len(qrs),
                        )
                    elif len(g4c_entries) == 1:
                        # ElTetrado JSON without a per-quadruplex path: fall
                        # back to the only exported entry available.
                        entry = g4c_entries[0]
                    if entry is not None:
                        entry = dict(entry)
                        if quadruplex_path:
                            entry["classic_path"] = exported_g4composer_path(
                                quadruplex_path
                            )
                        elif path_matches_qrs(entry["path"], qrs):
                            entry["classic_path"] = entry["path"]
                        else:
                            entry = None
                    if entry is not None and not path_matches_qrs(
                        entry["classic_path"], qrs
                    ):
                        entry = None
                    g4c_by_key[key] = entry
                    if entry is not None:
                        bulges_by_key[key] = bulges_per_column(
                            entry["classic_path"], qrs, description
                        )
                    else:
                        bulges_by_key[key] = [0, 0, 0, 0]
                    loops_by_key[key] = compute_loops_info(
                        quadruplex, chain_positions, chain
                    )

    rows = []
    for (molecule, qrs, qrs_chars, description), filenames in result.items():
        rows.append(
            {
                "molecule": molecule,
                "qrs": qrs,
                "qrs_chars": qrs_chars,
                "description": description,
                "filenames": sorted(filenames),
                "g4c": g4c_by_key[(molecule, qrs, qrs_chars, description)],
                "bulges": bulges_by_key[(molecule, qrs, qrs_chars, description)],
                "loops": loops_by_key[(molecule, qrs, qrs_chars, description)],
            }
        )

    df = pd.DataFrame(rows)
    df.to_json(args.output, orient="records")


if __name__ == "__main__":
    main()
