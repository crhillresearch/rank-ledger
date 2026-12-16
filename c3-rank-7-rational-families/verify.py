"""Replay the exact C3 rank-seven certificates in this standalone packet.

Run ``python verify.py`` for all lower and upper bounds, or ``--quick`` for
the model and rank-seven specialization certificates only.
"""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
PROOF = ROOT / "proof"


def check_hashes():
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        expected, relative = line.split("  ", 1)
        path = ROOT / relative
        assert path.is_file(), relative
        assert sha256(path.read_bytes()).hexdigest() == expected, relative


def check_catalogue():
    data = json.loads((ROOT / "data" / "catalogue.json").read_text())
    entries = data["entries"]
    assert len(entries) == 14
    assert [x["id"] for x in entries] == [f"G7-{i:02d}" for i in range(1, 15)]
    assert Counter(x["kind"] for x in entries) == {
        "symmetric": 6, "line-contact": 5, "smooth-tangency": 3
    }
    assert data["base"] == "Q(m)" and data["generic_rank"] == 7
    assert data["torsion"] == "Z/3Z"
    assert data["known_equivalent_ids"] == ["G7-02", "G7-04", "G7-06"]
    for entry in entries:
        for field in ("map_proof", "lower_proof", "upper_proof"):
            assert (ROOT / entry[field]).is_file(), (entry["id"], field)


def run(folder, script, *arguments):
    result = subprocess.run(
        [sys.executable, script, *map(str, arguments)], cwd=PROOF / folder,
        text=True, capture_output=True, check=True,
    )
    return result.stdout


def replay_lower_bounds():
    parent = run("parent", "certify.py")
    pairs = [x for x in parent.splitlines() if x.startswith("PAIR ")]
    assert len(pairs) == 6
    assert all("rank torsion rows (7, 3," in x for x in pairs)

    run("line", "graph_gate046.py")
    lines = run("line", "new_pairs_cert046.py")
    assert lines.count("NEW GRAPH ") == 5 and "TOTAL CERTIFIED 5" in lines

    run("tangency", "generate.py")
    tangent = run("tangency", "catalogue.py")
    anchors = [x for x in tangent.splitlines() if x.startswith("NEW RANK ")]
    assert len(anchors) == 6 and all(x.endswith("(7, 3)") for x in anchors)
    print("PASS: fourteen rational maps and rank-seven/C3 lower certificates")


def compile_ddf(folder):
    binary = PROOF / folder / "ddf"
    subprocess.run(
        ["g++", "-O3", "-std=c++17", str(PROOF / "base_bounds" / "ddf051.cpp"),
         "-o", str(binary)], check=True, capture_output=True, text=True,
    )
    return binary


def replay_upper_bounds():
    for key in ((0, 1, 3), (0, 2, 3), (1, 2, 3), (10, 23), (10, 37), (23, 37)):
        output = run("base_bounds", "rank051.py", *key)
        assert "UPPER RANK 7" in output, key
    print("PASS: six symmetric/smooth-tangency upper bounds")

    for script in ("fast_support.py", "rows.py", "anchor.py"):
        run("line_bounds", script, 2, 3, 12, 69, 72)
    binary = compile_ddf("line_bounds")
    try:
        output = run("line_bounds", "dual.py", 2, 3, 12, 69, 72)
        assert output.count("DUAL ZERO") == 5
    finally:
        binary.unlink(missing_ok=True)
    print("PASS: five line-contact upper bounds")

    for script in ("direct053.py", "support053.py", "rows053.py", "anchor053.py"):
        output = run("fifth_bounds", script, "01", "02", "12")
        if script == "anchor053.py":
            assert output.count("ANCHOR CERT") == 3
    equivalence = run("fifth_bounds", "equiv053.py")
    assert equivalence.count("WEIGHTED TATE MODELS EQUAL") == 2
    binary = compile_ddf("fifth_bounds")
    try:
        for key in ("01", "02", "12"):
            with (PROOF / "fifth_bounds" / f"ddf_{key}.log").open("w") as log:
                subprocess.run(
                    [str(binary), f"h{key}.txt", "11", "13", "17", "19", "23",
                     "29", "31", "37", "41", "43"],
                    cwd=PROOF / "fifth_bounds", stdout=log, check=True,
                )
        verified = run("fifth_bounds", "verify053.py")
        assert verified.count("exact upper 7") == 3
    finally:
        binary.unlink(missing_ok=True)
    print("PASS: three fifth-multiple upper bounds and their equivalence identities")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="replay lower bounds only")
    args = parser.parse_args()
    check_hashes()
    check_catalogue()
    replay_lower_bounds()
    if not args.quick:
        replay_upper_bounds()
        print("CERTIFIED: fourteen exact-rank-seven, exact-C3 rational constructions")


if __name__ == "__main__":
    main()
