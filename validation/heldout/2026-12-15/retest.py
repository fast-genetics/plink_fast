"""Compare a second binary against the frozen set. Run in a fresh copy of the review directory."""
import collections
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import shlex
import sys

import check
import freeze


def main():
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 retest.py /path/to/new/plink_fast")
    manifest = Path("manifest.tsv").read_bytes()
    if freeze.sha(manifest) != "3dbc6b07bcdabbf02388b379dd94dfb50a02d056bd187b1cbeedb46968c86475":
        raise SystemExit("The manifest has changed")
    if freeze.create() != manifest:
        raise SystemExit("The original commands, inputs or answers have changed")
    check.exe = Path(sys.argv[1]).resolve(strict=True)
    digest = freeze.sha(check.exe.read_bytes())
    print("Candidate SHA-256", digest, flush=True)
    cases = freeze.calls + freeze.wrappers
    modes = ("new_default", "new_plain")
    for mode in modes:
        directory = Path(mode)
        directory.mkdir()
        (directory / "inputs").symlink_to(Path("inputs").resolve(), target_is_directory=True)
        # The original runner adds --plain only when the mode is named "plain".
        def run(case):
            name, version, args = case
            if mode == "new_plain":
                args = [*args, "--plain"]
            check.launch((name, version, args), mode)
        with ThreadPoolExecutor(2) as pool:
            list(pool.map(run, cases))
        print(mode, "complete", flush=True)
    if freeze.sha(check.exe.read_bytes()) != digest:
        raise SystemExit("Binary changed during comparison")
    rows = []
    for case in cases:
        name, version, args = case
        compare = check.check_case if version else check.check_batch
        row = [name, version, shlex.join(args), *(compare(case, m) for m in modes)]
        if version:
            row.append(check.compare(*(freeze.files(Path(m, name)) for m in modes)))
        rows.append(row)
    Path("after.json").write_text(json.dumps(rows, indent=1) + "\n")
    with open("after.tsv", "w") as out:
        print("case", "reference", "arguments", "default vs reference", "plain vs reference", "plain vs default", sep="\t", file=out)
        for row in rows:
            if any(row[3:]):
                print(*row[:3], *(x[0] if x else "=" for x in row[3:]), sep="\t", file=out)
    for col, title in enumerate(("default", "plain", "plain vs default"), 3):
        diff = [r for r in rows if r[1] and r[col]]
        print(title, len(diff), "differences of", len(freeze.calls), collections.Counter(r[col][0].split()[0] for r in diff))
    print("Batch checks", [(r[0],r[3:]) for r in rows if not r[1]])


if __name__ == "__main__":
    main()
