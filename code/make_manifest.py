#!/usr/bin/env python3
"""
Write MANIFEST.tsv: path, size and SHA-256 for every file in the deposit.

A Zenodo record is a set of bytes with a DOI. Without a checksum list there is
no way for a reader to tell a partial download from a complete one, or to show
that the files behind a cited DOI are the files an analysis was run on. The
manifest is cheap to produce and is the only thing in the deposit that makes
the rest of it verifiable.

Paths are recorded relative to the deposit root and sorted, so the manifest of
an unchanged deposit is byte-identical between runs.
"""

import argparse
import csv
import hashlib
import os


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", default=".")
    p.add_argument("--out", required=True)
    p.add_argument("--include", nargs="*", default=["code", "results", "figures",
                                                    "supplementary"])
    p.add_argument("--exclude", nargs="*", default=[".git", "__pycache__",
                                                    ".ipynb_checkpoints"])
    a = p.parse_args()

    root = os.path.abspath(a.root)
    rows = []
    roots = [os.path.join(root, d) for d in a.include] if a.include else [root]
    for base in roots:
        if not os.path.isdir(base):
            continue
        for dirpath, dirnames, filenames in os.walk(base):
            dirnames[:] = [d for d in dirnames if d not in a.exclude]
            for fn in filenames:
                full = os.path.join(dirpath, fn)
                if os.path.islink(full) or not os.path.isfile(full):
                    continue
                rel = os.path.relpath(full, root)
                rows.append([rel, os.path.getsize(full), sha256(full)])

    # Top-level files that document the deposit itself.
    for fn in ("README.md", "LICENSE", "CITATION.cff", "config.yaml"):
        full = os.path.join(root, fn)
        if os.path.isfile(full):
            rows.append([fn, os.path.getsize(full), sha256(full)])

    rows.sort(key=lambda r: r[0])
    out = os.path.join(root, a.out) if not os.path.isabs(a.out) else a.out
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["path", "size_bytes", "sha256"])
        w.writerows(rows)
    print(f"{len(rows)} files, {sum(r[1] for r in rows)} bytes -> {a.out}")


if __name__ == "__main__":
    main()
