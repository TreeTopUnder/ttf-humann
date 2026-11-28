#!/usr/bin/env python3
"""Join per-sample HUMAnN tables into cohort tables.

HUMAnN ships humann_join_tables; this helper is used so unit tests do not
need the HUMAnN install, and so empty placeholder inputs from Nextflow can
be skipped. Column names are the sample IDs parsed from filenames.
"""
from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path


PLACEHOLDERS = {"NO_TABLE", "EMPTY_VERSIONS.yml", ".keep"}


def open_text(path: Path):
    if path.suffix == ".gz" or path.name.endswith(".tsv.gz"):
        return gzip.open(path, "rt")
    return path.open("rt")


def sample_id_from_name(name: str) -> str:
    stem = name
    for suffix in (
        ".tsv.gz",
        ".tsv",
        "_genefamilies",
        "_pathabundance",
        "_pathcoverage",
        "_renorm",
    ):
        if stem.endswith(suffix):
            stem = stem[: -len(suffix)]
    # Drop trailing regroup / units tokens after the sample id by splitting
    # on known table markers first.
    for marker in ("_genefamilies_", "_pathabundance_", "_pathcoverage_"):
        if marker in name:
            return name.split(marker)[0]
    for marker in ("_genefamilies", "_pathabundance", "_pathcoverage"):
        if marker in stem:
            return stem.split(marker)[0]
    return stem.split(".")[0]


def read_table(path: Path) -> tuple[str, list[str], dict[str, str]]:
    sample = sample_id_from_name(path.name)
    order: list[str] = []
    rows: dict[str, str] = {}
    header_seen = False
    with open_text(path) as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if not line:
                continue
            if line.startswith("#") and not header_seen:
                continue
            parts = line.split("\t")
            if not header_seen:
                header_seen = True
                # Some HUMAnN tables use the first non-comment line as header.
                if parts[0] in {"# Gene Family", "Gene Family", "# Pathway", "Pathway", "ID", "# Feature", "Feature"}:
                    continue
                if parts[0].lower() in {"gene family", "pathway"}:
                    continue
            key = parts[0]
            value = parts[1] if len(parts) > 1 else "0"
            if key not in rows:
                order.append(key)
            rows[key] = value
    return sample, order, rows


def join_group(paths: list[Path]) -> tuple[list[str], list[str], dict[str, dict[str, str]]]:
    samples: list[str] = []
    feature_order: list[str] = []
    seen = set()
    table: dict[str, dict[str, str]] = {}
    for path in paths:
        if not path.exists() or path.name in PLACEHOLDERS or path.stat().st_size == 0:
            continue
        if path.suffix not in {".gz", ".tsv", ".txt"} and not path.name.endswith(".tsv.gz"):
            continue
        sample, order, rows = read_table(path)
        if sample not in samples:
            samples.append(sample)
        for feature in order:
            if feature not in seen:
                seen.add(feature)
                feature_order.append(feature)
            table.setdefault(feature, {})[sample] = rows[feature]
    return samples, feature_order, table


def write_table(path: Path, feature_label: str, samples: list[str], features: list[str], table: dict[str, dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join([feature_label, *samples])]
    for feature in features:
        values = [table.get(feature, {}).get(sample, "0") for sample in samples]
        lines.append("\t".join([feature, *values]))
    path.write_text("\n".join(lines) + "\n")


def expand(values: list[str]) -> list[Path]:
    paths: list[Path] = []
    for value in values:
        path = Path(value)
        if path.is_dir():
            paths.extend(sorted(p for p in path.iterdir() if p.is_file()))
        else:
            paths.append(path)
    return paths


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--units", default="cpm")
    parser.add_argument("--genefamilies", nargs="*", default=[])
    parser.add_argument("--pathabundance", nargs="*", default=[])
    parser.add_argument("--pathcoverage", nargs="*", default=[])
    parser.add_argument("--genefamilies-renorm", nargs="*", default=[])
    parser.add_argument("--pathabundance-renorm", nargs="*", default=[])
    parser.add_argument("--regroup", nargs="*", default=[])
    parser.add_argument("--regroup-renorm", nargs="*", default=[])
    return parser.parse_args(argv)


def regroup_key(path: Path) -> str:
    name = path.name
    # sample1_genefamilies_uniref90_rxn.tsv.gz -> uniref90_rxn
    # sample1_genefamilies_uniref90_rxn_cpm.tsv.gz -> uniref90_rxn
    if "_genefamilies_" not in name:
        return "regroup"
    rest = name.split("_genefamilies_", 1)[1]
    rest = rest.replace(".tsv.gz", "").replace(".tsv", "")
    for units in ("_cpm", "_relab"):
        if rest.endswith(units):
            rest = rest[: -len(units)]
    return rest or "regroup"


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    written = []

    groups = [
        ("genefamilies.tsv", "Gene Family", args.genefamilies),
        ("pathabundance.tsv", "Pathway", args.pathabundance),
        ("pathcoverage.tsv", "Pathway", args.pathcoverage),
        (f"genefamilies_{args.units}.tsv", "Gene Family", args.genefamilies_renorm),
        (f"pathabundance_{args.units}.tsv", "Pathway", args.pathabundance_renorm),
    ]
    for filename, label, values in groups:
        paths = expand(values)
        samples, features, table = join_group(paths)
        if not samples:
            write_table(out / filename, label, [], [], {})
        else:
            write_table(out / filename, label, samples, features, table)
        written.append(filename)

    by_group: dict[str, list[Path]] = {}
    for path in expand(args.regroup):
        by_group.setdefault(regroup_key(path), []).append(path)
    for group_name, paths in sorted(by_group.items()):
        samples, features, table = join_group(paths)
        if not samples:
            continue
        filename = f"genefamilies_{group_name}.tsv"
        write_table(out / filename, "Gene Family", samples, features, table)
        written.append(filename)

    by_group_renorm: dict[str, list[Path]] = {}
    for path in expand(args.regroup_renorm):
        by_group_renorm.setdefault(regroup_key(path), []).append(path)
    for group_name, paths in sorted(by_group_renorm.items()):
        samples, features, table = join_group(paths)
        if not samples:
            continue
        filename = f"genefamilies_{group_name}_{args.units}.tsv"
        write_table(out / filename, "Gene Family", samples, features, table)
        written.append(filename)

    print("wrote", ", ".join(written), file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
