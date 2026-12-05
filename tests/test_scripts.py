#!/usr/bin/env python3
"""Unit tests for ttf-humann helper scripts and JSON schemas."""
from __future__ import annotations

import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "bin"
FIXTURES = ROOT / "tests" / "fixtures"


class JoinTablesTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmpdir = Path(tempfile.mkdtemp(prefix="ttf-humann-join-"))
        self.addCleanup(shutil.rmtree, self.tmpdir, True)

    def _table(self, name: str, rows: dict[str, str]) -> Path:
        path = self.tmpdir / name
        lines = ["# Gene Family\tSAMPLE"]
        lines.extend(f"{key}\t{value}" for key, value in rows.items())
        if name.endswith(".gz"):
            path.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode()))
        else:
            path.write_text("\n".join(lines) + "\n")
        return path

    def test_joins_genefamilies_by_sample_id(self) -> None:
        a = self._table("sampleA_genefamilies.tsv.gz", {"UNMAPPED": "10", "UniRef90_X": "5"})
        b = self._table("sampleB_genefamilies.tsv.gz", {"UNMAPPED": "7", "UniRef90_Y": "3"})
        out = self.tmpdir / "joined"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "join_humann_tables.py"),
                "--out-dir",
                str(out),
                "--units",
                "cpm",
                "--genefamilies",
                str(a),
                str(b),
            ]
        )
        table = (out / "genefamilies.tsv").read_text().splitlines()
        self.assertEqual(table[0], "Gene Family\tsampleA\tsampleB")
        by_feat = {line.split("\t")[0]: line.split("\t")[1:] for line in table[1:]}
        self.assertEqual(by_feat["UNMAPPED"], ["10", "7"])
        self.assertEqual(by_feat["UniRef90_X"], ["5", "0"])
        self.assertEqual(by_feat["UniRef90_Y"], ["0", "3"])

    def test_skips_placeholder_and_joins_regroup(self) -> None:
        placeholder = self.tmpdir / "NO_TABLE"
        placeholder.write_text("")
        rxn = self._table(
            "sampleA_genefamilies_uniref90_rxn.tsv.gz",
            {"UNMAPPED": "1", "RXN-1": "8"},
        )
        out = self.tmpdir / "joined"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "join_humann_tables.py"),
                "--out-dir",
                str(out),
                "--units",
                "cpm",
                "--regroup",
                str(placeholder),
                str(rxn),
            ]
        )
        table = (out / "genefamilies_uniref90_rxn.tsv").read_text().splitlines()
        self.assertEqual(table[0], "Gene Family\tsampleA")
        self.assertIn("RXN-1\t8", table)

    def test_renorm_units_in_joined_filename(self) -> None:
        a = self._table("sampleA_genefamilies_cpm.tsv.gz", {"UNMAPPED": "1000"})
        out = self.tmpdir / "joined"
        subprocess.check_call(
            [
                sys.executable,
                str(BIN / "join_humann_tables.py"),
                "--out-dir",
                str(out),
                "--units",
                "cpm",
                "--genefamilies-renorm",
                str(a),
            ]
        )
        self.assertTrue((out / "genefamilies_cpm.tsv").exists())


class SchemaTests(unittest.TestCase):
    def test_schemas_are_valid_json_schema(self) -> None:
        try:
            from jsonschema.validators import validator_for
        except ImportError as exc:  # pragma: no cover
            self.skipTest(f"jsonschema is not installed: {exc}")

        for rel in ("nextflow_schema.json", "assets/schema_input.json"):
            path = ROOT / rel
            with path.open() as handle:
                schema = json.load(handle)
            validator_for(schema).check_schema(schema)
            self.assertIn("$schema", schema)
            self.assertEqual(schema["type"] in {"object", "array"}, True)

    def test_nextflow_schema_required_and_hidden_databases(self) -> None:
        schema = json.loads((ROOT / "nextflow_schema.json").read_text())
        defs = schema.get("$defs") or schema.get("definitions")
        self.assertIsNotNone(defs)
        props = {}
        required = []
        for group in defs.values():
            props.update(group.get("properties", {}))
            required.extend(group.get("required", []))
        self.assertEqual(set(required), {"input", "outdir"})
        for key in [
            "input",
            "outdir",
            "genome",
            "igenomes_base",
            "igenomes_ignore",
            "genomes",
            "host_bowtie2_index",
            "skip_host_removal",
            "metaphlan_db",
            "metaphlan_index",
            "humann_nucleotide_db",
            "humann_protein_db",
            "humann_utility_mapping",
            "humann_renorm_units",
            "humann_regroup",
            "taxonomic_profiles",
            "min_read_len",
        ]:
            self.assertIn(key, props)
        self.assertFalse(props["genome"].get("hidden", False))
        self.assertTrue(props["igenomes_base"].get("hidden"))
        self.assertTrue(props["igenomes_ignore"].get("hidden"))
        self.assertTrue(props["host_bowtie2_index"].get("hidden"))
        self.assertTrue(props["metaphlan_db"].get("hidden"))
        self.assertTrue(props["humann_nucleotide_db"].get("hidden"))
        self.assertTrue(props["humann_protein_db"].get("hidden"))
        self.assertTrue(props["humann_utility_mapping"].get("hidden"))
        self.assertTrue(props["taxonomic_profiles"].get("hidden"))
        self.assertEqual(props["min_read_len"]["default"], 70)
        self.assertEqual(props["humann_renorm_units"]["default"], "cpm")
        self.assertEqual(props["humann_regroup"]["default"], "uniref90_rxn")
        self.assertEqual(props["metaphlan_index"]["default"], "mpa_vJun23_CHOCOPhlAnSGB_202403")
        self.assertEqual(
            props["host_bowtie2_index"]["default"],
            "s3://codonyat/refdb/public/host/GRCh38_noalt_as",
        )
        self.assertIsNone(props["igenomes_base"]["default"])
        self.assertFalse(props["igenomes_ignore"]["default"])
        self.assertNotIn("s3://ngi-igenomes", json.dumps(props["igenomes_base"]))
        self.assertIn("locally pre-staged", props["igenomes_base"]["description"])
        self.assertIsNone(props["genome"]["default"])
        self.assertEqual(
            props["humann_nucleotide_db"]["default"],
            "s3://codonyat/refdb/public/humann/v201901_v31/chocophlan/",
        )
        self.assertEqual(
            props["humann_protein_db"]["default"],
            "s3://codonyat/refdb/public/humann/v201901b/uniref90_diamond/",
        )
        self.assertEqual(
            props["humann_utility_mapping"]["default"],
            "s3://codonyat/refdb/public/humann/v201901b/utility_mapping/",
        )
        self.assertFalse(props["skip_host_removal"]["default"])

    def test_nextflow_config_has_no_nf_schema_or_validation_block(self) -> None:
        config = (ROOT / "nextflow.config").read_text()
        self.assertIsNone(re.search(r"id\s*['\"]nf-schema", config))
        self.assertIsNone(re.search(r"id\s*['\"]nf-validation", config))
        self.assertIsNone(re.search(r"(?m)^\s*validation\s*\{", config))
        self.assertIsNone(re.search(r"(?ms)^plugins\s*\{.*?\}", config))

    def test_nextflow_config_s3_defaults_and_offline_test_profile(self) -> None:
        config = (ROOT / "nextflow.config").read_text()
        self.assertIn("s3://codonyat/refdb/public/metaphlan4/mpa_vJun23_CHOCOPhlAnSGB_202403", config)
        self.assertIn("s3://codonyat/refdb/public/host/GRCh38_noalt_as", config)
        self.assertNotIn("s3://ngi-igenomes", config)
        self.assertRegex(config, r"(?m)^\s*igenomes_base\s*=\s*null\s*$")
        self.assertIn("s3://codonyat/refdb/public/humann/v201901_v31/chocophlan/", config)
        self.assertIn("version         = '0.1.2'", config)
        self.assertNotRegex(config, r"(?m)^\s*if\s*\(")
        self.assertIn("includeConfig 'conf/igenomes.config'", config)
        self.assertIn("name            = 'ttf-humann'", config)
        test_config = (ROOT / "conf" / "test.config").read_text()
        self.assertIn("tests/fixtures/host_index", test_config)
        self.assertIn("tests/fixtures/igenomes", test_config)
        self.assertIn("tests/fixtures/metaphlan_db", test_config)
        self.assertIn("tests/fixtures/humann_nucleotide", test_config)
        self.assertNotIn("s3://codonyat", test_config)
        self.assertNotIn("s3://ngi-igenomes", test_config)
        igenomes = (ROOT / "conf" / "igenomes.config").read_text()
        for key in ("GRCh38", "GRCh37", "GRCm38", "CanFam3.1"):
            self.assertIn(f"'{key}'", igenomes)
        self.assertIn("Homo_sapiens/NCBI/GRCh38/Sequence/Bowtie2Index/", igenomes)
        self.assertIn("Canis_familiaris/Ensembl/CanFam3.1/Sequence/Bowtie2Index/", igenomes)
        self.assertIn("${params.igenomes_base}/Canis_familiaris/Ensembl/CanFam3.1/Sequence/Bowtie2Index/", igenomes)
        self.assertNotIn("'GRCm39'", igenomes)
        self.assertNotIn("s3://ngi-igenomes", igenomes)
        canfam = FIXTURES / "igenomes" / "Canis_familiaris" / "Ensembl" / "CanFam3.1" / "Sequence" / "Bowtie2Index"
        self.assertTrue((canfam / "genome.1.bt2").exists())
        self.assertTrue((canfam / "genome.rev.1.bt2").exists())
        self.assertIn("workflow.stubRun", test_config)
        self.assertIn("max_cpus               = 2", test_config)
        self.assertIn("max_memory             = '4.GB'", test_config)
        self.assertIn("max_time               = '1.h'", test_config)
        base = (ROOT / "conf" / "base.config").read_text()
        self.assertIn("HUMANN3_HUMANN", base)
        self.assertIn("cpus   = 16", base)
        self.assertIn("64.GB", base)
        self.assertIn("24.h", base)
        self.assertIn("resourceLimits", config)
        modules = (ROOT / "conf" / "modules.config").read_text()
        self.assertIn("--length_required", modules)
        self.assertIn("pattern: \"*.bowtie2.log\"", modules)
        self.assertIn("--remove-temp-output", modules)
        readme = (ROOT / "README.md").read_text()
        self.assertIn("Research use only", readme)
        self.assertIn("v201901_v31", readme)
        self.assertIn("v201901b", readme)
        self.assertIn("--taxonomic_profiles", readme)
        self.assertIn("--genome CanFam3.1", readme)
        self.assertIn("--igenomes_base /path/to/igenomes", readme)
        self.assertNotIn("s3://ngi-igenomes", readme)
        usage = (ROOT / "docs" / "usage.md").read_text()
        self.assertIn("--genome CanFam3.1", usage)
        self.assertIn("--igenomes_base /data/igenomes", usage)
        self.assertNotIn("s3://ngi-igenomes", usage)
        workflow = (ROOT / "workflows" / "humann.nf").read_text()
        self.assertIn("BOWTIE2_ALIGN", workflow)
        self.assertRegex(workflow, r"true,\s*false")
        self.assertIn("--taxonomic-profile", (ROOT / "modules" / "local" / "humann3_humann" / "main.nf").read_text())
        self.assertIn("quay.io/biocontainers/humann:3.9--py312hdfd78af_0", (ROOT / "modules" / "local" / "humann3_humann" / "main.nf").read_text())
        self.assertIn("bioconda::humann=3.9", (ROOT / "modules" / "local" / "humann3_humann" / "environment.yml").read_text())
        self.assertIn("biocontainers/metaphlan:4.1.1--pyhdfd78af_0", (ROOT / "modules" / "nf-core" / "metaphlan" / "metaphlan" / "main.nf").read_text())

    def test_fastq_fixtures_meet_fastp_minlen(self) -> None:
        r1 = gzip.open(FIXTURES / "fastq" / "sample1_R1.fastq.gz", "rt").read().splitlines()
        self.assertGreaterEqual(len(r1[1]), 70)
        quals = set("".join(r1[3::4]))
        self.assertLess(min(ord(c) for c in quals), 59)

    def test_ngi_igenomes_uri_only_in_error_text(self) -> None:
        needle = "s3://ngi-igenomes"
        main_nf = (ROOT / "main.nf").read_text()
        self.assertIn("must not start with s3://ngi-igenomes", main_nf)
        self.assertIn("Parameter --igenomes_base is required when --genome is set", main_nf)
        skip_parts = {".git", ".nextflow", "work", "__pycache__", "results_host", "results_genome"}
        skip_suffixes = {".bt2", ".bt2l", ".fastq.gz", ".pkl", ".nwk", ".dmnd"}
        hits: list[str] = []
        for path in ROOT.rglob("*"):
            if not path.is_file():
                continue
            if any(part in skip_parts for part in path.parts):
                continue
            if path.suffix in skip_suffixes or path.name.endswith(".fastq.gz"):
                continue
            try:
                text = path.read_text(encoding="utf-8")
            except (UnicodeDecodeError, OSError):
                continue
            if needle not in text:
                continue
            rel = path.relative_to(ROOT).as_posix()
            if rel == "main.nf":
                for line in text.splitlines():
                    if needle in line:
                        stripped = line.strip()
                        self.assertTrue(
                            stripped.startswith("error ") or stripped.startswith("return raw.toString"),
                            f"main.nf mentions {needle} outside error text: {stripped}",
                        )
                continue
            if rel in {".github/workflows/ci.yml", "tests/test_scripts.py"}:
                continue
            hits.append(rel)
        self.assertEqual(hits, [], f"{needle} must only appear in error text, CI fail-fast, and this test: {hits}")


if __name__ == "__main__":
    os.chdir(ROOT)
    unittest.main(verbosity=2)
