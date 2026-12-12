#!/usr/bin/env python3
"""Testes da Fase 0 (unittest, só biblioteca padrão)."""
import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "pipeline"))
import collect  # noqa: E402
import validate  # noqa: E402


class TestConversao(unittest.TestCase):
    def test_ucsc_0based_para_1based(self):
        self.assertEqual(collect.ucsc_0based_to_1based(0, 10), (1, 10))
        self.assertEqual(collect.ucsc_0based_to_1based(99, 100), (100, 100))


class TestValidador(unittest.TestCase):
    def _doc(self):
        path = ROOT / "data" / "published" / "oca2_herc2.json"
        return json.loads(path.read_text(encoding="utf-8"))

    def _validate(self, doc):
        with tempfile.NamedTemporaryFile(
                "w", suffix=".json", delete=False, encoding="utf-8") as fh:
            json.dump(doc, fh)
            fh.flush()
            return validate.validate_doc(fh.name)

    def test_ficha_real_aprova(self):
        self.assertEqual(self._validate(self._doc()), [])

    def test_claim_sem_evidencia_reprova(self):
        doc = copy.deepcopy(self._doc())
        doc["claims"] = [{"text_pt": "afirmação sem fonte"}]
        self.assertTrue(any("PMID/DOI" in e for e in self._validate(doc)))

    def test_assembly_errado_reprova(self):
        doc = copy.deepcopy(self._doc())
        doc["assembly"] = "GRCh37"
        self.assertTrue(self._validate(doc))

    def test_hash_adulterado_reprova(self):
        doc = copy.deepcopy(self._doc())
        doc["sources"][0]["response_sha256"] = "0" * 64
        self.assertTrue(any("hash" in e for e in self._validate(doc)))

    def test_variante_e_gwas_presentes(self):
        for nome in ("oca2_herc2", "lct_mcm6", "or6a2_coentro", "abcc11_cerume", "gdf5_altura"):
            doc = json.loads((ROOT / "data" / "published" / f"{nome}.json").read_text())
            self.assertTrue(doc["variants"])
            for variant in doc["variants"]:
                self.assertGreaterEqual(len(variant["frequencies_by_ancestry"]), 5)
            if doc.get("gwas"):
                self.assertGreater(doc["gwas"]["association_count"], 0)
            for claim in doc["claims"]:
                for ev in claim["evidence"]:
                    self.assertTrue(ev.get("title") and ev.get("verified_at_utc"))
        lactase = json.loads((ROOT / "data" / "published" / "lct_mcm6.json").read_text())
        self.assertEqual(len(lactase["variants"]), 4)

    def test_config_sem_numeros_genomicos(self):
        config = json.loads((ROOT / "config" / "loci.json").read_text(encoding="utf-8"))
        self.assertEqual([tr["symbols"] for tr in config["traits"]],
                         [["OCA2", "HERC2"], ["LCT", "MCM6"], ["OR6A2", "OR10A2"], ["ABCC11", "LONP2"], ["GDF5", "UQCC1"], []])
        # IDs bibliográficos e de variante são permitidos; coordenadas, não.
        def chaves(obj):
            if isinstance(obj, dict):
                for k, v in obj.items():
                    yield k
                    yield from chaves(v)
            elif isinstance(obj, list):
                for v in obj:
                    yield from chaves(v)
        proibidas = {"start", "end", "position", "chromosome", "coordinate",
                     "start_1based_inclusive", "end_1based_inclusive"}
        self.assertFalse(proibidas & set(chaves(config)))


if __name__ == "__main__":
    unittest.main()
