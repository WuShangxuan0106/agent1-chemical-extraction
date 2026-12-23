import json
import struct
import sys
import tempfile
import unittest
import zlib
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import structures  # noqa: E402


def _png_chunk(kind: bytes, data: bytes) -> bytes:
    return (
        struct.pack(">I", len(data))
        + kind
        + data
        + struct.pack(">I", zlib.crc32(kind + data) & 0xFFFFFFFF)
    )


def _valid_png_bytes() -> bytes:
    ihdr = struct.pack(">IIBBBBB", 1, 1, 8, 2, 0, 0, 0)
    return (
        b"\x89PNG\r\n\x1a\n"
        + _png_chunk(b"IHDR", ihdr)
        + _png_chunk(b"IDAT", zlib.compress(b"\x00\x00\x00\x00"))
        + _png_chunk(b"IEND", b"")
    )


class _FakeResolver:
    """Small deterministic PubChem stand-in that never calls the network."""

    def __init__(self, image_dir: Path) -> None:
        self.image_dir = image_dir

    def image_path(self, cid: str) -> Path:
        return self.image_dir / f"pubchem_{cid}.png"

    def ensure_image(self, cid: str) -> Path | None:
        if not str(cid).isdigit():
            return None
        path = self.image_path(str(cid))
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(_valid_png_bytes())
        return path

    def resolve(self, name: str) -> dict[str, object]:
        key = str(name or "").casefold()
        if "hexanedithiol" in key:
            return {
                "status": "ok",
                "resolved": True,
                "query_name": name,
                "iupac_name": "hexane-1,6-dithiol",
                "pubchem_cid": "222",
                "smiles": "SCCCCCCS",
                "inchi_key": "NEW-INCHI-KEY",
                "structure_source": "pubchem",
            }
        if "benzenedithiol" in key:
            return {
                "status": "ok",
                "resolved": True,
                "query_name": name,
                "iupac_name": "benzene-1,4-dithiol",
                "pubchem_cid": "111",
                "smiles": "Sc1ccc(S)cc1",
                "inchi_key": "OLD-INCHI-KEY",
                "structure_source": "pubchem",
            }
        return {
            "status": "not_found",
            "resolved": False,
            "query_name": name,
            "structure_source": "unresolved",
        }


class StructureNameExtractionTests(unittest.TestCase):
    def test_figure_caption_enumerates_diaminoacenes(self):
        pages = [
            "Figure 1. Representative conductance histograms for "
            "1,4-diaminobenzene (1), 2,6-diaminonaphthalene (2) and "
            "2,6-diaminoanthracene (3)."
        ]
        mapping = structures.extract_name_map(pages)
        self.assertEqual(
            mapping,
            {
                "1": "1,4-diaminobenzene",
                "2": "2,6-diaminonaphthalene",
                "3": "2,6-diaminoanthracene",
            },
        )

    def test_reference_number_is_not_a_molecule_label(self):
        pages = [
            "Anthracene has lower aromatic stabilization per ring than "
            "naphthalene or benzene. (14) Mayor, M.; Weber, H. B.; Angew. "
            "Chem. Int. Ed. 2003, 42, 5834."
        ]
        self.assertNotIn("14", structures.extract_name_map(pages))

    def test_counterion_parentheses_do_not_cut_name(self):
        pages = [
            "The compound 1,1'-dimethyl-4,4'-bipyridinium bis(hexafluorophosphate) "
            "(PF6) (BIPY-Me2+) was measured."
        ]
        mapping = structures.extract_name_map(pages)
        self.assertIn("bipy-me2+", mapping)
        self.assertIn("bipyridinium", mapping["bipy-me2+"])

    def test_knows_bdt_alias(self):
        self.assertEqual(structures.known_standard_name("BDT"), "1,4-benzenedithiol")

    def test_knows_bipyridinium_hexafluorophosphate_salt(self):
        self.assertEqual(
            structures.known_standard_name("BIPY-Me\u20222PF6"),
            "1,1'-dimethyl-4,4'-bipyridinium bis(hexafluorophosphate)",
        )
        self.assertEqual(
            structures.display_label("BIPY-Me\u20222PF6"),
            "BIPY-Me\u20222PF6",
        )
        self.assertEqual(
            structures._parent_name_candidates(
                "1,1'-dimethyl-4,4'-bipyridinium bis(hexafluorophosphate)"
            ),
            ["1,1'-dimethyl-4,4'-bipyridinium"],
        )

    def test_radical_monocation_rejects_dicationic_pubchem_structure(self):
        dication_record = {
            "status": "ok",
            "resolved": True,
            "query_name": "1,1'-dimethyl-4,4'-bipyridin-1-ium",
            "pubchem_title": "Paraquat",
            "molecular_formula": "C12H14N2+2",
            "smiles": "C[n+]1ccc(cc1)c2cc[n+](cc2)C",
            "pubchem_cid": "15939",
            "structure_source": "pubchem",
        }
        self.assertTrue(
            structures._is_radical_monocation_query(
                "1,1'-dimethyl-4,4'-bipyridin-1-ium"
            )
        )
        self.assertFalse(
            structures._valid_pubchem_record(
                dication_record,
                "1,1'-dimethyl-4,4'-bipyridin-1-ium",
            )
        )

    def test_keeps_real_labels_and_rejects_counterions_and_methods(self):
        for label in ("S-T1-S", "C6DT", "BIPY", "staffane", "2,4-TP-SAc"):
            with self.subTest(label=label):
                self.assertTrue(structures._is_label_key(label))
                self.assertTrue(structures._is_label_boundary(label))
        for label in ("PF6", "DFT", "SI", "NMR", "DQI", "PEIA"):
            with self.subTest(label=label):
                self.assertFalse(structures._is_label_key(label))
                self.assertFalse(structures._is_label_boundary(label))

    def test_technical_abbreviations_are_not_extracted_as_molecules(self):
        pages = [
            "Destructive quantum interference (DQI) suppresses transport. "
            "Photoexcitation-induced aggregation (PEIA) changes the spectrum."
        ]
        mentions = structures.extract_label_mentions(pages)
        labels = {item["label"].casefold() for item in mentions}
        self.assertNotIn("dqi", labels)
        self.assertNotIn("peia", labels)

    def test_extracts_explicit_full_names_for_shorthand_labels(self):
        pages = [
            "1,4-benzenedithiol (S-T1-S) and "
            "2,4-bis(acetylsulfanyl)terphenyl (2,4-TP-SAc) were measured."
        ]
        mapping = structures.extract_name_map(pages)
        self.assertEqual(mapping.get("s-t1-s"), "1,4-benzenedithiol")
        self.assertEqual(
            mapping.get("2,4-tp-sac"),
            "2,4-bis(acetylsulfanyl)terphenyl",
        )

    def test_si_enriches_known_label_without_adding_si_only_label(self):
        molecules = [
            SimpleNamespace(
                paper_id="p",
                file_name="p.pdf",
                row_id="p#0",
                molecule_label="S-T1-S",
                candidate_ids="c1",
                condition_ids="cond-c1",
            )
        ]
        si_pages = [
            "Supporting Information\n"
            "1,4-benzenedithiol (S-T1-S), and "
            "1,6-hexanedithiol (S-T2-S)."
        ]
        rows = structures.resolve_structure_rows(
            molecules,
            pages_by_paper={"p": ["The molecule S-T1-S was measured."]},
            si_pages_by_paper={"p": si_pages},
        )
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["molecule_label"], "S-T1-S")
        self.assertEqual(rows[0]["standard_name"], "1,4-benzenedithiol")
        self.assertEqual(rows[0]["structure_source"], "si_name")


class StructureDigitizationTests(unittest.TestCase):
    def test_resolver_returns_identifiers_and_valid_image(self):
        payload = {
            "PropertyTable": {
                "Properties": [
                    {
                        "CID": 123,
                        "Title": "Benzene",
                        "IUPACName": "benzene",
                        "IsomericSMILES": "c1ccccc1",
                        "InChIKey": "UHOVQNZJYSORNB-UHFFFAOYSA-N",
                    }
                ]
            }
        }
        with tempfile.TemporaryDirectory() as tmp:
            resolver = structures.PubChemResolver(
                Path(tmp) / "cache.json",
                Path(tmp) / "images",
                json_fetcher=lambda url: payload,
                bytes_fetcher=lambda url: _valid_png_bytes(),
            )
            record = resolver.resolve("benzene")
            self.assertEqual(record["status"], "ok")
            self.assertEqual(record["pubchem_cid"], "123")
            self.assertEqual(record["smiles"], "c1ccccc1")
            self.assertEqual(record["inchi_key"], "UHOVQNZJYSORNB-UHFFFAOYSA-N")
            image = resolver.ensure_image("123")
            self.assertIsNotNone(image)
            self.assertTrue(structures.is_valid_png(image))

    def test_resolve_structure_rows_digitizes_known_name(self):
        molecules = [
            SimpleNamespace(
                paper_id="p",
                file_name="p.pdf",
                row_id="p#0",
                molecule_label="S-T1-S",
                candidate_ids="c1",
                condition_ids="cond-c1",
            )
        ]
        with tempfile.TemporaryDirectory() as tmp:
            resolver = _FakeResolver(Path(tmp) / "images")
            rows = structures.resolve_structure_rows(
                molecules,
                name_maps={"p": {"s-t1-s": "1,4-benzenedithiol"}},
                resolver=resolver,
                download_images=True,
            )
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["pubchem_cid"], "111")
            self.assertEqual(row["smiles"], "Sc1ccc(S)cc1")
            self.assertEqual(row["inchi_key"], "OLD-INCHI-KEY")
            self.assertEqual(row["structure_source"], "pubchem")
            self.assertEqual(
                row["structure_image"],
                "outputs/structure_images/pubchem_111.png",
            )
            self.assertTrue(
                structures.is_valid_png(resolver.image_path("111"))
            )

    def test_rename_clears_old_identifiers_and_resolves_new_identity(self):
        row = {name: "" for name in structures.STRUCTURE_FIELDS}
        row.update(
            {
                "row_id": "p#S-old",
                "paper_id": "p",
                "molecule_label": "S-T1-S",
                "molecule_name": "1,4-benzenedithiol",
                "standard_name": "1,4-benzenedithiol",
                "pubchem_cid": "111",
                "smiles": "Sc1ccc(S)cc1",
                "inchi_key": "OLD-INCHI-KEY",
                "structure_source": "pubchem",
                "structure_image": "outputs/structure_images/pubchem_111.png",
                "molecule_row_ids": "p#0",
            }
        )
        with tempfile.TemporaryDirectory() as tmp:
            overrides_path = Path(tmp) / "structure_overrides.json"
            overrides_path.write_text(
                json.dumps(
                    {
                        "p#S-old": {
                            "molecule_label": "1,6-hexanedithiol",
                        }
                    }
                ),
                encoding="utf-8",
            )
            resolver = _FakeResolver(Path(tmp) / "images")
            updated = structures.apply_structure_overrides(
                [row],
                overrides_path,
                resolver=resolver,
                download_images=True,
            )[0]
        self.assertEqual(updated["molecule_label"], "1,6-hexanedithiol")
        self.assertEqual(updated["pubchem_cid"], "222")
        self.assertEqual(updated["smiles"], "SCCCCCCS")
        self.assertEqual(updated["inchi_key"], "NEW-INCHI-KEY")
        self.assertEqual(
            updated["structure_image"],
            "outputs/structure_images/pubchem_222.png",
        )
        self.assertNotIn("111", json.dumps(updated))
        self.assertNotIn("OLD-INCHI-KEY", json.dumps(updated))

    def test_unresolved_rename_has_no_stale_structure_fields(self):
        row = {name: "" for name in structures.STRUCTURE_FIELDS}
        row.update(
            {
                "row_id": "p#S-old",
                "paper_id": "p",
                "molecule_label": "Old",
                "pubchem_cid": "111",
                "smiles": "OLD",
                "inchi_key": "OLD-KEY",
                "structure_source": "pubchem",
                "structure_image": "outputs/structure_images/pubchem_111.png",
            }
        )
        with tempfile.TemporaryDirectory() as tmp:
            overrides_path = Path(tmp) / "structure_overrides.json"
            overrides_path.write_text(
                json.dumps({"p#S-old": {"molecule_label": "Unobtainium"}}),
                encoding="utf-8",
            )
            updated = structures.apply_structure_overrides(
                [row],
                overrides_path,
                resolver=_FakeResolver(Path(tmp) / "images"),
            )[0]
        self.assertEqual(updated["structure_source"], "unresolved")
        self.assertEqual(updated["pubchem_cid"], "")
        self.assertEqual(updated["smiles"], "")
        self.assertEqual(updated["inchi_key"], "")
        self.assertEqual(updated["structure_image"], "")

    def test_legacy_label_override_uses_molecule_row_id(self):
        row = {name: "" for name in structures.STRUCTURE_FIELDS}
        row.update(
            {
                "row_id": "p#S-old",
                "paper_id": "p",
                "molecule_label": "S-T1-S",
                "molecule_name": "1,4-benzenedithiol",
                "standard_name": "1,4-benzenedithiol",
                "pubchem_cid": "111",
                "smiles": "Sc1ccc(S)cc1",
                "inchi_key": "OLD-INCHI-KEY",
                "structure_source": "pubchem",
                "molecule_row_ids": "p#0",
            }
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "structure_overrides.json").write_text("{}", encoding="utf-8")
            (root / "molecule_label_overrides.json").write_text(
                json.dumps({"p#0": "1,6-hexanedithiol"}),
                encoding="utf-8",
            )
            updated = structures.apply_structure_overrides(
                [row],
                root / "structure_overrides.json",
                resolver=_FakeResolver(root / "images"),
            )[0]
        self.assertEqual(updated["pubchem_cid"], "222")
        self.assertEqual(updated["inchi_key"], "NEW-INCHI-KEY")
        self.assertNotIn("OLD-INCHI-KEY", json.dumps(updated))


class PngValidationTests(unittest.TestCase):
    def test_rejects_truncated_and_bad_crc_png(self):
        valid = _valid_png_bytes()
        self.assertTrue(structures._is_valid_png_bytes(valid))
        self.assertFalse(structures._is_valid_png_bytes(valid[:-4]))
        corrupted = bytearray(valid)
        corrupted[29] ^= 0x01
        self.assertFalse(structures._is_valid_png_bytes(bytes(corrupted)))

    def test_ensure_image_rejects_bad_download_and_replaces_corrupt_cache(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            image_dir = root / "images"
            responses = iter([b"not a png", _valid_png_bytes()])
            resolver = structures.PubChemResolver(
                root / "cache.json",
                image_dir,
                json_fetcher=lambda url: {},
                bytes_fetcher=lambda url: next(responses),
            )
            self.assertIsNone(resolver.ensure_image("not-a-cid"))
            self.assertIsNone(resolver.ensure_image("123"))
            self.assertFalse(resolver.image_path("123").exists())

            image_dir.mkdir(parents=True, exist_ok=True)
            resolver.image_path("123").write_bytes(b"truncated")
            replaced = resolver.ensure_image("123")
            self.assertIsNotNone(replaced)
            self.assertTrue(structures.is_valid_png(replaced))


if __name__ == "__main__":
    unittest.main()
