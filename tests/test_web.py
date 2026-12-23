import copy
import json
import struct
import sys
import tempfile
import threading
import unittest
import urllib.error
import urllib.parse
import urllib.request
import zlib
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import agent1  # noqa: E402
from web import server as web  # noqa: E402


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
                "query_name": name,
                "iupac_name": "benzene-1,4-dithiol",
                "pubchem_cid": "111",
                "smiles": "Sc1ccc(S)cc1",
                "inchi_key": "OLD-INCHI-KEY",
                "structure_source": "pubchem",
            }
        return {
            "status": "not_found",
            "query_name": name,
            "structure_source": "unresolved",
        }

    def resolve_cid(self, cid: str) -> dict[str, object]:
        if str(cid) == "222":
            return {
                "status": "ok",
                "iupac_name": "hexane-1,6-dithiol",
                "pubchem_cid": "222",
                "smiles": "SCCCCCCS",
                "inchi_key": "NEW-INCHI-KEY",
                "structure_source": "pubchem",
            }
        return {"status": "not_found", "structure_source": "unresolved"}


class _QuietHandler(web.Handler):
    def log_message(self, _format: str, *_args: object) -> None:
        return


class WebServerTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tempdir = tempfile.TemporaryDirectory()
        self.root = Path(self.tempdir.name)
        self.outputs = self.root / "outputs"
        self.images = self.outputs / "structure_images"
        self.images.mkdir(parents=True)
        self.resolver = _FakeResolver(self.images)
        self.resolver.ensure_image("111")

        self.patchers = [
            patch.object(web, "OUTPUTS_DIR", self.outputs),
            patch.object(
                web,
                "_STRUCTURE_OVERRIDES_PATH",
                self.outputs / "structure_overrides.json",
            ),
            patch.object(
                web,
                "_LABEL_OVERRIDES_PATH",
                self.outputs / "molecule_label_overrides.json",
            ),
            patch.object(
                web,
                "_REVIEW_OVERRIDES_PATH",
                self.outputs / "candidate_review_overrides.json",
            ),
            patch.object(agent1, "WORKSPACE_ROOT", self.root),
            patch.object(web, "_structure_resolver", lambda: self.resolver),
        ]
        for patcher in self.patchers:
            patcher.start()

        self._saved_last_run = copy.deepcopy(web._LAST_RUN)
        web._LAST_RUN.clear()
        web._LAST_RUN.update(
            {
                "candidates": [
                    {
                        "candidate_id": "c1",
                        "paper_id": "p",
                        "file_name": "p.pdf",
                        "molecule_label": "BIPY",
                        "molecule_name": "4,4'-bipyridine",
                        "standard_name": "4,4'-bipyridine",
                        "configuration_or_state": "LC",
                        "condition_summary": "0.1 V in TCB",
                        "conductance_G0": "1.000000e-04",
                        "bias_voltage": "0.1 V",
                        "solvent": "TCB",
                        "molecule_row_id": "p#0",
                        "condition_id": "cond-c1",
                        "structure_row_id": "p#S-bipy",
                        "page": "2",
                        "confidence": "0.9",
                        "needs_review": "1",
                    }
                ],
                "molecules": [
                    {
                        "row_id": "p#0",
                        "paper_id": "p",
                        "file_name": "p.pdf",
                        "molecule_label": "BIPY",
                        "molecule_name": "4,4'-bipyridine",
                        "standard_name": "4,4'-bipyridine",
                        "configuration_or_state": "LC",
                        "condition_summary": "0.1 V in TCB",
                        "candidate_ids": "c1",
                        "condition_ids": "cond-c1",
                        "structure_row_id": "p#S-bipy",
                        "conductance_G0": "1.000000e-04",
                        "bias_voltage": "0.1 V",
                        "solvent": "TCB",
                        "needs_review": "1",
                    }
                ],
                "conditions": [
                    {
                        "condition_id": "cond-c1",
                        "candidate_id": "c1",
                        "molecule_row_id": "p#0",
                        "structure_row_id": "p#S-bipy",
                        "paper_id": "p",
                        "file_name": "p.pdf",
                        "molecule_label": "BIPY",
                        "standard_name": "4,4'-bipyridine",
                        "conductance_G0": "1.000000e-04",
                        "bias_voltage": "0.1 V",
                        "solvent": "TCB",
                        "condition_summary": "0.1 V in TCB",
                    }
                ],
                "structures": [
                    {
                        "row_id": "p#S-bipy",
                        "paper_id": "p",
                        "file_name": "p.pdf",
                        "molecule_label": "BIPY",
                        "molecule_name": "4,4'-bipyridine",
                        "standard_name": "4,4'-bipyridine",
                        "configuration_or_state": "LC",
                        "condition_summary": "0.1 V in TCB",
                        "pubchem_cid": "111",
                        "smiles": "Sc1ccc(S)cc1",
                        "inchi_key": "OLD-INCHI-KEY",
                        "structure_source": "pubchem",
                        "structure_image": "outputs/structure_images/pubchem_111.png",
                        "molecule_row_ids": "p#0",
                        "condition_ids": "cond-c1",
                        "candidate_ids": "c1",
                    }
                ],
                "relevance": [
                    {
                        "paper_id": "p",
                        "file_name": "p.pdf",
                        "relevance": "related",
                    }
                ],
                "coverage": [
                    {
                        "paper_id": "p",
                        "file_name": "p.pdf",
                        "pages": "3",
                        "candidate_rows": "1",
                        "status": "ok",
                        "notes": "n",
                    }
                ],
                "finished_at": 1.0,
            }
        )
        web.write_all_outputs(
            web._LAST_RUN["candidates"],
            web._LAST_RUN["molecules"],
            web._LAST_RUN["relevance"],
            web._LAST_RUN["coverage"],
            web._LAST_RUN["conditions"],
            web._LAST_RUN["structures"],
        )

        self.server = web.ThreadingHTTPServer(("127.0.0.1", 0), _QuietHandler)
        self.thread = threading.Thread(
            target=self.server.serve_forever,
            daemon=True,
        )
        self.thread.start()
        self.base_url = f"http://127.0.0.1:{self.server.server_port}"

    def tearDown(self) -> None:
        self.server.shutdown()
        self.server.server_close()
        self.thread.join(timeout=5)
        web._LAST_RUN.clear()
        web._LAST_RUN.update(self._saved_last_run)
        for patcher in reversed(self.patchers):
            patcher.stop()
        self.tempdir.cleanup()

    def request(
        self,
        path: str,
        *,
        method: str = "GET",
        payload: dict[str, object] | None = None,
    ) -> tuple[int, dict[str, str], bytes]:
        body = None
        headers: dict[str, str] = {}
        if payload is not None:
            body = json.dumps(payload).encode("utf-8")
            headers["Content-Type"] = "application/json"
        req = urllib.request.Request(
            f"{self.base_url}{path}",
            data=body,
            headers=headers,
            method=method,
        )
        try:
            with urllib.request.urlopen(req, timeout=5) as response:
                return (
                    response.status,
                    {key.lower(): value for key, value in response.headers.items()},
                    response.read(),
                )
        except urllib.error.HTTPError as exc:
            return (
                exc.code,
                {key.lower(): value for key, value in exc.headers.items()},
                exc.read(),
            )

    def test_candidates_api_returns_all_six_linked_tables(self) -> None:
        status, _headers, body = self.request("/api/candidates")
        self.assertEqual(status, 200)
        payload = json.loads(body)

        self.assertEqual(
            set(payload),
            {
                "candidates",
                "molecules",
                "conditions",
                "structures",
                "coverage",
                "relevance",
                "finished_at",
            },
        )
        self.assertEqual(len(payload["conditions"]), 1)
        condition = payload["conditions"][0]
        self.assertEqual(condition["condition_id"], "cond-c1")
        self.assertEqual(condition["candidate_id"], "c1")
        self.assertEqual(condition["molecule_row_id"], "p#0")
        self.assertEqual(condition["structure_row_id"], "p#S-bipy")
        self.assertEqual(
            payload["structures"][0]["row_id"],
            condition["structure_row_id"],
        )

    def test_condition_and_structure_downloads_match_saved_csv(self) -> None:
        expected = {
            "conditions": "value_conditions.csv",
            "structures": "molecule_structures.csv",
        }
        for which, filename in expected.items():
            with self.subTest(which=which):
                status, headers, body = self.request(
                    f"/api/download?which={which}"
                )
                self.assertEqual(status, 200)
                self.assertEqual(
                    headers["content-disposition"],
                    f'attachment; filename="{filename}"',
                )
                self.assertEqual(body, (self.outputs / filename).read_bytes())

    def test_structure_image_endpoint_accepts_only_numeric_cids(self) -> None:
        status, headers, body = self.request(
            "/api/structure-image?cid=111"
        )
        self.assertEqual(status, 200)
        self.assertEqual(headers["content-type"], "image/png")
        self.assertEqual(body, _valid_png_bytes())

        for bad_cid in ("not-a-cid", "../111", "111/../111"):
            with self.subTest(cid=bad_cid):
                query = urllib.parse.urlencode({"cid": bad_cid})
                status, _headers, _body = self.request(
                    f"/api/structure-image?{query}"
                )
                self.assertEqual(status, 404)

    def test_molecule_label_update_resolves_new_identity_across_tables(
        self,
    ) -> None:
        status, _headers, body = self.request(
            "/api/molecule-label",
            method="POST",
            payload={"row_id": "p#0", "label": "1,6-hexanedithiol"},
        )
        self.assertEqual(status, 200)
        payload = json.loads(body)
        self.assertTrue(payload["ok"])

        for table in ("molecules", "candidates", "conditions", "structures"):
            rows = payload[table]
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["molecule_label"], "1,6-hexanedithiol")
            self.assertEqual(row["pubchem_cid"], "222")
            self.assertEqual(row["smiles"], "SCCCCCCS")
            self.assertEqual(row["inchi_key"], "NEW-INCHI-KEY")
            self.assertEqual(row["structure_source"], "pubchem")
            self.assertEqual(
                row["structure_image"],
                "outputs/structure_images/pubchem_222.png",
            )
            serialized = json.dumps(row)
            self.assertNotIn("111", serialized)
            self.assertNotIn("OLD-INCHI-KEY", serialized)

        overrides = json.loads(
            (self.outputs / "structure_overrides.json").read_text(
                encoding="utf-8"
            )
        )
        self.assertEqual(
            overrides,
            {"p#S-bipy": {"molecule_label": "1,6-hexanedithiol"}},
        )
        for filename in (
            "conductance_candidates.csv",
            "molecule_conductance.csv",
            "value_conditions.csv",
            "molecule_structures.csv",
        ):
            text = (self.outputs / filename).read_text(encoding="utf-8-sig")
            self.assertIn("222", text)
            self.assertNotIn("111", text)
            self.assertNotIn("OLD-INCHI-KEY", text)

        status, _headers, refreshed_body = self.request("/api/candidates")
        self.assertEqual(status, 200)
        refreshed = json.loads(refreshed_body)
        self.assertEqual(
            refreshed["conditions"][0]["structure_row_id"],
            "p#S-bipy",
        )
        self.assertEqual(
            refreshed["conditions"][0]["pubchem_cid"],
            "222",
        )


if __name__ == "__main__":
    unittest.main()
