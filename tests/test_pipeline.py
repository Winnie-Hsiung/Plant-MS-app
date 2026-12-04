"""Automated unit and local-API tests for plant-ms-app."""

from __future__ import annotations

import base64
import io
import json
import struct
import sys
import tempfile
import unittest
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parent.parent
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

import app as web_app
from plant_ms import pipeline


def _encode_f32(values):
    raw = struct.pack(f"<{len(values)}f", *values)
    return base64.b64encode(raw).decode("ascii")


def _write_minimal_mzml(path: Path) -> None:
    """Create a valid minimal mzML with 1 Waters LockMass scan + 1 Quercetin MS2 scan."""
    q_mzs = [137.024, 153.018, 229.050, 257.045, 303.050]
    q_ints = [400.0, 900.0, 600.0, 500.0, 1000.0]
    lm_mzs = [120.081, 278.114, 397.187, 556.277]
    lm_ints = [500.0, 600.0, 700.0, 1000.0]

    xml_text = f"""<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="test_run">
    <spectrumList count="2">
      <spectrum index="0" id="function=3 scan=1" defaultArrayLength="{len(lm_mzs)}">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan" value=""/>
        <scanList count="1">
          <scan>
            <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="1.5" unitAccession="UO:0000031" unitName="minute"/>
          </scan>
        </scanList>
        <precursorList count="1">
          <precursor>
            <selectedIonList count="1">
              <selectedIon>
                <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="556.2775"/>
                <cvParam cvRef="MS" accession="MS:1000042" name="peak intensity" value="1000000"/>
              </selectedIon>
            </selectedIonList>
          </precursor>
        </precursorList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/>
            <binary>{_encode_f32(lm_mzs)}</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/>
            <binary>{_encode_f32(lm_ints)}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum index="1" id="controllerType=0 controllerNumber=1 scan=2" defaultArrayLength="{len(q_mzs)}">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan" value=""/>
        <scanList count="1">
          <scan>
            <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="5.2" unitAccession="UO:0000031" unitName="minute"/>
          </scan>
        </scanList>
        <precursorList count="1">
          <precursor>
            <selectedIonList count="1">
              <selectedIon>
                <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="303.0501"/>
                <cvParam cvRef="MS" accession="MS:1000042" name="peak intensity" value="5000000"/>
              </selectedIon>
            </selectedIonList>
          </precursor>
        </precursorList>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/>
            <binary>{_encode_f32(q_mzs)}</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/>
            <binary>{_encode_f32(q_ints)}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>
"""
    path.write_text(xml_text, encoding="utf-8")


class TestPlantMSPipeline(unittest.TestCase):
    def test_waters_and_thermo_discovery(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            raw_dir = root / "raw"
            waters = raw_dir / "sample_waters.raw"
            waters.mkdir(parents=True)
            (waters / "_FUNC001.DAT").write_bytes(b"waters")

            thermo = raw_dir / "sample_thermo.raw"
            thermo.write_bytes(b"\x01\xa1F\x00i\x00n\x00n\x00i\x00g\x00a\x00n\x00\x00")

            mzml = raw_dir / "sample_mzml.mzML"
            _write_minimal_mzml(mzml)

            recs = pipeline.discover_inputs([raw_dir], root / "mzml", recursive=True)
            by_id = {r.sample_id: r.vendor for r in recs}
            self.assertEqual(by_id["sample_waters"], "waters_dir")
            self.assertEqual(by_id["sample_thermo"], "thermo_file")
            self.assertEqual(by_id["sample_mzml"], "mzml_only")

    def test_end_to_end_lockmass_and_msp_mgf_matching(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            (root / "data" / "raw").mkdir(parents=True)
            (root / "data" / "blanks").mkdir(parents=True)
            (root / "data" / "mzml").mkdir(parents=True)
            (root / "libraries").mkdir(parents=True)
            (root / "results").mkdir(parents=True)

            _write_minimal_mzml(root / "data" / "raw" / "plant_test.mzML")
            (root / "libraries" / "MassBank_sample.msp").write_text(
                """Name: Quercetin
DB#: MSBNK-TEST-0001
PrecursorMZ: 303.0499
Precursor_type: [M+H]+
Ion_mode: POSITIVE
Formula: C15H10O7
Num Peaks: 5
137.024 400
153.018 900
229.050 600
257.045 500
303.050 1000
""",
                encoding="utf-8",
            )

            cfg = pipeline.load_config(None)
            res = pipeline.execute_pipeline(cfg, root, skip_convert=True)
            self.assertEqual(res.summary["samples_processed"], 1)
            self.assertEqual(res.summary["lockmass_stripped"], 1)
            self.assertEqual(res.summary["features_total"], 1)
            self.assertEqual(res.summary["identified_features"], 1)
            self.assertEqual(res.hits[0].compound_name, "Quercetin")
            self.assertGreater(res.hits[0].cosine_score, 0.99)
            self.assertTrue(Path(res.output_files["identifications"]).is_file())
            self.assertTrue(Path(res.output_files["unknowns"]).is_file())
            self.assertTrue(Path(res.output_files["report"]).is_file())
            self.assertIn("Quercetin", Path(res.output_files["report"]).read_text(encoding="utf-8"))

    def test_report_classifier_handles_unseen_names(self):
        from plant_ms import report

        cname, origin, cclass = report.classify_compound("CYTIDINE - 50.0 eV M+H")
        self.assertEqual(cname, "Cytidine")
        self.assertEqual(origin, "Plant Primary Metabolite")
        self.assertEqual(cclass, "Carbohydrates & Nucleobases")

        cname2, origin2, cclass2 = report.classify_compound("Novel Unknown Natural Product X 2M-H")
        self.assertEqual(cname2, "Novel Unknown Natural Product X")
        self.assertIn(origin2, ("Plant Secondary Metabolite", "Ambiguous / Artifact"))
        self.assertTrue(bool(cclass2))

    def test_local_http_handler_endpoints(self):
        class FakeSocket:
            def __init__(self, raw_request: bytes):
                self._r = io.BytesIO(raw_request)
                self._w = io.BytesIO()

            def makefile(self, mode, *args, **kwargs):
                return self._r if "r" in mode else self._w

            def sendall(self, data: bytes):
                self._w.write(data)

            def get_response(self) -> bytes:
                return self._w.getvalue()

        def dispatch(raw_req: bytes):
            sock = FakeSocket(raw_req)
            web_app.LocalAppHandler(sock, ("127.0.0.1", 0), None)
            raw_resp = sock.get_response()
            header_bytes, body = raw_resp.split(b"\r\n\r\n", 1)
            status_line = header_bytes.splitlines()[0].decode("ascii")
            return status_line, body

        status_line, body = dispatch(b"GET /api/status HTTP/1.1\r\nHost: 127.0.0.1\r\n\r\n")
        self.assertIn("200", status_line)
        data = json.loads(body.decode("utf-8"))
        self.assertIn("environment", data)
        self.assertEqual(data["status"], "idle")

        status_line, body = dispatch(b"GET / HTTP/1.1\r\nHost: 127.0.0.1\r\n\r\n")
        self.assertIn("200", status_line)
        self.assertIn(b"Plant MS/MS Metabolomics App", body)

        payload = json.dumps({"raw_dir": "data/raw", "library_path": "libraries"}).encode("utf-8")
        req = (
            f"POST /api/scan HTTP/1.1\r\nHost: 127.0.0.1\r\n"
            f"Content-Type: application/json\r\nContent-Length: {len(payload)}\r\n\r\n"
        ).encode("ascii") + payload
        status_line, body = dispatch(req)
        self.assertIn("200", status_line)
        scan_data = json.loads(body.decode("utf-8"))
        self.assertIn("samples_total", scan_data)
        self.assertIn("libraries", scan_data)


if __name__ == "__main__":
    unittest.main()
