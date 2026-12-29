"""Run the frontend checks offline, without opening a server socket."""

import csv
import io
import json
import shutil
import subprocess
import unittest
import zipfile
from pathlib import Path
from unittest.mock import Mock

if __package__:
    from . import preview
else:
    import preview

HERE = Path(__file__).resolve().parent


class PreviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files = preview.resources()

    def request(self, method, route):
        """Pass a local HTTP request to the same handler used by preview.py."""
        conn = Mock()
        conn.makefile.return_value = io.BytesIO(
            f"{method} {route} HTTP/1.0\r\nHost: localhost\r\n\r\n".encode()
        )
        with unittest.mock.patch.object(preview.Preview, "log_message"):
            preview.Preview(conn, ("127.0.0.1", 1), Mock(files=self.files))
        return b"".join(call.args[0] for call in conn.sendall.call_args_list)

    def test_routes(self):
        for key in (
            "/workspace",
            "/v30/workcalc47.js",
            "/v30/plot-frame61.js",
            "/v30/significance63.js",
        ):
            response = self.request("GET", key)
            self.assertIn(b"200 OK", response)
            self.assertIn(b"connect-src 'none'", response)
        for key in ("/preview.py", "/api/agent29", "/../frontend.tsv", "/mapping"):
            self.assertIn(b"404", self.request("GET", key))
        self.assertIn(b"501", self.request("POST", "/workspace"))

    def test_demo(self):
        data = json.loads(self.files["/v30/demo50-protein.js"].split(b"=", 1)[1])
        with zipfile.ZipFile(
            io.BytesIO(self.files["/workspace/examples/protein.zip"])
        ) as archive:
            self.assertEqual(archive.read("protein.tsv").decode(), data["matrix"])
            self.assertEqual(archive.read("protein-groups.tsv").decode(), data["meta"])
        self.assertEqual(len(data["matrix"].splitlines()), 13)
        self.assertEqual(len(data["meta"].splitlines()), 9)

    def test_manifest(self):
        with (HERE / "frontend.tsv").open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(rows), len({row["route"] for row in rows}))
        for row in rows:
            if row["kind"] != "workspace-data":
                self.assertTrue((HERE / row["path"]).is_file(), row["path"])

    @unittest.skipUnless(shutil.which("node"), "Node.js is optional")
    def test_worker(self):
        run = subprocess.run(
            ["node", "demo/check_worker.cjs"],
            cwd=HERE,
            capture_output=True,
            text=True,
            timeout=30,
        )
        self.assertEqual(run.returncode, 0, run.stdout + run.stderr)


if __name__ == "__main__":
    unittest.main()
