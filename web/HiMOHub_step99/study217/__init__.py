"""Serve a pre-verified static public study/model count archive."""

from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "HiMOHub_study_model_counts.zip"
ROUTE = "/api/browse30/study-model-counts.zip"


def download(handler):
    size = ARCHIVE.stat().st_size
    handler.send_response(200)
    handler.attach(ARCHIVE.name, "application/zip")
    handler.send_header("Content-Length", str(size))
    handler.end_headers()
    if handler.command != "HEAD":
        handler.wfile.write(ARCHIVE.read_bytes())


def server_patch(src, once):
    # Reuse the existing same-site and request-length checks for GET and HEAD.
    src = once(src, "def tsv(rows):", "import study217\ndef tsv(rows):")
    src = once(
        src,
        " def do_HEAD(self):\n",
        " def do_HEAD(self):\n  if self.path==study217.ROUTE:return self.do_GET()\n",
    )
    return once(
        src,
        "   if p=='/api/browse30/catalog':return self.js(public_cat)",
        "   if p==study217.ROUTE:\n    if self.path!=study217.ROUTE:return self.send(400,'No parameters allowed')\n    return study217.download(self)\n   if p=='/api/browse30/catalog':return self.js(public_cat)",
    )


def main(src):
    marker = "a30('/v30/HiMOHub30_projects.tsv','Study counts')"
    if src.count(marker) != 1:
        raise ValueError("Downloads navigation changed")
    return src.replace(marker, marker + f"+a30('{ROUTE}','Study & model counts (ZIP)')")


def build(out, source=None):
    source = Path(source) if source else HERE.parents[1] / "HiMOHub_step208/public/main.js"
    content = main(source.read_text())
    subprocess.run(["node", "--check", "-"], input=content, text=True, check=True)
    (Path(out) / "main.js").write_text(content)
