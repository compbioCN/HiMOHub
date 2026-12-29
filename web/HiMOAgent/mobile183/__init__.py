"""Avoid action occlusion by the floating agent on compact screens."""

from pathlib import Path

ROUTES = {"/", "/analysis", "/datasets", "/gene"}


def build(out):
    public = Path(out)
    public.mkdir(exist_ok=True, parents=True)
    (public / "mobile183.css").write_bytes(Path(__file__).with_name("mobile183.css").read_bytes())


def frame(path, body):
    if path.split("?", 1)[0] not in ROUTES:
        return body
    tag = '<link rel="stylesheet" href="/v30/mobile183.css">'
    if isinstance(body, bytes):
        return body.replace(b"</head>", tag.encode() + b"</head>", 1)
    return body.replace("</head>", tag + "</head>", 1)
