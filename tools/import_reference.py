"""Import the frozen aggregate anchors from a local HiMOHub data archive."""
import argparse
import hashlib
import os
from pathlib import Path
import tempfile
import zipfile

NAME = "Reference_mapping/ref51/centers51.npz"
TARGET = Path(__file__).resolve().parents[1] / "software" / NAME
JSON_SHA = "45ed6c842d1ebbb506bbd16e282402ac763f3f6489dd57f2f29be70d514b0ba3"
JSON_SIZE = 473639
SHA256 = "e3a96741d899ce6185b52f6141d0262dbfd294618754c76a91e4ab08adc3edb3"
SIZE = 42_577_698


def verify(body, size=SIZE, digest=SHA256):
    if len(body) != size or hashlib.sha256(body).hexdigest() != digest:
        raise ValueError("The reference size or SHA-256 digest differs from this release.")


def load(path, name, size):
    if path.is_dir():
        path = path / name
    if path.suffix.lower() == ".zip":
        with zipfile.ZipFile(path) as archive:
            matches = [row for row in archive.infolist() if row.filename == name]
            if len(matches) != 1 or matches[0].file_size != size:
                raise ValueError("Expected one matching " + name + " at the archive root.")
            with archive.open(matches[0]) as member:
                body = member.read(size + 1)
    elif path.is_file():
        with path.open("rb") as source:
            body = source.read(size + 1)
    else:
        raise ValueError("Supply a valid mapping archive or its extracted root.")
    return body


def save(body, target, size, digest):
    if target.is_symlink():
        raise ValueError("Refusing a symbolic link for the reference.")
    if target.exists():
        verify(target.read_bytes(), size, digest)
        print("Already verified " + target.name)
        return
    with tempfile.TemporaryDirectory(dir=target.parent) as folder:
        temp = Path(folder) / target.name
        temp.write_bytes(body)
        os.link(temp, target)
    print("Installed and verified " + target.name)


def install(path):
    centers = load(path, NAME, SIZE)
    info = load(path, NAME.replace("centers51.npz", "reference51.json"), JSON_SIZE)
    verify(centers)
    verify(info, JSON_SIZE, JSON_SHA)
    save(info, TARGET.parent / "reference51.json", JSON_SIZE, JSON_SHA)
    save(centers, TARGET, SIZE, SHA256)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="HiMOHub_mapping_reference.zip or its extracted root")
    args = parser.parse_args()
    try:
        install(args.archive)
    except (ValueError, OSError, zipfile.BadZipFile) as error:
        parser.error(str(error))
