"""S264 manifest naming, encoding and bounded stream. No files on disk."""

from contextlib import ExitStack, closing
from export264.archive264 import Stream, ZipFile, ZIP_DEFLATED, BOM, field, PART_SIZE
import json


def stream(info, rows):
    buf = Stream()
    count = 0
    parts = []
    header = BOM + ("\t".join(info["columns"]) + "\n").encode("utf-8")
    with closing(rows), ZipFile(buf, "w", compression=ZIP_DEFLATED, compresslevel=2) as archive:
        with ExitStack() as active:

            def start():
                active.close()
                name = "results-%03d.tsv" % (len(parts) + 1)
                parts.append({"file": name, "rows": 0})
                member = active.enter_context(archive.open(name, "w"))
                member.write(header)
                return member

            member = start()
            yield buf.take()
            packet = bytearray()
            for count, row in enumerate(rows, 1):
                if parts[-1]["rows"] == PART_SIZE:
                    if packet:
                        member.write(packet)
                        packet.clear()
                    member = start()
                packet.extend(("\t".join(field(v) for v in row) + "\n").encode("utf-8"))
                parts[-1]["rows"] += 1
                if len(packet) > 131072:
                    member.write(packet)
                    packet.clear()
                    if buf.buf:
                        yield buf.take()
            if packet:
                member.write(packet)
        if count != info["matched_rows"]:
            raise ValueError("Result count changed.")
        report = {**info, "result_parts": parts}
        archive.writestr(
            "manifest.json",
            json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False).encode("utf-8"),
        )
        archive.writestr(
            "manifest.tsv",
            BOM
            + b"field\tvalue\n"
            + "".join(k + "\t" + field(v) + "\n" for k, v in report.items()).encode("utf-8"),
        )
    yield buf.take()
