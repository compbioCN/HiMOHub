"""A two-sheet XLSX written to the response in bounded-memory chunks.
Every identifier, annotation and user-entered term is an inline string, never a formula.
"""

from zipfile import ZipFile, ZIP_DEFLATED
from xml.sax.saxutils import escape
import re

XML = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
PKG = "http://schemas.openxmlformats.org/package/2006"
DOC = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
MIME = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
COLUMNS = {
    "GPL22462": [
        ("target", "Family or region"),
        ("alias", "ALIAS"),
        ("accession", "GB_LIST"),
        ("kind", "repertoire"),
        ("spot", "SPOT_ID"),
        ("family", "family"),
        ("region", "functional_region"),
    ],
    "GPL21572": [
        ("target", "Transcript ID(Array Design)"),
        ("accession", "Accession"),
        ("accession_id", "Accession_ID"),
        ("mirna", "miRNA_ID"),
        ("kind", "Sequence Type"),
        ("species", "Species Scientific Name"),
        ("scope", "Design group"),
    ],
    "GPL19162": [
        ("taqman", "TaqMan_Assay_ID"),
        ("target", "miRNA"),
        ("target", "miRNA_ID"),
        ("pool", "RT_Pre-Amp_Pool"),
    ],
    "GPL19978": [
        ("target", "circRNA"),
        ("target", "SPOT_ID"),
        ("probe_type", "PROBE_TYPE"),
        ("build", "BUILD"),
    ],
    "GPL35323": [("target", "miRNA_ID")],
    "GPL20111": [("target", "miRNA_ID")],
}
NOTES = {
    "GPL22462": "Aliases and accessions are platform annotations. Each probe remains separate. A shared alias does not establish a gene-level measurement.",
    "GPL21572": "Species describes the probe design. Controls include spike-ins. A design group does not determine the species of an individual sample.",
    "GPL19162": "TaqMan assay IDs are six-character text. An empty pool means the platform left RT_Pre-Amp_Pool blank. miRNA and miRNA_ID agree in this matrix.",
    "GPL19978": "circRNA and SPOT_ID agree in this matrix. The measured circular RNA remains separate from its host gene.",
}


class Stream:
    """A non-seekable ZIP destination using data descriptors."""

    def __init__(self):
        self.size = 0
        self.buf = bytearray()

    def tell(self):
        return self.size

    def flush(self):
        pass

    def write(self, chunk):
        self.buf.extend(chunk)
        self.size += len(chunk)
        return len(chunk)

    def take(self):
        part = bytes(self.buf)
        self.buf.clear()
        return part


def envelope(z):
    z.writestr(
        "[Content_Types].xml",
        XML
        + f'<Types xmlns="{PKG}/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
        + "".join(
            f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
            for i in (1, 2)
        )
        + "</Types>",
    )
    z.writestr(
        "_rels/.rels",
        XML
        + f'<Relationships xmlns="{PKG}/relationships"><Relationship Id="rId1" Type="{DOC}/officeDocument" Target="xl/workbook.xml"/></Relationships>',
    )
    z.writestr(
        "xl/workbook.xml",
        XML
        + f'<workbook xmlns="{MAIN}" xmlns:r="{DOC}"><sheets><sheet name="Selection" sheetId="1" r:id="rId1"/><sheet name="Probe records" sheetId="2" r:id="rId2"/></sheets></workbook>',
    )
    z.writestr(
        "xl/_rels/workbook.xml.rels",
        XML
        + f'<Relationships xmlns="{PKG}/relationships">'
        + "".join(
            f'<Relationship Id="rId{i}" Type="{DOC}/worksheet" Target="worksheets/sheet{i}.xml"/>'
            for i in (1, 2)
        )
        + "</Relationships>",
    )


def row(i, vals):
    bits = [f'<row r="{i}">']
    for j, val in enumerate(vals):
        if val is None or val == "":
            continue
        addr = chr(65 + j) + str(i)
        if type(val) is int:
            bits.append(f'<c r="{addr}" t="n"><v>{val}</v></c>')
        else:
            val = str(val)
            # Literal underscore escapes in identifiers must survive spreadsheet readers.
            if "_x" in val:
                val = re.sub(r"_(?=x[0-9a-fA-F]{4}_)", "_x005F_", val)
            bits.append(
                f'<c r="{addr}" t="inlineStr"><is><t xml:space="preserve">{escape(val)}</t></is></c>'
            )
    bits.append("</row>")
    return "".join(bits).encode()


def start(widths, n):
    end = chr(64 + len(widths)) + str(n)
    cols = "".join(
        f'<col min="{j}" max="{j}" width="{w}" customWidth="1"/>' for j, w in enumerate(widths, 1)
    )
    return (
        XML
        + f'<worksheet xmlns="{MAIN}"><dimension ref="A1:{end}"/><sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews><cols>{cols}</cols><sheetData>'
    ).encode()


def selection(z):
    m = z["meta"]
    g = m["platform"]
    fields = {
        "GPL22462": "ID | ALIAS | GB_LIST | SPOT_ID | family | functional_region | repertoire",
        "GPL21572": "ID | Transcript ID(Array Design) | Accession | Accession_ID | miRNA_ID | Sequence Type | Species Scientific Name",
    }.get(g, m["source_fields"])
    data = [
        ("Selection", "HiMOHub probe lookup"),
        ("Study", m["project"]),
        ("Platform", g),
        ("Source matrix", m["key"]),
        ("Matching probe rows", z["n"]),
        ("All matrix probe rows", m["total"]),
        ("Exact identifier", z["term"]),
        ("Search field", z["field"]),
        ("Design group", z["scope"]),
        ("Pool" if g == "GPL19162" else "Type or repertoire", z["kind"] or "all"),
        (
            "Use",
            "Identify the original probes behind this selection. All matching rows are included in matrix order.",
        ),
        (
            "Evidence",
            NOTES.get(
                g,
                "The deposited probe ID and miRNA_ID agree in this matrix. Each record is an original assay target.",
            ),
        ),
        ("Platform fields", fields),
        ("Study URL", m["study_url"]),
        ("Platform file URL", m["platform_url"]),
        ("Platform SHA-256", m["platform_sha256"]),
        ("Source label SHA-256", m["matrix_order_sha256"]),
        ("Original target file SHA-256", m["native_targets_sha256"]),
    ]
    return data


def stream(z, records):
    buf = Stream()
    with ZipFile(buf, "w", compression=ZIP_DEFLATED, compresslevel=2) as archive:
        envelope(archive)
        summary = selection(z)
        archive.writestr(
            "xl/worksheets/sheet1.xml",
            start([32, 155], len(summary))
            + b"".join(row(i, x) for i, x in enumerate(summary, 1))
            + b"</sheetData></worksheet>",
        )
        yield buf.take()
        cols = [
            ("pos", "Matrix row"),
            ("source", "ID"),
            *COLUMNS[z["meta"]["platform"]],
            ("matched", "Matched fields"),
        ]
        widths = [14, 32] + [min(52, max(24, len(t) + 3)) for _, t in cols[2:]]
        with archive.open("xl/worksheets/sheet2.xml", "w") as sheet:
            sheet.write(start(widths, z["n"] + 1))
            sheet.write(row(1, (t for _, t in cols)))
            n = 0
            packet = bytearray()
            for n, item in enumerate(records, 1):
                packet.extend(
                    row(n + 1, (item[k] if k != "matched" else ", ".join(item[k]) for k, _ in cols))
                )
                if len(packet) >= 131072:
                    sheet.write(packet)
                    packet.clear()
                    if len(buf.buf) >= 65536:
                        yield buf.take()
            if n != z["n"]:
                raise ValueError("Probe count changed during export.")
            if packet:
                sheet.write(packet)
            end = chr(64 + len(cols)) + str(n + 1)
            sheet.write(f'</sheetData><autoFilter ref="A1:{end}"/></worksheet>'.encode())
        yield buf.take()
    yield buf.take()
