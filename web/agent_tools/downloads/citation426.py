"""ST001949 is a title match. The archived PMID was not the linked article."""

import re
import xml.etree.ElementTree as ET

PMID = "34940582"
PMCID = "PMC8706490"
DOI = "10.3390/metabo11120824"
TITLE = "Plasma Metabolome Normalization in Rheumatoid Arthritis Following Initiation of Methotrexate and the Identification of Metabolic Biomarkers of Efficacy."
LINK = "https://doi.org/" + DOI
PUBMED = f"https://pubmed.ncbi.nlm.nih.gov/{PMID}/"
FULL = f"https://pmc.ncbi.nlm.nih.gov/articles/{PMCID}/"
MATCH = "PubMed title match"
OLD = "https://pubmed.ncbi.nlm.nih.gov/32911284/"
OID = b"HI03137"
REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"


def coverage(data):
    """Preserve every other byte, including multiline fields and TSV quoting."""
    old = b"\tStudy-linked\t1\t32911284\t\t" + OLD.encode() + b"\t"
    new = f"\t{MATCH}\t1\t{PMID}\t{DOI}\t{LINK}\t".encode()
    lines = data.splitlines(keepends=True)
    for i, line in enumerate(lines):
        if line.startswith(OID + b"\t3136\tWorkbench/ST001949\t") and old in line:
            lines[i] = line.replace(old, new, 1)
    return b"".join(lines)


def update_row(raw, key, edits, required):
    """Locate by stable row label. Retain existing styles and untouched worksheet XML."""
    pos = raw.index(b">" + key + b"<")
    start = raw.rindex(b"<row ", 0, pos)
    end = raw.index(b"</row>", pos) + len(b"</row>")
    row = ET.fromstring(raw[start:end])
    num = row.attrib["r"]
    bycol = {cell.attrib["r"][: -len(num)]: cell for cell in row}
    for col, original in required.items():
        if "".join(bycol[col].itertext()) != original:
            raise ValueError("Unexpected source data at " + col + num)
    for col, (value, style) in edits.items():
        if col not in bycol:
            bycol[col] = ET.Element("c", r=col + num, s=str(style), t="inlineStr")
            ET.SubElement(ET.SubElement(bycol[col], "is"), "t")
        node = bycol[col].find(".//v" if bycol[col].get("t") == "n" else ".//t")
        node.text = str(int(node.text) + value) if style == "delta" else str(value)
    row[:] = [bycol[k] for k in sorted(bycol, key=lambda c: (len(c), c))]
    return raw[:start] + ET.tostring(row, encoding="utf-8") + raw[end:], num


def adjust(src):
    """Reclassify a single known stale record and update the two publication summaries."""
    result = {}

    def sheet(n):
        return "xl/worksheets/sheet%d.xml" % n

    def rels(n):
        return "xl/worksheets/_rels/sheet%d.xml.rels" % n

    # Ignore an unrelated record carrying the same PMID or a future curated correction.
    studies = src.read(sheet(4))
    if b">HI03137<" not in studies:
        return result
    target = studies.split(b">HI03137<", 1)[1].split(b"</row>", 1)[0]
    if OLD.encode() not in target:
        return result
    result[sheet(1)], _ = update_row(
        src.read(sheet(1)), b"Study publications", {"B": (-1, "delta")}, {}
    )
    result[sheet(1)], _ = update_row(result[sheet(1)], b"Title matches", {"B": (1, "delta")}, {})
    result[sheet(2)], _ = update_row(
        src.read(sheet(2)), b"Metabolomics", {"L": (-1, "delta"), "M": (1, "delta")}, {}
    )
    result[sheet(2)], _ = update_row(
        result[sheet(2)], b"Total", {"L": (-1, "delta"), "M": (1, "delta")}, {}
    )
    edits = {
        4: {"V": (MATCH, 7), "X": (PMID, 12), "Y": (DOI, 12), "Z": (LINK, 13)},
        5: {"I": (LINK, 13)},
        7: {
            chr(ord("E") + i): (value, style)
            for i, (value, style) in enumerate(
                zip(
                    [MATCH, TITLE, "Metabolites", "2021", PMID, DOI, PMCID, LINK, PUBMED, FULL],
                    [4, 4, 4, 10, 10, 10, 10, 11, 11, 11],
                )
            )
        },
    }
    for n, changes in edits.items():
        required = {
            "A": "HI03137",
            "B": "3136",
            "C": "Workbench/ST001949",
            {4: "Z", 5: "I", 7: "L"}[n]: OLD,
        }
        raw, num = update_row(src.read(sheet(n)), OID, changes, required)
        links = src.read(rels(n))
        for column, url in (
            {4: {"Z": LINK}, 5: {"I": LINK}, 7: {"L": LINK, "M": PUBMED}}[n]
        ).items():
            rid = re.search(
                rb'<hyperlink [^>]*ref="' + (column + num).encode() + rb'" r:id="([^"]+)"', raw
            )[1]
            old = b'Target="' + OLD.encode() + b'" TargetMode="External" Id="' + rid + b'"'
            if links.count(old) != 1:
                raise ValueError("Unexpected prior publication link")
            links = links.replace(old, old.replace(OLD.encode(), url.encode()))
        if n == 7:
            extra = f'<hyperlink xmlns:r="{REL}" ref="N{num}" r:id="rFullTextST001949"/>'
            raw = raw.replace(b"</hyperlinks>", extra.encode() + b"</hyperlinks>")
            rel = f'<Relationship Type="{REL}/hyperlink" Target="{FULL}" TargetMode="External" Id="rFullTextST001949"/>'
            links = links.replace(b"</Relationships>", rel.encode() + b"</Relationships>")
        result[sheet(n)], result[rels(n)] = raw, links
    return result
