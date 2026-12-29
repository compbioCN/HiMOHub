from emit import *

evi = {}
for z in (here / "evidence").glob("*.gz"):
    p, obj = json.load(gzip.open(z))

    def val(k, i):
        return " ".join(x[i] for x in obj.get(k, []) if len(x) > i)

    for i, gsm in enumerate(obj.get("Sample_geo_accession", [[]])[0]):

        def parts(keys, index):
            return " ".join(val(k, index) for k in keys)

        evi[gsm] = (
            parts(["Sample_title", "Sample_characteristics_ch1", "Sample_source_name_ch1"], i),
            val("Sample_extract_protocol_ch1", i),
            parts(["Series_summary", "Series_overall_design"], 0),
        )
N = re.compile(
    r"\b(?:nuclei\b|nucleus\b|snRNA|sn[-_ ]?RNA|single[-_ ]?nuc|sn[-_ ]?seq|sn[-_ ]?GEX|sn[-_ ]?10X|sNuc|nucl[-_]RNA)",
    re.I,
)
C = re.compile(
    r"\b(?:scRNA|sc[-_ ]?RNA|single[-_ ]?cell|sorted cells|cell suspension|isolated cells|viable cells|PBMC|T cells|lymphocytes|B cells|live cells|cells were|sc[-_ ]?seq|leukocytes|single[- ]?T cell)",
    re.I,
)


def vote(s):
    return "nucleus" if N.search(s) else "cell" if C.search(s) else ""


def mode(f):
    x = rows[f]
    p = primary(x)
    t = pk[p]["title"]
    g = fs[f]["gsm"]
    s, pr, a = evi.get(g, ("", "", ""))
    if p == "ArrayExpress/E-MTAB-14039":
        return "both", "sdrf"
    if p == "DDBJ GEA/E-GEAD-872":
        return "cell", "sdrf"
    vl = {j["suspension"] for j in J[p]}
    for source, txt in [
        ("library", x["name"].replace("_", " ") + " " + s),
        ("protocol", pr),
        ("title", t),
        ("series", a),
    ]:
        if vote(txt):
            return vote(txt), source
    if len(vl) == 1:
        return next(iter(vl)), "curated"
    return "unknown", ""


if __name__ == "__main__":
    for i, x in enumerate(read("input.tsv")):
        v = Counter(mode(f) for f, r in rows.items() if r["project"] == x["project"])
        p = primary(x)
        methods = {j["suspension"] for j in J[p]}
        f = next(f for f in rows if rows[f]["project"] == x["project"])
        print(
            i,
            p,
            ",".join("%s/%s=%s" % (k, t, n) for (k, t), n in v.items()),
            ",".join(methods),
            pk[p]["title"][:90],
            rows[f]["name"][:65],
            sep="\t",
        )
