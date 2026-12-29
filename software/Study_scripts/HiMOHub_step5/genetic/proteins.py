from common import *
import openpyxl

refs = {z["GeneID"]: z["Symbol"] for z in read(r2 / "gene_reference.tsv")}
sy = set(refs.values())
alias = {
    "FLT3L": "FLT3LG",
    "4E-BP1": "EIF4EBP1",
    "BETA-NGF": "NGF",
    "IL8": "CXCL8",
    "LAP TGF-BETA-1": "TGFB1",
    "MCP-1": "CCL2",
    "MCP-2": "CCL8",
    "MCP-3": "CCL7",
    "MCP-4": "CCL13",
    "NT-3": "NTF3",
    "OPG": "TNFRSF11B",
    "PD-L1": "CD274",
    "SCF": "KITLG",
    "ST1A1": "SULT1A1",
    "TGF-ALPHA": "TGFA",
    "TNFB": "LTA",
    "TRAIL": "TNFSF10",
    "TRANCE": "TNFSF11",
    "TWEAK": "TNFSF12",
    "UPA": "PLAU",
    "IFN-GAMMA": "IFNG",
}


def symbol(marker):
    a = marker.upper()
    g = alias.get(a, a.replace("-", ""))
    return g if g in sy else ""


ol = openpyxl.load_workbook((work / "6dfbfa").open("rb"), read_only=True, data_only=True)
sheet = lambda n: list(ol.worksheets[n - 1].values)
norm = lambda z: z.upper().replace("-", "")
accession = {norm(z[1]): z[2] for z in sheet(1)[3:] if z[1]}
P = []
for i, r in enumerate(
    list(
        openpyxl.load_workbook(
            (work / "255fe6").open("rb"), read_only=True, data_only=True
        ).active.values
    )[4:],
    5,
):
    rs, c, pos, ea, oa, marker, g, id0, d, p, q = r
    if not rs:
        continue
    gene = refs.get(str(id0), "")
    P.append(
        [
            "PGEN_S4",
            i,
            gene,
            g,
            marker,
            "",
            id0,
            rs,
            c,
            pos,
            "hg19",
            ea,
            oa,
            p,
            q,
            d,
            None,
            None,
            None,
            None,
            None,
            None,
            None,
            "Entrez" if gene else "unmapped",
        ]
    )
seen = set()
protids = set()
idx = []
for i in (11, 12):
    for k, r in enumerate(sheet(i)[3:], 4):
        p, rs, chr0, pos, marker, h, b, typ, alleles, ea = r
        if not rs:
            continue
        assert isinstance(p, float)
        seen.add((i, marker, rs, ea))
        protids.add(rs)
        idx.append([i, k, symbol(marker), marker, rs, ea, alleles, p, chr0, pos])
print("S11+S12", len(seen))
s13 = sheet(13)
hit = set()
markers = set()
for roundno, lines in [(1, range(4, 5478)), (2, [5480, 5481])]:
    for k in lines:
        r = s13[k]
        if not r[1]:
            continue
        if roundno == 1:
            marker, rs, c, _, ea, pc, dc, pu, du, pm = r
        else:
            marker, rs, c, ea, pc, _, dc, pu, du, pm = r
        assert 0 <= pc <= 1 and 0 <= pu <= 1 and 0 <= pm <= 1, r
        gene = symbol(marker)
        up = accession.get(norm(marker), "")
        markers.add((marker, gene, up))
        for i in [11, 12]:
            if (i, marker, rs, ea) in seen:
                hit.add((i, marker, rs, ea))
        P.append(
            [
                "IBD_S13_R" + str(roundno),
                k + 1,
                gene,
                "",
                marker,
                up,
                "",
                rs,
                c,
                "",
                "not_given",
                ea,
                "",
                pm,
                "",
                "",
                pc,
                dc,
                pu,
                du,
                int((11, marker, rs, ea) in seen),
                int((12, marker, rs, ea) in seen),
                int(dc * du > 0),
                "panel_alias" if marker != gene else "symbol",
            ]
        )
write(
    "cis_ibd.tsv",
    "sheet row_id gene marker variant effect_allele alleles p chr position in_S13",
    ([*z, int((z[0], z[3], z[4], z[5]) in hit)] for z in idx),
)
print(
    "matched",
    len(hit),
    sorted(seen - hit)[:5],
    "markers",
    len(markers),
    [q for q in markers if not q[1] or not q[2]],
)
write("protein_map.tsv", "marker gene uniprot", sorted(markers))
write(
    "pqtl.tsv.gz",
    "source source_row gene source_symbol marker uniprot gene_id rs chr position build effect_allele other_allele p fdr direction p_CD r_CD p_UC r_UC S11_CD S12_UC direction_agrees mapping",
    P,
)
X = []
for k, r in enumerate(sheet(14)[3:], 4):
    ens, rs, ib, ise, ip, cb, cse, cp, g = r
    if not rs:
        continue
    for tissue, b, se, p in [("ileum", ib, ise, ip), ("colon", cb, cse, cp)]:
        try:
            q = float(p)
        except (ValueError, TypeError):
            continue
        if not 0 <= q <= 1:
            print("nonp", r)
            continue
        X.append(
            [
                k,
                g,
                ens,
                rs,
                tissue,
                b,
                se,
                q,
                int(rs in protids),
                int(any(z[2] == g and z[7] == rs and (z[20] or z[21]) for z in P)),
            ]
        )
write(
    "ibd_S14.tsv", "row_id gene ensembl rs tissue beta se p matched_pqtl_rs matched_pqtl_gene_rs", X
)
prior = list(read(old / "genetics/pqtl.tsv.gz"))
assert len(prior) == len(P) - 2
for prev, r in zip(prior, P):
    assert (prev["rs"], prev["marker"], prev["allele"]) == (r[7], r[4], r[11]) and math.isclose(
        float(prev["p"]), r[13]
    )
print("rows", len(P), "S14", len(X), "panel", sorted({r[2] for r in P} & gp))
print("panel S4 q", Counter(z[2] for z in P if z[0] == "PGEN_S4" and z[14] < 0.05 and z[2] in gp))
print(
    "panel S11/12",
    [
        (z[2], z[7], z[20], z[21], z[17], z[19])
        for z in P
        if z[0] != "PGEN_S4" and z[2] in gp and (z[20] or z[21])
    ],
)
