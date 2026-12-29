"""Retain a stable source row key and native values. Do not collapse isomers, ions or study arms."""

from common import *
import numpy as np, unicodedata
from collections import Counter


def names(label):
    freq = Counter(label)
    return [
        (s if freq[s] == 1 and s else (s or "unnamed") + " [row " + str(i + 1) + "]")
        .replace("\t", " ")
        .replace("\n", " ")
        .replace('"', "")
        .strip()
        for i, s in enumerate(label)
    ]


def normalize(s):
    return re.sub(r"\s+", " ", unicodedata.normalize("NFKC", s)).strip()


def family(s, a):
    for k in ("Class", "SUB.PATHWAY", "sub_class", "main_class", "super_class", "SUPER.PATHWAY"):
        if a.get(k):
            return str(a[k]), "source " + k
    for re0, cls in [
        (
            r"^(?:Cer|HexCer|Hex2Cer|LacCer|GlcCer|d[hH]Cer|SM|So|Sph)(?:\s*\(|\s+\d)",
            "sphingolipid",
        ),
        (
            r"^(?:L?P[CEISGA]|LPC|LPE|LPI|GPC|GPE|PGP)(?:\s*\(|\s+\d)|-GP[CEISGA](\s|$)",
            "glycerophospholipid",
        ),
        (r"^(?:TG|DG|MG|TAG|DAG)(?:\s*\(|\s+\d)", "glycerolipid"),
        (r"^CE\(|cholesteryl ester", "cholesteryl ester"),
        (r"^AC \d+:|carnitine", "carnitine family"),
        (
            r"\b(?:HETE|EET|HODE|HEPE|EpOME|DiHOME|HDHA)\b|^Prostaglandin |^Leukotriene ",
            "oxygenated lipid",
        ),
        (r"^(?:glyco|tauro|urso|deoxy|cheno|litho)*cholic acid$|^cholate$", "bile acid family"),
    ]:
        if re.search(re0, s, re.I):
            return cls, "name rule"
    return "unclassified", "not assigned"


def clean(a):
    return {
        str(k): str(v).strip()
        for k, v in a.items()
        if v is not None and str(v).strip() not in ("", "NA", "null", "NaN", "N/A", "-")
    }


def mw(r):
    lines = r["p"].read_text().splitlines()
    subject = {
        z[2]: z for z in [s.split("\t") for s in lines if s.startswith("SUBJECT_SAMPLE_FACTORS")]
    }
    (units,) = [z.split("\t")[1].strip() for z in lines if "DATA:UNITS" in z]
    start = next(i for i, l in enumerate(lines) if l.endswith("_DATA_START"))
    end = next(i for i, l in enumerate(lines) if l.endswith("_DATA_END"))
    ids = lines[start + 1].split("\t")[1:]
    fac = lines[start + 2].split("\t")[1:]
    ix = [
        i
        for i, s in enumerate(ids)
        if s and s in subject and i < len(fac) and fac[i] == subject[s][3]
    ]
    s = [(ids[i], fac[i], subject[ids[i]][1]) for i in ix]
    a = lines.index("METABOLITES_START")
    b = lines.index("METABOLITES_END")
    h = lines[a + 1].split("\t")
    md = [z.split("\t") for z in lines[a + 2 : b]]
    mat = [z.split("\t") for z in lines[start + 3 : end]]
    allmatch = [z[0] for z in md] == [z[0] for z in mat]
    ref = collections.defaultdict(list)
    for z in md:
        ref[z[0]].append(z)
    for i, z in enumerate(mat):
        match = md[i] if allmatch else ref[z[0]][0] if len(ref[z[0]]) == 1 else []
        attr = clean(dict(zip(h, match)))
        yield (
            i + 1,
            z[0],
            attr,
            ("aligned_name" if allmatch else "unique_name_lookup" if match else "unmatched"),
            [number(z[j + 1]) for j in ix] if len(z) == len(ids) + 1 else None,
            s,
            units,
        )


def maf(r):
    a = select(r["code"], "s_" + r["code"] + ".txt")
    md = list(csv.reader(a.open(), delimiter="\t"))
    groups = {z[14]: z[15] for z in md[1:]}
    tab = list(csv.reader(r["p"].open(), delimiter="\t"))
    h = tab[0]
    ix = [j for j, k in enumerate(h) if k in groups]
    assert len(ix) == len(groups) == len(md) - 1
    s = [(h[j], groups[h[j]], "") for j in ix]
    units = (
        "per-analyte rescaled relative intensity [0,1]"
        if r["code"] == "MTBLS16284"
        else "not specified in MAF"
    )
    for i, z in enumerate(tab[1:]):
        yield (
            i + 1,
            z[4],
            clean(dict(zip(h[: min(ix)], z))),
            "same_row",
            [number(z[j]) for j in ix],
            s,
            units,
        )


def omix(r):
    wb = book(r["p"])
    ws = wb.worksheets[-1]
    ws.reset_dimensions()
    tab = list(ws.values)
    h = tab[0]
    ix = [j for j, k in enumerate(h) if re.match(r"^(?:.+Pubes_)?H[CS][0-9]+$", str(k))]
    s = [(h[j], "HS" if "HS" in h[j] else "HC", "") for j in ix]
    for i, z in enumerate(tab[1:]):
        yield (
            i + 1,
            str(z[1]),
            clean(dict(zip(h[: min(ix)], z))),
            "same_row",
            [number(z[j]) for j in ix],
            s,
            "not specified in workbook column headers",
        )


def lookup(a, opts):
    for k in opts.split("|"):
        if a.get(k):
            return a[k]
    return ""


def build():
    prevsha = {r["file_id"]: r["sha256"] for r in read(prev / "sources.tsv")}
    all0 = []
    subjects = []
    assays = []
    omitted = []
    for r in datasets:
        if r["name"].startswith("s_"):
            continue
        p = r["project"]
        k = r["code"]
        fid = r["id"]
        orig_file = r["name"]
        sha = hashlib.sha256(r["p"].read_bytes()).hexdigest()
        assert sha == prevsha[fid], orig_file
        data = list((mw if k.startswith("ST") else maf if k.startswith("MTBLS") else omix)(r))
        omitted.extend(
            dict(
                project=p,
                file_id=fid,
                source_row=d[0],
                feature=d[1],
                reason="row width disagrees with header",
            )
            for d in data
            if d[4] is None
        )
        data = [d for d in data if d[4] is not None]
        nn = [x[1] for x in data]
        ns = names(nn)
        keys = [normalize(s) for s in nn]
        rep = Counter(keys)
        Y = np.asarray([x[4] for x in data], dtype="float64")
        s = data[0][5]
        u = data[0][6]
        mode = (
            next(
                (
                    v.split("\t")[-1]
                    for v in r["p"].read_text().splitlines()
                    if v.startswith("MS:ION_MODE")
                ),
                "",
            )
            if k.startswith("ST")
            else ""
        )
        if not mode:
            mode = next((v for v in ["positive", "negative"] if v in orig_file), "")
        ids = [code(p, v) for v, _, _ in s]
        assert len(set(ids)) == len(s)
        # Hash numeric rows inside each assay for exact equality only.
        signatures = [
            hashlib.sha256(z.astype("<f8").tobytes()).hexdigest()[:24]
            if np.isfinite(z).sum() > 1 and np.nanmax(z) > np.nanmin(z)
            else ""
            for z in Y
        ]
        sigcount = Counter(signatures)
        sampleattr = []
        for i, (raw, g, sub) in enumerate(s):
            z = Y[:, i]
            valid = np.isfinite(z)
            who = code(p, sub) if sub not in ("-", "", "NA", "0", "6219") else ""
            sampleattr.append(
                dict(
                    project=p,
                    file_id=fid,
                    column=i + 1,
                    sample_key=ids[i],
                    specimen_key=code(p, re.sub("^(?:pos|neg)[_-]", "", raw))
                    if k in ("ST002949", "OMIX014939")
                    else ids[i],
                    source_subject_code_hash=who,
                    source_group=g,
                    finite=int(valid.sum()),
                    zero=int((z == 0).sum()),
                    positive=int((z > 0).sum()),
                )
            )
        subjects.extend(sampleattr)
        featurekeys = []
        for i, (row, orig, a, status, _, _, _) in enumerate(data):
            x = Y[i]
            nz = np.isfinite(x)
            cl, origin = family(orig, a)
            rid = fid[:16] + "_" + str(row)
            featurekeys.append(rid)
            dbid = lookup(a, "database_identifier|assigned_chebi_identifier")
            hmdb = lookup(a, "HMDB|hmdb_or_library_id")
            kegg = lookup(a, "KEGG|KEGG ID|KEGG COMPOUND ID|kegg_id")
            cid = lookup(a, "PUBCHEM|PubChem ID|PubChem CID|pubchem_id")
            inchi = lookup(a, "inchi_key")
            if dbid.startswith("HMDB"):
                hmdb = dbid
            if not re.fullmatch(r"HMDB[0-9]+", hmdb):
                hmdb = ""
            if not re.fullmatch(r"[CD][0-9]{5}", kegg):
                kegg = ""
            if not re.fullmatch(r"[0-9]+", cid):
                cid = ""
            if dbid.lower() == "unknown":
                dbid = ""
            if not inchi:
                inchi = lookup(a, "inchikey|InChIKey")
            if not re.fullmatch("[A-Z]{14}-[A-Z]{10}-[A-Z]", inchi):
                inchi = ""
            level = lookup(a, "msi_identification_level|reliability")
            flag = (
                "unmatched_metadata"
                if status == "unmatched"
                else "source_level4"
                if level == "level4"
                else "source_level3"
                if level in ("3", "level3")
                else "duplicate_name"
                if rep[keys[i]] > 1
                else "as_reported"
            )
            if level == "level4" and origin == "name rule":
                cl, origin = "unclassified", "not assigned"
            all0.append(
                dict(
                    project=p,
                    file_id=fid,
                    feature_key=rid,
                    matrix_row=i + 1,
                    source_row=row,
                    feature=ns[i],
                    source_label=orig,
                    display_label=keys[i],
                    annotation=status,
                    db_id=dbid,
                    hmdb=hmdb,
                    kegg=kegg,
                    pubchem=cid,
                    inchikey=inchi,
                    label_caution=flag,
                    source_class=cl,
                    class_basis=origin,
                    formula=lookup(a, "Formula|formula|chemical_formula"),
                    identification_level=lookup(a, "msi_identification_level|reliability"),
                    source_unit=u,
                    duplicate_name_rows=rep[keys[i]],
                    equal_profile_rows=sigcount[signatures[i]] if signatures[i] else 0,
                    n_finite=int(nz.sum()),
                    zero=int((x == 0).sum()),
                    n_positive=int((x > 0).sum()),
                    source_fields=json.dumps(a, ensure_ascii=False, separators=(",", ":")),
                )
            )
        np.savez_compressed(
            "input/" + fid[:16] + ".npz",
            values=Y,
            feature_keys=np.array(featurekeys),
            sample_keys=np.array(ids),
        )
        assays.append(
            dict(
                project=p,
                file_id=fid,
                file=orig_file,
                n_features=len(data),
                n_samples=len(ids),
                ion_mode=mode,
                raw_unit=u,
                finite=int(np.isfinite(Y).sum()),
                sha256=sha,
                duplicate_name_rows=sum(rep[x] > 1 for x in keys),
                exact_numeric_duplicates=sum(x != "" and sigcount[x] > 1 for x in signatures),
                unmatched_annotation=sum(z[3] == "unmatched" for z in data),
            )
        )
        print(k, orig_file[:21], Y.shape, u, flush=True)
    write("assays.tsv", assays)
    write("features.tsv.gz", all0)
    write("samples.tsv.gz", subjects)
    write("excluded_rows.tsv", omitted)


if __name__ == "__main__":
    build()
