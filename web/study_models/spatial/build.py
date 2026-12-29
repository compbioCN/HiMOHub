"""Rebuild the three Supplementary Fig. 28 fluorescence datasets offline."""

from pathlib import Path
import os, csv
import gzip
import hashlib
import json
import sqlite3
import zipfile

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import false_discovery_control, rankdata, t, ttest_1samp, wilcoxon

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DOWNLOAD = HERE / "download"
SOURCE_REGISTRY = ROOT / "source_registry"
STAGE = ROOT / "assay_comparisons/spatial"
COVERAGE = ROOT / "matrix_catalog"
BOOK = Path(os.environ["HIMOHUB_SPATIAL_WORKBOOK"])

STUDIES = {
    "GSE234713": ("Colonic mucosa", "specimen", "CD3"),
    "GSE283625": ("Colectomy for ulcerative colitis", "patient", "CD3"),
    "GSE314158": ("Psoriasis skin", "participant", "CD68"),
}
GROUPS = {
    "HC": "Non-IBD",
    "CD": "Crohn’s disease",
    "UC": "Ulcerative colitis",
    "Failure": "Pouch failure",
    "Non_failure": "No pouch failure",
    "LS": "Lesional",
    "NL": "Nonlesional",
}
MEASURES = ["near", "far", "delta", "rho", "both_fraction", "expected_fraction"]
ACTIONS = dict.fromkeys(MEASURES, "mean") | {"cells": "sum", "fields": "sum"}


def read(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        yield from csv.DictReader(f, delimiter="\t")


def sheet(name):
    return pd.read_excel(BOOK, sheet_name=name, engine="openpyxl")


def compare(actual, reference, keys, numbers, tolerance=1e-10):
    left = actual.set_index(keys).sort_index()
    right = reference.set_index(keys).sort_index()
    assert left.index.is_unique and left.index.equals(right.index), keys
    np.testing.assert_allclose(left[numbers].values, right[numbers].values, rtol=0, atol=tolerance)


def project_info():
    paper = {
        r["project"]: r
        for r in read(COVERAGE / "counts/paper.tsv")
        if r["assay"] == "Spatial protein"
    }
    assert set(paper) == {"GEO/" + p for p in STUDIES}
    data = {}
    for row in read(COVERAGE / "release/coverage.tsv"):
        project = row["project"]
        if project not in paper:
            continue
        code = project.split("/")[1]
        title, unit, marker = STUDIES[code]
        assert paper[project]["registration"] == row["registration"]
        assert row["source_url"] == paper[project]["source_url"]
        data[code] = dict(
            project=code,
            title=title,
            unit=unit,
            targets=[marker, "PanCK"],
            registration=row["registration"],
            idx=int(row["idx"]),
            url=row["source_url"],
            paper_url=row["paper_url"],
            channels=["Mean.CD45", "Mean." + marker, "Mean.PanCK"],
        )
    assert set(data) == set(STUDIES)
    return data


def skin_labels():
    labels = {}
    db = (SOURCE_REGISTRY / "source_registry.sqlite").as_uri() + "?mode=ro&immutable=1"
    with sqlite3.connect(db, uri=True) as conn:
        for gsm, metadata in conn.execute(
            "SELECT sample_id, characteristics_json FROM geo_samples WHERE project=?",
            ("GEO/GSE314158",),
        ):
            fields = dict(s.split(": ", 1) for s in json.loads(metadata) if ": " in s)
            fov = int(fields["fields of view (fov)"])
            assert fov not in labels
            labels[fov] = fields.get("patient id", gsm), fields["lesional/nonlesional"]
    return labels


def input_tables():
    old = pd.read_table(STAGE / "if_fov.tsv.gz")
    old["project"] = old.project.str.removeprefix("GEO/")
    old = old[old.project.isin(STUDIES)].copy()
    assert len(old) == 542 and old.n.sum() == 879319
    assert not old.duplicated(["file_id", "fov"]).any()
    # The manuscript's public record numbers follow sorted project and coded unit.
    old["record"] = (
        pd.factorize(pd.MultiIndex.from_frame(old[["project", "unit"]]), sort=True)[0] + 1
    )
    file_ids = set(old.file_id)
    staged = {r["file_id"]: r for r in read(STAGE / "sources.tsv") if r["file_id"] in file_ids}
    local = {
        r["file_id"]: r for r in read(SOURCE_REGISTRY / "tables/manifest.tsv") if r["file_id"] in file_ids
    }
    assert set(staged) == set(local) == file_ids and len(file_ids) == 11
    skin = skin_labels()
    for file_id, group in old.groupby("file_id"):
        src, filename = staged[file_id], Path(local[file_id]["path"])
        project = src["project"].split("/")[1]
        marker = STUDIES[project][2]
        assert filename.name == src["filename"]
        assert filename.stat().st_size == int(src["bytes"])
        with filename.open("rb") as f:
            assert hashlib.file_digest(f, "sha256").hexdigest() == src["sha256"]
        xy = (
            ["x_FOV_px", "y_FOV_px"]
            if project == "GSE283625"
            else ["CenterX_local_px", "CenterY_local_px"]
        )
        names = ["Mean.CD45", "Mean." + marker, "Mean.PanCK"]
        cols = ["fov", "Area", *xy, *names]
        extra = ["sample", "jpouch_result"] if project == "GSE283625" else []
        table = pd.read_csv(filename, usecols=cols + extra, float_precision="round_trip")
        valid = (
            (table.Area > 0)
            & (table[names].min(axis=1) >= 0)
            & np.isfinite(table[cols]).all(axis=1)
        )
        fields = {}
        unlinked = small = invalid = 0
        for fov, rr in table.groupby("fov"):
            if project == "GSE314158":
                if fov not in skin or skin[fov][1] not in ("LS", "NL"):
                    unlinked += len(rr)
                    continue
                unit, category = skin[fov]
            elif project == "GSE283625":
                assert rr["sample"].nunique() == rr.jpouch_result.nunique() == 1
                unit, category = rr[extra].iloc[0]
            else:
                unit, category = filename.name.split("_")[:2]
            keep = valid.loc[rr.index]
            invalid += (~keep).sum()
            rr = rr[keep]
            if len(rr) < 50:
                small += len(rr)
                continue
            # Verify sample linkage independently against the archived field key.
            key = hashlib.sha256((src["project"] + "|" + str(unit)).encode()).hexdigest()[:16]
            fields[fov] = (key, category, rr[xy].to_numpy(), rr[names].to_numpy())
        assert set(fields) == set(group.fov)
        assert len(table) == group.n.sum() + unlinked + invalid + small
        source = dict(
            project=project,
            filename=src["filename"],
            rows=len(table),
            outside_selection=unlinked,
            invalid=int(invalid),
            below_50=small,
            fields=len(group),
            cells=int(group.n.sum()),
            x=xy[0],
            y=xy[1],
            channels="|".join(names),
            sha256=src["sha256"],
            url=src["url"],
        )
        yield source, group, fields


def neighbors(xy, k):
    # Reproduce the two separate nearest-neighbor queries used in the manuscript,
    # including distance ties. Exclude the anchor by row, preserving duplicate locations.
    ids = cKDTree(xy).query(xy, k=k + 1)[1]
    return np.stack([row[row != i][:k] for i, row in enumerate(ids)])


def analyze(row, xy, raw, source, maps, cells):
    project, fov, n = row.project, row.fov, row.n
    assert n == len(xy) == len(raw) and n >= 50
    field_id = f"{project}-{row.record}-{fov}"
    log = np.log2(1 + raw)
    assert log.std(axis=0).min() > 1e-8
    z = (log - log.mean(axis=0)) / log.std(axis=0)
    q1, q3 = np.quantile(log, [0.25, 0.75], axis=0)
    assert q3[0] > q1[0]
    low, high = log[:, 0] <= q1[0], log >= q3
    near, far = neighbors(xy, 6), neighbors(xy, 24)[:, 18:24]
    assert not np.any(near[:, :, None] == far[:, None, :])
    rho = np.corrcoef(rankdata(log, axis=0), rowvar=False)[0, 1:]
    np.testing.assert_allclose(rho, [row.rho_CD45_partner, row.rho_CD45_PanCK], atol=1e-10, rtol=0)
    np.testing.assert_allclose(
        log.mean(axis=0), [row.CD45, row.partner, row.PanCK], atol=1e-10, rtol=0
    )
    assert row.marker == STUDIES[project][2]
    if project == "GSE314158" and fov == 109:
        ref = sheet("IF_map")
        assert (ref.field == fov).all()
        np.testing.assert_allclose(np.c_[xy, log, z], ref.drop(columns="field"), atol=1e-9, rtol=0)

    # A single field stores all three markers. Each point has an identical order
    # across the two target selections and the downloadable source table.
    flags = high.astype(int) @ np.array([1, 2, 4])
    values = [
        list(coords) + vals + [flag]
        for coords, vals, flag in zip(xy.tolist(), np.c_[log, z].round(7).tolist(), flags.tolist())
    ]
    maps.writestr(field_id, json.dumps(values, separators=(",", ":"), allow_nan=False))
    is_skin = project == "GSE314158"
    for i, ((x, y), (anchor, partner, panck)) in enumerate(zip(xy.tolist(), raw.tolist()), 1):
        cells.writerow(
            [
                project,
                field_id,
                row.record,
                row.group,
                fov,
                i,
                x,
                y,
                anchor,
                "" if is_skin else partner,
                partner if is_skin else "",
                panck,
            ]
        )

    for j, target in enumerate([row.marker, "PanCK"], 1):

        def means(nb):
            return log[nb[high[:, 0]], j].mean(), log[nb[low], j].mean()

        nh, nl = means(near)
        fh, fl = means(far)
        np.testing.assert_allclose(
            nh - nl, [row.neighbor_partner, row.neighbor_PanCK][j - 1], atol=1e-10, rtol=0
        )
        both = int(np.sum(high[:, 0] & high[:, j]))
        expected = float(high[:, 0].sum() * high[:, j].sum() / n)
        yield dict(
            project=project,
            id=field_id,
            record=row.record,
            group=GROUPS[row.group],
            group_code=row.group,
            fov=fov,
            cells=n,
            target=target,
            near=nh - nl,
            far=fh - fl,
            delta=(nh - nl) - (fh - fl),
            near_high=nh,
            near_low=nl,
            far_high=fh,
            far_low=fl,
            rho=rho[j - 1],
            both=both,
            expected=expected,
            high=int(high[:, 0].sum()),
            low=int(low.sum()),
            target_high=int(high[:, j].sum()),
            both_fraction=both / n,
            expected_fraction=expected / n,
            q1=q1[0],
            q3=q3[0],
            target_q3=q3[j],
            anchor_mean=log[:, 0].mean(),
            target_mean=log[:, j].mean(),
            filename=source["filename"],
            url=source["url"],
        )


def aggregate(fields):
    key = ["project", "target", "record"]
    specimens = (
        fields.assign(fields=1).groupby(key + ["group", "group_code"], as_index=False).agg(ACTIONS)
    )
    units = (
        specimens.groupby(key, as_index=False)
        .agg(ACTIONS | {"group": "size"})
        .rename(columns={"group": "specimens"})
    )
    assert len(specimens) == 62 and len(units) == 48
    assert (units.specimens == 1 + (units.project == "GSE314158").astype(int)).all()
    compare(
        specimens.drop(columns="group").rename(columns={"group_code": "group", "fields": "fovs"}),
        sheet("IF_specimens"),
        key + ["group"],
        ["near", "far", "delta", "cells", "fovs"],
    )
    compare(units[units.target != "PanCK"], sheet("GHI pairs"), key, ["near", "far", "delta"])
    rows = []
    for (project, target), g in units.groupby(["project", "target"]):
        n = len(g)
        y = g.delta.to_numpy()
        ci = t.ppf(0.975, n - 1) * y.std(ddof=1) / np.sqrt(n)
        rows.append(
            dict(
                project=project,
                target=target,
                n=n,
                cells=g.cells.sum(),
                fields=g.fields.sum(),
                **g[MEASURES].mean().to_dict(),
                lo=y.mean() - ci,
                hi=y.mean() + ci,
                p=ttest_1samp(y, 0).pvalue,
                signed_p=wilcoxon(y, method="exact").pvalue,
            )
        )
    result = pd.DataFrame(rows)
    result["q"] = false_discovery_control(result.p)
    result["signed_q"] = false_discovery_control(result.signed_p)
    ranks = sheet("IF_ranks")
    for distance in ["near", "far", "delta"]:
        subset = ranks[ranks.distance == distance].rename(columns={"mean": distance})
        cols = [distance, "n"] + (["lo", "hi", "p", "q"] if distance == "delta" else [])
        compare(result, subset, key[:2], cols)
    compare(result, sheet("IF_signed_rank"), key[:2], ["signed_p", "signed_q"])
    return specimens, units, result


def build():
    DOWNLOAD.mkdir(exist_ok=True)
    projects = project_info()
    sources, fields = [], []
    with (
        zipfile.ZipFile(HERE / "maps.zip", "w", zipfile.ZIP_DEFLATED, compresslevel=2) as maps,
        gzip.GzipFile(DOWNLOAD / "cells.tsv.gz", "wb", compresslevel=4, mtime=0) as raw,
    ):
        import io

        with io.TextIOWrapper(raw, encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(
                "project id record group_code fov cell x_px y_px Mean.CD45 Mean.CD3 Mean.CD68 Mean.PanCK".split()
            )
            for src, group, data in input_tables():
                print(src["filename"], src["fields"], src["cells"], flush=True)
                sources.append(src)
                for row in group.sort_values(["record", "fov"]).itertuples():
                    unit, category, xy, signals = data[row.fov]
                    assert unit == row.unit and category == row.group
                    fields.extend(analyze(row, xy, signals, src, maps, writer))
    fields = pd.DataFrame(fields).sort_values(["project", "record", "fov", "target"])
    assert len(fields) == 1084 and not fields.duplicated(["id", "target"]).any()
    specimens, units, result = aggregate(fields)
    sources = pd.DataFrame(sources).sort_values(["project", "filename"])
    for name, table in dict(
        fields=fields, sources=sources, units=units, specimens=specimens, summary=result
    ).items():
        assert not table.isna().any().any()
        table.to_csv(DOWNLOAD / (name + ".tsv"), sep="\t", index=False, float_format="%.15g")
    for code, p in projects.items():
        unique = fields[fields.project == code].drop_duplicates("id")
        p.update(
            fields=len(unique),
            cells=int(unique.cells.sum()),
            units=unique.record.nunique(),
            specimens=len(unique.drop_duplicates(["group", "record"])),
            default_field=unique.nlargest(1, "cells").id.iloc[0],
        )
    data = list(projects.values())
    totals = {k: sum(p[k] for p in data) for k in ["fields", "cells", "units", "specimens"]}
    assert totals == dict(fields=542, cells=879319, units=24, specimens=31)
    (HERE / "projects.json").write_text(
        json.dumps(
            dict(projects=data, totals=dict(projects=len(data), **totals)),
            indent=2,
            ensure_ascii=False,
        )
        + "\n"
    )
    print(result.to_string(index=False))
    print("Validated all 11 source checksums, field statistics and SupFig28 fluorescence tables.")


if __name__ == "__main__":
    build()
