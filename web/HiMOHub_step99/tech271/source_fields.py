from matrix_check import *


def technical(v):
    out = defaultdict(list)
    with gzip.open(v["path"], "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            name, _, content = line.partition("\t")
            if name not in (
                "!Sample_platform_id",
                "!Sample_instrument_model",
                "!Sample_library_strategy",
                "!Series_supplementary_file",
                "!Series_title",
                "!Series_summary",
                "!Series_overall_design",
                "!Sample_extract_protocol_ch1",
                "!Sample_label_protocol_ch1",
                "!Sample_hyb_protocol",
                "!Sample_scan_protocol",
                "!Sample_data_processing",
            ):
                continue
            values = set(s.strip().strip('"') for s in content.strip().split("\t"))
            out[name.split("_", 1)[1]].extend(sorted(values))
    return out


def source(i, gpl):
    (meta,) = [
        f for f in map(technical, series[records[i]["project"]]) if set(f["platform_id"]) == {gpl}
    ]
    return meta


if __name__ == "__main__":
    for i, study in json.load(open("screen.json")).items():
        if not (
            "nano" in study["keywords"]
            and max(study["counts"]) <= 1000
            or i in ("841", "1464", "1155")
        ):
            continue
        for gpl in study["registry"]:
            t = source(i, gpl)
            m = next(m for m in byid[i] if m["platform"] == gpl or m["platform"] == "Gene symbols")
            mm = next(a for a in M[i]["matrices"] if a["key"] == m["matrix_key"])
            print(
                i,
                gpl,
                m["matrix_key"],
                mm["units"],
                m["source_rows"],
                m["sample_columns"],
                [x for x, v in t.items() if re.search("nCounter", " ".join(v), re.I)],
            )
            if i in ["1464", "841", "1096", "1124"]:
                print(" ".join(t["data_processing"])[:365])
                print(
                    (
                        re.findall(
                            ".{0,40}(?:TaqMan|OpenArray|Ct values|nCounter|Quantitative|real.time PCR).{0,85}",
                            " ".join(sum(t.values(), [])),
                            flags=re.I,
                        )
                        or [""]
                    )[0][:145]
                )
