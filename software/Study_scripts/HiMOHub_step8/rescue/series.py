from cells import *


def readseries(p):
    for k in profiles[p]:
        if "series_matrix" not in files[k]["name"]:
            continue
        z = {}
        with gzip.open(manifest[k]["path"], "rt", errors="ignore") as f:
            for l in f:
                if not l.startswith("!Sample_"):
                    continue
                c = next(csv.reader([l], delimiter="\t"))
                key = c[0][8:]
                v = c[1:]
                if key == "characteristics_ch1":
                    key = v[0].split(": ")[0]
                    v = [s.split(": ", 1)[-1] for s in v]
                z[key] = v
        for j, gsm in enumerate(z["geo_accession"]):
            yield {k: v[j] for k, v in z.items() if len(v) > j}


if __name__ == "__main__":
    for p in sys.argv[1:]:
        z = list(readseries("GEO/GSE" + p))
        print(
            p,
            len(z),
            [
                (k, v[:46])
                for k, v in z[0].items()
                if k
                not in [
                    "status",
                    "title_long",
                    "submission_date",
                    "contact_name",
                    "contact_city",
                    "contact_email",
                    "contact_country",
                    "contact_address",
                    "contact_institute",
                    "last_update_date",
                    "type",
                    "channel_count",
                    "contact_state",
                    "contact_department",
                    "contact_laboratory",
                    "contact_zip/postal_code",
                    "contact_phone",
                    "extract_protocol_ch1",
                    "molecule_ch1",
                    "growth_protocol_ch1",
                    "treatment_protocol_ch1",
                    "taxid_ch1",
                    "description",
                    "data_processing",
                    "data_row_count",
                    "instrument_model",
                    "library_strategy",
                    "library_source",
                    "library_selection",
                    "relation",
                    "platform_id",
                    "biosample",
                    "supplementary_file_1",
                    "organism_ch1",
                ]
            ],
            flush=True,
        )
