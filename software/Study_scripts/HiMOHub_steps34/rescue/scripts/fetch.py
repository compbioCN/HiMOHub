import urllib.request as req, urllib.parse as up, sys, hashlib, pathlib, time, concurrent.futures


def get(args):
    name, url = args
    p = pathlib.Path("sources") / name
    try:
        if not p.exists():
            with req.urlopen(
                req.Request(url, headers={"User-Agent": "Mozilla/5.0"}), timeout=28
            ) as f:
                b = f.read(64 * 1024**2)
            assert len(b) < 64 * 1024**2
            p.write_bytes(b)
        b = p.read_bytes()
        print(name, url, len(b), hashlib.sha256(b).hexdigest(), sep="\t", flush=True)
    except Exception as e:
        print(name, url, "FAILED", str(e), sep="\t", flush=True)


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        list(
            pool.map(
                get,
                [
                    (
                        p + ".xml",
                        "https://www.ebi.ac.uk/europepmc/webservices/rest/" + p + "/fullTextXML",
                    )
                    for p in [
                        "PMC7275086",
                        "PMC11960548",
                        "PMC13019963",
                        "PMC8409132",
                        "PMC11830620",
                    ]
                ]
                + [
                    (
                        "PMC7275086.zip",
                        "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7275086/supplementaryFiles?includeInlineImage=false",
                    )
                ],
            )
        )
    for i, q in [
        ("nmo", '("neuromyelitis" OR "NMOSD" OR "Devic syndrome" OR "NMO-IgG")'),
        (
            "oc",
            '("oral candidiasis" OR "oral candidosis" OR "denture stomatitis" OR "oropharyngeal candidiasis" OR "oral thrush" OR "oral Candida" OR "candidal stomatitis")',
        ),
    ]:
        get(
            (
                i + ".json",
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&retmode=json&retmax=200&term="
                + up.quote(q + ' AND "Homo sapiens"[Organism] AND gse[ETYP]'),
            )
        )
        time.sleep(1)
