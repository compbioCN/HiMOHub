from fetch import *
import json, re

s3 = "https://pmc-oa-opendata.s3.amazonaws.com/"


def file_list(i):
    get((i + ".listing", s3 + "?list-type=2&prefix=" + i + "."))
    p = pathlib.Path("sources") / (i + ".listing")
    if p.exists():
        for obj in re.findall("<Key>([^<]+)</Key>", p.read_text()):
            if obj.endswith((".xml", ".xlsx", ".xls", ".zip")):
                get((obj.split("/")[1], s3 + obj))


with concurrent.futures.ThreadPoolExecutor(5) as pool:
    jobs = [
        pool.submit(file_list, i)
        for i in [
            "PMC9786753",
            "PMC7275086",
            "PMC11960548",
            "PMC13019963",
            "PMC8409132",
            "PMC11830620",
        ]
    ]
    for i in ["nmo", "oc"]:
        ids = json.load(open(f"sources/{i}.json"))["esearchresult"]["idlist"]
        if ids:
            get(
                (
                    i + ".summary",
                    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&retmode=json&id="
                    + ",".join(ids),
                )
            )
        time.sleep(1)
