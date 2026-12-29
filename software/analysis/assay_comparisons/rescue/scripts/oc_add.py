from fetch import *
import json, re

s3 = "https://pmc-oa-opendata.s3.amazonaws.com/"
import os


def add_all(i):
    get((i + ".listing", s3 + "?list-type=2&prefix=" + i + "."))
    p = pathlib.Path("sources") / (i + ".listing")
    if p.exists():
        for obj in re.findall("<Key>([^<]+)</Key>", p.read_text()):
            if obj.endswith((".xml", ".xlsx", ".xls", ".zip", ".docx", ".doc", ".csv", ".tsv")):
                get((obj.split("/")[1], s3 + obj))


with concurrent.futures.ThreadPoolExecutor(4) as pool:
    jobs = [pool.submit(add_all, i) for i in ["PMC8418087"]]
    get(
        (
            "OT_id.json",
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pmc&retmode=json&term=10.1371%2Fjournal.pone.0284043%5BDOI%5D",
        )
    )
    res = json.load(open("sources/OT_id.json"))["esearchresult"]["idlist"]
    if len(res) == 1:
        add_all("PMC" + res[0])
