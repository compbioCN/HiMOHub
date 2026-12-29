from design import read, write
from pathlib import Path
import json

notes = {
    "326253": "EBV epithelial tumor model",
    "326252": "EBV epithelial tumor model",
    "296481": "oral tumor interaction model",
    "225460": "APS-1 cohort. No explicit candidiasis contrast identified",
    "169278": "oral carcinoma model",
    "133603": "APS-1 susceptibility study. No explicit candidiasis contrast identified",
    "56091": "cell model",
    "291954": "cell model",
    "271586": "47 longitudinal observations with no confirmed pairing key. Existing descriptive only",
    "242232": "antigen-specific T cell study. No verified donor-resolved NMOSD contrast",
    "246608": "mouse model",
    "186508": "neutrophil study. No verified donor-resolved NMOSD contrast",
    "133028": "one NMO participant",
}
out = []
for i in ["nmo", "oc"]:
    z = json.load(open("sources/" + i + ".summary"))["result"]
    for uid in z["uids"]:
        v = z[uid]
        g = str(int(uid) - 200000000)
        out.append(dict(query=i, project="GEO/GSE" + g, title=v["title"], screening_note=notes[g]))
write("geo_screen.tsv", out)
