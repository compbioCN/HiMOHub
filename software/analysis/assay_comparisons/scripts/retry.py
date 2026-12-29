from qfetch import *
import re

bad = set(re.findall(r"ERR (base|interaction) (\d+) ", Path("logs/qfetch.log").read_text()))
sel = [
    dict(x, complete_range="0")
    for x in small()
    if ((x["archive"], str(x["number"])) in bad or "--all" in sys.argv)
    and not (out / (x["archive"] + str(x["number"]) + ".gz")).exists()
]
print(len(sel), flush=True)
with cf.ThreadPoolExecutor(4) as pool:
    list(pool.map(take, sel))
print("after", len(list(out.glob("*.gz"))))
