from source import *

T = Counter()
for x in read("core/index.tsv"):
    T[x["project"]] += int(x["retained"])
for p, n in T.most_common():
    r = projects[p]
    print(p[:14], n, r["registered"], r["title"][:80], sep="\t")
