from base import *
import time

src = Path(os.environ["SC_CACHE"]) / "gpl450.soft.gz"


def gen():
    with gzip.open(src, "rt", errors="replace") as f:
        for s in f:
            if s.startswith("!platform_table_begin"):
                break
        h = next(f).rstrip().split("\t")
        for s in f:
            if s.startswith("!platform_table_end"):
                return
            if not s.startswith("cg"):
                continue
            a = s.rstrip("\r\n").split("\t")
            if a[11] not in set(map(str, range(1, 23))) or a[18] or not a[12].isdigit():
                continue
            yield dict(
                probe=a[0],
                chr37=a[11],
                pos37=a[12],
                symbol="|".join(sorted(set(a[21].split(";")) - {""})),
                region="TSS"
                if set(a[23].split(";")) & {"TSS200", "TSS1500"}
                else "body_other"
                if a[21]
                else "unassigned",
                island=a[25],
            )
        raise ValueError("no platform end")


for trial in range(9):
    try:
        write("methyl/autosome.tsv", gen())
        assert sum(1 for _ in rows("methyl/autosome.tsv")) > 350000
        break
    except EOFError:
        time.sleep(12)
else:
    raise ValueError("Incomplete platform annotation")
