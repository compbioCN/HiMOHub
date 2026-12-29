from p_scan import *


def show(ks):
    for r in files:
        k, t, p = r["code"], r["name"], r["p"]
        if k not in ks:
            continue
        if t.endswith((".xlsx", ".XLSX")):
            if k in ["PXD026189"] and "12" not in t:
                continue
            if k in ["OMIX004638", "PXD039847"] and ("01" not in t and "lowMW" not in t):
                continue
            if k in ["PXD069517"] and "Patient" in t:
                continue
            print(k, t, flush=True)
            try:
                w = book(p)
                for j, s in enumerate(w.worksheets):
                    if j > 1 and k not in ["JCI165616", "PXD028922"]:
                        break
                    print(s.title, s.max_row, s.max_column, flush=True)
                    s.reset_dimensions()
                    for n, b in enumerate(itertools.islice(s.values, 3)):
                        print("|".join(str(x)[:40] if x is not None else "" for x in b)[:200])
            except Exception as ex:
                print(ex)
        if t.endswith((".csv", ".tsv")) and k not in ["PXD061849"]:
            print(t)
            for a in itertools.islice(open(p, errors="replace"), 5):
                print(a.strip()[:240])


if __name__ == "__main__":
    show(sys.argv[1:])
