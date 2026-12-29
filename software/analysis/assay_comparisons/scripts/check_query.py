from base import *
import subprocess

c = db(ROOT / "assay_comparisons.sqlite")


def run(k):
    return json.loads(subprocess.check_output([sys.executable, "scripts/query.py", *k.split()]))[
        "results"
    ]


assert len(run("coverage --limit 60")) == 60
assert run("coverage --disease 口腔念珠菌病")[0]["disease_id"] == "08.08"
assert run("models --project PMC7275086")[0]["n1"] == 26
assert run("registry --project GSE6012")
assert run("integration --gene LAPTM5")["kidney"][0]["q"] < 0.05
assert len(run("candidates --limit 500")) == 104
assert run("genetics --gene IL6")
assert run("methyl --feature cg17496887 --limit 1")
assert run("methyl --gene S100A9 --disease 06.01 --limit 2")
assert run("evidence --gene IL15 --disease 09.02")
assert not run("evidence --gene UNKNOWN_gene_himohub")
print("11 query tests PASS", flush=True)
assert c.execute("pragma quick_check").fetchone()[0] == "ok"
print("SQLite quick_check PASS")
