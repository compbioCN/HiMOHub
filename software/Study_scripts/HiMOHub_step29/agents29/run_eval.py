import random, json, time, concurrent.futures as cf
from pathlib import Path
from engine29 import process

d = Path(__file__).resolve().parents[1]
pool = d / "review/eval"
pool.mkdir(exist_ok=True)
items = [json.loads(row) for row in (d / "benchmark29/questions.jsonl").read_text().splitlines()]
assert len({x["id"] for x in items}) == len(items) == 120
modes = ["rules", "single", "team"]
rnd = random.Random(290122)
rnd.shuffle(items)
done = set()
for m in modes:
    f = pool / (m + ".jsonl")
    if f.exists():
        done.update((m, json.loads(row)["id"]) for row in f.read_text().splitlines())
jobs = []
for row in items:
    for m in rnd.sample(modes, len(modes)):
        if (m, row["id"]) not in done:
            jobs.append((m, row["id"], row["question"]))
t0 = time.monotonic()


def go(j):
    m, i, q = j
    return dict(id=i, **process(q, m))


with cf.ThreadPoolExecutor(max_workers=5) as t:
    for num, f in enumerate(cf.as_completed([t.submit(go, j) for j in jobs]), start=1):
        res = f.result()
        with (pool / (res["mode"] + ".jsonl")).open("a") as dest:
            dest.write(json.dumps(res, ensure_ascii=False, allow_nan=False) + "\n")
        if num % 10 == 0:
            print(num, len(jobs), round(time.monotonic() - t0))
print("Finished", len(jobs))
