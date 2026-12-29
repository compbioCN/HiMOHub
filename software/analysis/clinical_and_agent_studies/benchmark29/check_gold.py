"""Offline verification and exact matching for the frozen V29 internal tool-plan benchmark."""

import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
from oracle import HERE, BASE, build, source


def load(path):
    with Path(path).open(encoding="utf8") as handle:
        rows = [json.loads(s) for s in handle if s.strip()]
    byid = {r["id"]: r for r in rows}
    if len(rows) != len(byid):
        raise ValueError(f"Duplicate prediction or reference id in {path}")
    return byid


def agrees(gold, got, exact_keys=False):
    if isinstance(gold, dict):
        return (
            isinstance(got, dict)
            and (not exact_keys or got.keys() == gold.keys())
            and all(k in got and agrees(v, got[k], exact_keys) for k, v in gold.items())
        )
    if isinstance(gold, list):
        return (
            type(got) == list
            and len(gold) == len(got)
            and all(agrees(a, b, exact_keys) for a, b in zip(gold, got))
        )
    if type(gold) == float:
        return (
            type(got) in (float, int)
            and math.isfinite(got)
            and math.isclose(gold, got, rel_tol=1e-6, abs_tol=1e-10)
        )
    return type(got) == type(gold) and gold == got


def verify():
    for row in (HERE / "freeze.sha256").read_text().splitlines():
        digest, f = row.split(maxsplit=1)
        if digest != hashlib.sha256((HERE / f).read_bytes()).hexdigest():
            raise ValueError("Modified frozen file " + f)
    if source != json.loads((HERE / "source_hashes.json").read_text()):
        raise ValueError("Source snapshot mismatch")
    questions = load(HERE / "questions.jsonl")
    keys = load(HERE / "key.jsonl")
    q, r = build()
    if list(questions.values()) != q or not agrees(list(keys.values()), r, True):
        raise ValueError("Oracle mismatch")
    return questions, keys


def canonical(step):
    return json.dumps(step, ensure_ascii=False, sort_keys=True, allow_nan=False)


def score(gold, pred, plans_only=False):
    if pred is None:
        return "missing", 0, None if plans_only else 0
    steps = pred.get("plan")
    if not isinstance(steps, list) or not all(isinstance(step, dict) for step in steps):
        return "malformed", 0, None if plans_only else 0
    want = [canonical(step) for step in gold["plan"]]
    try:
        got = [canonical(step) for step in steps]
    except ValueError:
        return "malformed", 0, None if plans_only else 0
    if sorted(want) != sorted(got):
        return "plan_mismatch", 0, None if plans_only else 0
    if plans_only:
        return "plan_ok", 1, None
    results = pred.get("results")
    if not isinstance(results, list) or len(results) != len(got):
        return "missing_results", 1, 0
    order = dict(zip(got, results))
    if not all(agrees(item, order[k]) for k, item in zip(want, gold["expected"])):
        return "result_mismatch", 1, 0
    return "ok", 1, 1


def evaluate(questions, keys, preds, plans_only=False):
    unknown = set(preds).difference(keys)
    if unknown:
        raise ValueError("Unknown prediction ids " + str(sorted(unknown)))
    rows = []
    for tid, q in questions.items():
        status, a, b = score(keys[tid], preds.get(tid), plans_only)
        rows.append(
            dict(
                id=tid,
                group=q["group"],
                lang=q["lang"],
                status=status,
                plan_ok=a,
                results_ok=b,
                correct=a if plans_only else b,
            )
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pred", type=Path, help="JSONL prediction file")
    parser.add_argument("--out", type=Path, help="Optional path for a task-level TSV")
    parser.add_argument(
        "--plans-only",
        action="store_true",
        help="Score plans only, without claims about output values.",
    )
    args = parser.parse_args()
    if not args.pred and (args.out or args.plans_only):
        parser.error("--out and --plans-only require --pred")
    questions, keys = verify()
    print("Frozen files and independent recalculation verified", len(keys), "tasks")
    if args.pred:
        rows = evaluate(questions, keys, load(args.pred), args.plans_only)
        if args.out:
            if args.out.resolve().parent == HERE and args.out.suffix != ".tsv":
                parser.error("Use a .tsv output filename in the benchmark directory")
            with args.out.open("w", encoding="utf8", newline="") as out:
                writer = csv.DictWriter(
                    out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                writer.writerows(rows)
        print(
            "Correct",
            sum(row["correct"] for row in rows),
            "of",
            len(rows),
            "(plan only)" if args.plans_only else "(plan and expected fields)",
        )
        print(dict(Counter(row["status"] for row in rows)))


if __name__ == "__main__":
    main()
