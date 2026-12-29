"""GSE20881 response comparison. No additional estimates or external requests."""

from pathlib import Path
from functools import wraps
from urllib.parse import urlencode
import json, re, hashlib

D = Path(__file__).resolve().parent
BASE = D.parents[1] / "HiMOHub_step304/public/matrix44.js"
KEY = "m1073_700da58c89f0"
FIELDS = ("Response", "Response · colon", "Response · ileum")
SITES = ("all", "colon", "ileum")
TOTALS = (13575, 13566, 13529)
DESIGN = ((27, 16, 56, 30), (25, 14, 46, 24), (10, 6, 10, 6))
ARMS = ("responder", "non_responder")
MIN = 3


def read():
    data = (D / "reason326.json").read_bytes()
    if (
        hashlib.sha256(data).hexdigest()
        != "43a291aff8b100bf01b593299167c9a05a5a799a08d93a0251ff15137a1ae798"
    ):
        raise ValueError("Verify the anonymized GSE20881 coverage data.")
    items = json.loads(data)
    if len(items) != 75 or len({g.upper() for g in items}) != 75:
        raise ValueError("Check the response gene catalog.")
    for gene, by_site in items.items():
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,38}", gene) or len(by_site) != 3:
            raise ValueError("Unexpected gene or scope.")
        for sample, design in zip(by_site, DESIGN):
            if len(sample) != 4 or any(
                type(x) is not int or x < 0 or x > n for x, n in zip(sample, design)
            ):
                raise ValueError("Unexpected observation count.")
            a, b, x, y = sample
            if a > x or b > y:
                raise ValueError("Too many donor codes.")
    if any(
        sum(min(v[i][:2]) < MIN for v in items.values()) != 13604 - total
        for i, total in enumerate(TOTALS)
    ):
        raise ValueError("Reconcile untested rows with the response tests.")
    return items


def enrich(z, items):
    """Augment confirmed missing-test rows. Ignore unrelated registries and all free text."""
    names = z.get("gene")
    if not isinstance(names, str) or names not in items or type(z.get("reverse")) is not bool:
        return z
    rev = z["reverse"]
    a, b = ARMS[::-1] if rev else ARMS
    for r in z.get("rows", ()):
        if r.get("effect_status") != "untestable" or r.get("field") not in FIELDS:
            continue
        i = FIELDS.index(r["field"])
        n1, n2, b1, b2 = items[names][i]
        d1, d2, c1, c2 = DESIGN[i]
        if rev:
            n1, n2, b1, b2, d1, d2, c1, c2 = n2, n1, b2, b1, d2, d1, c2, c1
        expect = dict(
            project="GSE20881",
            key=KEY,
            idx=1073,
            site=SITES[i],
            gene=names,
            reverse=rev,
            group1=a,
            group2=b,
            paired=False,
            method="Welch t test",
            test_unit="donor codes",
            design_n1=d1,
            design_n2=d2,
            biopsies1=c1,
            biopsies2=c2,
            bh_tests=TOTALS[i],
            observed_n1=n1,
            observed_n2=n2,
            **dict.fromkeys(("test_n1", "test_n2", "effect", "lo", "hi", "p", "q")),
        )
        if min(n1, n2) >= MIN or any(k not in r or r[k] != v for k, v in expect.items()):
            continue
        origin = "/assay?" + urlencode(
            dict(
                idx=1073,
                key=KEY,
                selected=KEY,
                field=FIELDS[i],
                mode="contrast",
                level="gene",
                a=a,
                b=b,
            )
        )
        if r.get("url") != origin:
            continue
        r.update(
            url=origin + "&" + urlencode(dict(find74=names)),
            minimum_donor_codes_per_group=MIN,
            observed_biopsies1=b1,
            observed_biopsies2=b2,
            untestable_reason="Fewer than three measured donor codes in at least one group",
        )
    return z


def install(donors321):
    # Only S321 response summaries are changed. No agent routing or shared query hooks.
    if getattr(donors321, "_reason326", False):
        return
    items = read()
    old = donors321.lookup

    @wraps(old)
    def lookup(gene, reverse=False):
        return enrich(old(gene, reverse), items)

    donors321.lookup = lookup
    donors321._reason326 = True


def matrix(js):
    anchor = " function local302(z,write){"
    if "function reason326(" in js:
        return js
    patch = (
        (D / "reason326.js")
        .read_text()
        .replace("null/*ANONYMOUS326*/", json.dumps(read(), separators=(",", ":")))
    )
    changes = [
        (anchor, patch + " function local302(z,write,args){"),
        (
            "if(id===ticket&&host.isConnected&&(!q||share302()))address74(q)\n     }):null",
            "if(id===ticket&&host.isConnected&&(!q||share302()))address74(q)\n     },args):null",
        ),
        (
            "     let previous\n     f.addEventListener('input',event=>{",
            "     const info326=reason326(root,table,z,args)\n     let previous=info326?null:undefined\n     f.addEventListener('input',event=>{",
        ),
        (
            """       table.exactRows225=match?.rows||null
       if(match===previous)return
       previous=match
       write(match?.name||'')""",
            """       const missing=info326?.(event.isComposing?'':text,match)
       table.exactRows225=missing?[]:match?.rows||null
       const next=missing||match
       if(next===previous)return
       previous=next
       write(missing||match?.name||'')""",
        ),
    ]
    for old, new in changes:
        if js.count(old) != 1:
            raise ValueError("Recheck matrix44 comparison search integration.")
        js = js.replace(old, new)
    return js


def build(out, src=BASE):
    (Path(out) / "matrix44.js").write_text(matrix(Path(src).read_text()))
