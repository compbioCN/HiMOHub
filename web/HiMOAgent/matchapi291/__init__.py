"""Compare correlations on identical observations when a program member is omitted."""

from functools import wraps
import joint291, leave288, sensitivity288


class MatchedScores:
    matches = staticmethod(leave288.matches)

    @staticmethod
    def adjust(svc, d, z):
        reduced = leave288.adjust(svc, d, z)
        z["_joint291"] = joint291.reconcile(svc, d, z, reduced)
        return reduced


def install(cached, agent):
    if getattr(agent, "_matched291", False):
        return
    if not getattr(agent, "_check288", False):
        raise RuntimeError("Install sensitivity288 first.")
    original = sensitivity288.summary
    previous = sensitivity288.reply

    @wraps(original)
    def summary(svc, d, z):
        # Private copy and delayed token publication keep concurrent requests isolated.
        local = dict(z)
        token = local.pop("profile284", None)
        output = original(svc, d, local)
        for row in output["rows"]:
            row.update(local["_joint291"][row["arm"]])
        if token:
            api = sensitivity288.profile284
            with api.lock:
                expiry, rec = api.store.get(token, (0, None))
                if rec and expiry > sensitivity288.time.monotonic():
                    url = (
                        rec["url"]
                        + "&"
                        + sensitivity288.urlencode(dict(without288=output["meta"]["gene"]))
                    )
                    rec.update(check288=dict(output), url=url)
                    output.update(profile284=token, url=url)
        return output

    @wraps(previous)
    def reply(q, history, chart, rec):
        obj = previous(q, history, chart, rec)
        changed = [v for v in rec["check288"]["rows"] if v.get("joint_changed")]
        if not changed or not obj.get("records"):
            return obj
        zh = obj["scope"]["zh"]

        def tr(c, e):
            return c if zh else e

        def num(x):
            return "–" if x is None else f"{x:.4g}"

        def matched(v):
            n = v["joint_n"]
            k = v["joint_columns"]
            units = (
                tr("位供者", " donors") if v["unit"] == "donor" else tr("次测量", " measurements")
            )
            return (
                v["arm"]
                + tr(f" 同一批 {k} 列，{n}{units}", f" on the same {k} columns, {n}{units}")
                + " · ρ "
                + num(v["joint_before_rho"])
                + " → "
                + num(v["joint_after_rho"])
            )

        obj["result"]["answer"] += " " + matched(changed[0]) + tr("。", ".")
        ev = obj["result"]["evidence"][0]
        ext = " · ".join(matched(v) for v in changed[1:3])
        if ext:
            obj["records"][0]["finding"] = ev["text"] = ev["text"] + " · " + ext
        return obj

    sensitivity288.leave288 = MatchedScores
    sensitivity288.summary = summary
    sensitivity288.reply = reply
    agent._matched291 = True


def build(out):
    import matched291

    matched291.build(out)
