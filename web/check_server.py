"""Exercise the portal on loopback using read-only requests and no credentials."""

import argparse
import csv
import http.client
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAGES = (
    "/datasets",
    "/study?id=68",
    "/research",
    "/diseases",
    "/downloads",
    "/documentation",
    "/statistics",
    "/spatial-protein",
    "/analysis",
    "/gene",
    "/spatial",
)
QUERIES = (
    "/api/sc30?view=status",
    "/api/extra30?tab=status",
    "/api/mx31?view=inventory",
    "/api/spatial30?view=list",
    "/api/mx31?view=coverage",
    "/api/extra30?tab=survival&list=1&cohort=GSE169360",
    "/api/browse30/inventory200",
    "/api/browse30/catalog",
    "/api/browse30/assets",
    "/api/landscape",
    "/mapping/atlas.json",
    "/api/omics14?view=index",
    "/workspace/reference.json",
)
DOWNLOADS = (
    "/v30/HiMOHub30_projects.tsv",
    "/v30/HiMOHub30_groups.tsv",
    "/workspace/examples/bulk.tsv",
    "/workspace/clusters.tsv",
)
BLOCKED = "/v30/HiMOHub_main27.pdf"


def targets():
    types = {
        "script": "javascript",
        "style": "text/css",
        "template": "text/html",
        "image": "image/",
    }
    with (HERE / "frontend.tsv").open(encoding="utf-8", newline="") as stream:
        routes = {
            row["route"]: types.get(row["kind"], "")
            for row in csv.DictReader(stream, delimiter="\t")
        }
    # The wheel endpoint extracts the script embedded in the archived HTML.
    routes["/wheel19.js"] = "javascript"
    routes.update(dict.fromkeys(PAGES, "text/html"))
    routes.update(dict.fromkeys(QUERIES, "application/json"))
    routes.update(dict.fromkeys(DOWNLOADS, "tab-separated-values"))
    routes["/api/browse30/brief?id=0"] = "image/png"
    routes["/v30/HiMOHub30.xlsx"] = "spreadsheetml.sheet"
    routes[BLOCKED] = ""
    return routes


def check(port, route, mime):
    client = http.client.HTTPConnection("127.0.0.1", port, timeout=45)
    try:
        client.request("GET", route)
        response = client.getresponse()
        body = response.read()
        media = response.getheader("Content-Type", "")
        if route == BLOCKED:
            if response.status != 404:
                raise ValueError(f"expected 404, received {response.status}")
            return
        if response.status != 200 or not body or mime not in media:
            raise ValueError(f"received HTTP {response.status}, {len(body)} bytes, {media}")
        if route in QUERIES:
            content = json.loads(body)
            if not content or isinstance(content, dict) and content.get("error"):
                raise ValueError("empty response or API error")
            if route == "/api/browse30/catalog" and len(content["rows"]) != 2998:
                raise ValueError("unexpected assay count")
            if route == "/api/landscape":
                counts = [len(content[key]) for key in ("labels", "classes", "clusters")]
                if counts != [85, 33, 176]:
                    raise ValueError(f"unexpected program, class and display-label counts {counts}")
        if route.endswith(".xlsx") and not body.startswith(b"PK"):
            raise ValueError("invalid workbook header")
        if mime == "image/png" and not body.startswith(b"\x89PNG"):
            raise ValueError("invalid image header")
    finally:
        client.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=18780)
    args = parser.parse_args()
    failures = []
    routes = targets()
    for route, mime in routes.items():
        try:
            check(args.port, route, mime)
        except (ValueError, KeyError, TypeError, OSError, http.client.HTTPException) as error:
            failures.append(f"{route}  {error}")
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"Verified {len(routes) - 1} routes and the manuscript download exclusion.")


if __name__ == "__main__":
    main()
