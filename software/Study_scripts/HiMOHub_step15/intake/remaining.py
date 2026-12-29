from extras import *

d = files().query(
    "category=='result' and not excluded and idx in [1720,1738,1755,1786,1796,1807,1813]"
)
with ThreadPoolExecutor(3) as p:
    list(p.map(lambda r: job(r, extra), d.sort_values("expected_bytes").itertuples()))
