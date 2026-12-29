from hlib import *
import concurrent.futures as cf

src = rows("""select distinct v.project,v.name,v.file_id,m.url,v.original_path,v.expected_bytes from v_project_files v join manifest m using(file_id)
 where v.project in ('GEO/GSE197546','GEO/GSE317366','GEO/GSE237120','GEO/GSE347797','GEO/GSE206621','GEO/GSE202011','PRIDE/PXD055509','PRIDE/PXD007535','PRIDE/PXD043901') or v.name='aifi_altra_sound-life_olink.csv'
 order by 1,2""")
assert len(src) > 0


def once(z):
    code, n, f, url, src, size = z
    if n.endswith((".dcc.gz", "json.gz")):
        return
    target = local(n)
    if not target.exists():
        with open(src, "rb") as inp, target.with_suffix(".tmp").open("wb") as out:
            while part := inp.read(524288):
                out.write(part)
        assert target.with_suffix(".tmp").stat().st_size == size
        target.with_suffix(".tmp").replace(target)
    assert target.stat().st_size == size
    with open(target, "rb") as f0:
        sha = hashlib.file_digest(f0, "sha256").hexdigest()
    return (code, n, f, url, size, sha)


with cf.ThreadPoolExecutor(6) as ex:
    items = [z for z in ex.map(once, src) if z]
write("sources.tsv", "project filename file_id url bytes sha256", items)
print(collections.Counter(a[0] for a in items), sum(a[4] for a in items))
