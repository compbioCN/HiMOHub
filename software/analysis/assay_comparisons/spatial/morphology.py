from common import *
from PIL import Image
import zipfile, io
from scipy.ndimage import sobel
from scipy.stats import spearmanr

out = []
imageqa = []
p = "GEO/GSE283945"
for v in sourceids(p, ".zip"):
    with zipfile.ZipFile(toid(v)) as f:
        take = lambda k: next(z for z in f.namelist() if z.endswith("/" + k))
        if not any(z.endswith("tissue_hires_image.png") for z in f.namelist()):
            continue
        raw = (
            np.asarray(
                Image.open(io.BytesIO(f.read(take("tissue_hires_image.png")))).convert("RGB")
            )
            / 255
        )
        sc = json.loads(f.read(take("scalefactors_json.json")))
        h = sc["tissue_hires_scalef"]
        radius = max(2, int(sc["spot_diameter_fullres"] * h / 2))
        spots = list(csv.reader(io.TextIOWrapper(f.open(take("tissue_positions_list.csv")))))
        H, W = raw.shape[:2]
        luma = raw @ np.array([0.2126, 0.7152, 0.0722])
        edge = np.hypot(sobel(luma, 0), sobel(luma, 1)) / 8
        local = []
        Y, X = np.mgrid[-radius : radius + 1, -radius : radius + 1]
        inside = Y**2 + X**2 <= radius**2
        Y = Y[inside]
        X = X[inside]
        for s in spots:
            if s[1] != "1":
                continue
            y, x = (round(float(b) * h) for b in s[4:6])
            if y < radius or y >= H - radius or x < radius or x >= W - radius:
                continue
            block = luma[y + Y, x + X]
            local.append(
                [
                    p,
                    v["file_id"],
                    s[0],
                    s[2],
                    s[3],
                    x,
                    y,
                    radius,
                    block.mean(),
                    block.std(),
                    edge[y + Y, x + X].mean(),
                ]
            )
        arr = np.array([a[-3:] for a in local])
        imageqa.append(
            [
                p,
                v["name"].split("_")[0],
                v["file_id"],
                W,
                H,
                sum(s[1] == "1" for s in spots),
                len(local),
                *np.median(arr, axis=0),
            ]
        )
        out.extend(local)
write(
    "image_qc.tsv",
    "project gsm file_id width height in_tissue full_spots median_luma median_sd median_edge",
    imageqa,
)
write("image_spots.tsv.gz", "project file_id barcode row col x y radius luma sd edge", out)
print(len(imageqa), len(out))
