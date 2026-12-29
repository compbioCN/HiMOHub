from common import *
import numpy as np

samples = list(read("samples.tsv"))


def sget(k):
    return [x for x in samples if x["source"] == k]


def get(k):
    g = (dk / (k + ".genes")).read_text().splitlines()
    a = np.fromfile(dk / (k + ".bin"), dtype="<f4").reshape((-1, len(g))).astype(float)
    assert len(a) == len(sget(k)) and np.allclose(a.mean(1), 50)
    return np.array(g), a


train = cohorts[:2]
