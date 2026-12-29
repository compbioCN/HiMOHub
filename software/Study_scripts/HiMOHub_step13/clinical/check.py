from style import *
from matplotlib.collections import PathCollection


def check(p):
    hazards = []
    for a in p.fig.axes:
        for ix in a.collections:
            if isinstance(ix, PathCollection):
                q = ix.get_offsets()
                xmin, xmax = sorted(a.get_xlim())
                ymin, ymax = sorted(a.get_ylim())
                outside = (q[:, 0] < xmin) | (q[:, 0] > xmax) | (q[:, 1] < ymin) | (q[:, 1] > ymax)
                if outside.any():
                    hazards.append(ix)
                    print(
                        p.name,
                        a.get_xlabel(),
                        a.get_ylabel(),
                        len(q),
                        outside.sum(),
                        q[outside][:4],
                    )
        for ix in a.images:
            z = ix.get_array()
            low, up = ix.get_clim()
            if z.min() < low or z.max() > up:
                hazards.append(ix)
                print(
                    "Image clip", p.name, a.get_xlabel(), a.get_ylabel(), z.min(), z.max(), low, up
                )
    assert not hazards, p.name


Page.save = check
import gut, tx, cross, extra

for fn in [gut.F6, tx.F7, cross.S10, extra.S9]:
    fn()
