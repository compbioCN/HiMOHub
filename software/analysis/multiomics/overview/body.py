from art14 import *

fig, ax = plt.subplots(figsize=(3.4, 7.6))
fig.subplots_adjust(0, 0, 1, 1)
import collections

anatomical(ax, collections.defaultdict(str))
for t in list(ax.texts):
    t.remove()
for t in list(ax.lines):
    t.remove()
for t in list(ax.patches):
    if isinstance(t, Ellipse) and abs(t.width - 1.05) < 0.001:
        t.remove()
ax.set(xlim=(25, 63), ylim=(72, 0))
fig.savefig(HERE / "portal/public/anatomy.png", transparent=True, dpi=190)
