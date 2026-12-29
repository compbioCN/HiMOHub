"""Original compact illustrations in panel coordinates."""

from himofig import *
from matplotlib.patches import Circle, Ellipse, Polygon
from math import sin, cos, pi


def line(a, x, y, c, w=0.62):
    a.plot(x, y, color=c, lw=w, solid_capstyle="round", solid_joinstyle="round", zorder=2)


def oval(a, x, y, w, h, c, stroke="none", theta=0, lw=0.42):
    a.add_patch(Ellipse((x, y), w, h, angle=theta, fc=c, ec=stroke, lw=lw, zorder=2))


def chip(a, x, y):
    t = np.linspace(0, pi * 2, 130)
    for rad, bg, edge in [(3.55, "#ADD9CB", "#3D8F81"), (3.19, "#E0F2EC", "#88B8AC")]:
        u = x + rad * np.cos(t) * (1 + 0.025 * np.cos(7 * t))
        v = y + rad * np.sin(t) * (1 + 0.025 * np.cos(7 * t))
        a.add_patch(
            Polygon(np.column_stack([u, v]), facecolor=bg, edgecolor=edge, lw=0.55, zorder=2)
        )
    oval(a, x - 0.72, y - 0.12, 4.13, 3.23, "#9F99CF", "#766BB2", -37)
    oval(a, x - 1.31, y - 0.54, 1.43, 1.07, "#DAD2EA")
    oval(a, x - 0.11, y + 0.09, 0.71, 0.71, "#7069B1")
    for j in range(5):
        theta = -0.96 + j * 0.47
        oval(
            a, x + 2.32 * cos(theta), y + 2.32 * sin(theta), 0.98, 0.37, TEAL, theta=theta * 57 + 88
        )
    # Cell-surface receptors and bound antibodies
    for theta in [-2.45, -0.98, 0.04, 1.24, 2.21]:
        u = np.array([cos(theta), sin(theta)])
        v = np.array([-u[1], u[0]])

        def plot(q, r, c, w):
            m = np.array([x, y]) + u * q[0] + v * q[1]
            n = np.array([x, y]) + u * r[0] + v * r[1]
            line(a, [m[0], n[0]], [m[1], n[1]], c, w)

        plot((3.1, 0), (3.93, 0), "#276D9F", 0.96)
        for z in [-1, 1]:
            plot((3.93, 0), (4.8, z * 0.74), "#276D9F", 1.06)
        if theta in [-0.98, 0.04]:
            for z in [-1, 1]:
                plot((5.3, 0), (4.4, 0.68 * z), RED, 1.15)
            plot((5.22, 0), (5.52, 0), RED, 1.05)
            oval(a, x + u[0] * 5.61, y + u[1] * 5.61, 0.98, 0.98, "#F5BC6E", "#B37B3C")


def cytometer(a, x, y):
    for off in [-3.7, 3.7]:
        line(a, [x + off, x + off], [y - 3.55, y + 3.55], "#44647C", 0.66)
    # Signal populations as a schematic cytometry plot.
    line(a, [x - 3.7, x + 3.7], [y + 3.55] * 2, "#44647C", 0.66)
    t = np.linspace(-pi, pi, 90)
    for u, v, w, k, c in [
        (-1.53, 1.54, 1.37, 0.86, TEAL),
        (1.4, -1.41, 1.28, 1.01, PURPLE),
        (0.5, 0.42, 1.45, 0.66, BLUE),
    ]:
        for f in [0.36, 0.7, 1.0]:
            line(
                a,
                x + u + f * w * np.cos(t),
                y + v + f * k * np.sin(t) - 0.27 * f * w * np.cos(t),
                c,
                0.54,
            )


def histones(a, x, y):
    # Two rows of modified nucleosomes connected along a continuous DNA fibre.
    u = np.linspace(-10.65, 10.65, 240)
    line(a, x + u, y + 1.17 + 0.44 * np.sin(1.3 * u), BLUE, 0.89)
    line(a, x + u, y + 1.77 + 0.44 * np.sin(1.3 * u), "#61B0B8", 0.59)
    for j, t in enumerate([-6.6, 0.0, 6.6]):
        v = y + 1.28 + 0.45 * np.cos(t)
        for du, z, cc in [
            (-1.04, -0.99, "#BAACDE"),
            (0.96, -0.89, "#A297D0"),
            (-1.04, 0.75, "#9A8CCA"),
            (0.96, 0.72, "#8D80B8"),
        ]:
            oval(a, x + t + du, v + z, 2.94, 2.76, cc, "#746AAF")
        tt = np.linspace(-2.61, 2.61, 44)
        for s in [-0.81, 0.02, 0.84]:
            r = v + 0.59 * np.cos(0.63 * tt) - 0.22 * tt + s
            line(a, x + t + tt, r, "#3D7298", 1.32)
            line(a, x + t + tt, r - 0.09, "#96D8DE", 0.57)
        for k in [-1, 1]:
            line(
                a,
                x + t + k * np.array([0.7, 0.8, 0.58, 1.38, 2]),
                v + np.array([-1.3, -2.56, -3.38, -3.9, -3.92]),
                "#8366AB",
                0.84,
            )
            oval(
                a,
                x + t + k * 2,
                v - 3.99,
                1.68,
                1.68,
                [GOLD, "#E78864", TEAL][(k + j) % 3],
                "#885F65",
            )
            oval(a, x + t + k * 2 - 0.21, v - 4.27, 0.56, 0.5, "#FBE8D8")


def chroms(a, x, y):
    for j, dx in enumerate([-6.8, -1.5, 4.55]):
        u = np.linspace(-1, 1, 54)
        for k in (-1, 1):
            xs = x + dx + k * (0.34 + 1.12 * np.abs(u) ** 1.2)
            ys = y + u * (3.2 - 0.51 * j)
            line(a, xs, ys, ["#536BA8", "#3D887C", "#8065A1"][j], 2.38)
            line(a, xs - 0.09, ys, ["#A5B7E6", "#92D4C0", "#CAAFD8"][j], 1.17)
            if j in [0, 1]:
                line(a, xs[7:13], ys[7:13], GOLD, 0.88)
        if j == 1:
            oval(a, x + dx + 1.33, y - 1.82, 2.22, 2.22, "#FFEFBD", "#C07D35")
            line(a, [x + dx + 1.33, x + 4.3], [y - 1.06, y + 4.02], "#BD8951", 0.4)


def lipid(a, x, y):
    for j in range(4):
        u = x + (j - 1.5) * 1.85
        for k in [-0.36, 0.36]:
            line(
                a,
                u + np.array([0, k, k + 0.16, k - 0.18, k + 0.17, k - 0.17, k + 0.16]),
                y + np.array([-2.3, -1.47, -0.89, -0.23, 0.51, 1.31, 2.19]),
                "#A7803A",
                0.55,
            )
        oval(a, u, y - 2.53, 1.56, 1.56, GOLD, "#A77531")
        oval(a, u - 0.27, y - 2.82, 0.53, 0.47, "#FFF3D8")
