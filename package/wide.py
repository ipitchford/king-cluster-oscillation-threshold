"""The computations for the depths outside [1.5, 2.5], for `checks.py`.

The programs are in `wide/`. Each is compiled once per range of depth, with -DRANGE=0 to -DRANGE=4, and the
range is also the first argument of every run. The statements (N6) to (N9) are those of the paper.
"""
import re
from collections import namedtuple
from fractions import Fraction as F
from pathlib import Path

import checks as C
from checks import need, hexa, near, lines_of, single

SRC = Path(__file__).resolve().parent / "wide"

# Depths [start, end], number of slabs of equal width, arguments of the cover program, and bounds for the sum of
# the sizes of the coefficients of the polynomial for P', for the same sum for P'', and for H.
Range = namedtuple("Range", "start end slabs grid pieces coefficients derivative height")
RANGES = [Range(F(0), F(3, 2), 96, 2048, 8, 90, 150, F("3.3")),
          Range(F(5, 2), F(3), 64, 4096, 8, 150, 230, F("4.3")),
          Range(F(3), F(4), 64, 4096, 8, 250, 350, F("5.6")),
          Range(F(4), F(5), 128, 4096, 8, 450, 650, F("8.1")),
          Range(F(5), F(6), 128, 4096, 8, 1100, 1900, F("13.5"))]
LAST_CONTINUUM = F(11, 4)

LIMIT = {
    "wide first": F("1.0045"), "wide second": F("0.9523"),
    "wide norm 1": F("0.99443"), "wide norm 2": F("0.96971"), "wide norm 3": F("0.85661"), "wide norm 4": F("0.98505"),
    "wide low 0": F("0.9752"), "wide middle 0": F("0.8986"), "wide tail 0": F("0.7274"),
    "wide low 1": F("0.8590"), "wide middle 1": F("0.9591"), "wide tail 1": F("0.7872"),
    "wide ratio 7.25": 1 + F("7.3e-7"), "wide ratio 7.3125": 1 + F("8.3e-6"), "wide ratio 7.5": 1 + F("8.1e-5"),
    "wide ratio 8": 1 + F("3.6e-4"), "wide ratio 9": 1 + F("1.0e-3"),
}

# range, first slab, last slab, cells in r, cells in s, radial intervals; 32 nodes and 128 groups throughout
GAP = """
0 0 4 448 320 1024
0 5 10 424 288 896
0 11 16 416 288 896
0 17 23 416 288 896
0 24 31 416 288 896
0 32 39 400 272 896
0 40 47 384 256 896
0 48 55 400 272 896
0 56 63 400 272 896
0 64 71 400 272 896
0 72 79 400 288 896
0 80 85 448 304 1024
0 86 90 480 336 1152
0 91 93 512 352 1280
0 94 95 576 384 1280
1 0 2 656 448 1536
1 3 5 624 416 1408
1 6 10 600 400 1408
1 11 16 496 352 1152
1 17 23 456 320 1024
1 24 31 416 304 1024
1 32 41 400 288 896
1 42 51 384 272 896
1 52 63 384 272 896
2 0 4 384 272 896
2 5 9 368 256 896
"""
# The arguments are those of SWEEP and MID in checks.py, after the number of the range.
SWEEP = """
0 0 5 164 248 52 6 1 6 20 100 36
1 0 5 200 304 56 6 1 6 22 116 46
1 6 10 204 304 56 6 1 6 23 120 46
1 11 15 208 312 56 6 1 6 23 124 48
1 16 20 212 312 56 6 1 6 24 126 48
1 21 25 216 320 56 6 1 6 24 128 48
1 26 31 224 328 56 6 1 6 25 132 50
"""
MID = """
0 0 5 152 232 44 6 6 39 46 156 26
1 0 5 192 296 48 6 6 47 54 208 36
1 6 10 196 304 48 6 6 48 55 210 36
1 11 15 200 312 48 6 6 48 55 216 36
1 16 20 204 312 48 6 6 49 56 216 36
1 21 25 208 320 48 6 6 49 56 224 38
1 26 28 212 328 48 6 6 50 57 228 38
1 29 31 212 328 48 6 6 50 57 228 38
"""
# depth, points per unit of x, intervals of the angle, 4096*a, bits, stride
WITNESS = [("7.25", 65536, 4194304, 6, 40, 6), ("7.3125", 16384, 524288, 12, 37, 1), ("7.5", 16384, 262144, 25, 33, 1),
           ("8", 4096, 65536, 46, 28, 1), ("9", 4096, 131072, 57, 30, 1)]
NODES, GROUPS = 32, 128


def plan():
    out = [("cover", (r, i, v.grid, v.pieces)) for r, v in enumerate(RANGES) for i in range(v.slabs)]
    gap = C.rows(GAP) + [(2, i, i + 4 if i < 60 else 63, 352, 240, 768) for i in range(10, 64, 5)]
    gap += [(r, i, i + 7, 352, 240, 768) for r in (3, 4) for i in range(0, 128, 8)]
    out += [("gap", (*a, NODES)) for a in gap]
    out += [("sweep", a) for a in C.rows(SWEEP) + [(0, i, i + 5, 172, 256, 52, 6, 1, 6, 22, 104, 38) for i in range(6, 96, 6)]]
    out += [("mid", a) for a in C.rows(MID) + [(0, i, i + 5, 156, 240, 44, 6, 6, 40, 48, 164, 26) for i in range(6, 96, 6)]]
    out += [("witness", (5, *a)) for a in WITNESS]
    return [(p + str(a[0]), a) for p, a in out]


QUICK = [("cover0", (0, 0, 2048, 8)), ("cover1", (1, 31, 4096, 8)), ("cover4", (4, 127, 4096, 8)),
         ("gap0", (0, 72, 79, 400, 288, 896, NODES)), ("gap4", (4, 0, 7, 352, 240, 768, NODES)),
         ("sweep0", (0, *C.rows(SWEEP)[0][1:])), ("mid0", (0, *C.rows(MID)[0][1:])), ("witness5", (5, *WITNESS[4]))]


def files(program):
    kind, r = program[:-1], program[-1]
    data = [f"fits{r}.h", f"profiles{r}.h", "range.h", "interval.h"]
    if kind == "witness":
        return ["witness.cpp", "range.h", "interval.h"]
    if kind == "cover":
        return ["cover.cpp", "profile.h", *data]
    shared = ["geometry.h", "orbits.h", "profile.h", *data]
    return [kind + ".cpp", *(["grouped.h"] if kind == "gap" else ["finite.h", "radial.h"]), *shared]


PROGRAMS = [f"{kind}{r}" for kind, ranges in (("cover", "01234"), ("gap", "01234"), ("sweep", "01"), ("mid", "01"),
                                              ("witness", "5")) for r in ranges]
SOURCES = {p: files(p) for p in PROGRAMS}


def flag(program):
    return "-DRANGE=" + program[-1]


def name_of(program, args):
    if program.startswith("cover"):
        return f"{program}-{args[1]:03}"
    if program.startswith("witness"):
        return f"{program}-{args[1]}"
    return f"{program}-{args[1]:03}-{args[2]:03}"


# Forms and order of the lines, as in checks.py. A group of slabs is a[1] to a[2].
one = lambda a: a[2] - a[1] + 1
SHAPE = ("shape %d %d %a %a e1 %a e2 %a first %a %a second %a %a H %a %a", lambda a: one(a) + 1)
MESHES = [SHAPE, ("sizes U %a %a M %a %a cap %a", 1), ("central average %g %g", one), ("paired %d %a", one),
          ("grid %d x %d cpu %g", 1), ("exact Q %a Qb %a", 1), *C.MESHES[5:6], ("mode %d cpu %g", lambda a: a[9]), C.MESHES[7]]


def shifted(entries):
    """Entries for the arguments without the number of the range."""
    return [(s, n if isinstance(n, int) else (lambda a, n=n: n(a[1:]))) for s, n in entries]


GEOMETRY = [("shape ", 1), ("sizes ", 1), ("shape |central |paired ", one), ("grid ", 1), ("exact Q ", 1)]
NORMS = [(f"n=%d ns=%d m=%d q=%d groups=%d gapmin %g {side} Schur %g Rayleigh %g HS2 %g", 1) for side in ("upper", "lower")]
EXACT = "exact deficit %a Schur %a Rayleigh %a HS2 %a"
LINES = {
    "cover": [C.DEPTH, ("piece %a %a C=[%g,%g] H=[%g,%g] tau=[%g,%g] b=[%g,%g] variation %g", lambda a: a[3]),
              ("grid=%d errors %g at %g, %g at %g near=%g far=%g", lambda a: a[3]),
              ("profile %d %a %a %a %a %a %a", 1), ("slab %d %a %a", 1), C.SECONDS],
    "gap0": [(SHAPE[0], 1), *NORMS, (EXACT, 2), ("exact first %a second %a", 1), C.SECONDS],
    "gap": [(SHAPE[0], 1), NORMS[0], (EXACT, 1), ("exact norm %a", 1), C.SECONDS],
    "sweep": [*MESHES, *shifted(C.LINES["sweep"][len(C.MESHES):])],
    "mid": [*MESHES, *shifted(C.LINES["mid"][len(C.MESHES):])],
    "witness": [("points %d H=[%g,%g] left %d right %d", 1), ("exact depth %a %a a %a ratio %a %a", 1), C.SECONDS],
}
ORDER = {
    "cover": [("depth ", 1), ("piece |grid=", lambda a: a[3]), ("profile |slab |CPU ", 1)],
    "gap0": [("shape ", 1), ("n=|exact deficit ", 2), ("exact first |CPU ", 1)],
    "gap": [("shape ", 1), ("n=|exact deficit |exact norm |CPU ", 1)],
    "sweep": [*GEOMETRY, *shifted(C.ORDER["sweep"][len(C.GEOMETRY):])],
    "mid": [*GEOMETRY, *shifted(C.ORDER["mid"][len(C.GEOMETRY):])],
    "witness": [("points |exact |CPU ", 1)],
}


def depths(r, first, last):
    v = RANGES[r]
    width = (v.end - v.start) / v.slabs
    return v.start + first * width, v.start + (last + 1) * width


def table(r, file, columns):
    return C.table(SRC / f"{file}{r}.h", columns, RANGES[r].slabs)


SMALL = F(1, 10**12)


def check_cover(args, body):
    r, i, grid, pieces = args
    lower, upper = depths(r, i, i)
    C.check_depth(body, (lower + upper) / 2)
    p = [(hexa(x[1]), hexa(x[2])) for x in lines_of(body, "piece")]
    need(len(p) == pieces == RANGES[r].pieces, "number of pieces")
    need(re.findall(r"^grid=(\d+) ", body, re.M) == [str(grid)] * pieces, "grid of a piece")
    width = (upper - lower) / pieces
    for j, (a, b) in enumerate(p):
        need(a <= lower + j * width and lower + (j + 1) * width <= b and b - a < width * F(1001, 1000), "piece of a slab")
    s = single(body, "slab")
    need(int(s[1]) == i and lower - SMALL < hexa(s[2]) <= lower and upper <= hexa(s[3]) < upper + SMALL, "slab")
    q = single(body, "profile")
    need(int(q[1]) == i, "profile")
    e1, e2, h0, h1, d1, d2 = map(hexa, q[2:])
    b = table(r, "profiles", 6)[i]
    need(0 < e1 <= b[0] and 0 < e2 <= b[1] and b[2] <= h0 <= h1 <= b[3] and 0 < d1 <= b[4] and 0 < d2 <= b[5], "profile bounds")
    return {}


def check_shape(row, r, first, last):
    """One line `shape`: the depths of the slabs first to last and the sizes of the profiles on them."""
    need((int(row[1]), int(row[2])) == (first, last), "slabs of a shape")
    a, b, e1, e2, g0, g1, d0, d1, h0, h1 = (hexa(row[i]) for i in (3, 4, 6, 8, 10, 11, 13, 14, 16, 17))
    lower, upper = depths(r, first, last)
    need(lower - SMALL < a <= lower and upper <= b < upper + SMALL, "depths of a shape")
    need(0 < e1 and 0 < e2 and 9 < g0 < g1 < (150 if r < 2 else 2000) and 0 < d0 < d1 and 0 < h0 < h1, "sizes")
    return e1, e2, d1


def repeated(mesh, exact):
    """The decimals of the lines `n=` against the exact numbers of the lines `exact deficit`."""
    for x, line in zip(mesh, exact):
        for text, i in zip((x[5], *x[7:]), (2, 4, 6, 8)):
            v = hexa(line[i])
            near(text, v, 1e-7 * max(1, float(v)))


def check_gap(args, body):
    r, l, h, n, ns, m, q = args
    check_shape(single(body, "shape"), r, l, h)
    mesh = re.findall(r"^n=(\d+) ns=(\d+) m=(\d+) q=(\d+) groups=(\d+) gapmin (\S+) (upper|lower) Schur (\S+) Rayleigh (\S+) HS2 (\S+)$", body, re.M)
    sides = ["upper", "lower"] if r == 0 else ["upper"]
    need([x[:5] for x in mesh] == [tuple(map(str, (n, ns, m, q, GROUPS)))] * len(sides) and [x[6] for x in mesh] == sides, "mesh")
    values = []
    exact = lines_of(body, "exact")
    for x, line in zip(mesh, exact):
        need(line[1] == "deficit", "norm values")
        d, schur, ray, hs = (hexa(line[i]) for i in (2, 4, 6, 8))
        need(d > 0, "the plunge is not shown to be the slowest orbit")
        values.append((schur, ray, hs))
    last = exact[-1]
    if r:
        norm = hexa(last[2])
        need(last[1] == "norm" and norm == values[0][0], "norm values")
        need(0 < norm < LIMIT[f"wide norm {r}"], "(N7) norm")
        repeated(mesh, exact)
        return {f"wide norm {r}": norm}
    need(last[1] == "first" and last[3] == "second", "norm values")
    first, second = hexa(last[2]), hexa(last[4])
    need(first == values[1][1] and values[0][2] - first**2 <= second, "norm values")
    need(first > LIMIT["wide first"], "(N6) norm")
    need(second < LIMIT["wide second"], "(N6) second eigenvalue")
    repeated(mesh, exact)
    return {"wide first": first, "wide second": second}


def check_geometry(args, body):
    r, l, h, n, m = args[:5]
    rows = lines_of(body, "shape")
    need(len(rows) == h - l + 2, "shapes")
    for row, (a, b) in zip(rows, [(l, h), *((i, i) for i in range(l, h + 1))]):
        e1, e2, d1 = check_shape(row, r, a, b)
        need(e1 < 1 and e2 < 1 and d1 < 500, "sizes")
    s = single(body, "sizes")
    u0, u1, m0, m1, cap = (hexa(s[i]) for i in (2, 3, 5, 6, 8))
    need(1 < u0 < u1 < 2000 and 25 < m0 < m1 < 200 and 0 < cap < 100, "sizes")
    need(len(re.findall(rf"^grid {n} x {m} cpu ", body, re.M)) == 1, "geometry")
    paired = lines_of(body, "paired")
    need([int(x[1]) for x in paired] == list(range(l, h + 1)) and all(hexa(x[2]) > F(1, 100) for x in paired), "cutoff")
    x = [line for line in lines_of(body, "exact") if line[1] == "Q"]
    need(len(x) == 1 and all(F(1, 20) < hexa(v) < 2 for v in (x[0][2], x[0][4])), "geometry")
    need([int(x[1]) for x in lines_of(body, "mode")] == list(range(1, args[9] + 1)), "harmonics")
    need(len(lines_of(body, "total")) == 1, "end of run")


def rest(body):
    """The output without the line `exact Q`, which the tests of the cells do not know."""
    return re.sub(r"^exact Q .*\n", "", body, flags=re.M)


def check_sweep(args, body):
    check_geometry(args, body)
    key = f"wide low {args[0]}"
    return {key: C.sweep_cells(args[1:], rest(body), lambda peak: need(peak <= LIMIT[key], "(N8) bound for x <= 6"))}


def check_mid(args, body):
    check_geometry(args, body)

    def accept(peak, tail):
        need(tail <= LIMIT[f"wide tail {args[0]}"], "(N8) bound for x >= X")
        need(peak <= LIMIT[f"wide middle {args[0]}"], "(N8) bound for 6 <= x <= X")

    peak, tail = C.mid_cells(args[1:], rest(body), 39, 50, accept)
    return {f"wide middle {args[0]}": peak, f"wide tail {args[0]}": tail}


def check_witness(args, body):
    x = single(body, "exact")
    k = F(args[1])
    need(x[1] == "depth" and hexa(x[2]) < k < hexa(x[3]), "depth")
    need(hexa(x[5]) == F(args[4], 4096), "turning point")
    a, b = hexa(x[7]), hexa(x[8])
    need(a <= b, "order")
    need(a > LIMIT[f"wide ratio {args[1]}"], "(N9) ratio of periods")
    return {f"wide ratio {args[1]}": a}


TESTS = {"cover": check_cover, "gap": check_gap, "sweep": check_sweep, "mid": check_mid, "witness": check_witness}


def check_sizes():
    """Sizes of the inputs, stated in the appendix."""
    for r, v in enumerate(RANGES):
        for row in table(r, "profiles", 6):
            need(all(x > 0 for x in row) and row[2] < row[3] < v.height, "height")
        for row in table(r, "fits", 23):
            a = [abs(x) for x in row[1:12]]
            need(0 < row[0] < 1 and sum(a) < v.coefficients and sum(2 * j * x for j, x in enumerate(a)) < v.derivative, "coefficients")


def check_plan(jobs):
    """The slabs of every range exactly once in each family, and the ranges themselves without a hole."""
    ends = [(RANGES[0].start, RANGES[0].end), (F(3, 2), F(5, 2)), *((v.start, v.end) for v in RANGES[1:])]
    C.chained(ends, F(0), F(6), "ranges of depth")
    for r, v in enumerate(RANGES):
        for kind in ("cover", "gap", *(("sweep", "mid") if r < 2 else ())):
            seen = [i for p, a in jobs if p == f"{kind}{r}" for i in range(a[1], a[1 if kind == "cover" else 2] + 1)]
            last = v.slabs if r != 1 or kind in ("cover", "gap") else (LAST_CONTINUUM - v.start) / (v.end - v.start) * v.slabs
            need(sorted(seen) == list(range(int(last))), f"depths of {kind}{r}")
    need([a[1] for p, a in jobs if p == "witness5"] == [w[0] for w in WITNESS], "depths of witness")
    for r, low, high in ((0, 11330, 69504), (1, 5160, 38272)):
        need(sum(5 * (a[10] + a[11]) for p, a in jobs if p == f"sweep{r}") == low, "intervals below x = 6")
        need(sum((a[8] - a[7]) * C.BINS for p, a in jobs if p == f"mid{r}") == high, "intervals above x = 6")
