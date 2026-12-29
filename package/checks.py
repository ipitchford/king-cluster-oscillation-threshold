"""The list of computations, the bounds stated in the paper, and the tests applied to every record.

A record is the complete output of one program run after a header:

    # command   program and arguments
    # sources   SHA-256 of the source files of that program
    # binary    SHA-256 of the executable
    # exit      exit status
    # output    SHA-256 of the output

Bounds are compared as exact rational numbers. The programs print the numbers that matter in
hexadecimal, so no rounding of printed decimals enters. No test uses `assert`.

This file treats the programs in `src/`, for depths in [1.5, 2.5], and the tests common to all programs.
The programs for the other depths are described in `wide.py`.
"""
import hashlib
import math
import re
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"
SLABS = 128

COMMON = ["interval.h", "profile.h", "orbits.h", "slope.h"]
SOURCES = {
    "period": ["period.cpp", "interval.h"],
    "grouped": ["grouped.cpp", "grouped.h", *COMMON],
    "residual": ["residual.cpp", "grouped.h", "residual.h", "trialfield.h", *COMMON],
    "scalar": ["scalar.cpp", "trialfield.h", *COMMON],
    "cover": ["cover.cpp", "polynomials.h", "profiles.h", *COMMON],
    "sweep": ["sweep.cpp", "finite.h", "radial.h", "geometry.h", "polynomials.h", "profiles.h", *COMMON],
    "mid": ["mid.cpp", "finite.h", "radial.h", "geometry.h", "polynomials.h", "profiles.h", *COMMON],
}

# Bounds stated in the paper. LIMIT["low"] and so on may be replaced only by the controls.
LIMIT = {
    "norm at 1.5": F("1.039"), "hs2 at 1.5": F("1.62"),
    "norm at 2.03": F("1.00173"),
    "quotient low": F("0.99541"), "quotient high": F("0.99790"),
    "hs2 at 2.07": F("1.30628"), "residual2": F("0.0003733"), "level": F("0.999"), "rest": F("0.58"),
    "margin": F("0.02"), "outer": F("0.038"),
    "slope 0-50": F("0.994"), "slope 51-89": F("0.966"), "slope 90-127": F("0.975"),
    "low": F("0.962157"), "middle": F("0.970060"), "tail": F("0.827458"), "critical": F("0.920714"),
}
CRITICAL = (67, 72)  # depths 2.0234375 to 2.0703125
PIECES = 32
BINS = 128

# first slab, last slab, cells in s, cells in v, radial blocks, parts, first x, last x, harmonics, parts in y, parts in s
SWEEP = """
0 8 160 240 52 6 1 6 18 90 34
9 17 160 240 52 6 1 6 18 90 34
18 26 160 240 52 6 1 6 18 90 34
27 35 160 240 52 6 1 6 18 90 34
36 43 176 264 52 6 1 6 19 103 40
44 51 176 264 52 6 1 6 19 107 40
52 59 160 240 52 6 1 6 18 90 34
60 66 160 240 52 6 1 6 18 90 34
67 72 160 240 52 6 1 6 18 100 36
73 79 160 240 52 6 1 6 19 95 36
80 86 160 240 52 6 1 6 19 95 36
87 93 168 256 52 6 1 6 19 98 36
94 100 168 256 52 6 1 6 19 98 36
101 107 176 272 52 6 1 6 20 100 40
108 114 184 288 56 6 1 6 20 110 44
115 121 192 288 56 6 1 6 21 112 44
122 127 192 288 56 6 1 6 21 112 44
"""
MID = """
0 8 148 224 44 5 6 40 47 150 24
9 17 148 224 44 5 6 40 47 150 24
18 26 164 248 48 6 6 40 47 168 26
27 35 148 224 44 5 6 40 47 150 24
36 43 152 232 44 5 6 40 47 156 26
44 51 164 248 48 6 6 40 47 168 26
52 59 168 256 48 6 6 42 49 174 28
60 66 160 240 48 6 6 42 49 168 26
67 72 160 240 48 6 6 42 49 168 26
73 79 160 240 48 6 6 42 49 170 28
80 86 160 240 48 6 6 42 49 170 28
87 93 168 256 48 6 6 42 49 174 30
94 100 168 256 48 6 6 44 51 180 30
101 107 176 272 48 6 6 44 51 186 32
108 114 176 272 48 6 6 46 53 190 32
115 121 184 288 48 6 6 46 53 196 34
122 127 176 272 48 6 6 46 53 190 32
"""


def rows(text):
    return [tuple(map(int, line.split())) for line in text.split("\n") if line]


def plan():
    out = [("period", (2048, 1024)),
           ("grouped", (0, 384, 256, 768, 32, 0, 96)), ("grouped", (0, 384, 240, 768, 16, 1, 96)),
           ("grouped", (2, 640, 448, 1280, 32, 1, 128)),
           ("scalar", (1, 384, 256, 384)), ("scalar", (2, 448, 304, 448)),
           ("residual", (2, 1728, 1152, 3456, 64))]
    out += [("sweep", r) for r in rows(SWEEP)] + [("mid", r) for r in rows(MID)]
    out += [("cover", (i, 8192, 1, PIECES, 272, 176, 512, 64)) for i in range(SLABS)]
    return out


QUICK = [("grouped", (0, 384, 256, 768, 32, 0, 96)), ("grouped", (0, 384, 240, 768, 16, 1, 96)),
         ("cover", (69, 8192, 1, PIECES, 272, 176, 512, 64)), ("sweep", rows(SWEEP)[8]), ("mid", rows(MID)[8])]


class Rejected(Exception):
    """A record, file or bound does not pass."""


def need(ok, why):
    if not ok:
        raise Rejected(why)


def folder_of(program):
    return SRC if program in OLD else wide.SRC


def digest(data):
    return hashlib.sha256(data).hexdigest()


HEXA = r"-?0x[0-9a-f](?:\.[0-9a-f]{1,60})?p[+-]\d{1,4}"
DECIMAL = r"-?\d+(?:\.\d+)?(?:e[+-]\d{1,3})?"


def hexa(text):
    """Exact value of a number printed by `%a`, in any spelling with one digit before the point.
    Text whose exact value is not a finite binary64 number is refused."""
    m = re.fullmatch(r"(-?)0x([0-9a-f])(?:\.([0-9a-f]{1,60}))?p([+-]\d{1,4})", text)
    need(m, "not an exact number: " + text)
    digits, power = m[3] or "", int(m[4])
    need(abs(power) < 1400, "not an exact number: " + text)
    value = F(int(m[2] + digits, 16)) * F(2) ** (power - 4 * len(digits)) * (-1 if m[1] else 1)
    need(abs(value) < F(2) ** 1024 - F(2) ** 970 and F(float.fromhex(text)) == value, "not an exact number: " + text)
    return value


def near(text, value, tolerance):
    """A decimal repeats, for the reader, a number that is also printed exactly. The two must agree."""
    need(abs(float(text) - float(value)) <= tolerance, f"decimal {text} differs from the exact number")


# Every line that a program prints: shape, and how often it occurs for the given arguments. ORDER gives the order.
# %a is a number in hexadecimal, %g a decimal number, %d a natural number. Decimals are not used in bounds.
DEPTH = ("depth %a %a H=[%g,%g] c=[%g,%g] errors %g %g (w near %g)", 1)
TRIAL = ("trial a=1 b=1 n=11 norm2=[%g,%g]", 1)
SECONDS = ("CPU seconds %g", 1)
MESHES = [DEPTH, ("shape e1 %g e2 %g cap %g M %g %g U %g %g", lambda a: a[1] - a[0] + 2),
          ("central average %g %g", lambda a: a[1] - a[0] + 1), ("paired c %g, cutoff %g", lambda a: a[1] - a[0] + 1),
          ("grid %d x %d minQ %g minQb %g cpu %g", 1), ("spans total CPU %g", 1),
          ("mode %d cpu %g", lambda a: a[8]), ("total %g cpu %g", 1)]
LINES = {
    "period": [("COVER n=%d m=%d stride=1 boxes=%d margin>=%g outer>=%g core=[%g,%g] R<=%g parameter_err<=%g", 1),
               ("exact margin %a outer %a", 1)],
    "grouped": [DEPTH, ("n=%d ns=%d m=%d q=%d groups=%d gapmin %g upper Schur %g Rayleigh %g HS2 %g", lambda a: a[5]),
                ("n=%d ns=%d m=%d q=%d groups=%d gapmin %g lower Schur %g Rayleigh %g HS2 %g", lambda a: 1 - a[5]),
                ("exact Rayleigh %a HS2 %a", 1), SECONDS],
    "scalar": [DEPTH, TRIAL, ("scalar n=%d ns=%d q=%d R=[%g,%g] CPU %g", 1), ("exact quotient %a %a", 1)],
    "residual": [DEPTH, TRIAL, ("Residual at one n=%d ns=%d m=%d q=%d squared<=%g norm<=%g", 1),
                 ("exact residual2 %a", 1), SECONDS],
    "cover": [DEPTH, ("fit scale=1 mstar/m=[%g,%g]", 2),
              ("piece %a %a C=[%g,%g] H=[%g,%g] tau=[%g,%g] b=[%g,%g] variation %g", lambda a: a[3]),
              ("grid=%d errors %g at %g, %g at %g near=%g far=%g", lambda a: a[3]), ("profile %d %a %a %a %a", 1),
              ("Slab radius 2^(-8) in %d pieces H/d=[%g,%g] errors %g %g CPU %g", 1), ("slab %d %a %a", 1),
              ("majorant n=%d ns=%d m=%d q=%d upper=%g CPU %g", 1), ("exact upper %a", 1), ("Enclosed slab %d of 128", 1)],
    "sweep": [*MESHES, ("cut %d %a %a %a", lambda a: a[7] - a[6]), ("jobs %d", 1),
              *[("band %d x %g %g " + c + " %g %g mid %g resid %g rest %g Bessel %g sum %g", n) for c, n in
                (("s", lambda a: 5 * a[10]), ("y", lambda a: 5 * a[9]))],
              *[("exact %d " + c + " %a %a %a %a %a", n) for c, n in
                (("s", lambda a: 5 * a[10]), ("y", lambda a: 5 * a[9]))]],
    "mid": [*MESHES, ("x>=%d mass %g hit %g rest %g X %g (mx %g) sum %g", 1), ("exact tail %a %a", 1),
            ("bin %d %a %a", lambda a: (a[7] - a[6]) * BINS), ("band %d peak %g sum %g", lambda a: a[7] - a[6])],
}

# The order of the lines, as groups of beginnings, each with its number of repetitions.
GEOMETRY = [("depth ", 1), ("shape ", 1), ("shape |central |paired ", lambda a: a[1] - a[0] + 1), ("grid ", 1)]
ORDER = {
    "period": [("COVER |exact ", 1)],
    "grouped": [("depth |n=|exact |CPU ", 1)],
    "scalar": [("depth |trial |scalar |exact ", 1)],
    "residual": [("depth |trial |Residual |exact |CPU ", 1)],
    "cover": [("depth |fit ", 1), ("piece |grid=", lambda a: a[3]),
              ("profile |Slab |slab |fit |majorant |exact |Enclosed ", 1)],
    "sweep": [*GEOMETRY, ("spans ", 1), ("cut ", lambda a: a[7] - a[6]), ("jobs ", 1), ("mode ", lambda a: a[8]),
              ("band |exact ", lambda a: (a[7] - a[6]) * (a[9] + a[10])), ("total ", 1)],
    "mid": [*GEOMETRY, ("x>=|exact |spans ", 1), ("mode ", lambda a: a[8]), ("bin ", lambda a: (a[7] - a[6]) * BINS),
            ("band ", lambda a: a[7] - a[6]), ("total ", 1)],
}


def source_digest(program):
    text = "".join(f"{digest((folder_of(program) / f).read_bytes())}  {f}\n" for f in sorted(SOURCES[program]))
    return digest(text.encode())


def name_of(program, args):
    if program not in OLD:
        return wide.name_of(program, args)
    if program == "cover":
        return f"cover-{args[0]:03}"
    if program in ("sweep", "mid"):
        return f"{program}-{args[0]:03}-{args[1]:03}"
    return "-".join([program, *map(str, args)])


def write_record(path, program, args, binary, status, output):
    """`output` holds the bytes that the program wrote."""
    head = (f"# command {program} {' '.join(map(str, args))}\n# sources {source_digest(program)}\n"
            f"# binary {binary}\n# exit {status}\n# output {digest(output)}\n")
    with open(path, "xb") as f:
        f.write(head.encode() + output)


def read_record(data, program, args, binary=None):
    """Return the output after checking the header. `data` holds the bytes of the file. The digest of the
    executable is known only in a fresh run; otherwise `check_all` compares it between records."""
    m = re.match(rb"# command ([^\n]*)\n# sources ([^\n]*)\n# binary ([^\n]*)\n# exit ([^\n]*)\n# output ([^\n]*)\n", data)
    need(m and data.isascii(), "record header")
    body = data[m.end():]
    command, sources, built, status, output = (x.decode() for x in m.groups())
    need(command == f"{program} {' '.join(map(str, args))}", "command")
    for x in (sources, built, output):
        need(re.fullmatch("[0-9a-f]{64}", x), "malformed digest")
    need(sources == source_digest(program), "source digest")
    need(binary is None or built == binary, "executable digest")
    need(status == "0", "exit status")
    need(output == digest(body), "output digest")
    return body.decode(), built


def lines_of(body, start):
    return [x.split() for x in body.split("\n") if x.split(" ")[0] == start]


def single(body, start):
    found = lines_of(body, start)
    need(len(found) == 1, f"exactly one line '{start}'")
    return found[0]


def pattern(form):
    return re.compile(re.escape(form).replace("%a", f"({HEXA})").replace("%g", f"({DECIMAL})").replace("%d", r"(\d+)"))


def whole(program, test):
    """The test of a record. Every line has one of the shapes of its program, every number in it is exact or
    a finite decimal, and the lines come in the right number and order."""
    forms, order_of = LINES[program], ORDER[program]
    shapes = [pattern(s) for s, _ in forms]
    kinds = [re.findall(r"%([agd])", s) for s, _ in forms]

    def run(args, body):
        need(body.endswith("\n"), "end of the record")
        count = [0] * len(forms)
        lines = body[:-1].split("\n")
        for line in lines:
            found = [(i, m) for i, m in ((i, s.fullmatch(line)) for i, s in enumerate(shapes)) if m]
            need(len(found) == 1, "malformed line: " + line[:80])
            i, m = found[0]
            count[i] += 1
            for kind, x in zip(kinds[i], m.groups()):
                if kind == "a":
                    hexa(x)
                need(kind != "g" or math.isfinite(float(x)), "decimal out of range: " + x)
        values = test(args, body)
        size = lambda n: n if isinstance(n, int) else n(args)
        for c, (s, n) in zip(count, forms):
            need(c == size(n), "number of lines: " + s)
        order = [s for group, n in order_of for _ in range(size(n)) for s in group.split("|")]
        need(len(order) == len(lines) and all(x.startswith(s) for x, s in zip(lines, order)), "order of lines")
        return values
    return run


def check_period(args, body):
    n, m = args
    found = re.findall(r"^COVER n=(\d+) m=(\d+) stride=1 boxes=(\d+) ", body, re.M)
    need(len(found) == 1 and found[0][:2] == (str(n), str(m)), "period cover")
    need(int(found[0][2]) == 14289656, "number of boxes")
    x = single(body, "exact")
    need(len(x) == 5 and x[1] == "margin" and x[3] == "outer", "period values")
    a, b = hexa(x[2]), hexa(x[4])
    near(re.search(r" margin>=(\S+)", body)[1], a, 1e-7)
    near(re.search(r" outer>=(\S+)", body)[1], b, 1e-7)
    need(a >= LIMIT["margin"] and b >= LIMIT["outer"], "(N1) margins")
    return {"margin": a, "outer": b}


def check_depth(body, k):
    d = single(body, "depth")
    a, b = hexa(d[1]), hexa(d[2])
    need(a <= k <= b and b - a < F(1, 10**12), "depth")


def check_grouped(args, body):
    check_depth(body, [F(3, 2), F("2.03"), F("2.07")][args[0]])
    x = single(body, "exact")
    need(len(x) == 5 and x[1] == "Rayleigh" and x[3] == "HS2", "norm values")
    ray, hs = hexa(x[2]), hexa(x[4])
    kind = "upper" if args[5] else "lower"
    need(len(re.findall(rf"^n={args[1]} ns={args[2]} m={args[3]} q={args[4]} groups={args[6]} .* {kind} Schur ", body, re.M)) == 1, "mesh")
    shown = re.search(r" Rayleigh (\S+) HS2 (\S+)$", body, re.M)
    near(shown[1], ray, 1e-8)
    near(shown[2], hs, 1e-8)
    if args[0] == 0 and kind == "lower":
        need(ray > LIMIT["norm at 1.5"], "(N2) norm")
        return {"norm": ray}
    need(kind == "upper", "direction")
    need(0 < hs < LIMIT["hs2 at 1.5" if args[0] == 0 else "hs2 at 2.07"], "Hilbert-Schmidt bound")
    return {"hs2": hs}


def check_scalar(args, body):
    check_depth(body, [None, F("2.03"), F("2.07")][args[0]])
    need(len(re.findall(rf"^scalar n={args[1]} ns={args[2]} q={args[3]} ", body, re.M)) == 1, "mesh")
    x = single(body, "exact")
    a, b = hexa(x[2]), hexa(x[3])
    need(a <= b, "order")
    shown = re.search(r" R=\[([^,]+),([^\]]+)\]", body)
    near(shown[1], a, 1e-10)
    near(shown[2], b, 1e-10)
    if args[0] == 1:
        need(a > LIMIT["norm at 2.03"], "(N3) norm at 2.03")
    else:
        need(LIMIT["quotient low"] < a and b < LIMIT["quotient high"], "(N3) quotient at 2.07")
    return {"quotient": a}


def check_residual(args, body):
    check_depth(body, F("2.07"))
    need(f"n={args[1]} ns={args[2]} m={args[3]} q={args[4]} " in body, "mesh")
    x = hexa(single(body, "exact")[2])
    near(re.search(r" squared<=(\S+)", body)[1], x, 1e-12)
    need(0 < x < LIMIT["residual2"], "(N3) residual")
    return {"residual2": x}


def check_schur():
    """The arithmetic after (resnum): the norm at 2.07 is below 0.999. Uses the stated bounds only."""
    lo, hi, hs, r2 = (LIMIT[x] for x in ("quotient low", "quotient high", "hs2 at 2.07", "residual2"))
    need(0 < hs - lo * lo < LIMIT["rest"] ** 2, "rest")
    need(LIMIT["rest"] < LIMIT["level"] and hi + r2 / (LIMIT["level"] - LIMIT["rest"]) < LIMIT["level"], "Schur complement")


def chained(cells, lower, upper, why):
    """Closed intervals in the given order that cover [lower, upper], each starting where the last one ended."""
    need(cells and all(a < b for a, b in cells), why + ": empty interval")
    need(cells[0][0] <= lower and cells[-1][1] >= upper, why + ": end points")
    for (a, b), (c, d) in zip(cells, cells[1:]):
        need(b == c, why + ": gap, overlap or repeated interval")


def check_cover(args, body):
    i = args[0]
    lower, upper = F(3, 2) + F(i, SLABS), F(3, 2) + F(i + 1, SLABS)
    check_depth(body, (lower + upper) / 2)
    p = [(hexa(x[1]), hexa(x[2])) for x in lines_of(body, "piece")]
    need(len(p) == PIECES == args[3], "number of pieces")
    need(re.findall(r"^Slab radius 2\^\(-8\) in (\d+) pieces ", body, re.M) == [str(PIECES)], "stated number of pieces")
    need(re.findall(r"^grid=(\d+) ", body, re.M) == [str(args[1])] * PIECES, "grid of a piece")
    width = F(1, SLABS * PIECES)
    for j, (a, b) in enumerate(p):
        need(a <= lower + j * width and lower + (j + 1) * width <= b and b - a < width * F(1001, 1000), "piece of a slab")
    s = single(body, "slab")
    need(int(s[1]) == i and lower - F(1, 10**12) < hexa(s[2]) <= lower and
         upper <= hexa(s[3]) < upper + F(1, 10**12), "slab")
    q = single(body, "profile")
    need(int(q[1]) == i, "profile")
    bound = profile_table()[i]
    e1, e2, h0, h1 = map(hexa, q[2:6])
    need(0 < e1 < bound[0] and 0 < e2 < bound[1] and bound[2] < h0 <= h1 < bound[3], "profile bounds")
    need(body.count(f"Enclosed slab {i} of 128\n") == 1, "end of run")
    need(re.search(rf"^majorant n={args[4]} ns={args[5]} m={args[6]} q={args[7]} ", body, re.M), "mesh")
    x = single(body, "exact")
    need(x[1] == "upper", "value")
    v = hexa(x[2])
    zone = "slope 0-50" if i <= 50 else "slope 51-89" if i <= 89 else "slope 90-127"
    need(0 < v < LIMIT[zone], "(N4) bound")
    near(re.search(r"^majorant .* upper=(\S+) ", body, re.M)[1], v, 1e-8)
    return {zone: v}


def table(file, columns, slabs=SLABS):
    out = []
    for line in (SRC / file).read_text().split("\n"):
        if line.startswith("{"):
            row = [F(float.fromhex(x) if "0x" in x else float(x)) for x in line.strip("{},;").split(",")]
            need(len(row) == columns, str(file))
            out.append(row)
    need(len(out) == slabs, str(file))
    return out


def profile_table():
    return table("profiles.h", 4)


def check_sizes():
    """Sizes assumed by the interval library for the inputs of every slab."""
    need(max(r[3] for r in profile_table()) < F("3.99"), "height")
    for r in table("polynomials.h", 23):
        a = [abs(x) for x in r[1:12]]
        need(abs(r[0]) < 1 and sum(a) < 199 and sum(2 * j * x for j, x in enumerate(a)) < 499, "coefficients")


def check_geometry(args, body):
    check_depth(body, F("2.05"))  # the profile on which the grids are set up, the same for all groups
    l, h, n, m, J = *args[:4], args[8]
    q = re.findall(rf"^grid {n} x {m} minQ (\S+) minQb (\S+) cpu ", body, re.M)
    need(len(q) == 1 and all(0.051 < float(v) < 2 for v in q[0]), "geometry")
    c = re.findall(r"^paired c ([^,]+), cutoff (\S+)$", body, re.M)
    need(len(c) == h - l + 1 and all(float(u) > 0 and float(v) > 0.01 for u, v in c), "cutoff")
    s = re.findall(r"^shape e1 (\S+) e2 (\S+) cap (\S+) M (\S+) (\S+) U (\S+) (\S+)$", body, re.M)
    need(len(s) == h - l + 2, "shapes")
    for r in s:
        a, b, d, e, f, g, k = map(float, r)
        need(0 < a < 1 and 0 < b < 1 and 0 < d < 100 and 40.01 < e < f < 200 and 1 < g < k < 1999, "sizes")
    need([int(x[1]) for x in lines_of(body, "mode")] == list(range(1, J + 1)), "harmonics")
    need(len(lines_of(body, "total")) == 1, "end of run")


def covered(parts, lower, upper):
    """Do the closed intervals, in any order, cover [lower, upper]?"""
    for a, b in sorted(parts):
        if a > lower:
            return False
        lower = max(lower, b)
        if lower >= upper:
            return True
    return False


def sweep_cells(args, body, accept):
    """Coverage of 1 <= x <= 6 by the cells of a record. Calls `accept` with the largest bound and returns it."""
    first, end, div, dt = args[6], args[7], args[9], args[10]
    need((first, end) == (1, 6), "range of x")
    cuts = lines_of(body, "cut")
    cells = lines_of(body, "exact")
    bands = lines_of(body, "band")
    plan = [(j, t) for j in range(first, end) for t in "s" * dt + "y" * div]
    need([int(x[1]) for x in cuts] == list(range(first, end)), "cuts")
    need([(int(x[1]), x[2]) for x in cells] == plan, "cells")
    need([(int(x[1]), x[5]) for x in bands] == plan, "bands")
    need(int(single(body, "jobs")[1]) == len(plan), "stated number of cells")
    circle = {(hexa(x[2]), hexa(x[3])) for x in cuts}
    need(len(circle) == 1, "one circular cutoff orbit")
    low, high = circle.pop()
    need(0 < low <= high <= 1, "circular cutoff orbit")
    peak = F(0)
    for j, cut in zip(range(first, end), cuts):
        need(low >= F(j - 1, j), "circular cutoff orbit below (j-1)/j")
        start = hexa(cut[4])
        need(F(j, j + 1) - F(1, 2**50) < start <= F(j, j + 1), "lower end of the interior cells")
        part = [[hexa(v) for v in x[3:8]] for x in cells if int(x[1]) == j]  # ends of x, ends of the parameter, bound
        s, y = part[:dt], part[dt:]
        for x0, x1, a, b, v in part:
            need(j <= x0 <= x1 <= j + 1, "range of x")
            need(0 < v, "sign")
            peak = max(peak, v)
        # Resonance on the cutoff: the whole cutoff, 0 <= s0 <= 1. The interval of x is read, not derived. Necessary
        # conditions: it contains x = j at s0 = 0, it meets its neighbours, and the last one meets the circular orbit.
        for i, (x0, x1, a, b, v) in enumerate(s):
            need(a == F(i / dt) and b == F((i + 1) / dt) and a < b, "cutoff cell")
        chained([x[2:4] for x in s], F(0), F(1), "cutoff cells")
        need(s[0][0] == j, "x = j at s0 = 0")
        need(all(p[0] <= q[1] and q[0] <= p[1] for p, q in zip(s, s[1:])), "intervals of x on neighbouring cutoff cells")
        need(s[-1][0] <= j / low and s[-1][1] >= min(F(j + 1), j / high), "interval of x at the circular cutoff orbit")
        # Resonance inside: j/x from j/(j+1) to beyond the circular cutoff orbit, s0 = 1.
        need(all(0 < x[2] < x[3] <= 1 for x in y), "parameter of an interior cell out of range")
        chained([x[2:4] for x in y], F(j, j + 1), high, "interior cells")
        need(y[0][2] == start and y[-1][3] == high, "interior cells: ends differ from the cut")
        for x0, x1, a, b, v in y:
            u0, u1 = max(F(j), j / b), min(F(j + 1), j / a)
            need(u0 <= u1 and x0 <= u0 and u1 <= x1, "interval of x")
        need(covered([x[:2] for x in part], F(j), F(j + 1)), "union of the intervals of x")
    accept(peak)
    for x, z in zip(bands, cells):
        for text, exact in zip((x[3], x[4], x[6], x[7], x[-1]), z[3:8]):
            near(text, hexa(exact), 1e-5)
    near(single(body, "total")[1], peak, 1e-11)
    return peak


def check_sweep(args, body):
    check_geometry(args, body)

    def accept(peak):
        need(peak <= LIMIT["low"], "(N5) bound for x <= 6")
        if CRITICAL == args[:2]:
            need(peak <= LIMIT["critical"], "(N5) bound at the critical depth")

    return {"low": sweep_cells(args, body, accept)}


def mid_cells(args, body, least, most, accept):
    """Coverage of 6 <= x <= X by the intervals of a record. Calls `accept` with the largest bound there and the
    bound beyond X, and returns both. X lies between `least` and `most`."""
    first, end = args[6], args[7]
    need(first == 6 and least <= end <= most, "range of x")
    bins = lines_of(body, "bin")
    need(len(bins) == (end - first) * BINS, "number of intervals")
    values = []
    for i, x in enumerate(bins):
        need(int(x[1]) == i and hexa(x[2]) == first + F(i, BINS), "missing or repeated interval")
        values.append(hexa(x[3]))
        need(0 < values[-1], "sign")
    peak = max(values)
    t = single(body, "exact")
    need(t[1] == "tail" and hexa(t[2]) == end, "tail")
    tail = hexa(t[3])
    need(re.findall(r"^x>=(\d+) ", body, re.M) == [str(end)], "stated beginning of the tail")
    bands = lines_of(body, "band")
    need([int(x[1]) for x in bands] == list(range(first, end)), "bands")
    need(0 < tail, "sign")
    accept(peak, tail)
    near(re.search(r"^x>=.* sum (\S+)$", body, re.M)[1], tail, 1e-6)
    for i, x in enumerate(bands):
        near(x[5], max(values[i * BINS:(i + 1) * BINS]), 1e-8)
    near(single(body, "total")[1], max(peak, tail), 1e-11)
    return peak, tail


def check_mid(args, body):
    check_geometry(args, body)

    def accept(peak, tail):
        need(tail <= LIMIT["tail"], "(N5) bound for x >= X")
        need(peak <= LIMIT["middle"], "(N5) bound for 6 <= x <= X")
        if CRITICAL == args[:2]:
            need(max(peak, tail) <= LIMIT["critical"], "(N5) bound at the critical depth")

    peak, tail = mid_cells(args, body, 40, 46, accept)
    return {"middle": peak, "tail": tail}


CHECK = {p: whole(p, f) for p, f in {
    "period": check_period, "grouped": check_grouped, "scalar": check_scalar, "residual": check_residual,
    "cover": check_cover, "sweep": check_sweep, "mid": check_mid}.items()}

OLD = frozenset(SOURCES)
import wide  # noqa: E402  (it uses the definitions above)
SOURCES.update(wide.SOURCES)
for p in wide.PROGRAMS:
    kind = p if p in wide.LINES else p[:-1]
    LINES[p], ORDER[p] = wide.LINES[kind], wide.ORDER[kind]
    CHECK[p] = whole(p, wide.TESTS[p[:-1]])


def jobs_of(part, quick=False):
    """The computations of a part: "narrow" for [1.5, 2.5], "wide" for the other depths, or "all"."""
    old, new = (QUICK, wide.QUICK) if quick else (plan(), wide.plan())
    return (old if part != "wide" else []) + (new if part != "narrow" else [])


def check_inputs(part):
    """Everything that is tested before a program runs or a record is read."""
    if part != "wide":
        check_sizes()
        check_schur()
        check_plan(plan())
    if part != "narrow":
        wide.check_sizes()
        wide.check_plan(wide.plan())


def check_plan(jobs):
    """Every depth slab exactly once in each of the three families, and enough intervals in all."""
    for kind in ("sweep", "mid", "cover"):
        seen = [i for p, a in jobs if p == kind for i in (range(a[0], a[1] + 1) if kind != "cover" else [a[0]])]
        need(sorted(seen) == list(range(SLABS)), "depths of " + kind)
    need(sum(5 * (a[9] + a[10]) for p, a in jobs if p == "sweep") == 11530, "intervals below x = 6")
    need(sum((a[7] - a[6]) * BINS for p, a in jobs if p == "mid") == 78848, "intervals above x = 6")
    need([a for p, a in jobs if p == "sweep" and a[:2] == CRITICAL] and
         [a for p, a in jobs if p == "mid" and a[:2] == CRITICAL], "critical group")


def check_all(folder, jobs, binaries=None):
    """Check every record of `jobs`. Returns the least favourable values."""
    folder = Path(folder)
    names = {name_of(p, a) + ".log" for p, a in jobs}
    need({x.name for x in folder.iterdir()} == names, "the folder does not hold exactly the expected records")
    worst, builds = {}, {}
    for p, a in jobs:
        try:
            body, b = read_record((folder / (name_of(p, a) + ".log")).read_bytes(), p, a,
                                  binaries[p] if binaries else None)
            need(builds.setdefault(p, b) == b, "records of different executables")
            for key, v in CHECK[p](a, body).items():
                key = key if p not in ("grouped", "scalar") else f"{key} {name_of(p, a)}"
                smaller = key.startswith(("norm", "quotient", "margin", "outer", "wide first", "wide ratio"))
                worst[key] = v if key not in worst else (min if smaller else max)(worst[key], v)
        except (Rejected, ValueError, IndexError, ArithmeticError) as e:
            raise Rejected(f"{name_of(p, a)}: {e}") from None
    return worst


def check_files():
    """The listed digests, and that the list names exactly the files of the package."""
    listed = {}
    for line in (ROOT / "SHA256SUMS").read_text().split("\n"):
        if line:
            h, f = line.split("  ", 1)
            need(re.fullmatch("[0-9a-f]{64}", h) and f not in listed, "SHA256SUMS")
            listed[f] = h
    present = {str(x.relative_to(ROOT)) for x in ROOT.rglob("*") if x.is_file()}
    present = {x for x in present if not x.startswith(("work/", ".git")) and "__pycache__" not in x and x != "SHA256SUMS"}
    need(present == set(listed), f"files differ from the list: {sorted(present ^ set(listed))}")
    for f, h in listed.items():
        need(digest((ROOT / f).read_bytes()) == h, "altered file " + f)
    return len(listed)
