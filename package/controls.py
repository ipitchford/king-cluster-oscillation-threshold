"""Damaged records and weakened bounds that must be rejected, each for the reason named."""
import re

import checks as C
import wide as W
from checks import F, Rejected, digest, lines_of

OLD_SAMPLES = [j for j in C.QUICK if j[0] in ("cover", "sweep", "mid")]
NEW_SAMPLES = W.QUICK


def rejected(why, f, *a):
    try:
        f(*a)
    except Rejected as e:
        C.need(why in str(e), f"control '{why}' failed for another reason: {e}")
        return
    raise Rejected("accepted a damaged input: " + why)


def reseal(text, body):
    """Give a changed output a correct output digest, so that the later tests are reached."""
    head = text[:text.index("# output ")]
    return f"{head}# output {digest(body.encode())}\n{body}"


def run(folder, part="all"):
    """`folder` holds valid records of the samples of a part. Returns the number of controls."""
    return (run_old(folder) if part != "wide" else 0) + (run_new(folder) if part != "narrow" else 0)


def run_old(folder):
    n = 0
    text = {p: (folder / (C.name_of(p, a) + ".log")).read_bytes().decode() for p, a in OLD_SAMPLES}
    args = dict(OLD_SAMPLES)

    def full(p, t):
        C.CHECK[p](args[p], C.read_record(t.encode(), p, args[p])[0])

    def bad(why, p, t):
        nonlocal n
        C.need(t != text[p], "control changed nothing: " + why)
        rejected(why, full, p, t)
        n += 1

    # 1. A bound just below the computed value, and a computed value just above the bound.
    value = {p: C.CHECK[p](args[p], C.read_record(t.encode(), p, args[p])[0]) for p, t in text.items()}
    for p, key, limit, why in [("sweep", "low", "low", "(N5) bound for x <= 6"), ("mid", "middle", "middle", "(N5) bound for 6 <="),
                               ("mid", "tail", "tail", "(N5) bound for x >="), ("sweep", "low", "critical", "(N5) bound at the critical"),
                               ("cover", "slope 51-89", "slope 51-89", "(N4) bound")]:
        old = C.LIMIT[limit]
        C.LIMIT[limit] = value[p][key] - F(1, 10**9)
        try:
            rejected(why, full, p, text[p])
        finally:
            C.LIMIT[limit] = old
        n += 1

    def replaced(p, pattern, new):
        body = C.read_record(text[p].encode(), p, args[p])[0]
        found = re.search(pattern, body, re.M)
        C.need(found, "control pattern " + pattern)
        return reseal(text[p], body[:found.start(1)] + new + body[found.end(1):])

    up = lambda x: float(x + F(1, 10**9)).hex()
    bad("(N5) bound for x <= 6", "sweep", replaced("sweep", r"^exact 1 s .* (\S+)$", up(C.LIMIT["low"])))
    bad("(N5) bound at the critical", "sweep", replaced("sweep", r"^exact 1 s .* (\S+)$", up(C.LIMIT["critical"])))
    bad("(N5) bound for 6 <=", "mid", replaced("mid", r"^bin 7 \S+ (\S+)$", up(C.LIMIT["middle"])))
    bad("(N5) bound at the critical", "mid", replaced("mid", r"^bin 7 \S+ (\S+)$", up(C.LIMIT["critical"])))
    bad("(N5) bound for x >=", "mid", replaced("mid", r"^exact tail \S+ (\S+)$", up(C.LIMIT["tail"])))
    bad("(N4) bound", "cover", replaced("cover", r"^exact upper (\S+)$", up(C.LIMIT["slope 51-89"])))

    # 2. Missing, repeated, exchanged and shortened intervals.
    def lines(p, change):
        body = C.read_record(text[p].encode(), p, args[p])[0].split("\n")
        change(body)
        return reseal(text[p], "\n".join(body))

    def at(body, start, k=0):
        return [i for i, x in enumerate(body) if x.startswith(start)][k]

    def drop(start, k=0):
        return lambda b: b.pop(at(b, start, k))

    def double(start, k=0):
        return lambda b: b.insert(at(b, start, k), b[at(b, start, k)])

    def overwrite(start):  # the first cell stands twice, the second is lost: the count is right
        def f(b):
            b[at(b, start, 1)] = b[at(b, start, 0)]
        return f

    def swap(start):
        def f(b):
            i, j = at(b, start, 3), at(b, start, 4)
            b[i], b[j] = b[j], b[i]
        return f

    bad("cells", "sweep", lines("sweep", drop("exact 1 s")))
    bad("cells", "sweep", lines("sweep", double("exact 1 s")))
    bad("cutoff cell", "sweep", lines("sweep", overwrite("exact 1 s")))
    bad("cutoff cell", "sweep", lines("sweep", swap("exact 1 s")))
    bad("cells", "sweep", lines("sweep", drop("exact 3 y")))
    bad("interior cells: gap", "sweep", lines("sweep", overwrite("exact 3 y")))
    bad("interior cells: gap", "sweep", lines("sweep", swap("exact 3 y")))
    bad("one circular cutoff orbit", "sweep", replaced("sweep", r"^cut 3 \S+ (\S+) ", "0x1.fp-1"))
    bad("interior cells: end points", "sweep", replaced("sweep", r"^exact 1 y \S+ \S+ (\S+) ", "0x1.0000001p-1"))
    bad("number of intervals", "mid", lines("mid", drop("bin 100 ")))
    bad("number of intervals", "mid", lines("mid", double("bin 100 ")))
    bad("missing or repeated", "mid", lines("mid", overwrite("bin ")))
    bad("tail", "mid", replaced("mid", r"^exact tail (\S+) ", "0x1.58p+5"))
    bad("harmonics", "mid", lines("mid", drop("mode 5 ")))
    bad("number of pieces", "cover", lines("cover", drop("piece ")))
    bad("piece of a slab", "cover", lines("cover", overwrite("piece ")))
    bad("profile bounds", "cover", replaced("cover", r"^profile 69 (\S+) ", "0x1p-4"))
    # A cell in y with a negative or zero left end, whose interval of x is cut down to one point: a hole.
    for left in ("-0x1p+0", "0x0p+0"):
        bad("parameter of an interior cell out of range", "sweep",
            replaced("sweep", r"^exact 1 y (\S+ \S+ \S+) ", "0x1p+0 0x1p+0 " + left))
    bad("interval of x", "sweep", replaced("sweep", r"^exact 1 y (\S+ \S+) ", "0x1p+0 0x1p+0"))
    bad("x = j at s0 = 0", "sweep", replaced("sweep", r"^exact 1 s (\S+) ", "0x1.0000000000001p+0"))

    def cut_down(b):  # the interval of x of a cell in s0 in the middle is replaced by one point
        i = at(b, "exact 1 s", 20)
        b[i] = re.sub(r"^(exact 1 s) \S+ \S+ ", r"\1 0x1p+0 0x1p+0 ", b[i])

    bad("intervals of x on neighbouring", "sweep", lines("sweep", cut_down))
    bad("one circular cutoff orbit", "sweep", replaced("sweep", r"^cut 5 (\S+) ", "0x1p-1"))
    circle = r"^(cut \d) \S+ "
    body = C.read_record(text["sweep"].encode(), "sweep", args["sweep"])[0]
    bad("circular cutoff orbit below", "sweep", reseal(text["sweep"], re.sub(circle, r"\1 0x1p-1 ", body, flags=re.M)))
    bad("interior cells: end points", "sweep",
        reseal(text["sweep"], re.sub(r"^(cut \d \S+) \S+ ", r"\1 0x1.fp-1 ", body, flags=re.M)))
    bad("circular cutoff orbit", "sweep", reseal(text["sweep"], re.sub(circle, r"\1 -0x1p-1 ", body, flags=re.M)))
    bad("lower end of the interior cells", "sweep", replaced("sweep", r"^cut 2 .* (\S+)$", "0x1p-1"))
    bad("not an exact number", "sweep", replaced("sweep", r"^cut 1 .* (\S+)$", "0x1p-1075"))
    bad("stated number of cells", "sweep", replaced("sweep", r"^jobs (\d+)$", "1"))
    rejected("union", lambda: C.need(C.covered([(F(1), F(5, 4)), (F(4, 3), F(2))], F(1), F(2)), "union"))
    n += 1
    bad("bands", "mid", replaced("mid", r"^(band 7) ", "band 6"))
    bad("differs from the exact number", "mid", replaced("mid", r"^band 7 peak \S+ sum (\S+)$", "0.5"))
    bad("decimal out of range", "mid", replaced("mid", r"^total (\S+) ", "1e+999"))
    bad("depth", "cover", replaced("cover", r"^depth (\S+ \S+) ", "0x1p+0 0x1p+0"))
    bad("not an exact number", "cover", replaced("cover", r"^depth (\S+) ", "0x1p-1075"))
    bad("grid of a piece", "cover", replaced("cover", r"^grid=(\d+) ", "32"))
    bad("stated number of pieces", "cover", replaced("cover", r"^Slab radius .* in (\d+) ", "2"))
    bad("order of lines", "cover", lines("cover", lambda b: b.insert(0, b.pop(at(b, "Enclosed")))))
    jobs = C.plan()
    for damaged in ([j for j in jobs if C.name_of(*j) != "sweep-000-008"], jobs + [jobs[-1]],
                    [j for j in jobs if C.name_of(*j) != "mid-067-072"]):
        rejected("depths of", C.check_plan, damaged)
        n += 1

    # 3. Lines that are not of the form printed by the programs. The records of these two programs are
    #    made up here: only the reading of the lines is tested.
    depth = "depth {} {} H=[3.5,3.6] c=[13.4,13.5] errors 0.0003 0.0127 (w near 1.00001)\ntrial a=1 b=1 n=11 norm2=[0.1,0.2]\n"
    made = [("scalar", (1, 384, 256, 384), "2.03", "scalar n=384 ns=256 q=384 R=[1.00390625,1.00390625] CPU 1.5\n",
             "exact quotient 0x1.01p+0 0x1.01p+0\n", ""),
            ("residual", (2, 1728, 1152, 3456, 64), "2.07",
             "Residual at one n=1728 ns=1152 m=3456 q=64 squared<=0.000244140625 norm<=0.015\n",
             "exact residual2 0x1p-12\n", "CPU seconds 1.5\n")]
    for p, a, k, mesh, good, end in made:
        k0 = F(k) * 2**48 // 1
        head = depth.format((k0 * 2.0**-48).hex(), ((k0 + 1) * 2.0**-48).hex()) + mesh
        C.CHECK[p](a, head + good + end)
        label = good.split()[1]
        rejected("not an exact number", C.CHECK[p], a, head +
                 good.replace("0x1.01p", "0x1.01000000000000001p").replace("0x1p", "0x1.01000000000000001p") + end)
        n += 1
        # The same number in another spelling is accepted.
        C.CHECK[p](a, head + good.replace("0x1.01p+0", "0x8.08p-3").replace("0x1p-12", "0x8.00p-15") + end)
        for line in (good.replace(label, "wrong")[:-1] + " trailing\n", good.replace(label, "wrong"), good[:-1] + " trailing\n", good + "\n"):
            rejected("malformed line", C.CHECK[p], a, head + line + end)
            n += 1
        rejected("exactly one line", C.CHECK[p], a, head + good + good + end)
        rejected("number of lines", C.CHECK[p], a, head + "trial a=1 b=1 n=11 norm2=[0.1,0.2]\n" + good + end)
        n += 2
    bad("malformed line", "mid", replaced("mid", r"^(bin 7 \S+ \S+)$", "bin 7 0x1.838p+2 0x1p-1 0x1p-1"))
    bad("malformed line", "sweep", replaced("sweep", r"^(jobs )\d+$", "job "))

    # 4. Provenance: malformed, altered and exchanged digests, altered output, exit status and command.
    real = re.search(r"^# binary (\S+)", text["sweep"], re.M)[1]
    flip = lambda m: m[1] + ("1" if m[2] == "0" else "0")
    for field, why in (("sources", "source digest"), ("binary", "executable digest"), ("output", "output digest")):
        rejected("malformed digest", full, "sweep", re.sub(rf"^# {field} \S+", f"# {field} ", text["sweep"], count=1, flags=re.M))
        for damaged in (re.sub(rf"^# {field} \S+", f"# {field} {'0' * 64}", text["sweep"], count=1, flags=re.M),
                        re.sub(rf"^(# {field} \w{{40}})(\w)", flip, text["sweep"], count=1, flags=re.M)):
            rejected(why, C.read_record, damaged.encode(), "sweep", args["sweep"], real)
        n += 3
    bad("output digest", "sweep", text["sweep"] + " ")
    head, body = text["mid"].split("# output ")[0], C.read_record(text["mid"].encode(), "mid", args["mid"])[0]
    crlf = body.replace("\n", "\r\n")
    bad("output digest", "mid", f"{head}# output {digest(body.encode())}\n{crlf}")
    bad("malformed line", "mid", reseal(text["mid"], crlf))
    bad("exit status", "sweep", text["sweep"].replace("# exit 0", "# exit 1", 1))
    bad("command", "sweep", text["sweep"].replace("# command sweep 67 72", "# command sweep 67 73", 1))
    return n


def run_new(folder):
    """The same for the programs in `wide/`."""
    n = 0
    text = {p: (folder / (C.name_of(p, a) + ".log")).read_bytes().decode() for p, a in NEW_SAMPLES}
    args = dict(NEW_SAMPLES)
    body = {p: C.read_record(t.encode(), p, args[p])[0] for p, t in text.items()}
    value = {p: C.CHECK[p](args[p], b) for p, b in body.items()}

    def full(p, t):
        C.CHECK[p](args[p], C.read_record(t.encode(), p, args[p])[0])

    def bad(why, p, changed):
        nonlocal n
        C.need(changed != body[p], "control changed nothing: " + why)
        rejected(why, full, p, reseal(text[p], changed))
        n += 1

    def put(p, pattern, new):
        found = re.search(pattern, body[p], re.M)
        C.need(found, "control pattern " + pattern)
        return body[p][:found.start(1)] + new + body[p][found.end(1):]

    def edit(p, start, change, k=0):
        """Apply `change` to the list of lines at the k-th line with this beginning."""
        b = body[p].split("\n")
        change(b, [i for i, x in enumerate(b) if x.startswith(start)][k])
        return "\n".join(b)

    def drop(b, i):
        b.pop(i)

    def double(b, i):
        b.insert(i, b[i])

    def swap(b, i):
        b[i], b[i + 1] = b[i + 1], b[i]

    def repeat(b, i):  # a line stands twice and its successor is lost
        b[i + 1] = b[i]

    tiny = F(1, 10**9)
    # 1. A bound just below, for a norm above 1 just above, the computed value.
    for p in text:
        for key, v in value[p].items():
            lower = key in ("wide first",) or key.startswith("wide ratio")
            old = C.wide.LIMIT[key]
            C.wide.LIMIT[key] = v + tiny if lower else v - tiny
            try:
                rejected({"witness": "(N9)", "gap0": "(N6)", "gap4": "(N7)"}.get(p.rstrip("5"), "(N8)"), full, p, text[p])
            finally:
                C.wide.LIMIT[key] = old
            n += 1
    up = lambda name: float(W.LIMIT[name] + tiny).hex()

    # 2. Profiles on the slabs.
    for p in ("cover0", "cover1", "cover4"):
        r, i = args[p][:2]
        row = W.table(r, "profiles", 6)[i]
        for column, v in enumerate(row):  # every column of the table, just outside its bound
            wrong = float(v * (1 + (-tiny if column == 2 else tiny))).hex()
            bad("profile bounds", p, put(p, rf"^profile {i} " + r"\S+ " * column + r"(\S+)", wrong))
        bad("number of pieces", p, edit(p, "piece ", drop))
        bad("number of pieces", p, edit(p, "piece ", double))
        bad("piece of a slab", p, edit(p, "piece ", lambda b, i: b.__setitem__(i + 2, b[i])))
        bad("grid of a piece", p, put(p, r"^grid=(\d+) ", "32"))
        bad("depth", p, put(p, r"^depth (\S+ \S+) ", "0x1p-9 0x1p-9"))
        bad("slab", p, put(p, r"^slab \d+ (\S+) ", float(W.depths(r, i, i)[0] + F(1, 10**6)).hex()))
        bad("profile", p, put(p, r"^profile (\d+) ", str(i + 1)))
        bad("order of lines", p, edit(p, "slab ", lambda b, i: b.insert(0, b.pop(i))))

    # 3. The gap and its edge.
    for p in ("gap0", "gap4"):
        r, l, h = args[p][:3]
        bad("depths of a shape", p, put(p, r"^shape \d+ \d+ (\S+) ", float(W.depths(r, l, h)[0] + F(1, 10**6)).hex()))
        bad("depths of a shape", p, put(p, r"^shape \d+ \d+ \S+ (\S+) ", float(W.depths(r, l, h)[1] - F(1, 10**6)).hex()))
        bad("slabs of a shape", p, put(p, r"^shape \d+ (\d+) ", str(h - 1)))
        bad("the plunge is not shown", p, put(p, r"^exact deficit (\S+) ", "-0x1p-3"))
        bad("the plunge is not shown", p, put(p, r"^exact deficit (\S+) ", "0x0p+0"))
        bad("mesh", p, put(p, r"^n=(\d+) ", "8"))
        bad("mesh" if r == 0 else "malformed line", p, put(p, r"^n=.* (upper) Schur", "lower"))
        bad("differs from the exact number", p, put(p, r"^n=.* Rayleigh (\S+) ", "0.5"))
        bad("not an exact number", p, put(p, r"^exact deficit (\S+) ", "0x1p-1075"))
        bad("malformed line", p, put(p, r"^(exact deficit) ", "exact surplus"))
        bad("mesh" if r == 0 else "slabs of a shape", p, edit(p, "n=" if r == 0 else "shape ", lambda b, i: b.__setitem__(
            i, b[i].replace("groups=128", "groups=64") if r == 0 else b[i].replace(f"shape {l} ", f"shape {l + 1} "))))
    first, second = lines_of(body["gap0"], "exact")[-1][2::2]  # a norm of exactly 1, consistently in every line
    bad("(N6) norm", "gap0", body["gap0"].replace(first, "0x1p+0").replace(second, "0x1.d4p-1"))
    bad("norm values", "gap0", put("gap0", r"^exact first (\S+) ", "0x1.8p+0"))
    bad("norm values", "gap0", put("gap0", r"^exact first \S+ second (\S+)$", "0x1p-3"))
    bad("(N6) second", "gap0", put("gap0", r"^exact first \S+ second (\S+)$", up("wide second")))
    bad("norm values", "gap4", put("gap4", r"^exact norm (\S+)$", "0x1p-3"))
    big = float(W.LIMIT["wide norm 4"] + tiny)
    bad("(N7) norm", "gap4", re.sub(r"^(exact norm |exact deficit \S+ Schur )\S+", lambda m: m[1] + big.hex(),
                                    body["gap4"], flags=re.M))

    # 4. The frequency cells.
    p = "sweep0"
    bad("(N8) bound for x <= 6", p, put(p, r"^exact 1 s .* (\S+)$", up("wide low 0")))
    bad("cells", p, edit(p, "exact 1 s", drop))
    bad("cells", p, edit(p, "exact 1 s", double))
    bad("cells", p, edit(p, "exact 3 y", drop))
    bad("order of lines", p, edit(p, "band 1 ", swap))
    second = lambda b, i: b.__setitem__(i, b[i - 2])  # a cell stands twice, its successor is lost
    bad("cutoff cell", p, edit(p, "exact 1 s", second, 1))
    bad("interior cells: gap", p, edit(p, "exact 3 y", second, 1))
    bad("interval of x", p, put(p, r"^exact 1 y (\S+ \S+) ", "0x1p+0 0x1p+0"))
    bad("parameter of an interior cell out of range", p, put(p, r"^exact 1 y (\S+ \S+ \S+) ", "0x1p+0 0x1p+0 0x0p+0"))
    bad("x = j at s0 = 0", p, put(p, r"^exact 1 s (\S+) ", "0x1.0000000000001p+0"))
    bad("one circular cutoff orbit", p, put(p, r"^cut 3 \S+ (\S+) ", "0x1.fp-1"))
    bad("lower end of the interior cells", p, put(p, r"^cut 2 .* (\S+)$", "0x1p-1"))
    bad("stated number of cells", p, put(p, r"^jobs (\d+)$", "1"))
    p = "mid0"
    bad("(N8) bound for 6 <=", p, put(p, r"^bin 7 \S+ (\S+)$", up("wide middle 0")))
    bad("(N8) bound for x >=", p, put(p, r"^exact tail \S+ (\S+)$", up("wide tail 0")))
    bad("number of intervals", p, edit(p, "bin 100 ", drop))
    bad("number of intervals", p, edit(p, "bin 100 ", double))
    bad("missing or repeated", p, edit(p, "bin 100 ", repeat))
    bad("missing or repeated", p, edit(p, "bin 100 ", swap))
    bad("tail", p, put(p, r"^exact tail (\S+) ", "0x1.4p+5"))
    bad("stated beginning of the tail", p, put(p, r"^x>=(\d+) ", "40"))
    bad("sign", p, put(p, r"^bin 9 \S+ (\S+)$", "-0x1p-1"))
    for p in ("sweep0", "mid0"):
        bad("harmonics", p, edit(p, "mode 5 ", drop))
        bad("shapes", p, edit(p, "shape 3 3 ", drop))
        bad("depths of a shape", p, put(p, r"^shape 3 3 (\S+) ", "0x1p-4"))
        bad("cutoff", p, edit(p, "paired 2 ", drop))
        bad("cutoff", p, put(p, r"^paired 2 (\S+)$", "-0x1p-3"))
        bad("geometry", p, put(p, r"^exact Q (\S+) ", "0x0p+0"))
        bad("sizes", p, put(p, r"^sizes U (\S+) ", "0x1p-1"))
        bad("decimal out of range", p, put(p, r"^total (\S+) ", "1e+999"))

    # 5. The orbit slower than the plunge.
    p = "witness5"
    bad("(N9)", p, put(p, r" ratio (\S+) ", "0x1p+0"))
    bad("depth", p, put(p, r"^exact depth (\S+) ", "0x1.2p+3"))
    bad("turning point", p, put(p, r" a (\S+) ratio", "0x1p-7"))
    bad("order", p, put(p, r" ratio \S+ (\S+)$", "0x1p+0"))
    bad("exactly one line", p, edit(p, "exact ", double))
    bad("malformed line", p, put(p, r"^(exact depth) ", "exact depths"))

    # 6. The lists of computations.
    jobs = W.plan()
    for kind in ("cover0", "cover3", "gap0", "gap2", "sweep1", "mid0", "witness5"):
        chosen = [j for j in jobs if j[0] == kind][1]
        rejected("depths of", W.check_plan, [j for j in jobs if j != chosen])
        rejected("depths of", W.check_plan, jobs + [chosen])
        n += 2
    # 7. Provenance.
    t = text["gap0"]
    for damaged, why in ((t.replace("# exit 0", "# exit 2", 1), "exit status"), (t + " ", "output digest"),
                         (t.replace("# command gap0 0 72", "# command gap0 0 64", 1), "command"),
                         (re.sub(r"^# sources \S+", "# sources " + "0" * 64, t, count=1, flags=re.M), "source digest")):
        C.need(damaged != t, "control changed nothing")
        rejected(why, full, "gap0", damaged)
        n += 1
    return n
