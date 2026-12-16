"""Synthetic-only abundance review. No network, shell or arbitrary data input."""

from pathlib import Path
import argparse, hashlib, json, csv, platform, re
import numpy as np
import scipy
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / "assets"
SAMPLES = ["E1", "E2", "E3", "T1", "T2", "T3"]
TYPES = ["miRNA", "tRNA", "rRNA", "other", "Unassigned"]
BASES = "ACGU"


def check(ok, msg="Invalid input"):
    if not ok:
        raise ValueError(msg)


def read(f):
    return json.loads((A / f).read_text(encoding="utf8"))


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def digest(p):
    return hashlib.sha256(json.dumps(p, sort_keys=True).encode()).hexdigest()


def guard(p, token):
    check(digest(p) == token, "Missing or stale preview confirmation")


def verify():
    h = read("checks.json")
    check(all(sha(A / k) == v for k, v in h.items()), "Input checksum mismatch")
    return h


def plan(top=20, reads=1, rep=2, rank="all", actor="demo"):
    import matplotlib

    check(
        all(type(x) == int and x >= 1 for x in (top, reads, rep))
        and top <= 100
        and rep <= 3
        and reads <= 1000000
    )
    check(rank in ("all", "E", "T") and re.fullmatch("[A-Za-z0-9_-]{1,40}", actor))
    return dict(
        top=top,
        reads=reads,
        rep=rep,
        rank=rank,
        actor=actor,
        version="0.4",
        mode="synthetic preview only",
        source=read("provenance.json"),
        inputs=verify(),
        code=[sha(ROOT / "scripts" / s) for s in ["abundance.py", "plots.py"]],
        methods=sha(ROOT / "references/method.md"),
        versions=[
            platform.python_version(),
            np.__version__,
            scipy.__version__,
            matplotlib.__version__,
        ],
    )


def detect(x, r, k):
    return (x >= r).sum(0) >= k


def overlap(x, r, k):
    a, b = detect(x[:3], r, k), detect(x[3:], r, k)
    return [int(t.sum()) for t in [a & ~b, a & b, b & ~a, ~(a | b)]]


def calculate():
    verify()
    ref = read("reference.json")
    fam = read("family.json")
    names = sorted(fam)
    family = sorted(set(fam.values()))
    seq = {m: s.replace("T", "U") for s, m in ref.items() if m in fam}
    check(set(seq) == set(names))
    counts = np.zeros((6, len(names)), int)
    nt = np.zeros((6, 13), int)
    ct = np.zeros((6, 5), int)
    for j, sm in enumerate(SAMPLES):
        lines = (A / (sm + "_clean.fq")).read_text().splitlines()
        seen = set()
        check(lines and not len(lines) % 4)
        for i in range(0, len(lines), 4):
            h, s, plus, q = lines[i : i + 4]
            check(
                h.startswith("@")
                and h not in seen
                and plus.startswith("+")
                and len(q) == len(s)
                and 18 <= len(s) <= 30
                and re.fullmatch("[ACGT]+", s)
            )
            seen.add(h)
            nt[j, len(s) - 18] += 1
            m = ref.get(s, "Unassigned")
            if m in fam:
                counts[j, names.index(m)] += 1
                m = "miRNA"
            ct[j, TYPES.index(m)] += 1
    sizes = nt.sum(1)
    tot = counts.sum(1)
    check(
        np.all(tot > 0)
        and np.array_equal(sizes, ct.sum(1))
        and np.array_equal(tot, ct[:, 0])
    )
    rpm = counts / tot[:, None] * 1e6
    types = ct / sizes[:, None] * 100
    lengths = nt / sizes[:, None] * 100
    bins = np.stack(
        [lengths[:, :2].sum(1), lengths[:, 2:5].sum(1), lengths[:, 5:].sum(1)], axis=1
    )
    mat = np.array([[fam[m] == f for f in family] for m in names], int)
    families = rpm @ mat / 1e4
    members = mat.sum(0)
    lens = sorted({len(x) for x in seq.values()})
    first = np.zeros((6, len(lens), 4))
    position = np.zeros((6, max(lens), 4))
    for i, m in enumerate(names):
        s = seq[m]
        first[:, lens.index(len(s)), BASES.index(s[0])] += counts[:, i]
        for j, b in enumerate(s):
            position[:, j, BASES.index(b)] += counts[:, i]
    first_n = first.sum(-1)
    pos_n = position.sum(-1)
    for x in [first, position]:
        den = x.sum(-1, keepdims=True)
        x[:] = np.divide(100 * x, den, out=np.full_like(x, np.nan), where=den > 0)
    curve = np.cumsum(np.sort(rpm, axis=1)[:, ::-1], axis=1) / 1e4
    log = np.log2(rpm + 1)
    u, s, v = np.linalg.svd(log - log.mean(0), full_matrices=False)
    pc = u * s
    var = 100 * s**2 / (s**2).sum()
    corr = np.corrcoef(rankdata(counts, axis=1))
    return {
        k: v
        for k, v in locals().items()
        if k
        in "sizes names counts rpm nt ct types lengths bins families members family first position lens first_n pos_n curve log pc var corr".split()
    }


def order(d, p):
    x = d["rpm"][{"all": slice(None), "E": slice(0, 3), "T": slice(3, None)}[p["rank"]]]
    return np.argsort(-x.mean(0), kind="stable")[: p["top"]]


def tables(d, p, out):
    def write(name, header, rows):
        with (out / (name + ".csv")).open("x", encoding="utf-8-sig", newline="") as h:
            w = csv.writer(h)
            w.writerow(header)
            w.writerows(rows)

    for k, cols in [
        ("counts", d["names"]),
        ("rpm", d["names"]),
        ("nt", range(18, 31)),
        ("lengths", range(18, 31)),
        ("ct", TYPES),
        ("types", TYPES),
        ("bins", ["18-19", "20-22", "23-30"]),
        ("families", d["family"]),
        ("curve", range(1, 17)),
        ("corr", SAMPLES),
        ("pc", ["PC" + str(i) for i in range(1, 7)]),
    ]:
        write(k, ["sample", *cols], [[sm, *row] for sm, row in zip(SAMPLES, d[k])])
    for k, n, cols in [
        ("first", "first_n", d["lens"]),
        ("position", "pos_n", range(1, 24)),
    ]:
        write(
            k,
            ["sample", "length" if k == "first" else "position", "denominator", *BASES],
            [
                [sm, c, int(d[n][j, i]), *d[k][j, i]]
                for j, sm in enumerate(SAMPLES)
                for i, c in enumerate(cols)
            ],
        )
    x = d["counts"]
    e, t = (x[:3] >= p["reads"]).sum(0), (x[3:] >= p["reads"]).sum(0)
    a, b = d["rpm"][:3], d["rpm"][3:]
    k = p["rep"]
    ranks = list(order(d, p))
    write(
        "catalog",
        [
            "ID",
            "illustrative_family",
            "E_mean_RPM",
            "T_mean_RPM",
            "E_sd",
            "T_sd",
            "E_n",
            "T_n",
            "detected",
            "rank_in_plot",
        ],
        [
            [
                m,
                read("family.json")[m],
                a[:, i].mean(),
                b[:, i].mean(),
                a[:, i].std(ddof=1),
                b[:, i].std(ddof=1),
                e[i],
                t[i],
                ["neither", "T", "E", "both"][int(e[i] >= k) * 2 + int(t[i] >= k)],
                ranks.index(i) + 1 if i in ranks else "",
            ]
            for i, m in enumerate(d["names"])
        ],
    )
    write(
        "thresholds",
        ["min_reads", "min_libraries", "E_only", "shared", "T_only", "neither"],
        [
            [r, k, *overlap(x, r, k)]
            for r in sorted({1, 5, 10, 20, p["reads"]})
            for k in [1, 2, 3]
        ],
    )
    write("variance", ["PC", "percent"], enumerate(d["var"], 1))


def main():
    cli = argparse.ArgumentParser(allow_abbrev=False)
    cli.add_argument("action", choices=["preview", "render"])
    for key, default in [
        ("top", 20),
        ("reads", 1),
        ("rep", 2),
        ("rank", "all"),
        ("actor", "demo"),
    ]:
        cli.add_argument("--" + key, default=default, type=type(default))
    cli.add_argument("--approved")
    args = vars(cli.parse_args())
    action = args.pop("action")
    token = args.pop("approved")
    p = plan(**args)
    h = digest(p)
    if action == "preview":
        print(json.dumps(dict(plan=p, digest=h), indent=2))
        return
    guard(p, token)
    d = calculate()
    out = Path("abundance-" + h[:12])
    out.mkdir()
    from plots import render

    tables(d, p, out)
    render(d, p, out)
    check(plan(**args) == p, "source changed")
    (out / "manifest.json").write_text(
        json.dumps(
            dict(
                plan=p,
                digest=h,
                outputs={
                    f.relative_to(out).as_posix(): sha(f)
                    for f in out.rglob("*")
                    if f.is_file()
                },
            ),
            indent=2,
        )
    )
    print(out)


if __name__ == "__main__":
    main()
