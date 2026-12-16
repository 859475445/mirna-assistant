"""Local, synthetic results only. All parameters are data, never commands."""

import argparse, csv, hashlib, io, json, math, re, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CASES = {
    "vesicle": "Vesicle / Tissue",
    "leaf": "Leaf B / Leaf A",
    "terms": "Independent simulated gene sets",
}


def check(ok, message="invalid parameters"):
    if not ok:
        raise ValueError(message)


def dump(x):
    return json.dumps(
        x, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":")
    )


def sha(x):
    return hashlib.sha256(x).hexdigest()


FIXTURES = {
    "vesicle": "04e4a65eb3fc4d7e740c3651701c22e5a363c94f458f9cd852bfbb4453f4c22d",
    "leaf": "3183ae2d09c63677ac4b52a5a2ce75d09896abdc22cdf512678f724defcf5065",
    "terms": "1bad7065178864380b2e177097dd07cd19f9f8023f6da139814efd45d8c7da4c",
}


def samples(case):
    check(case in CASES)
    data = (ROOT / "assets" / (case + ".csv")).read_bytes()
    check(sha(data) == FIXTURES[case], "synthetic fixture changed")
    return data


def parse(case, text):
    terms = case == "terms"
    fields = (
        "id,library,hits,fold,padj" if terms else "id,case_cpm,control_cpm,log2fc,padj"
    ).split(",")
    table = csv.reader(io.StringIO(text), strict=True)
    check(next(table, []) == fields, "required columns or order")
    rows = []
    seen = set()
    for cells in table:
        check(len(cells) == 5, "bad width")
        r = dict(zip(fields, cells))
        key = r["id"]
        check(
            re.fullmatch("[A-Za-z][A-Za-z0-9 -]{0,45}", key) and key not in seen,
            "duplicate or invalid ID",
        )
        seen.add(key)
        for k in fields[1:]:
            if k != "library":
                r[k] = float(r[k])
                check(math.isfinite(r[k]), "non-finite")
        check(0 < r["padj"] <= 1, "adjusted P outside (0,1]")
        if terms:
            check(
                r["library"] in ("KEGG", "GO")
                and r["hits"].is_integer()
                and r["hits"] >= 0
                and r["fold"] >= 0
            )
        else:
            check(min(r["case_cpm"], r["control_cpm"]) >= 0, "negative CPM")
        rows.append(r)
    check(rows, "empty input")
    return rows


def plan(case, actor, opts):
    check(
        type(opts) == dict and re.fullmatch("[a-zA-Z0-9_-]{1,48}", actor),
        "invalid options or alias",
    )
    raw = samples(case)
    rows = parse(case, raw.decode("utf8"))
    terms = case == "terms"
    p = dict(alpha=0.05, keep=4, display=2)
    if terms:
        p.update(library="both", sort="fold", plot="bar")
    else:
        p.update(direction="up", effect=1, min_cpm=0, sort="abundance", plot="volcano")
    check(opts.keys() <= p.keys(), "unknown fields")
    p.update(opts)
    for k in ["keep", "display"]:
        check(type(p[k]) == int and 1 <= p[k] <= 100)
    check(p["display"] <= p["keep"], "display exceeds keep")
    for k in ["alpha"] + ([] if terms else ["effect", "min_cpm"]):
        check(type(p[k]) in (int, float) and math.isfinite(p[k]) and p[k] >= 0)
        p[k] = float(p[k])
    check(0 < p["alpha"] <= 1)
    if terms:
        check(
            p["library"] in ["both", "KEGG", "GO"]
            and p["sort"] in ["fold", "padj"]
            and p["plot"] == "bar"
        )
    else:
        check(
            p["direction"] in ["up", "down", "both"]
            and p["sort"] in ["abundance", "effect", "padj"]
            and p["plot"] in ["volcano", "bar"]
        )
    a = dict(
        case=case,
        comparison=CASES[case],
        synthetic=True,
        actor=actor,
        params=p,
        version="0.2.0",
        rows=len(rows),
        data=sha(raw),
        code=sha(Path(__file__).read_bytes()),
        rules=sha((ROOT / "references/contract.md").read_bytes()),
    )
    return dict(a, digest=sha(dump(a).encode()))


def execute(a, digest, actor):
    expected = plan(a["case"], actor, a["params"])
    check(
        dump(expected) == dump(a) and digest == expected["digest"], "approval mismatch"
    )
    case = a["case"]
    p = a["params"]
    terms = case == "terms"
    raw = samples(case)
    check(sha(raw) == a["data"])
    rows = parse(case, raw.decode("utf8"))
    for r in rows:
        reasons = []
        if r["padj"] >= p["alpha"]:
            reasons.append("BH")
        if terms:
            if p["library"] not in ("both", r["library"]):
                reasons.append("library")
        else:
            f = r["log2fc"]
            if abs(f) <= p["effect"]:
                reasons.append("effect")
            if p["direction"] not in ("both", "up" if f > 0 else "down"):
                reasons.append("direction")
            if r["case_cpm"] < p["min_cpm"]:
                reasons.append("CPM")
        r["reason"] = "|".join(reasons)

    def sort(r):
        return (
            {
                "padj": r["padj"],
                "fold": -r.get("fold", 0),
                "effect": -abs(r.get("log2fc", 0)),
                "abundance": -r.get("case_cpm", 0),
            }[p["sort"]],
            r["id"],
        )

    eligible = sorted((r for r in rows if not r["reason"]), key=sort)
    selected = [r["id"] for r in eligible[: p["keep"]]]
    shown = selected[: p["display"]]
    for r in rows:
        r.update(selected=r["id"] in selected, shown=r["id"] in shown)
        if not r["reason"] and not r["selected"]:
            r["reason"] = "rank"
    return dict(
        plan=a,
        rows=rows,
        eligible=len(eligible),
        selected=selected,
        shown=shown,
        status="complete" if selected else "empty",
    )


def graph(r):
    a = r["plan"]
    p = a["params"]
    rows = r["rows"]
    buf = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 640 360" font-family="Arial,sans-serif" font-size="13" fill="#254456"><rect width="640" height="360" fill="#fff"/>'
    ]

    def label(x, y, t):
        buf.append(f'<text x="{x}" y="{y}">{t}</text>')

    label(22, 24, "SIMULATED   /   " + a["comparison"])
    if p["plot"] == "volcano":
        dx = max(1, p["effect"], *(abs(x["log2fc"]) for x in rows)) * 1.2
        dy = (
            max(1, -math.log10(p["alpha"]), *(-math.log10(x["padj"]) for x in rows))
            * 1.12
        )
        X = lambda n: 322 + 250 * n / dx
        Y = lambda n: 294 - 223 * n / dy
        label(20, 51, "−log10(BH adjusted P)")
        for i in range(5):
            y = Y(i * dy / 4)
            buf.append(f'<path d="M55 {y}h540" stroke="#dfebef"/>')
            label(20, y + 4, round(i * dy / 4, 1))
            label(X((i - 2) * dx / 2) - 10, 315, round((i - 2) * dx / 2, 1))
        label(289, 341, "log2FC")
        for n in [-p["effect"], p["effect"]]:
            buf.append(
                f'<path d="M{X(n)} 65V294" stroke="#84959f" stroke-dasharray="4 4"/>'
            )
        buf.append(
            f'<path d="M55 {Y(-math.log10(p["alpha"]))}h540" stroke="#84959f" stroke-dasharray="4 4"/>'
        )
        for x in rows:
            u = X(x["log2fc"])
            v = Y(-math.log10(x["padj"]))
            c = "#007e75" if x["selected"] else "#b4c4d2"
            buf.append(
                f'<circle cx="{u}" cy="{v}" r="6" fill="{c}"><title>{x["id"]}</title></circle>'
            )
            if x["shown"]:
                label(u + 8, v - 6, x["id"])
        label(439, 51, "Teal = selected")
    else:
        field = {"terms": "fold"}.get(a["case"], "case_cpm")
        label(22, 52, "Fold enrichment" if field == "fold" else "Case mean CPM")
        data = [next(x for x in rows if x["id"] == key) for key in r["shown"]]
        if not data:
            label(22, 122, "No retained rows")
        for i, x in enumerate(data):
            y = 76 + i * 245 / len(data)
            w = 340 * x[field] / max(1, max(z[field] for z in data))
            label(22, y + 12, x["id"])
            buf.append(
                f'<rect x="175" y="{y}" width="{w}" height="14" fill="#007e75"/>'
            )
            label(185 + w, y + 12, x[field])
    label(490, 345, a["digest"][:12])
    return "".join(buf) + "</svg>"


def main():
    cli = argparse.ArgumentParser(allow_abbrev=False)
    cli.add_argument("op", choices=["preview", "run"])
    cli.add_argument("case", choices=list(CASES))
    cli.add_argument("--actor", required=True)
    cli.add_argument("--params", required=True)
    cli.add_argument("--approved")
    args = cli.parse_args()

    def unique(pairs):
        check(len(dict(pairs)) == len(pairs), "duplicate key")
        return dict(pairs)

    a = plan(args.case, args.actor, json.loads(args.params, object_pairs_hook=unique))
    if args.op == "preview":
        print(dump(a))
        return
    r = execute(a, args.approved, args.actor)
    dest = Path("review-" + a["digest"][:16])
    dest.mkdir(exist_ok=False)
    (dest / "report.json").write_text(dump(r), encoding="utf8")
    (dest / "plot.svg").write_text(graph(r), encoding="utf8")
    with (dest / "audit.csv").open("w", newline="", encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(r["rows"][0]))
        w.writeheader()
        w.writerows(r["rows"])
    print(dest)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, FileExistsError, csv.Error) as e:
        sys.exit(str(e))
