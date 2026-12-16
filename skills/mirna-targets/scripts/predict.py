"""Two pinned, offline command-line predictors on a fixed, synthetic benchmark."""

from pathlib import Path
import json, hashlib, shutil, csv, argparse, subprocess, re, math

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "assets/demo.json"
PIN = {
    "miranda": (
        "miranda",
        "3.3a",
        "6f76a2ecb5cbae6b0fffb3613a23bae78f20f1c7a687927ee405b867a7eba607",
    ),
    "rnahybrid": (
        "RNAhybrid",
        "2.1.2",
        "ef2a11d6167f7f9c4d61a99380b797c2b3512c3d4b5b5e0c7293444ea980b898",
    ),
}


def check(ok, why="invalid setting or data"):
    if not ok:
        raise ValueError(why)


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def digest(p):
    return hashlib.sha256(
        json.dumps(p, sort_keys=True, allow_nan=False).encode()
    ).hexdigest()


def guard(p, h):
    check(h == digest(p), "Missing or stale confirmation")


def overlaps(x, y):
    return max(x[0], y[0]) <= min(x[1], y[1])


def load():
    check(
        sha(DATA) == "aff34aa525ec396836ca222072155774eeee314c566938ccb59c6f7f56bddc17"
    )
    return json.loads(DATA.read_text())


def select(source, library, rank, top, ids):
    data = load()
    q = data["seq"]
    check(
        source in ("observed", "panel")
        and library in ("primary", "full")
        and rank in ("E", "T", "all")
    )
    if source == "panel":
        q = {k: v for k, v in q.items() if int(k[-2:]) % 2}
    if ids:
        check(
            top == None
            and rank == "all"
            and set(ids) <= q.keys()
            and len(ids) == len(set(ids))
        )
        q = {k: q[k] for k in ids}
    if top != None:
        check(1 <= top <= len(q) and rank != "all")
        rpm = {x["ID"]: float(x[rank + "_mean_RPM"]) for x in data["abundance"]}
        q = {k: q[k] for k in sorted(q, key=lambda k: (-rpm[k], k))[:top]}
    else:
        check(rank == "all")
    t = {v["tx"]: v for v in data["targets"] if library == "full" or v["primary"]}
    check(
        q
        and t
        and len(set(q.values())) == len(q)
        and all(
            re.fullmatch("[ACGU]+", x)
            for x in [*q.values(), *(r["seq"] for r in t.values())]
        )
    )
    return q, t


def binary(m):
    name, v, expected = PIN[m]
    f = shutil.which(name)
    check(
        f and sha(Path(f)) == expected,
        "Missing or unverified binary: " + name + " " + v,
    )
    return str(Path(f).resolve())


FROZEN = {
    "miranda": "f9610f3870cbf31430fd5523425c0510ef7dffe863c109e02217c72c331bddce",
    "rnahybrid": "927c3074de7a583e900eec9e7be1b8efdda554ce1092d8a1e76a427006de7e67",
}


def plan(opts):
    q, t = select(**{k: opts[k] for k in ["source", "library", "rank", "top", "ids"]})
    check(re.fullmatch("[a-zA-Z0-9_-]{1,40}", opts["actor"]))
    check(
        100 <= opts["score"] <= 250
        and -60 <= opts["mir_energy"] <= 0
        and -60 <= opts["hyb_energy"] <= 0
    )
    cmd = {
        "miranda": [
            "query.fa",
            "target.fa",
            "-sc",
            str(opts["score"]),
            "-en",
            str(opts["mir_energy"]),
            "-scale",
            "4",
            "-strict",
            "-quiet",
        ],
        "rnahybrid": [
            "-s",
            "3utr_human",
            "-c",
            "-f",
            "2,8",
            "-e",
            str(opts["hyb_energy"]),
            "-b",
            "1",
            "-t",
            "target.fa",
            "-q",
            "query.fa",
        ],
    }
    methods = list(cmd) if opts["method"] == "both" else [opts["method"]]
    if opts["replay"]:
        check(
            (opts["score"], opts["mir_energy"], opts["hyb_energy"]) == (168, -10, -20),
            "replay needs fixed thresholds",
        )
        for m in methods:
            check(sha(ROOT / "assets" / (m + ".txt")) == FROZEN[m])
    else:
        for m in methods:
            binary(m)
    return dict(
        version="0.5",
        frozen=FROZEN if opts["replay"] else {},
        scope="synthetic test only / QC hold",
        options=opts,
        query=list(q),
        target=list(t),
        input=sha(DATA),
        upstream=load()["upstream"],
        code=sha(Path(__file__)),
        policy=sha(ROOT / "references/policy.md"),
        tools={m: PIN[m] for m in methods},
        commands={m: cmd[m] for m in methods},
    )


def parse(m, raw, q, t):
    hits = []
    ref = ""
    if m == "miranda":
        check("miranda v3.3a" in raw and "Complete" in raw, "incomplete miRanda")
    for ln in raw.splitlines():
        if not ln.strip():
            continue
        if m == "miranda":
            if ln.strip().startswith("Ref:"):
                ref = ln.split()[2].replace("-", "").upper().replace("T", "U")
            if not ln.startswith(">") or ln.startswith(">>"):
                continue
            mi, tx, score, en, qpos, span, *_ = ln[1:].split("\t")
            start, end = map(int, span.split())
            check(math.isfinite(float(score)))
        else:
            a = ln.split(":")
            check(len(a) == 11, "RNAhybrid record")
            tx, nt, mi, nq, en, _, pos, x, y, _, _ = a
            check(
                len(x) == len(y)
                and int(nt) == len(t[tx]["seq"])
                and int(nq) == len(q[mi])
            )
            ref = "".join(i if i != " " else j for i, j in zip(x, y)).replace(" ", "")
            start = int(pos)
            end = start + len(ref) - 1
            score = ""
        check(
            mi in q
            and tx in t
            and 1 <= start <= end <= len(t[tx]["seq"])
            and math.isfinite(float(en))
        )
        site = t[tx]["seq"][start - 1 : end]
        check(site == ref, "site mismatch, inspect raw results")
        hits.append(
            dict(
                miRNA=mi,
                mature_5to3=q[mi],
                gene=t[tx]["gene"],
                transcript=tx,
                method=m,
                start=start,
                end=end,
                target_5to3=site,
                score=score,
                energy_kcal_mol=float(en),
                evidence="SIMULATED prediction",
            )
        )
    return hits


def combine(rows):
    for r in rows:
        other = [
            x
            for x in rows
            if x["miRNA"] == r["miRNA"]
            and x["gene"] == r["gene"]
            and x["method"] != r["method"]
        ]
        same = [x for x in other if x["transcript"] == r["transcript"]]
        r.update(
            both_gene=int(bool(other)),
            both_transcript=int(bool(same)),
            overlap=int(
                any(
                    overlaps((x["start"], x["end"]), (r["start"], r["end"]))
                    for x in same
                )
            ),
        )
    return rows


def write(d, name, fields, rows):
    with (d / name).open("x", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields.split())
        w.writeheader()
        w.writerows(rows)


def run(opts, h):
    p = plan(opts)
    guard(p, h)
    q, t = select(**{k: opts[k] for k in ["source", "library", "rank", "top", "ids"]})
    d = Path("targets-" + h[:12])
    d.mkdir()
    for f, z in [("query", q), ("target", {k: v["seq"] for k, v in t.items()})]:
        (d / (f + ".fa")).write_text(
            "".join(">" + k + "\n" + v + "\n" for k, v in z.items())
        )
    hits = []
    for m, args in p["commands"].items():
        if opts["replay"]:
            raw = (ROOT / "assets" / (m + ".txt")).read_text()
            qall, tall = select("observed", "full", "all", None, [])
            hits.extend(
                x
                for x in parse(m, raw, qall, tall)
                if x["miRNA"] in q and x["transcript"] in t
            )
            (d / (m + "-full-replay.txt")).write_text(raw)
            continue
        result = subprocess.run(
            [binary(m), *args],
            cwd=d,
            capture_output=True,
            timeout=90,
            check=True,
            text=True,
        )
        (d / (m + ".txt")).write_text(result.stdout)
        if result.stderr.strip():
            raise ValueError(result.stderr[:300])
        hits.extend(parse(m, result.stdout, q, t))
    combine(hits)
    hits.sort(
        key=lambda x: (x["miRNA"], x["gene"], x["transcript"], x["start"], x["method"])
    )
    write(
        d,
        "sites.csv",
        "miRNA mature_5to3 gene transcript method start end target_5to3 score energy_kcal_mol evidence both_gene both_transcript overlap",
        hits,
    )
    pairs = []
    for mi, g in sorted({(x["miRNA"], x["gene"]) for x in hits}):
        z = [x for x in hits if (x["miRNA"], x["gene"]) == (mi, g)]
        pairs.append(
            dict(
                miRNA=mi,
                mature_5to3=q[mi],
                gene=g,
                transcripts="|".join(sorted(set(x["transcript"] for x in z))),
                methods="|".join(sorted(set(x["method"] for x in z))),
                records=len(z),
                both_gene=max(x["both_gene"] for x in z),
                both_transcript=max(x["both_transcript"] for x in z),
                overlap=max(x["overlap"] for x in z),
            )
        )
    write(
        d,
        "pairs.csv",
        "miRNA mature_5to3 gene transcripts methods records both_gene both_transcript overlap",
        pairs,
    )
    meta = {x["ID"]: x for x in load()["abundance"]}
    summary = []
    for mi, seq in q.items():
        z = [x for x in pairs if x["miRNA"] == mi]
        summary.append(
            dict(
                miRNA=mi,
                mature_5to3=seq,
                nt=len(seq),
                E_RPM=round(float(meta[mi]["E_mean_RPM"]), 3),
                T_RPM=round(float(meta[mi]["T_mean_RPM"]), 3),
                **{
                    m: sum(m in x["methods"] for x in z) if m in p["commands"] else "NA"
                    for m in PIN
                },
                union=len(z),
                both=sum(x["both_gene"] for x in z)
                if len(p["commands"]) == 2
                else "NA",
                genes="|".join(x["gene"] for x in z),
            )
        )
    write(
        d,
        "mirnas.csv",
        "miRNA mature_5to3 nt E_RPM T_RPM miranda rnahybrid union both genes",
        summary,
    )
    write(d, "targets.csv", "gene tx primary seq", list(t.values()))
    stats = dict(
        queries=len(q),
        queries_with_hits=sum(bool(x["union"]) for x in summary),
        background_genes=len({x["gene"] for x in t.values()}),
        background_transcripts=len(t),
        records=len(hits),
        genes=len({x["gene"] for x in pairs}),
        pairs=len(pairs),
        both_genes=len({x["gene"] for x in pairs if x["both_gene"]}),
        **{
            k: sum(x[k] for x in pairs)
            for k in ["both_gene", "both_transcript", "overlap"]
        },
    )
    for m in p["commands"]:
        z = [x for x in hits if x["method"] == m]
        stats[m] = dict(
            records=len(z),
            queries=len({x["miRNA"] for x in z}),
            genes=len({x["gene"] for x in z}),
            pairs=len({(x["miRNA"], x["gene"]) for x in z}),
        )
    guard(plan(opts), h)
    (d / "manifest.json").write_text(
        json.dumps(
            dict(
                plan=p,
                digest=h,
                summary=stats,
                files={f.name: sha(f) for f in d.iterdir()},
            ),
            indent=2,
        )
    )
    print(json.dumps(stats))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(allow_abbrev=False)
    cli.add_argument("action", choices=["preview", "run"])
    cli.add_argument("--approved")
    for k, options in [
        ("source", ["observed", "panel"]),
        ("library", ["full", "primary"]),
        ("rank", ["all", "E", "T"]),
        ("method", ["both", "miranda", "rnahybrid"]),
    ]:
        cli.add_argument("--" + k, choices=options, default=options[0])
    for k, v in [
        ("score", 168),
        ("mir-energy", -10),
        ("hyb-energy", -20),
        ("top", None),
    ]:
        cli.add_argument("--" + k, type=int, default=v)
    cli.add_argument("--ids", nargs="+", default=[])
    cli.add_argument("--actor", default="demo")
    cli.add_argument("--replay", action="store_true")
    opts = vars(cli.parse_args())
    act = opts.pop("action")
    h = opts.pop("approved")
    if act == "preview":
        p = plan(opts)
        print(json.dumps(dict(plan=p, digest=digest(p)), indent=2))
    else:
        run(opts, h)
