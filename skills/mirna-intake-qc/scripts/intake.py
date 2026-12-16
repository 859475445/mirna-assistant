"""Synthetic small-RNA intake. Python 3.10+, Cutadapt 5.2 and FastQC 0.12.1."""

from pathlib import Path
import hashlib, sys, json, io, csv, collections, uuid, argparse, subprocess, zipfile, re, datetime, shutil, platform

ROOT = Path(__file__).resolve().parents[1]
A = ROOT / "assets"


def check(ok, why="invalid"):
    if not ok:
        raise ValueError(why)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def dump(x):
    return json.dumps(x, ensure_ascii=False, sort_keys=True, allow_nan=False)


def digest(x):
    return sha(dump(x).encode())


def confirm(x, h):
    check(digest(x) == h, "approval missing or stale")


def project(name, purpose, actor):
    check(
        all(x and x.strip() and len(x) <= 180 for x in (name, purpose, actor)),
        "name, purpose and user alias required",
    )
    return dict(
        name=name, purpose=purpose, actor=actor, id=uuid.uuid4().hex, synthetic=True
    )


def stats(raw):
    lines = raw.decode("ascii").splitlines()
    check(lines and len(lines) % 4 == 0, "truncated or empty FASTQ")
    seen = set()
    lengths = collections.Counter()
    n = g = b = q20 = q30 = 0
    for i in range(0, len(lines), 4):
        h, s, plus, q = lines[i : i + 4]
        key = h.split(" ")[0]
        check(
            key.startswith("@")
            and len(key) > 1
            and key not in seen
            and plus.startswith("+")
            and re.fullmatch("[ACGTN]+", s)
            and len(q) == len(s)
            and re.fullmatch("[!-~]+", q),
            "FASTQ format or repeated ID",
        )
        seen.add(key)
        lengths[str(len(s))] += 1
        n += s.count("N")
        g += s.count("G") + s.count("C")
        b += len(s)
        q20 += sum(ord(c) >= 53 for c in q)
        q30 += sum(ord(c) >= 63 for c in q)
    return dict(
        reads=len(seen),
        bases=b,
        Q20_pct=round(100 * q20 / b, 4),
        Q30_pct=round(100 * q30 / b, 4),
        N_pct=round(100 * n / b, 4),
        GC_pct=round(100 * g / (b - n), 4) if b > n else None,
        lengths=lengths,
    )


def classify(raw):
    if raw.startswith(b"@"):
        return dict(kind="FASTQ", reads=stats(raw)["reads"], stage="requires_manifest")
    line = raw.decode("utf-8-sig").splitlines()[0]
    fields = set(re.split("[,\t]", line.lower()))
    hits = [
        k
        for k, v in {
            "metadata": {"sample", "group", "file"},
            "differential": {"id", "log2fc", "padj"},
            "enrichment": {"library", "hits", "padj"},
            "expression": {"id", "case_cpm", "control_cpm"},
        }.items()
        if v <= fields
    ]
    return dict(kind=hits[0] if len(hits) == 1 else "unknown", evidence=sorted(fields))


def inventory(p):
    desired = json.loads((A / "checks.json").read_text())
    files = sorted(p.iterdir())
    check(
        {f.name for f in files} == set(desired),
        "only the complete synthetic file set is accepted",
    )
    found = {}
    for f in files:
        check(
            f.is_file() and not f.is_symlink() and f.stat().st_size < 100000,
            "unsafe input",
        )
        raw = f.read_bytes()
        check(sha(raw) == desired[f.name], "unknown file or changed contents")
        found[f.name] = classify(raw)
    check(len(set(desired.values())) == len(desired), "duplicate input")
    rows = list(csv.DictReader((p / "sheet.csv").read_text().splitlines()))
    check(
        len(rows) == len(set(x["sample"] for x in rows)) == len(files) - 1,
        "bad manifest",
    )
    check({x["file"] for x in rows} == set(desired) - {"sheet.csv"})
    for x in rows:
        check(
            found[x["file"]]["kind"] == "FASTQ"
            and [
                x[k] for k in ["stage", "assay", "layout", "umi", "adapter", "encoding"]
            ]
            == ["raw", "smallRNA", "SE", "no", "AGATCGGA", "33"],
            "stage unresolved",
        )
    return dict(files=found, manifest=rows, checksums=desired)


def versions():
    def ver(a):
        return subprocess.check_output(a, text=True, timeout=20).strip()

    c = ver([sys.executable, "-m", "cutadapt", "--version"])
    f = ver(["fastqc", "--version"])
    check((c, f) == ("5.2", "FastQC v0.12.1"), "version mismatch")
    return dict(cutadapt=c, fastqc=f, python=platform.python_version())


def snapshot(p):
    return dict(
        project=json.loads((p / "project.json").read_text(encoding="utf8")),
        inventory=inventory(p / "inputs"),
        code=sha(Path(__file__).read_bytes()),
        protocol=sha((ROOT / "references/protocol.md").read_bytes()),
        version="0.3.0",
    )


def put(p, x):
    with p.open("x", encoding="utf8") as f:
        f.write(dump(x))


def log(p, event, token):
    with (p / "audit.jsonl").open("a", encoding="utf8") as f:
        f.write(
            dump(
                dict(
                    time=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                    event=event,
                    digest=token,
                )
            )
            + "\n"
        )


def plan(s, lo, hi):
    check(1 <= lo <= hi <= 50, "length range")
    return dict(
        **s,
        tools=versions(),
        options=[
            "-a",
            "AGATCGGA$",
            "-e",
            "0",
            "--no-indels",
            "-q",
            "20",
            "--discard-untrimmed",
            "--max-n",
            "0",
            "-m",
            str(lo),
            "-M",
            str(hi),
        ],
        deduplicate=False,
        quality_trim="3prime Q20",
    )


def encoding_match(label):
    return label == "Sanger / Illumina 1.9"


def measure(p, a, out):
    out.mkdir()
    (out / "clean").mkdir()
    (out / "fastqc").mkdir()
    qc = []
    fq = []
    summary = []
    allstats = []
    for x in a["inventory"]["manifest"]:
        name = x["sample"]
        fn = x["file"]
        src = p / "inputs" / fn
        dest = out / "clean" / (name + "_clean.fq")
        before = stats(src.read_bytes())
        report = out / (name + ".json")
        subprocess.run(
            [
                sys.executable,
                "-m",
                "cutadapt",
                *a["options"],
                "--json",
                report,
                "-o",
                dest,
                src,
            ],
            stdout=subprocess.DEVNULL,
            check=True,
            timeout=90,
        )
        after = stats(dest.read_bytes())
        counts = json.loads(report.read_text())["read_counts"]
        n = before["reads"]
        m = after["reads"]
        excluded = {k: v for k, v in counts["filtered"].items() if v != None}
        check(
            n == counts["input"] == m + sum(excluded.values())
            and counts["output"] == m,
            "unbalanced counts",
        )
        summary.append(
            dict(
                sample=name,
                group=x["group"],
                input=n,
                retained=m,
                retained_pct=round(100 * m / n, 3),
                adapter_pct=round(100 * counts["read1_with_adapter"] / n, 3),
                **excluded,
            )
        )
        for phase, f, r in [("raw", src, before), ("clean", dest, after)]:
            fq.append(f)
            allstats.append(dict(sample=name, stage=phase, **r))
    subprocess.run(
        ["fastqc", "--quiet", "--threads", "2", "--outdir", out / "fastqc", *fq],
        check=True,
        timeout=180,
        stdout=subprocess.DEVNULL,
    )
    encodings = {}
    for path in fq:
        prefix = out / "fastqc" / (path.stem + "_fastqc")
        check(prefix.with_suffix(".html").is_file(), "missing FastQC HTML")
        with zipfile.ZipFile(prefix.with_suffix(".zip")) as z:
            encodings[path.name] = next(
                (
                    line.split("\t", 1)[1]
                    for line in z.read(prefix.name + "/fastqc_data.txt")
                    .decode()
                    .splitlines()
                    if line.startswith("Encoding\t")
                ),
                "unknown",
            )
            for ln in z.read(prefix.name + "/summary.txt").decode().splitlines():
                flag, module, fn = ln.split("\t")
                qc.append(dict(file=fn, module=module, status=flag))
    for name, rows in [("modules", qc), ("metrics", allstats), ("retention", summary)]:
        with (out / (name + ".tsv")).open("x", encoding="utf8", newline="") as h:
            w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            for row in rows:
                if "lengths" in row:
                    row["lengths"] = dump(row["lengths"])
                w.writerow(row)
    put(out / "approved-plan.json", a)
    put(
        out / "review.json",
        dict(
            status="awaiting_review"
            if all(map(encoding_match, encodings.values()))
            else "blocked_encoding",
            encodings=encodings,
            counts=summary,
            flags=dict(collections.Counter(r["status"] for r in qc)),
            unmeasured=[
                "mapping",
                "RNA type composition",
                "biological replicates concordance",
            ],
        ),
    )


def fingerprint(p):
    return {
        f.relative_to(p).as_posix(): sha(f.read_bytes())
        for f in sorted(p.rglob("*"))
        if f.is_file()
    }


def main():
    cli = argparse.ArgumentParser(allow_abbrev=False)
    cli.add_argument(
        "step", choices=["new", "inspect", "preview", "run", "accept", "hold"]
    )
    for k in ["name", "purpose", "actor", "approve", "reason"]:
        cli.add_argument("--" + k, default="")
    cli.add_argument("--lo", type=int, default=18)
    cli.add_argument("--hi", type=int, default=30)
    cli.add_argument("--example", action="store_true")
    args = cli.parse_args()
    p = Path.cwd() / "intake"
    phase = args.step
    if phase == "new":
        a = project(args.name, args.purpose, args.actor)
        p.mkdir()
        put(p / "project.json", a)
        (p / "inputs").mkdir()
    else:
        proj = json.loads((p / "project.json").read_text(encoding="utf8"))
        check(args.actor == proj["actor"], "actor mismatch")
        if phase == "inspect" and args.example and not list((p / "inputs").iterdir()):
            for f in json.loads((A / "checks.json").read_text()):
                shutil.copyfile(A / f, p / "inputs" / f)
        a = snapshot(p)
        if phase == "inspect":
            if not (p / "classification.json").exists():
                put(p / "classification.json", a)
            else:
                check(
                    a
                    == json.loads(
                        (p / "classification.json").read_text(encoding="utf8")
                    ),
                    "classification changed",
                )
        else:
            check(
                a == json.loads((p / "classification.json").read_text(encoding="utf8")),
                "reclassify in fresh workspace",
            )
            out = p / "result"
            if phase == "preview":
                confirm(a, args.approve)
                a = plan(a, args.lo, args.hi)
                put(p / ("plan-" + digest(a) + ".json"), a)
            elif phase == "run":
                a = plan(a, args.lo, args.hi)
                confirm(a, args.approve)
                check(
                    a
                    == json.loads(
                        (p / ("plan-" + digest(a) + ".json")).read_text(encoding="utf8")
                    )
                )
                check(not out.exists(), "output exists")
                log(p, "approved", digest(a))
                tmp = p / "pending"
                try:
                    measure(p, a, tmp)
                    check(
                        snapshot(p)
                        == json.loads(
                            (p / "classification.json").read_text(encoding="utf8")
                        )
                    )
                    tmp.rename(out)
                except Exception:
                    log(p, "failed", digest(a))
                    raise
                a = dict(plan=digest(a), results=fingerprint(out))
                put(p / "receipt.json", a)
            else:
                a = json.loads((p / "receipt.json").read_text())
                check(a["results"] == fingerprint(out), "changed output")
                confirm(a, args.approve)
                if phase == "accept":
                    check(
                        json.loads((out / "review.json").read_text())["status"]
                        == "awaiting_review",
                        "encoding conflict",
                    )
                check(bool(args.reason.strip()), "reason required")
                put(
                    p / "decision.json",
                    dict(
                        action=phase,
                        reason=args.reason,
                        actor=args.actor,
                        receipt=digest(a),
                    ),
                )
    log(p, phase, digest(a))
    print(
        dump(
            dict(
                step=phase,
                digest=digest(a),
                record=a
                if phase not in ("run", "accept", "hold")
                else json.loads((p / "result/review.json").read_text())
                if phase == "run"
                else phase,
            )
        )
    )


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        sys.exit(str(e))
