"""Local synthetic chain. Run one gate per invocation in a private working directory."""

import os, sys, json, csv, re, uuid, hashlib, shutil, tempfile, argparse, datetime, contextlib, fcntl, platform, importlib.metadata
from pathlib import Path

root = Path(__file__).resolve().parents[1]


def require(test, msg):
    if not test:
        raise ValueError(msg)


def locate(name):
    paths = [
        p.parent
        for p in root.parent.glob("mirna-*/SKILL.md")
        if "name: mirna-" + name in p.read_text().splitlines()[:5]
    ]
    require(len(paths) == 1, "missing/ambiguous module " + name)
    return paths[0]


mods = [
    locate(k) for k in ("intake-qc", "abundance", "targets", "pathways", "evidence")
]
for f in mods:
    sys.path.insert(0, str(f / "scripts"))
import intake as a, abundance as b, predict as c, atlas as d, evidence as e


def load(p):
    return json.loads(Path(p).read_text(encoding="utf8"))


def write(p, r):
    p = Path(p)
    tmp = p.with_name("." + uuid.uuid4().hex)
    tmp.write_text(
        json.dumps(r, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf8"
    )
    tmp.replace(p)


def table(f, sep=","):
    with Path(f).open(encoding="utf-8-sig", newline="") as h:
        return list(csv.DictReader(h, delimiter=sep))


def sha(v):
    return hashlib.sha256(
        json.dumps(v, sort_keys=True, ensure_ascii=False, allow_nan=False).encode()
    ).hexdigest()


def files(path):
    require(path.is_dir() and not path.is_symlink(), "missing output")
    fs = {}
    for p in sorted(path.rglob("*")):
        require(not p.is_symlink(), "symlink")
        if p.is_file():
            fs[str(p.relative_to(path))] = hashlib.sha256(p.read_bytes()).hexdigest()
    return fs


def package_version(name):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        if name != "cutadapt":
            raise
        return None  # Preview is available. Live execution still checks tool versions.


def versions():
    return dict(
        python=platform.python_version(),
        modules=[
            sha(
                {
                    str(p.relative_to(m)): a.sha(p.read_bytes())
                    for p in sorted(m.rglob("*"))
                    if p.is_file()
                    and p.suffix
                    in (".py", ".md", ".json", ".html", ".tsv", ".txt", ".fq", ".csv")
                }
            )
            for m in [root, *mods]
        ],
        packages={
            n: package_version(n)
            for n in ("cutadapt", "scipy", "numpy", "matplotlib")
        },
        binaries={
            n: a.sha(Path(shutil.which(n)).read_bytes()) if shutil.which(n) else None
            for n in ("fastqc", "miranda", "RNAhybrid")
        },
    )


def path(i):
    return Path("%02d" % i)


def check(s):
    require(s["versions"] == versions(), "版本变化，需建立新分支复核")
    for name, expected in s["sealed"].items():
        require(files(Path(name)) == expected, "交付物改变 " + name)
    require(sha(s) == load("state.json")["checksum"], "状态改变")


def config(s):
    require(not s["offline"] or s["params"]["engine"] == "replay", "offline requires replay")
    q = s["params"]
    require(
        set(q) == {"top", "rep", "reads", "rank", "topic", "focus", "engine"},
        "unknown parameter",
    )
    require(
        q["engine"] in ("live", "replay")
        and isinstance(q["topic"], str)
        and isinstance(q["focus"], list),
        "invalid mode",
    )
    b.plan(q["top"], q["reads"], q["rep"], q["rank"], s["actor"])
    e.profile(q["topic"], q["focus"])
    if q["focus"]:
        book = e.book()
        require(
            q["topic"].casefold() in {x.casefold() for x in book["topics"]}
            and all(
                w.casefold()
                in {
                    v.casefold()
                    for g in book["groups"]
                    for v in [g["name"], *g["aliases"]]
                }
                for w in q["focus"]
            ),
            "主题方向没有核实依据",
        )


def persist(s, op, reason="", token=""):
    s["audit"].append(
        dict(
            at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
            actor=s["actor"],
            operation=op,
            reason=reason,
            digest=token,
            stage=s["i"],
            phase=s["phase"],
            test=s["test"],
        )
    )
    write("state.json", dict(state=s, checksum=sha(s)))


def state():
    s = load("state.json")["state"]
    check(s)
    return s


def init(name, actor, topic, test=False, catalogue=False, offline=False):
    require(re.fullmatch("[a-zA-Z0-9_-]{1,40}", actor), "actor")
    require(not Path("state.json").exists(), "existing workspace")
    project = a.project(name, "合成单端小 RNA · E 与 T 各三库", actor)
    p = path(0)
    (p / "inputs").mkdir(parents=True)
    write(p / "project.json", project)
    for f in load(a.A / "checks.json"):
        dest = p / "inputs" / f
        shutil.copyfile(a.A / f, dest)
        dest.chmod(0o400)
    write(p / "classification.json", a.snapshot(p))
    if catalogue:
        source = Path("miRNA-FigureStudio.html")
        require(
            source.is_file()
            and not source.is_symlink()
            and source.stat().st_size < 3000000,
            "请提供原始演示词表页",
        )
        raw = source.read_bytes()
        require(a.sha(raw) == e.read()[1]["source"], "仅支持与锁定基准相同的目录快照")
        cat = json.JSONDecoder().raw_decode(raw.decode().split("const cat=")[1])[0]
        write(p / "catalog.json", cat)
    s = dict(
        id=project["id"],
        actor=actor,
        name=name,
        test=test, offline=offline,
        i=1,
        phase="plan",
        audit=[],
        sealed={"00": files(p)},
        versions=versions(),
        params=dict(
            top=16, reads=1, rep=2, rank="all", engine="replay" if offline else "live", topic=topic, focus=[]
        ),
        reports=[],
        qc="pending",
        history=[],
    )
    config(s)
    persist(s, "init")
    return current()


titles = [
    "",
    "数据识别与清洗",
    "丰度与组成",
    "靶向预测",
    "GO 与 KEGG",
    "主题解读与报告",
]
criteria = [
    "",
    "核对 6 库的分组、接头及编码。检查计数守恒、Q20/Q30、长度和异常模块，告警不自动放行。",
    "检查归一化分母、重复一致性和阈值敏感性。排名只影响图片，交付全部 16 条。",
    "核对成熟序列、模拟受体范围、方法和位点。区分工具记录、配对和基因，不把预测当验证。",
    "背景为全部被搜索的 18 个基因。检查 18 个预设检验和 BH 校正，人工映射不支持机制结论。",
    "对照完整表及阴性证据。未检验不等于无效，任何模拟输出均只可演示。",
]
resources = [
    [],
    ["01/retention.tsv", "01/metrics.tsv", "01/modules.tsv", "01/review.json"],
    ["02/Atlas.pdf", "02/catalog.csv", "02/thresholds.csv", "02/counts.csv"],
    ["03/mirnas.csv", "03/pairs.csv", "03/sites.csv", "03/targets.csv", "03/query.fa"],
    ["04/miRNA-Pathways.html", "04/miRNA-Terms.csv", "04/complete.json"],
    ["05/miRNA-Evidence.html", "05/miRNA-Matches.csv", "05/miRNA-Evidence.json"],
]


def current():
    s = state()
    i = s["i"]
    q = s["params"]
    phase = s["phase"]
    choices = {
        "plan": ["approve"],
        "review": ["demo-only" if i == 1 else "accept"],
        "paused": ["resume"],
        "running": ["recover"],
        "done": [],
        "rejected": [],
    }[phase]
    if phase in ("plan", "review"):
        choices += ["hold", "reject"]
    if phase == "plan":
        choices += ["revise"]
    specs = [
        "",
        ("固定质控回放 · 未现场运行工具" if s["offline"] else "Phred+33 · SE · AGATCGGA$ · Q20 · 18–30 nt · N=0 · 不去重 · Cutadapt 5.2 / FastQC 0.12.1"),
        {k: q[k] for k in ("top", "rank", "rep", "reads")},
        q["engine"]
        + " · miRanda 3.3a ≥168 / ≤−10 严格模式 + RNAhybrid 2.1.2 ≤−20 · 全部 16 条 × 24 条模拟转录本",
        "双方法同一 miRNA–基因配对 · 单侧超几何 · 全 18 项 BH · 0.05",
        dict(topic=q["topic"], focus=q["focus"], source="冻结文献表，仅末端匹配"),
    ]
    return dict(
        files=(
            resources[i]
            if phase == "review" or phase == "done"
            else (["00/classification.json"] if i == 1 else resources[i - 1])
        ),
        project=s["name"], offline=s["offline"],
        id=s["id"],
        actor=s["actor"],
        test=s["test"],
        stage=i,
        title=titles[i],
        phase=phase,
        options=choices,
        qc=s["qc"],
        basis=criteria[i],
        settings=specs[i],
        last=s["reports"][-1] if s["reports"] else "00/classification.json",
        digest=sha(s),
    )


QC_PINS = {
    "mirna-intake-qc/assets/E2.fq": "da24744b2408f6552ced5ab310cc8ab3c10de5cc1da9125182355720344a9274",
    "mirna-intake-qc/assets/T3.fq": "a0283bf5981aeb0e88f0ca301eb7635d331ce1c682ff538a812531a71c7d09e8",
    "mirna-intake-qc/assets/T1.fq": "8f95fda757275a1aa21c1e3029ae13531204d8e52e420735ca3d6d33847dc5a5",
    "mirna-intake-qc/assets/E1.fq": "555ea8ac8fd43a73aabdb77e19df4d5ee45f1ebe7f62b7a9b296633fa290bf1d",
    "mirna-intake-qc/assets/T2.fq": "f4c20eeb3689654c5dd3c0cf27b2fe3da4ea5ba338f9f721ada061b00d19c513",
    "mirna-intake-qc/assets/E3.fq": "f694f1900342e1d026a2a7ec1947170b46aa30c586c1974804af85832c922ccb",
    "mirna-intake-qc/assets/sheet.csv": "6a8c2a83e3530d737bd295c22f1716998f97dcf2f0eef9bb0e3408ca17071f51",
    "mirna-abundance/assets/E1_clean.fq": "4f5491781c249c4ad4cf10fdef37b0e240c829a42b9aadfa04eccc8160b9c2bf",
    "mirna-abundance/assets/T1_clean.fq": "766b8b3ea2def8773ed2f482a7922b0fbf7a2ab3e3bb66b9e0c3953a8d824031",
    "mirna-abundance/assets/E2_clean.fq": "c2157d67ed1e89f9e168b476bbba51f5575074dd2631dc51033b20401aefecdd",
    "mirna-abundance/assets/T2_clean.fq": "303e457a351c8c3c821d91a9d5376f6ee23a1ea680214fcf1ef2b253937bc2ce",
    "mirna-abundance/assets/T3_clean.fq": "b1fb84cb800f45337f78659f5a4627fbfcd9972537541b74d3ecb588e64797d5",
    "mirna-abundance/assets/E3_clean.fq": "4716c80b2ad0d7376bf51602b58cac5e17ea65a6d4b18e1c01fecdbb7902872e",
    "mirna-intelligence/assets/retention.tsv": "9575d5c1dedaca1a1ec2ccbcc80d98187ac3a1baa34cae5a654b0af4be67b6ea",
    "mirna-intelligence/assets/metrics.tsv": "2322e792e3f06f845d276bbd6f53c82954b1e27c36de63b5e6a95e11cc730145",
    "mirna-intelligence/assets/modules.tsv": "af016555cb295a9392d23bc283bfbf53d6c4d5ee3b255419b83a5548ec021417",
    "mirna-intelligence/assets/review.json": "2f5e023ba18d0c7b0afb942091111b03b72449caaf8b2b38daed2c275f1f31ff"
}

def stage1(s, out):
    base = path(0)
    snap = a.snapshot(base)
    require(snap == load(base / "classification.json"), "classification changed")
    if s["offline"]:
        out.mkdir()
        (out / "clean").mkdir()
        for key, expected in QC_PINS.items():
            src = root.parent / key
            if key.startswith("mirna-intake-qc/"):
                src = base / "inputs" / src.name
            data = src.read_bytes()
            require(a.sha(data) == expected, "offline QC fixture mismatch")
            if key.startswith("mirna-intelligence/"):
                (out / src.name).write_bytes(data)
            if key.startswith("mirna-abundance/"):
                (out / "clean" / src.name).write_bytes(data)
    else:
        a.measure(base, a.plan(snap, 18, 30), out)
    z = load(out / "review.json")
    require(
        z["status"] == "awaiting_review" and len(z["counts"]) == 6, "编码或库数异常"
    )
    counts = z["counts"]
    m = table(out / "modules.tsv", "\t")
    return dict(
        qc_engine="replay" if s["offline"] else "live",
        raw=sum(x["input"] for x in counts),
        clean=sum(x["retained"] for x in counts),
        flags=z["flags"],
        failed=sorted({x["module"] for x in m if x["status"] == "FAIL"}),
        decision="HOLD · 未作科研放行",
    )


def stage2(s, out):
    require(s["qc"] == "hold-demo-only", "QC not reviewed")
    q = s["params"]
    out.mkdir()
    old = b.A
    with tempfile.TemporaryDirectory() as td:
        temp = Path(td)
        for f in ["checks.json", "reference.json", "family.json", "provenance.json"]:
            shutil.copyfile(old / f, temp / f)
        for sm in b.SAMPLES:
            shutil.copyfile(
                path(1) / "clean" / (sm + "_clean.fq"), temp / (sm + "_clean.fq")
            )
        try:
            b.A = temp
            plan = b.plan(q["top"], q["reads"], q["rep"], q["rank"], s["actor"])
            v = b.calculate()
            from plots import render

            b.tables(v, plan, out)
            render(v, plan, out)
            ref = b.read("reference.json")
            seq = {
                v: k.replace("T", "U")
                for k, v in ref.items()
                if v in b.read("family.json")
            }
            write(out / "mature.json", seq)
        finally:
            b.A = old
    plan["source"] = {"actual": sha(s["sealed"]["01"]), "mode": "hold-demo-only"}
    write(out / "manifest.json", plan)
    require(
        sum(map(int, v["sizes"])) == s["reports"][0]["clean"]
        and (out / "Atlas.pdf").is_file(),
        "read mismatch",
    )
    return dict(
        clean=int(v["sizes"].sum()),
        miRNA_reads=int(v["counts"].sum()),
        miRNAs=len(seq),
        group_counts_E_shared_T_neither=b.overlap(v["counts"], q["reads"], q["rep"]),
    )


def stage3(s, out):
    seq = load(path(2) / "mature.json")
    rows = table(path(2) / "catalog.csv")
    ref = c.load()
    require(
        seq == ref["seq"]
        and len(rows) == len(seq)
        and {x["ID"] for x in rows} == set(seq),
        "成熟序列不匹配",
    )
    for x, y in zip(rows, ref["abundance"]):
        require(
            x["ID"] == y["ID"]
            and all(
                abs(float(x[k]) - float(y[k])) < 1e-6
                for k in ("E_mean_RPM", "T_mean_RPM")
            ),
            "丰度不一致",
        )
    opts = dict(
        source="observed",
        library="full",
        rank="all",
        method="both",
        score=168,
        mir_energy=-10,
        hyb_energy=-20,
        top=None,
        ids=[r["ID"] for r in rows],
        actor=s["actor"],
        replay=s["params"]["engine"] == "replay",
    )
    # Restrict to the exact upstream benchmark, then use those sequences and counts.
    original = c.load
    try:
        c.load = lambda: dict(
            ref, seq=seq, abundance=rows, upstream=sha(s["sealed"]["02"])
        )
        with tempfile.TemporaryDirectory(dir=out.parent) as td:
            wd = Path(td).resolve()
            with contextlib.chdir(wd), contextlib.redirect_stdout(None):
                h = c.digest(c.plan(opts))
                c.run(opts, h)
            (wd / ("targets-" + h[:12])).rename(out)
    finally:
        c.load = original
    z = load(out / "manifest.json")["summary"]
    require(
        z["queries"] == len(seq) and z["pairs"] == len(table(out / "pairs.csv")),
        "target mismatch",
    )
    return dict(engine=s["params"]["engine"], **z)


def stage4(s, out):
    src = path(3)
    pairs = table(src / "pairs.csv")
    queries = table(src / "mirnas.csv")
    bg = sorted({x["gene"] for x in table(src / "targets.csv")})
    old = d.lock
    require(
        pairs == old["pairs"]
        and bg == old["background"]
        and {r["miRNA"] for r in queries} == {r["miRNA"] for r in old["mirnas"]},
        "第三步与锁定基准不符",
    )
    try:
        d.lock = dict(
            pairs=pairs, mirnas=queries, background=bg, sha256=sha(s["sealed"]["03"])
        )
        kept, terms = d.calc("both")
        args = sys.argv
        try:
            cat = path(0) / "catalog.json"
            snap = cat.read_bytes() if cat.exists() else b""
            sys.argv = [
                "atlas",
                "--actor",
                s["actor"],
                "--approved",
                d.plan("both", [], s["actor"], snap),
                "--out",
                str(out),
            ] + (["--catalog", str(cat)] if snap else [])
            with contextlib.redirect_stdout(None):
                d.main()
        finally:
            sys.argv = args
    finally:
        d.lock = old
    data = dict(pairs=[{k: r[k] for k in ["miRNA", "gene"]} for r in kept], terms=terms)
    require(
        len(table(out / "miRNA-Terms.csv")) == len(terms) == 18
        and len(kept) == s["reports"][2]["both_gene"],
        "incomplete enrichment",
    )
    write(out / "complete.json", data)
    return dict(
        catalogue=len(load(cat)["rows"]) if snap else 0,
        pairs=len(kept),
        n=terms[0]["n"],
        N=len(bg),
        terms=len(terms),
        BH_below_005=sum(t["q"] < 0.05 for t in terms),
    )


def stage5(s, out):
    data = load(path(4) / "complete.json")
    _, cat = e.read()
    q = s["params"]
    prof = e.profile(q["topic"], q["focus"])
    payload = e.match(data, cat, prof, e.book())
    payload["source"] = a.sha((path(4) / "complete.json").read_bytes())
    payload["digest"] = sha([payload["digest"], payload["source"], s["id"]])
    out.mkdir()
    write(out / "profile.json", prof)
    write(out / "miRNA-Evidence.json", payload)
    (out / "miRNA-Evidence.html").write_text(e.render(payload), encoding="utf8")
    with (out / "miRNA-Matches.csv").open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            ["theme", "term", "name", "status", "reason", "references", "simulation"]
        )
        for x in payload["links"]:
            w.writerow(
                [
                    x["theme"],
                    x["id"],
                    x["label"],
                    x["status"],
                    x["reason"],
                    " | ".join(payload["references"][j][2] for j in x["refs"]),
                    True,
                ]
            )
    require(payload["terms"] == data["terms"], "baseline changed")
    return dict(
        topic=q["topic"],
        known=payload["known"],
        all_terms=len(data["terms"]),
        candidate=len(payload["links"]),
        matched=sum(x["hit"] for x in payload["links"]),
        baseline=payload["baseline"],
    )


def event(actor, op, token="", reason="", patch=None):
    with open(".guard", "a") as guard:
        fcntl.flock(guard, fcntl.LOCK_EX | fcntl.LOCK_NB)
        s = state()
        require(actor == s["actor"], "actor mismatch")
        if op == "show":
            return current()
        i = s["i"]
        card = current()
        require(
            token == card["digest"] and op in card["options"] and reason.strip(),
            "wrong decision, stale approval or missing reason",
        )
        require(op == "revise" or not patch, "unexpected parameters")
        if op == "approve":
            require(i == 1 or s["qc"] == "hold-demo-only", "QC hold")
            s["phase"] = "running"
            persist(s, op, reason, token)
            work = Path("pending-" + uuid.uuid4().hex)
            try:
                report = [None, stage1, stage2, stage3, stage4, stage5][i](s, work)
                check(s)
                require(not path(i).exists(), "output exists")
                write(
                    work / "handoff.json",
                    dict(
                        stage=i,
                        project=s["id"],
                        operator=actor,
                        simulation=True,
                        test=s["test"],
                        qc="HOLD",
                        inputs=sha(s["sealed"]["%02d" % (i - 1)]),
                        approved=token,
                        report=report,
                        basis=criteria[i],
                        parameters=card["settings"],
                    ),
                )
                decision = [
                    "",
                    "只可暂缓、退回，或确认 HOLD 下的独立合成演练。",
                    "是否认可排名、检出规则及完整候选列表？",
                    "是否认可两种算法和去重口径，并使用两种方法共同支持的基因？",
                    "是否认可统计口径并按完整 18 项进入主题审阅？",
                    "是否仅作为合成结果归档？禁止发布为研究结论。",
                ][i]
                details = [
                    "",
                    "查看 modules.tsv 中 FAIL 和 WARN 对应的模块及样本。高重复不能单独证明污染，须结合长度谱和文库类型。",
                    "group_counts 的顺序为 E 独有、共有、T 独有、均未达标。比较 thresholds.csv 的其他阈值，检出不代表差异显著。",
                    "records 是工具输出条数，pairs 是去重关系，both_gene 是两种工具都支持的配对数。",
                    "图谱中的标准名称与人工映射必须分开。核对 n/N、P 和 BH 校正值，不能从通路命中推断调控方向。",
                    "known 为否表示没有核实的示例主题。候选匹配不改变原始显著性，未检验不等于不存在。",
                ][i]
                content = [
                    "# 0%d · " % i + titles[i],
                    "合成演练 · 科研放行状态 HOLD · 仅供验收",
                    criteria[i],
                    details[i],
                    "## 本轮结果",
                    "```json\n"
                    + json.dumps(report, ensure_ascii=False, indent=2)
                    + "\n```",
                    "## 判断材料",
                    *[
                        "- [" + Path(f).name + "](" + Path(f).name + ")"
                        for f in resources[i]
                    ],
                    "## 待确认",
                    decision,
                    "本页为静态记录。决定需在原会话提交，旧摘要和本地打开文件均不算批准。",
                ]
                (work / "Review.md").write_text("\n\n".join(content), encoding="utf8")
                sealed = files(work)
                work.rename(path(i))
            except Exception as err:
                s["phase"] = "plan"
                persist(s, "failed", str(err)[:360], token)
                raise
            s["reports"].append(report)
            s["sealed"][str(path(i))] = sealed
            s["phase"] = "review"
            if i == 1:
                s["qc"] = "hold"
            persist(s, "computed", "待独立复核", token)
            return current()
        if op == "hold":
            s["prev"] = s["phase"]
            s["phase"] = "paused"
        if op == "resume":
            s["phase"] = s.pop("prev")
        if op == "reject":
            s["phase"] = "rejected"
        if op == "recover":
            if path(i).exists():
                path(i).rename("uncommitted-" + uuid.uuid4().hex)
            s["phase"] = "plan"
        if op == "revise":
            require(patch and isinstance(patch, dict), "empty changes")
            allowed = (
                {"topic", "focus"}
                | ({"top", "rank", "rep", "reads"} if i <= 2 else set())
                | ({"engine"} if i <= 3 else set())
            )
            require(set(patch) <= allowed, "已完成阶段不可改写")
            s["history"].append(dict(before=s["params"].copy(), changes=patch))
            s["params"].update(patch)
            config(s)
        if op in ("accept", "demo-only"):
            if i == 1:
                s["qc"] = "hold-demo-only"
            if i == 5:
                s["phase"] = "done"
            else:
                s["i"] += 1
                s["phase"] = "plan"
        persist(s, op, reason, token)
        return current()


if __name__ == "__main__":
    p = argparse.ArgumentParser(allow_abbrev=False)
    p.add_argument(
        "action",
        choices=[
            "init",
            "show",
            "approve",
            "accept",
            "demo-only",
            "hold",
            "resume",
            "reject",
            "recover",
            "revise",
        ],
    )
    p.add_argument("--actor", required=True)
    p.add_argument("--name", default="")
    p.add_argument("--topic", default="")
    p.add_argument("--digest", default="")
    p.add_argument("--reason", default="")
    p.add_argument("--patch", type=json.loads)
    p.add_argument("--catalog", action="store_true")
    p.add_argument("--offline-demo", action="store_true", help="explicit synthetic QC and target replay")
    x = p.parse_args()
    require(not x.offline_demo or x.action == "init", "offline mode is fixed at init")
    if x.action == "init":
        r = init(x.name, x.actor, x.topic, catalogue=x.catalog, offline=x.offline_demo)
    else:
        require(not x.topic and not x.name and not x.catalog, "使用 revise 修改偏好")
        r = event(x.actor, x.action, x.digest, x.reason, x.patch)
    print(json.dumps(r, ensure_ascii=False, indent=2))
