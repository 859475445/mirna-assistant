# miRNA 测序分析智能助手 · 1.0.0-rc.1

**公开预览版 · 仅支持内置合成数据 · 尚未完成第三方独立部署验收**

提供给有本地文件和 Python 执行权限的 AI 宿主。宿主负责自然语言交互和模型调用。本包提供入口指令、五个分析模块、本地执行程序、合成示例、测试和网页。未内置模型、密钥、远程服务或可上传真实数据的接口。网页版 index.html 可独立打开，只显示合成案例。

## 在自己的 AI 工作区使用
1. 完整解压，保留目录结构。使用 Linux 或 Windows 的 WSL 环境。下面的命令从项目根目录执行，已测试 Python 3.12。首次安装依赖需要可访问的软件源。
2. 让支持仓库指令的 AI 打开本项目，阅读 AGENTS.md。若宿主采用独立模块目录，可将 skills 下全部六个目录一起复制到该宿主指定的位置，保持同级且不改名。宿主必须能读写独立工作目录并执行 Python。普通聊天界面只贴网址不足以运行。无需提供作者的账号或令牌。
3. 建议先执行校验，再把下面的示例请求交给 AI。仅在受信任的本地项目中执行代码。

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python verify.py
```

> 请读取 AGENTS.md，使用内置合成数据做离线演练。项目名为示例一，别名 demo，主题 NAFLD。先核对文库和分组，展示第一步的计划和完整摘要，停下来等我确认。

## 不接模型也可检查入口
激活上述环境，在项目根目录执行下列命令。每次新建独立工作目录。若已由 AI 建立项目，请直接在对应目录 show，不重复 init。

```bash
ENTRY="$PWD/agent.py"
WORK=$(mktemp -d)
cd "$WORK"
pwd
python "$ENTRY" init --actor demo --name example --topic NAFLD --offline-demo
python "$ENTRY" show --actor demo
```

人工阅读预览。决定执行时使用当前卡片中的动作和完整摘要，例如 `python "$ENTRY" approve --actor demo --digest "替换为本次完整摘要" --reason "填写本人判断依据"`。每次决定后重新 show。执行后阅读当步 Review.md。第一步仅可在保留科研暂停时选择 demo-only 继续演示，其余各步认可后使用 accept。hold 暂缓、resume 恢复、reject 终止。修改方案需 revise 并重新审批。详见 [审批协议](skills/mirna-intelligence/references/chain.md)。别名不验证真实身份，摘要防止误用旧方案，无法抵御恶意宿主。

## 包内组件
|目录（位于 skills/）|职责与输出|
|---|---|
|mirna-intelligence|对话入口、五步调度、状态与审批记录、独立差异演练|
|mirna-intake-qc|六个模拟文库、数据识别、质量报告|
|mirna-abundance|丰度矩阵、组间交集、图表与 PDF|
|mirna-targets|预测记录、候选配对和位点表|
|mirna-pathways|模拟注释、GO 与 KEGG 统计表、图谱|
|mirna-evidence|主题匹配、冻结的文献索引和报告|

## 演示范围
- 明确选择 --offline-demo 后，第一步读取已校验的质控快照和清洗文件，第三步重新解析固定工具输出。第二、四、五步运行本地计算。五次计划与五次结果复核仍然保留。verify.py 只在临时测试中模拟决定。
- 省略该选项时现场运行还需要 Cutadapt 5.2、Java、FastQC 0.12.1、miRanda 3.3a、RNAhybrid 2.1.2。后两者须匹配 predict.py 的二进制校验值。未捆绑第三方工具，本发行版未重测这些现场调用。两种模式均限内置合成数据。
- 本地演示不含完整数据库，不会自动检索最新论文。18 个模拟条目均未通过显著性门槛，主题匹配不说明因果。请勿将真实样本、工作目录或凭据提交到仓库。

## 许可与引用
本项目原创内容的授权以仓库根目录的 LICENSE 为准。若尚无 LICENSE，请先联系权利人取得授权。第三方工具、数据库和文献各自适用其原有许可。示例中的模拟注释不能作为数据库原始记录使用。
