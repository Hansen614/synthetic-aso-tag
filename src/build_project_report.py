"""Generate a presentation-facing report from a completed real human screen."""
from pathlib import Path
import json,pandas as pd
from select_diverse_leads import distance
ROOT=Path(__file__).resolve().parents[1]
def table(df):
    cols=list(df.columns);lines=['| '+' | '.join(cols)+' |','| '+' | '.join(['---']*len(cols))+' |']
    for _,r in df.iterrows():lines.append('| '+' | '.join(str(r[c]).replace('|','\\|').replace('\n',' ') for c in cols)+' |')
    return '\n'.join(lines)
def build(run):
    run=Path(run);m=json.loads((run/'run_manifest.json').read_text())
    if m.get('run_kind')!='PRODUCTION' or m.get('run_status')!='SUCCESS':raise ValueError('requires real, reviewed successful current-profile run')
    df=pd.read_csv(run/'tables/human_screened_candidates.tsv',sep='\t');leads=df[df.lead_group!='not_selected'];counts=m['stage_counts'];ref=pd.read_csv(ROOT/'data/ref/reference_manifest.tsv',sep='\t')
    td=leads[['candidate_id','core_length','target_core_rna_5to3','aso_sequence_5to3','tag_sequence_5to3']].copy();td.columns=['候选','Core nt','RNA core（5′→3′）','ASO 序列（5′→3′，DNA 字母）','标签（DNA 等价字母）']
    metrics=leads[['candidate_id','lead_group','core_gc','n_mature_ED3','n_premrna_ED3','n_mature_ED4','n_premrna_ED4','strict_mode_pass','human_screen_score','rank_stability']].copy();metrics.human_screen_score=metrics.human_screen_score.round(4);metrics.core_gc=metrics.core_gc.round(3)
    metrics.lead_group=metrics.lead_group.map({'primary_sequence_proposal':'主候选','backup_sequence_proposal':'备选'});metrics.strict_mode_pass=metrics.strict_mode_pass.map({True:'通过',False:'未通过'});metrics.columns=['候选','分组','Core GC','成熟 RNA ED3','pre-mRNA ED3','成熟 RNA ED4','pre-mRNA ED4','严格模式','当前筛选分数','最大排名变化']
    min_dist=min(distance(a,b) for i,a in enumerate(leads.core) for b in leads.core.iloc[i+1:]);strict=int(df.strict_mode_pass.sum())
    stage=table(pd.DataFrame([{'阶段':k,'数量':v} for k,v in counts.items()]))
    reasons=[]
    for _,r in leads.iterrows():
        reasons.append(f"- **{r.candidate_id}**（{'主序列候选' if r.lead_group=='primary_sequence_proposal' else '备选'}）：本轮排名 {int(r.rank_default)}；human-screen score {r.human_screen_score:.4f}；mature/pre-mRNA 的 ED3 区间数分别为 {int(r.n_mature_ED3)}/{int(r.n_premrna_ED3)}，ED4 为 {int(r.n_mature_ED4)}/{int(r.n_premrna_ED4)}；GC {r.core_gc:.1%}；更严格模式{'通过' if r.strict_mode_pass else '未通过'}。在三组当前范围权重下最大排名变化 {int(r.rank_stability)} 位。选择同时满足与已选核心的距离约束，而不是将不同 flanks 当成不同核心。")
    escalation=json.dumps(m.get('length_escalations',[]),ensure_ascii=False)
    text=f'''# Synthetic ASO Tag：先设计独立的 RNA 身份，再优化它所处的环境

> **本轮结论与边界**：已完成真实 GENCODE 50 ALL mature RNA 与 pre-mRNA 背景下的 construct-agnostic 序列筛选。本轮产生 {len(df)} 个带合格 flank 的人类参考筛选通过核心，并提出 3 个主序列候选和 3 个备选。所有入选核心均未发现按本轮定义属于 near-full、ED≤2 的人类参考命中。
>
> 这是**人类序列层面的优先候选集**。ORCA 最终转录本可及性、真实构建体内部脱靶、标签与构建体连接处 motif、ASO 化学结构和细胞效果仍待验证；没有计算或填充原规范的完整 O/A/Q/R/C 总分，也没有宣称可直接下单或零生物学脱靶。Reporter 是后续可选的实验验证载体，不是本次筛选的前置条件。

## 设计动机：为工程转录本增加一个可识别的关闭接口

项目希望为工程转录本提供一个可由匹配 ASO 识别的 RNA 标签。在合适的 gapmer 化学结构、递送和细胞条件下，ASO/RNA 配对可支持 RNase H1 相关的 RNA 降解，从而降低工程输出。设计的核心挑战是让这个识别接口尽量区别于人体已有 RNA，同时为后续在真实 ORCA 转录本中获得可及性保留调整空间。

本轮计算负责候选优先排序，不负责证明细胞内机制。RNA 减少、蛋白输出变化和恢复过程需要分别测量。已切断的 RNA 分子本身不会复原；若表达在 ASO 作用减弱后恢复，应解释为新 RNA 的生成和系统输出的恢复。

## 为什么从 synthetic tag 反向设计

传统 ASO 设计从一个固定天然 RNA 出发，必须在有限靶区中权衡序列独特性与可及性。这里的 RNA 靶位点可以由我们创造，因此可以先寻找在人类 RNA 背景中足够独特的 core，再设计两侧 flanks，最后放入实际转录本环境做优化。

这种顺序让“识别谁”和“能否接近它”成为两个可单独改进的工程层。前者通过本次 human off-target screen 建立，后者留给真实 ORCA 上下文。若后续结构不理想，可以优先调整 flanks 或插入位置，而不必立即放弃已经通过人类背景筛选的核心。

## 本次工程闭环

```mermaid
flowchart TD
    A[冻结 GENCODE50 ALL / GRCh38.p14] --> B[参考 QC 与真实软件控制测试]
    B --> C{{当前范围全部 acceptance 通过}}
    C --> D[20 nt 核心生成与序列 QC]
    D --> E[human mature / pre-mRNA substitution 检索]
    E --> F[独立 gapped ED≤2 硬筛选]
    F --> G[不足时进入 22 nt 分支；不放宽阈值]
    G --> H[对通过核心统计 ED3/ED4]
    H --> I[构建体无关 flanks、标签内部 PAS 与重复 QC]
    I --> J[Human O / sequence Q / heuristic R 排序]
    J --> K[人工序列复核、权重敏感性与多样性选择]
    K --> L[本轮：3 主候选 + 3 备选]
    L --> M[下一轮：ORCA 结构与真实连接处优化]
    M --> N[可选 reporter 与 ORCA 实验验证]
```

### 筛选层的目的与依据

| 层级 | 本轮规则 | 目的与解释 |
|---|---|---|
| 参考覆盖 | mature transcripts 与 strand-oriented gene spans 分开检索 | 同时覆盖剪接后 RNA 与包含内含子的 RNA 背景 |
| 核心质量 | GC 30–70%；拒绝≥4 连续同碱基、二核苷酸≥4 次或三核苷酸≥3 次串联重复 | 预先排除明显低复杂度序列；属于工程 guardrails |
| Human hard filter | 任一 near-full 人类比对 ED≤2 即淘汰 | 包含 substitutions 与小 indels/bulges，不用其他高分补偿硬失败 |
| 覆盖范围 | 完整 core 或单侧末端少 1 nt 的 core；至少 L−1 个 query 位置 | 显式处理 near-full 定义；末端 trimming 不另加 edit cost |
| ED3/ED4 | 记录全部相关参考区间并参与排序 | 阈值之外仍有风险差异；ED3 不被自动视为安全 |
| Flanks / PAS | 每 core 200 对 flanks，扫描完整 tag 的 AATAAA/ATTAAA | 建立可供后续结构优化的中性序列起点；外部连接处尚未评估 |
| RNase H1 | heuristic_v0.1；内部 CA↓AG 与有限上游 G 偏好 | 只作弱排序因素，不冒充原论文定量模型或确定的 DNA-gap 定位 |
| 多样性 | Core 两两 Hamming/edit 距离至少 5 | 避免把三个高度相似核心当成三次独立设计尝试 |

对 gapmer 特异性的实验研究表明，意外 RNA 配对是需要主动评估的风险，ASO 结合亲和力和修饰也会影响作用；因此本项目把序列筛选与化学/细胞验证分开。[Hagedorn et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6009603/)

RNase H1 偏好研究提供了序列影响切割的依据，但不能据此保证任一具体 ASO 的活性。本轮只使用明确标注的启发式。[Kiełpiński et al., 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5728404/)

## 参考与运行冻结

{table(ref[['reference_id','sequence_count','total_nt','ambiguous_nt','sha256']])}

官方数据来源为 [GENCODE Release 50](https://www.gencodegenes.org/human/release_50.html)。Gene span 提取逐一检查长度，按真实基因方向输出，并对正负链进行固定种子的抽查。未知碱基按字面 mismatch 处理，其未观测的真实碱基不在“未发现命中”的保证范围内。

运行开始：`{m['started_at']}`；完成：`{m.get('finished_at','')}`。随机种子 `{m['seed']}`；代码 commit `{m.get('git_commit')}`；版本、配置和参考哈希见 `run_manifest.json`。

## 参数与排名的含义

每长度首批生成 200,000 个 core，最大 2,000,000。20 nt 先行；其预定 200-core pilot 不足最低 50 个通过者时进入 22 nt，而不是降低人类硬筛选阈值。这一策略不能证明所有 20 nt 序列都不可行。每个通过核心采样 200 对 7+7 nt flanks，先按序列质量保留一个版本；此时尚未优化真实结构。

当前独立评分为 `human_screen_score = 0.70 O + 0.20 Q + 0.10 R`，另用 0.85/0.10/0.05 与 0.60/0.30/0.10 两组权重检查稳定性。O 是由最近观察距离及 ED3/ED4 区间负担得到的 shortlist 内百分位，Q 是 GC/ARE 序列偏好，R 是 RNase H1 启发式。它们不是安全概率。Strict mode 在默认 near-full ED≤2 硬筛选之外，额外要求没有完整 core 的 ED3 命中；near-full ED3 仍记录和惩罚。原五分量 `final_score` 保持 NA。

Flank 的 Q 是 core 与 tag 的 GC 偏好均值，再对每个 ATTTA 记录 0.05 的有界扣分；所有内部 PAS 和重复硬筛选仍优先执行。相同核心的不同 flanks 不作为独立主候选。

## 实际候选如何收缩

{stage}

各计数有明确单位：raw 与序列 QC 是 core 数，flank 阶段是 tag 设计数，末端主/备选是不同核心数。Gapped 检索只作用于预定 specificity shortlist；未进入 shortlist 的核心不能被称为已经通过 gapped 筛选。

长度分支事件：`{escalation}`。

![候选阶段数量](figures/01_stage_counts.png)

## 主要 QC 结果

全部 {len(df)} 个输出核心通过当前人类 near-full ED≤2 标准；其中 {strict} 个同时通过所定义的 strict mode。六个序列提案的最小两两距离为 **{min_dist} nt**。

![核心 GC 分布](figures/02_gc.png)

![最近人类编辑距离](figures/03_nearest_human_ed.png)

![ED3/ED4 区间负担](figures/04_nearhit_burden.png)

超过检索范围的最近距离报告为 `>4`，不是精确的 5。命中数是不同参考 ID 与起止位置的区间数，可能包括 isoform/alternate locus 重复和相邻重叠区间，不能解释为独立基因数量。

![当前范围评分分量](figures/08_profile_components.png)

![当前范围权重敏感性](figures/09_profile_rank_stability.png)

结构相关的三类 QC 图按用户修订范围延后：上下文可及性分布、reporter/editor scatter、orthogonality/accessibility scatter。没有用零值或人工数据填充这些图。

## 主序列候选与备选

{table(td)}

{table(metrics)}

{chr(10).join(reasons)}

![六个序列提案的距离矩阵](figures/10_proposal_distances.png)

更完整的近似配对证据见 `tables/review_nearest_hits.tsv` 和各 gapped 搜索目录的 SQLite/TSV。ASO 以 5′→3′ DNA 字母表达互补序列，不包含尚未确定的修饰方案。以上候选均不被标为 synthesis-ready。

## 工程问题与采用的处理

- Reporter 门槛根据用户明确修订取消；ORCA 与工程系统相关评估延后，并明确标为 DEFERRED，未冒充通过。
- RNAplfold 2.7.2 Python docstring 与实际索引行为不一致。保留初始失败记录，并通过独立 CLI 在三组 W/L 和 20/22 nt core 上验证终点索引；该模块可用于后续 ORCA 优化，但不参与本轮结果。
- Gapped 验证覆盖完整参考，不仅检查快速比对命中附近。SIMD/并行加速与磁盘存储通过独立穷尽枚举对照；这些是执行优化，没有改变 hard-filter 逻辑。
- 原始工作中被中断的参考索引未被认可为完成；部分文件与日志保留，完整重建后才通过 acceptance。
- 原规范未完全指定 near-full clipping、计数去重和连续评分公式。这些解释和本轮长度升级策略已在正式运行前冻结，见 `docs/issues.md` 与 `docs/USER_SCOPE_REVISION_20260908.md`。

## 下一步：把独立标签放回真实 ORCA

首先确认最终 ORCA 的完整转录本和允许插入的 3′ UTR 区间。在不改变已筛过的人类识别核心的前提下，再设计 flanks 或比较插入位置，扫描真实连接处 PAS，并检查 ORCA 及同一实验系统的全部转录序列是否有内部近似靶点。

可及性模块随后使用 ViennaRNA 2.7.2、37°C、u=core 长度及三组窗口/配对跨度参数，比较完整 core 的连续不配对概率，而不是只展示孤立 tag 的最低自由能结构。[RNAplfold 官方说明](https://www.tbi.univie.ac.at/RNA/ViennaRNA/doc/html/man/RNAplfold.html)

Reporter 可以作为更易测量的验证载体。先检查无 ASO 时 tag 是否改变基线，再比较 no-tag/tagged × control ASO/anti-tag ASO 四组合，并同时测量 RNA 与蛋白输出。RNA 降低不能单独证明直接的 RNase H1 因果性；若提出该机制或恢复性主张，应增加相应机制与时间过程证据。最终仍应在 ORCA 本身验证控制效果。

## 局限性与适合 Wiki 的结论

当前参考不覆盖未知碱基的真实状态和所有人群变异；额外 ncRNA、miRNA/RBP 与表达加权层未纳入；ASO 修饰、递送、蛋白结合与细胞状态未建模。评分来自工程先验而非训练模型，scope 内计算通过不能推导零生物学脱靶。

适合本阶段的表述是：**“我们通过构建体无关的反向设计，获得了一组通过预先定义人类 RNA 近似配对筛选的 synthetic tag/ASO 序列组合，并为后续 ORCA 上下文优化保留了明确接口。”** 完整上下文优化、化学方案和实验验证完成后，才能进一步评价这个模块的实际关闭能力。
'''
    (run/'PROJECT_REPORT.md').write_text(text);return run/'PROJECT_REPORT.md'
if __name__=='__main__':
    import sys
    print(build(sys.argv[1]))
