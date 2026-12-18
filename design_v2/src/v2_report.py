from pathlib import Path
import sys,json,math,os
import numpy as np,pandas as pd
from v2_pipeline import ROOT,V2
from v2_loci import pareto_mask
sys.path.insert(0,str(ROOT/'src'));from common import dump,now
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'environment/matplotlib-cache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def wilson(x,n):
 if not n:return (None,None)
 z=1.95996398454;p=x/n;den=1+z*z/n;mid=(p+z*z/(2*n))/den;half=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
 return max(0,mid-half),min(1,mid+half)
def table(d):
 return '| '+' | '.join(map(str,d.columns))+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join(str(x).replace('|','\\|') for x in row)+' |' for row in d.itertuples(index=False,name=None))
def report(run):
 run=Path(run);allc=pd.read_csv(run/'tables/all_candidates.tsv',sep='\t');d=pd.read_csv(run/'tables/candidate_orthogonality.tsv',sep='\t');m=json.loads((run/'run_manifest.json').read_text());rows=[]
 for L in [20,22]:
  a=allc[allc.core_length==L];g=d[d.core_length==L];n=len(a);qc=int(a.sequence_qc_pass.sum());p=len(g);lo,hi=wilson(p,n);ql,qh=wilson(p,qc)
  r={'length':L,'generated':n,'QC_pass':qc,'mature_ED2_pass':int(a.mature_ED2_pass.fillna(False).sum()),'premrna_ED2_pass':int(a.premrna_ED2_pass.fillna(False).sum()),'both_ED2_pass':p,'pass_rate_generated':p/n,'rate_Wilson_low':lo,'rate_Wilson_high':hi,'pass_rate_QC':p/qc,'QC_rate_Wilson_low':ql,'QC_rate_Wilson_high':qh,'nearfull_ED3_free':int(g.nearfull_ED3_free.sum()),'full_core_ED3_free':int(g.full_core_ED3_free.sum()),'pareto_within_length':int(g.pareto_within_length.sum()),'pareto_pooled':int(g.pareto_pooled.sum())}
  for col in ['union_genes_le3','union_genes_le4','union_loci_le3','union_loci_le4','mature_interval_ED3','mature_interval_ED4','premrna_interval_ED3','premrna_interval_ED4','mature_genes_le3','mature_genes_le4','premrna_genes_le3','premrna_genes_le4']:
   for name,q in [('min',0),('q25',.25),('median',.5),('q75',.75),('max',1)]:r[col+'_'+name]=float(g[col].quantile(q)) if len(g) else None
  rows.append(r)
 stats=pd.DataFrame(rows);stats.to_csv(run/'tables/comparison_statistics.tsv',sep='\t',index=False)
 x,y=rows;diff=y['pass_rate_generated']-x['pass_rate_generated'];dl=y['rate_Wilson_low']-x['rate_Wilson_high'];dh=y['rate_Wilson_high']-x['rate_Wilson_low'];burden_better=bool(len(d[d.core_length==20]) and all(y[k+'_median']<x[k+'_median'] for k in ['union_genes_le3','union_genes_le4','union_loci_le3','union_loci_le4']));frontier_better=y['pareto_pooled']>x['pareto_pooled'];support=dl>0 and burden_better and frontier_better
 conclusion={'pass_rate_difference_22_minus_20':diff,'conservative_interval_difference_Wilson_bounds':[dl,dh],'all_four_median_burdens_lower_22':burden_better,'pooled_frontier_more_22':frontier_better,'provisional_22_default_supported':support,'decision_scope':'human sequence orthogonality only; chemistry/context unresolved'};dump(run/'tables/comparison_conclusion.json',conclusion)
 colors={20:'#d97735',22:'#187b91'}
 def save(name):
  plt.tight_layout();plt.savefig(run/f'figures/{name}.png',dpi=180,bbox_inches='tight');plt.savefig(run/f'figures/{name}.svg',bbox_inches='tight');plt.close()
 fig,ax=plt.subplots(1,2,figsize=(11,4));labels=['Generated','QC pass','Mature ED2 pass','Pre-mRNA ED2 pass','Both ED2 pass'];xx=np.arange(5)
 for j,r in enumerate(rows):ax[0].bar(xx+(j-.5)*.34,[r[k] for k in ['generated','QC_pass','mature_ED2_pass','premrna_ED2_pass','both_ED2_pass']],width=.34,label=str(r['length'])+' nt',color=colors[r['length']])
 ax[0].set_xticks(xx,labels,rotation=30,ha='right');ax[0].set_ylabel('Cores (independent reference filters)');ax[0].legend()
 for j,r in enumerate(rows):p=r['pass_rate_generated'];ax[1].errorbar(j,p,yerr=[[p-r['rate_Wilson_low']],[r['rate_Wilson_high']-p]],fmt='o',capsize=6,color=colors[r['length']])
 ax[1].set_xticks([0,1],['20 nt','22 nt']);ax[1].set_ylabel('Both-reference ED2 pass / generated\n95% Wilson interval');save('01_cohort_pass_rates')
 fig,axes=plt.subplots(2,2,figsize=(10,8))
 for ax,col in zip(axes.flat,['union_genes_le3','union_genes_le4','union_loci_le3','union_loci_le4']):
  for L in [20,22]:v=np.sort(d.loc[d.core_length==L,col]);ax.step(v,np.arange(1,len(v)+1)/max(1,len(v)),where='post',color=colors[L],label=str(L)+' nt')
  ax.set_xscale('symlog',linthresh=1);ax.set_xlabel(col.replace('_',' '));ax.set_ylabel('Cumulative fraction of ED2 passers');ax.legend()
 save('02_deduplicated_burdens')
 fig,axes=plt.subplots(2,2,figsize=(10,8))
 for ax,(kind,e) in zip(axes.flat,[(k,e) for k in ['mature','premrna'] for e in [3,4]]):
  for L in [20,22]:v=np.sort(d.loc[d.core_length==L,f'{kind}_interval_ED{e}']);ax.step(v,np.arange(1,len(v)+1)/max(1,len(v)),where='post',color=colors[L],label=str(L)+' nt')
  ax.set_xscale('symlog',linthresh=1);ax.set_xlabel(f'{kind} ED{e} reference intervals');ax.set_ylabel('Cumulative fraction');ax.legend()
 save('03_reference_nearhits')
 fig,axes=plt.subplots(1,2,figsize=(11,4))
 for ax,cols in zip(axes,[['union_genes_le3','union_genes_le4'],['union_loci_le3','union_loci_le4']]):
  for L in [20,22]:
   g=d[d.core_length==L];ax.scatter(g[cols[0]],g[cols[1]],s=14,alpha=.5,color=colors[L],label=str(L)+' nt');pf=g[g.pareto_pooled];ax.scatter(pf[cols[0]],pf[cols[1]],s=80,facecolors='none',edgecolors=colors[L],linewidths=1.5)
  ax.set_xscale('symlog',linthresh=1);ax.set_yscale('symlog',linthresh=1);ax.set_xlabel(cols[0]);ax.set_ylabel(cols[1]);ax.legend();ax.set_title('Rings: pooled four-objective Pareto set')
 save('04_specificity_pareto')
 pos=pd.read_csv(run/'tables/mismatch_positions.tsv',sep='\t');fig,axes=plt.subplots(2,2,figsize=(11,6))
 for ax,(L,kind) in zip(axes.flat,[(L,k) for L in [20,22] for k in ['mature','premrna']]):
  v=pos[(pos.length==L)&(pos.reference==kind)&(pos.operation=='X')];piv=v.pivot_table(index='ED',columns='relative_decile',values='count',aggfunc='sum',fill_value=0).reindex(index=[3,4],columns=range(10),fill_value=0);arr=piv.to_numpy(float);den=arr.sum(axis=1,keepdims=True);arr=np.divide(arr,den,out=np.zeros_like(arr),where=den>0);im=ax.imshow(arr,aspect='auto',vmin=0,vmax=.25,cmap='viridis');ax.set_title(f'{L} nt / {kind}');ax.set_yticks([0,1],['ED3','ED4']);ax.set_xlabel('Target-core position decile, 5′ → 3′');fig.colorbar(im,ax=ax,label='Fraction of mismatch events')
 save('05_mismatch_positions')
 shape=pd.read_csv(run/'tables/alignment_shapes.tsv',sep='\t');fig,axes=plt.subplots(1,2,figsize=(11,4))
 for ax,e in zip(axes,[3,4]):
  bottom=np.zeros(4);labels=[]
  for mode,color in [('full','#187b91'),('trim_left','#d97735'),('trim_right','#a5adba')]:
   vals=[]
   for L in [20,22]:
    for kind in ['mature','premrna']:
     sub=shape[(shape.length==L)&(shape.reference==kind)&(shape.ED==e)];vals.append(sub.loc[sub.coverage_mode==mode,'count'].sum()/max(1,sub['count'].sum()))
   ax.bar(range(4),vals,bottom=bottom,label=mode,color=color);bottom+=vals
  ax.set_xticks(range(4),['20 mature','20 pre','22 mature','22 pre'],rotation=25);ax.set_ylabel(f'Fraction of ED{e} intervals');ax.legend()
 save('06_nearfull_coverage')
 fig,ax=plt.subplots(figsize=(7,4));xx=np.arange(2)
 for j,key in enumerate(['full_core_ED3_free','nearfull_ED3_free']):ax.bar(xx+(j-.5)*.3,[r[key] for r in rows],width=.3,label=key)
 ax.set_xticks(xx,['20 nt','22 nt']);ax.set_ylabel('ED2-passing cores with no qualifying ED3 hits');ax.legend();save('07_ED3_free_counts')
 pretty=stats[['length','generated','QC_pass','mature_ED2_pass','premrna_ED2_pass','both_ED2_pass','full_core_ED3_free','nearfull_ED3_free','pareto_pooled']].copy();pretty.columns=['长度 nt','生成数','QC 通过','mature ED≤2 通过','pre-mRNA ED≤2 通过','双库 ED≤2 通过','完整 core ED3-free','near-full ED3-free','联合 Pareto 数']
 burden=stats[['length']+[k+'_median' for k in ['union_genes_le3','union_genes_le4','union_loci_le3','union_loci_le4']]].copy();burden.columns=['长度','ED≤3 unique gene 中位数','ED≤4 unique gene 中位数','ED≤3 genomic cluster 中位数','ED≤4 genomic cluster 中位数']
 answer='本轮证据支持将 **22 nt 作为以 human orthogonality 为目标的暂定默认长度**。' if support else '按预先声明的组合证据，本轮尚不足以直接把 22 nt 定为新的默认长度。'
 text=f'''# Design v2：20 nt 与 22 nt synthetic ASO core 的平行比较

{answer} 这个判断仅涉及序列层面的特异性，不代表 gapmer 活性、毒性、递送或 ORCA 上下文已验证。

## 这轮改了什么

Design v1 保留为历史工程迭代。v2 取消“20 nt 够用就停止”规则，也取消各长度只选 top 200 才做 gapped 搜索的选择步骤。两种长度各生成 **{x['generated']:,}** 个核心，seed 为 20260909、各长度有效 seed 为 seed+length；每个序列合格核心接受相同的人类背景硬筛选。没有根据结果补样或更改阈值。

这一规模是事前固定的完整随机队列，不是 v1 的 200,000-core 搜索池。v1 的精选 200-core 通过率不能与本轮随机队列直接比较。本轮可以比较这两个等规模队列，不能证明整个序列空间中是否存在某类候选。

## 相同输入与筛选逻辑

沿用经哈希核对的 GENCODE50 ALL：670,670 条 mature RNA、86,411 条 sense-oriented gene spans，以及 GRCh38.p14 基因组和匹配 GTF。原始文件和 v1 manifest 没有因迁移而改写，v2 另存当前路径与哈希。

QC 仍为 GC 30–70%、同碱基连续 ≥4、二核苷酸 ≥4 次/三核苷酸 ≥3 次串联重复拒绝。Bowtie 全命中 substitution 检索后，对尚未被该参考的 ED≤2 命中淘汰的核心执行独立穷尽 gapped 检索。near-full 仍为完整 core 或单侧末端少 1 nt，覆盖 ≥L−1，末端裁剪不另收 edit cost。没有放松 v1 hard filter。

所有双参考 ED≤2 通过者都接受完整 ED≤4 枚举，**没有 top-N 截断**。已硬失败核心的 ED3/ED4 标为未评估，不伪装成零；全部生成核心和每一层的决定见 [完整队列表](tables/all_candidates.tsv)。下文 near-hit 分布与 Pareto 的分母是双库硬筛选通过者。

Q 与 RNase H1 heuristic 仅保留 annotation，不参与主要排名。无 flank/ORCA 输入要求，也没有补造 accessibility。

## 通过率：用共同分母比较

{table(pretty)}

20 nt 的双库 ED≤2 通过率为 **{x['pass_rate_generated']:.2%}**（95% Wilson 区间 {x['rate_Wilson_low']:.2%}–{x['rate_Wilson_high']:.2%}）；22 nt 为 **{y['pass_rate_generated']:.2%}**（{y['rate_Wilson_low']:.2%}–{y['rate_Wilson_high']:.2%}）。22−20 的差为 **{diff*100:.2f} 个百分点**；用两组 Wilson 端点相减得到的保守区间为 {dl*100:.2f}–{dh*100:.2f} 个百分点。这里的区间表达随机候选抽样的不确定性，不能当作生物学安全置信区间。QC 条件通过率分别为 {x['pass_rate_QC']:.2%} 与 {y['pass_rate_QC']:.2%}。

![等规模队列与通过率](figures/01_cohort_pass_rates.png)

## ED3-free 是否存在

完整 core 的 ED3-free 沿用 v1 strict-mode 定义；near-full ED3-free 还排除允许一端裁剪的 ED3 命中。两者都首先要求双库 ED≤2 通过，避免将低 ED 命中当作“没有恰好 ED3”。本轮 20/22 nt 完整 core ED3-free 数分别为 **{x['full_core_ED3_free']} / {y['full_core_ED3_free']}**，更保守的 near-full ED3-free 数为 **{x['nearfull_ED3_free']} / {y['nearfull_ED3_free']}**。零表示在这个固定队列中未观察到，不代表不存在。

![ED3-free 数量](figures/07_ED3_free_counts.png)

## 从 transcript hit 到 gene / genomic site

同一基因的多个转录本会重复计数，同一靶点附近不同起止位置也可能形成多条比对。因此保留原始 interval 数，并增加三种清楚定义的统计：

1. **Unique gene**：按 GENCODE gene ID 去重，不使用可能重复的 gene symbol。
2. **精确 genomic footprint**：成熟转录本通过外显子映射回基因组，保留跨剪接位点的 block 路径；pre-mRNA 按基因方向映射。
3. **重叠 genomic site cluster**：同一 contig、同一链、实际覆盖 block 存在重叠的命中合并为连通簇。跨内含子的大跨度不会被误当作整段覆盖，但连通关系仍可能合并相邻事件，所以同时保留精确 footprint 数。

对每条映射后的命中重建基因组序列并与原 target window 核对；未映射命中不能静默消失。不同 alternate/haplotype contig 保持分开，没有无依据地映射到同一主染色体。

{table(burden)}

这里的 ED≤4 是累计负担，包含 ED3 位点；另在完整表中保留恰好 ED3/ED4 的 unique gene 与最低 ED 分类。将同一基因/位点的不同证据归到最低 ED，可以避免把更差的 ED3 风险误当成“ED4 数变少”。

![去重后的累积分布](figures/02_deduplicated_burdens.png)

![mature 与 pre-mRNA 独立 near-hit 分布](figures/03_reference_nearhits.png)

## Mismatch 与 near-full 特征

[位置统计](tables/mismatch_positions.tsv)保留绝对 core 坐标和相对十分位；方向均为 target core 5′→3′，不是 ASO 方向。CIGAR 中 I/D 分别按 query 消耗定义。下图只展示 mismatch 事件；[完整比对形态表](tables/alignment_shapes.tsv)还区分替换、bulge、完整覆盖及左右端裁剪。

![Mismatch 位置](figures/05_mismatch_positions.png)

![完整与末端裁剪的比对分布](figures/06_nearfull_coverage.png)

这些是保留的代表性最优比对路径。同一 edit distance 可存在并列最优路径，位置不能解释成唯一的分子结合几何，也不能在尚未指定 DNA gap 时称为“中央 gap 完美配对”。统计按保留的 interval 加权，isoform 数会影响位置图；主比较的负担指标使用 gene/site 去重。

## Specificity Pareto frontier

同时最小化四项：联合参考 unique genes ED≤3、unique genes ED≤4、genomic clusters ED≤3、genomic clusters ED≤4。一条候选只有在至少一个目标更好且其余目标不差时才能支配另一条；不加入 Q/R 总分。分别给出各长度内部 frontier 与双长度联合 frontier。

![四目标 Pareto 候选的二维投影](figures/04_specificity_pareto.png)

联合 frontier 中 20 nt 有 **{x['pareto_pooled']}** 个，22 nt 有 **{y['pareto_pooled']}** 个。图为四目标结果的二维投影，圈出的点不一定都是该二维平面的 frontier。完整结果见 [所有通过者指标](tables/candidate_orthogonality.tsv)、[各长度 frontier](tables/pareto_by_length.tsv) 与 [联合 frontier](tables/pareto_pooled.tsv)，不是只交付 Top candidates。

## 是否应改默认长度

{answer}

预先声明的证据检查结果：通过率差的保守下界为正 **{dl>0}**；四项 gene/site 负担中位数均降低 **{burden_better}**；联合 frontier 中 22 nt 更多 **{frontier_better}**。这些结果与上面的 ED3-free 观察共同支持本轮判断。Pareto 数量也受每种长度通过者数量影响，因此不能单独作为效应大小；通过率和负担分布需一起解释。

即使支持 22 nt，这也只是序列设计的默认起点。长度改变同时改变化学设计、结合与结构问题；仍需在最终 ORCA 上检查可及性、构建体内部 off-target、真实 junction、化学方案与细胞读出。本轮不提供这些层面的效果保证。

## Engineering Cycle 与可追溯性

Design v1 提示近似命中和精选队列偏差值得继续检验；Design v2 冻结等规模双长度队列、取消旧 stopping rule、引入 gene/genomic-site 去重和 Pareto 比较。未改变 human ED≤2 阈值或 near-full 定义。设计与事前 issue 见 [v2 设计记录](../../docs/DESIGN.md)，v1 原始结果仍独立保留。

[完整比较统计](tables/comparison_statistics.tsv)包含四分位数、极值和不同分母通过率；[mapping QC](tables/mapping_qc.json)记录映射核对；[run manifest](run_manifest.json)记录 seed、输入、软件与输出。所有 QC 提供 PNG/SVG，全部比对中间结果和数据库保留。
'''
 (run/'COMPARISON_REPORT.md').write_text(text);dump(run/'tables/report_summary.json',{'created_at':now(),'summary':rows,'conclusion':conclusion})
 return conclusion
if __name__=='__main__':report(sys.argv[1])
