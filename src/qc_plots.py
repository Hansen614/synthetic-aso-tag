import os
os.environ.setdefault('MPLCONFIGDIR',str(__import__('pathlib').Path(__file__).resolve().parents[1]/'environment/matplotlib-cache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
from select_diverse_leads import distance

def plots(out,counts,raw,final,long,fixture=False):
    out.mkdir(parents=True,exist_ok=True);plt.rcParams.update({'font.size':9,'figure.dpi':140})
    title='TEST FIXTURE — NOT BIOLOGICAL RESULTS' if fixture else 'Synthetic ASO tag v0.1'
    def save(name):
        plt.gcf().suptitle(title,fontsize=10);plt.tight_layout();plt.savefig(out/(name+'.png'),bbox_inches='tight');plt.savefig(out/(name+'.svg'),bbox_inches='tight');plt.close()
    plt.figure(figsize=(9,4));plt.bar(range(len(counts)),list(counts.values()));plt.xticks(range(len(counts)),list(counts),rotation=45,ha='right');plt.ylabel('Candidates (stage-specific units)');save('01_survivors')
    plt.figure();plt.hist(raw.core_gc,bins=np.linspace(0,1,21),density=True,alpha=.5,label='Generated cores');plt.hist(final.core_gc,bins=np.linspace(0,1,21),density=True,alpha=.7,label='Eligible tag designs');plt.ylabel('Probability density');plt.legend();plt.xlabel('GC fraction');save('02_gc')
    plt.figure();plt.hist(final[['mature_min_ed_capped5','premrna_min_ed_capped5']].min(axis=1),bins=np.arange(2.5,6.5));plt.xticks([3,4,5],['3','4','>4 (censored)']);plt.xlabel('Nearest human ED; near-full alignment');save('03_nearest_ed')
    plt.figure();plt.scatter(final.n_human_ED3,final.n_human_ED4,s=8);plt.xlabel('ED3 interval count');plt.ylabel('ED4 interval count');save('04_hit_burden')
    plt.figure();contexts=['reporter','editor'];plt.boxplot([long[long.context==x].P_unpaired_core for x in contexts],tick_labels=contexts);plt.ylabel('Full-core unpaired probability');save('05_accessibility_context')
    plt.figure();plt.scatter(final.reporter_Punpaired_median,final.editor_Punpaired_median,s=8);plt.xlabel('Reporter median P(unpaired core)');plt.ylabel('Editor median P(unpaired core)');save('06_context_scatter')
    plt.figure();plt.scatter(final.orthogonality_score,final.accessibility_score,s=8);plt.xlabel('Orthogonality percentile');plt.ylabel('Accessibility score');save('07_orthogonality_accessibility')
    from rank_candidates import FEATURES
    top=final.head(20);plt.figure(figsize=(8,6));plt.imshow(top[FEATURES],aspect='auto',vmin=0,vmax=1);plt.colorbar();plt.xticks(range(5),['O','A','Q','R','C']);plt.yticks(range(len(top)),top.candidate_id,fontsize=6);save('08_components')
    plt.figure(figsize=(8,5))
    for _,r in top.iterrows():plt.plot([0,1,2],[r.rank_default,r.rank_specificity_heavy,r.rank_accessibility_heavy],alpha=.6)
    plt.xticks([0,1,2],['default','specificity-heavy','accessibility-heavy']);plt.ylabel('Rank (smaller is better)');plt.gca().invert_yaxis();save('09_rank_stability')
    lead=final[final.lead_group.isin(['primary','backup'])];dm=np.array([[distance(a,b) for b in lead.core] for a in lead.core]);plt.figure(figsize=(7,6));plt.imshow(dm);plt.colorbar();plt.xticks(range(len(lead)),lead.candidate_id,rotation=80,fontsize=6);plt.yticks(range(len(lead)),lead.candidate_id,fontsize=6)
    for i in range(len(lead)):
        for j in range(len(lead)):plt.text(j,i,str(dm[i,j]),ha='center',va='center')
    save('10_lead_distances')
