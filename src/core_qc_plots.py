import os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parents[1]/'environment/matplotlib-cache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from select_diverse_leads import distance

def plots(out,counts,raw,df,fixture=False):
    out.mkdir(exist_ok=True,parents=True);plt.rcParams.update({'font.size':9,'figure.dpi':160})
    title='ARTIFICIAL VALIDATION ONLY' if fixture else 'Human-screened synthetic ASO tags | context optimization deferred'
    def save(name):
        plt.gcf().suptitle(title,fontsize=9);plt.tight_layout();plt.savefig(out/(name+'.png'),bbox_inches='tight');plt.savefig(out/(name+'.svg'),bbox_inches='tight');plt.close()
    vals={k:v for k,v in counts.items() if k.endswith(('_generated','_sequence_pass','_passA')) or k in ['gapped_cores_evaluated','human_hard_pass_cores','cores_with_passing_tag','primary_sequence_proposals','backup_sequence_proposals']}
    plt.figure(figsize=(12,5));plt.bar(range(len(vals)),list(vals.values()),color='#227d91');plt.yscale('symlog',linthresh=1);plt.xticks(range(len(vals)),list(vals),rotation=65,ha='right');plt.ylabel('Count (symlog; stages may have different units)');save('01_stage_counts')
    plt.figure();plt.hist(raw.core_gc,bins=np.linspace(0,1,21),density=True,alpha=.5,label='All generated cores');plt.hist(df.core_gc,bins=np.linspace(0,1,21),density=True,alpha=.6,label='Human-qualified cores');plt.xlabel('Core GC fraction');plt.ylabel('Probability density');plt.legend();save('02_gc')
    plt.figure();plt.hist(df[['mature_min_ed_capped5','premrna_min_ed_capped5']].min(axis=1),bins=[2.5,3.5,4.5,5.5]);plt.xticks([3,4,5],['3','4','>4 (censored)']);plt.xlabel('Nearest observed human near-full ED');plt.ylabel('Cores');save('03_nearest_human_ed')
    plt.figure();plt.scatter(df.n_human_ED3,df.n_human_ED4,s=14,color='#227d91');plt.xlabel('ED3 intervals');plt.ylabel('ED4 intervals');save('04_nearhit_burden')
    top=df.head(20);plt.figure(figsize=(7,6));plt.imshow(top[['orthogonality_score','sequence_quality_score','rnaseh_score']],vmin=0,vmax=1,aspect='auto',cmap='viridis');plt.colorbar();plt.xticks([0,1,2],['Human O','Sequence Q','Heuristic R']);plt.yticks(range(len(top)),top.candidate_id,fontsize=6);save('08_profile_components')
    plt.figure(figsize=(8,5))
    for _,row in top.iterrows():plt.plot([0,1,2],[row.rank_default,row.rank_specificity_heavy,row.rank_sequence_heavy],alpha=.7)
    plt.xticks([0,1,2],['default O/Q/R','specificity-heavy','sequence-heavy']);plt.gca().invert_yaxis();plt.ylabel('Rank');save('09_profile_rank_stability')
    leads=df[df.lead_group!='not_selected'];dm=np.array([[distance(a,b) for b in leads.core] for a in leads.core]);plt.figure(figsize=(8,7));plt.imshow(dm,vmin=0);plt.colorbar();plt.xticks(range(len(leads)),leads.candidate_id,rotation=75,fontsize=6);plt.yticks(range(len(leads)),leads.candidate_id,fontsize=6)
    for i in range(len(leads)):
        for j in range(len(leads)):plt.text(j,i,str(dm[i,j]),ha='center',va='center')
    save('10_proposal_distances')
    (out/'DEFERRED_PLOTS.md').write_text('The three context-dependent QC plots (accessibility by context, reporter/editor scatter, orthogonality/accessibility scatter) are deferred by the user-directed construct-agnostic scope. No zero or fabricated accessibility values were substituted.\n')
