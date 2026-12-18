import numpy as np,pandas as pd
WEIGHTS={'default':[.40,.25,.15,.10,.10],'specificity_heavy':[.55,.20,.10,.05,.10],'accessibility_heavy':[.35,.35,.10,.10,.10]}
FEATURES=['orthogonality_score','accessibility_score','sequence_quality_score','rnaseh_score','context_robustness']
def percentile(values):
    s=pd.Series(values,dtype=float)
    if len(s)==1:return pd.Series([.5],index=s.index)
    return (s.rank(method='average')-1)/(len(s)-1)
def accessibility_scores(long):
    d=long.copy();d['percentile_within_setting']=d.groupby(['context','W','L'])['P_unpaired_core'].transform(lambda x: (x.rank(method='average')-1)/(len(x)-1) if len(x)>1 else .5)
    out=[]
    for cid,g in d.groupby('candidate_id'):
        contexts=g.groupby('context')['percentile_within_setting'].median()
        if set(contexts.index)!={'reporter','editor'}: raise ValueError('required reporter/editor context missing')
        out.append({'candidate_id':cid,'accessibility_score':.7*g.percentile_within_setting.median()+.3*g.percentile_within_setting.min(),'context_robustness':1-abs(contexts['reporter']-contexts['editor']),**{c+'_Punpaired_median':g[g.context==c].P_unpaired_core.median() for c in ['reporter','editor']}})
    return pd.DataFrame(out),d

def rank(df):
    df=df.copy()
    if not np.isfinite(df.loc[df.eligible,FEATURES].to_numpy(dtype=float)).all():raise ValueError('NaN/inf in eligible score')
    for name,w in WEIGHTS.items():
        score=df[FEATURES].mul(w).sum(axis=1).where(df.eligible,np.nan)
        df['score_'+name]=score;df['rank_'+name]=score.rank(method='min',ascending=False)
    df['final_score']=df.score_default
    df['rank_stability']=df[[f'rank_{k}' for k in WEIGHTS]].max(axis=1)-df[[f'rank_{k}' for k in WEIGHTS]].min(axis=1)
    return df.sort_values(['final_score','candidate_id'],ascending=[False,True])
