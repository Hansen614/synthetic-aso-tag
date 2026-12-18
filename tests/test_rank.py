import pandas as pd,numpy as np,pytest
from rank_candidates import rank,FEATURES,accessibility_scores
from select_diverse_leads import select,distance
from rnaseh_score import score

def test_no_rescue():
    d=pd.DataFrame([dict(candidate_id='bad',eligible=False,**{x:1. for x in FEATURES}),dict(candidate_id='good',eligible=True,**{x:.1 for x in FEATURES})])
    r=rank(d).set_index('candidate_id')
    assert np.isnan(r.loc['bad','final_score']) and r.loc['good','rank_default']==1

def test_nan_stop():
    d=pd.DataFrame([dict(candidate_id='bad',eligible=True,**{x:float('nan') for x in FEATURES})])
    with pytest.raises(ValueError):rank(d)

def test_sensitivity_diversity():
    cores=['ACGTCAGATGCATCGTACGA','TGCAGCTACGATGCATGACT','GATCGTACAGCTGACATCGT','CTAGCATGCAGTCGTAGACT','AGCTGATCGTACTGACTGCA','TCGATGCATCAGCTAGTCGA']
    d=pd.DataFrame([dict(candidate_id=str(i),core=c,eligible=True,**{f:(i+j)%6/6 for j,f in enumerate(FEATURES)}) for i,c in enumerate(cores)])
    r=select(rank(d));p=r[r.lead_group=='primary']
    assert len(p)==3 and 'rank_specificity_heavy' in r and 'rank_accessibility_heavy' in r
    assert all(distance(a,b)>=5 for i,a in enumerate(p.core) for b in p.core.iloc[i+1:])

def test_heuristic_label():assert score('ACGTCAAGTGACGTACGTCA')['rnaseh_score_method']=='heuristic_v0.1'
