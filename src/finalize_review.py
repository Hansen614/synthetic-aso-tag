"""Finalize a completed production run only with file-grounded top-20 review.
Review is an explicit artifact; this module does not fabricate biological review.
"""
import argparse,json,math
from pathlib import Path
import pandas as pd
from common import sha256,dump,now
from select_diverse_leads import distance

def finalize(run,review):
    run=Path(run);review=Path(review);mp=run/'run_manifest.json';m=json.loads(mp.read_text());r=json.loads(review.read_text());fp=run/'tables/final_candidates.tsv'
    if m['run_kind']!='PRODUCTION' or not fp.exists():raise ValueError('requires completed real computational stages')
    if r['candidate_table_sha256']!=sha256(fp):raise ValueError('review table hash mismatch')
    df=pd.read_csv(fp,sep='\t');expected=set(df.head(20).candidate_id)|set(df[df.lead_group.isin(['primary','backup'])].candidate_id);entries={x['candidate_id']:x for x in r['top20_reviews']}
    if set(entries)!=expected:raise ValueError('review must cover exactly top20 (or all if fewer)')
    for cid,entry in entries.items():
        for field in ['nearest_mature_hit','nearest_premrna_hit','system_hits','bulge_pattern','PAS_repeat_warnings','reporter_editor_profiles','parameter_sensitivity','chemistry_feasibility','decision']:
            if not entry.get(field):raise ValueError('missing review evidence: '+field)
        if entry['decision'] not in ['ACCEPT_SEQUENCE_ONLY','REJECT']:raise ValueError('invalid decision')
        if entry['decision']=='REJECT':raise ValueError('rejected candidate requires re-selection and new review, not silent score rescue')
    for _,x in df[df.lead_group.isin(['primary','backup'])].iterrows():
        if x.candidate_id not in entries or not x.eligible or x.pas_hardfail or not math.isfinite(x.final_score):raise ValueError('lead not reviewed/eligible')
    leads=df[df.lead_group.isin(['primary','backup'])]
    if len(leads)!=6 or any(distance(a,b)<5 for i,a in enumerate(leads.core) for b in leads.core.iloc[i+1:]):raise ValueError('diversity failure')
    df['manual_review_status']=df.candidate_id.map(lambda x:'REVIEWED_SEQUENCE_ONLY' if x in entries else 'NOT_IN_TOP20')
    df.to_csv(fp,sep='\t',index=False);m.update(run_status='SUCCESS',manual_review_sha256=sha256(review),final_candidates_sha256=sha256(fp),review_completed_at=now(),reason='Computational prioritization complete; chemistry and cellular efficacy remain experimental')
    dump(mp,m)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('run');p.add_argument('review');a=p.parse_args();finalize(a.run,a.review)
