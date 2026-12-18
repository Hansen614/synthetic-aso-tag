"""Prepare file-grounded sequence-only review; never silently finalize a run."""
from pathlib import Path
import json,sqlite3,csv
import pandas as pd
from common import dump,tsv,sha256
from sequence_qc import qc
from motif_qc import scan
from select_diverse_leads import distance
ROOT=Path(__file__).resolve().parents[1]
def prepare(run):
    run=Path(run);df=pd.read_csv(run/'tables/human_screened_candidates.tsv',sep='\t');m=json.loads((run/'run_manifest.json').read_text());selected=df[(df.rank_default<=20)|(df.lead_group!='not_selected')];rows=[];alignments=[]
    genes={}
    with (ROOT/'data/ref/gencode_premrna_gene_spans.genes.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):genes[r['gene_id']]=r['gene_name']
    for _,row in selected.iterrows():
        cid=row.core_id;evidence={};counts={}
        for kind in ['mature','premrna']:
            matches=[];found_query=False
            for folder in sorted((run/'intermediate').glob('gapped_ED4_*_'+kind)):
                if not any(line.startswith(cid+':') for line in (folder/'queries.tsv').read_text().splitlines()):continue
                found_query=True;con=sqlite3.connect(folder/'intervals.sqlite')
                for rid,start,end,ed,cov,cigar,target in con.execute('SELECT rid,start,end,ed,cov,cigar,target FROM hits WHERE cid=? ORDER BY ed,start,end LIMIT 10',(cid,)):
                    parts=rid.split('|');gene=parts[1] if kind=='mature' and len(parts)>1 else parts[0];name=parts[5] if kind=='mature' and len(parts)>5 else genes.get(gene,'unknown')
                    matches.append({'candidate_id':row.candidate_id,'core_id':cid,'reference_type':kind,'reference_id':rid,'gene_id':gene,'gene_name':name,'start':start,'end':end,'edit_distance':ed,'core_coverage':cov,'cigar':cigar,'target_window':target})
                con.close()
            if not found_query:raise ValueError('missing exhaustive search evidence for '+cid+' '+kind)
            matches.sort(key=lambda x:(x['edit_distance'],x['reference_id'],x['start']));evidence[kind]=matches[:10];alignments.extend(matches[:10]);counts[kind]=str(row[kind+'_min_edit_distance'])
        checks={'core_qc':qc(row.core)['sequence_qc_pass'],'tag_qc':qc(row.tag)['sequence_qc_pass'],'no_internal_PAS':not scan('',row.tag,'')['pas_hardfail'],'human_ED2_absent':all(v=='>4' or float(v)>2 for v in counts.values()),'full_context_score_absent':pd.isna(row.final_score),'no_synthesis_ready_claim':not bool(row.synthesis_ready),'both_references_searched':True}
        rows.append({'candidate_id':row.candidate_id,'core_id':cid,'lead_group':row.lead_group,'checks':checks,'nearest_hit_evidence':evidence,'rnaseh_method':row.rnaseh_score_method,'scope':'human sequence specificity only','review_status':'READY_FOR_REVIEW','deferred':['ORCA accessibility','construct-system matches','external junction PAS','chemistry','cellular validation']})
    leads=df[df.lead_group!='not_selected'];dist=[distance(a,b) for i,a in enumerate(leads.core) for b in leads.core.iloc[i+1:]]
    artifact={'run_profile':m['run_profile'],'candidates_sha256':sha256(run/'tables/human_screened_candidates.tsv'),'all_automated_checks_pass':all(all(r['checks'].values()) for r in rows),'minimum_proposal_distance':min(dist),'top20_plus_proposals':rows,'review_decision':'PENDING_AGENT_REVIEW'}
    dump(run/'tables/sequence_review.json',artifact);tsv(run/'tables/review_nearest_hits.tsv',alignments);print(json.dumps({'all_checks_pass':artifact['all_automated_checks_pass'],'minimum_distance':min(dist),'reviewed_rows':len(rows)},indent=2));return artifact
if __name__=='__main__':
    import sys
    prepare(sys.argv[1])
