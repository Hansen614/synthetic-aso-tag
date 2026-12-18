"""Equal-scale Design v2. Reuses unchanged v1 sequence/search kernels."""
from pathlib import Path
import sys,json,subprocess,random,csv,datetime
ROOT=Path(__file__).resolve().parents[2];V2=ROOT/'design_v2';sys.path.insert(0,str(ROOT/'src'))
from common import dump,sha256,now,write_fasta,rc,tsv,binary_hashes,runtime_versions
from generate_candidates import generate
from sequence_qc import qc,quality,warnings
from rnaseh_score import score
from search_offtargets import search,build_index
from gapped_store import build_store,summaries
import pandas as pd

def identity():
 return {str(p.relative_to(ROOT)):sha256(p) for folder in [ROOT/'src',V2/'src',V2/'tests',V2/'config'] for p in sorted(folder.rglob('*')) if p.is_file() and '__pycache__' not in str(p)}
def verify_references():
 ans={}
 for kind,stem in [('mature','gencode_mature_all'),('premrna','gencode_premrna_gene_spans')]:
  f=ROOT/'data/ref'/f'{stem}.fa';old=ROOT/'data/ref'/f'{stem}.manifest.json';m=json.loads(old.read_text());assert sha256(f)==m['reference_sha256']
  files={str(ROOT/'data/ref'/Path(p).name):h for p,h in m['files'].items()};assert len(files)==6 and all(sha256(p)==h for p,h in files.items())
  ans[kind]={'path':str(f),'sha256':m['reference_sha256'],'index_files':files,'historical_manifest_sha256':sha256(old)}
 return ans

def screen(c,out,refs,fixture=False):
 out=Path(out)
 for f in ['tables','intermediate','logs','figures']:(out/f).mkdir(parents=True,exist_ok=True)
 m={'design':'Design v2 comparison','run_kind':'FIXTURE' if fixture else 'PRODUCTION','run_status':'RUNNING','started_at':now(),'configuration':c,'source_hashes':identity(),'binary_hashes':binary_hashes(ROOT),'runtime_versions':runtime_versions(),'reference_paths':{k:str(v) for k,v in refs.items()},'counts':{},'context_status':'DEFERRED','v1_status':'preserved unchanged'}
 def checkpoint(s):m['stage']=s;dump(out/'run_manifest.json',m);print(s,flush=True)
 rows=[];cores={}
 for L in c['lengths']:
  for r in generate(L,c['generated_per_length'],c['seed']+L):
   r['candidate_id']='V2_'+r['candidate_id'];r.update(qc(r['core']));r.update(warnings(r['core']));r.update(score(r['core']));r['Q_annotation']=quality(r['core']);r['ASO_5to3']=rc(r['core']);r['target_RNA_5to3']=r['core'].replace('T','U');r['ED3_ED4_status']='NOT_EVALUATED_SEQUENCE_QC_FAIL'
   rows.append(r)
   if r['sequence_qc_pass']:cores[r['candidate_id']]=r['core']
 byid={r['candidate_id']:r for r in rows};tsv(out/'tables/generated_core_qc.tsv',rows);checkpoint('GENERATED_BOTH_LENGTHS')
 try:
  for kind,ref in refs.items():
   checkpoint('PASS_A_'+kind);qfa=out/f'intermediate/{kind}_all_QC.fa';write_fasta(qfa,cores.items())
   mm=search(qfa,ref.with_suffix(''),out/f'intermediate/{kind}.bowtie.tsv',ROOT/'environment/bowtie-1.3.1/bowtie',out/'logs/bowtie.log',threads=8)
   active={cid:q for cid,q in cores.items() if not sum(mm.get(cid,[0]*4)[:3])}
   checkpoint('GAPPED_ED2_'+kind)
   db=build_store(active,ref,ROOT/'environment/exhaustive_endpoints',out/f'intermediate/ED2_{kind}',2) if active else None
   sm=summaries(db,active) if db else {}
   for cid in cores:
    rr=byid[cid];ct=mm.get(cid,[0]*4)
    for e in range(4):rr[f'{kind}_sub_ED{e}']=ct[e]
    rr[kind+'_ED2_pass']=cid in active and sm[cid]['minimum']>2
    rr[kind+'_ED2_rejection']='' if rr[kind+'_ED2_pass'] else ('substitution_ED_le2' if sum(ct[:3]) else 'gapped_nearfull_ED_le2')
   pd.DataFrame(rows).to_csv(out/'tables/screening_decisions.tsv',sep='\t',index=False)
  passed={cid:q for cid,q in cores.items() if all(byid[cid][k+'_ED2_pass'] for k in refs)}
  for cid in cores:byid[cid].update(human_ED2_pass=cid in passed,ED3_ED4_status='ENUMERATING' if cid in passed else 'NOT_EVALUATED_ED2_HARDFAIL')
  for kind,ref in refs.items():
   checkpoint('GAPPED_ED4_'+kind)
   if not passed:continue
   db=build_store(passed,ref,ROOT/'environment/exhaustive_endpoints',out/f'intermediate/ED4_{kind}',4);sm=summaries(db,passed)
   assert all(v['minimum']>2 for v in sm.values()),'ED2/ED4 discrepancy'
   for cid,v in sm.items():byid[cid].update({kind+'_min_ED':v['minimum'] if v['minimum']<5 else '>4',kind+'_interval_ED3':v['n3'],kind+'_interval_ED4':v['n4'],kind+'_full_core_ED3_free':not v['strict_fail']})
  for cid in passed:
   byid[cid].update(ED3_ED4_status='COMPLETE',nearfull_ED3_free=all(byid[cid][k+'_interval_ED3']==0 for k in refs),full_core_ED3_free=all(byid[cid][k+'_full_core_ED3_free'] for k in refs))
  df=pd.DataFrame(rows);df.to_csv(out/'tables/all_candidates.tsv',sep='\t',index=False);df[df.candidate_id.isin(passed)].to_csv(out/'tables/human_ED2_passers.tsv',sep='\t',index=False)
  for L in c['lengths']:
   sub=df[df.core_length==L];m['counts'][str(L)]={'generated':len(sub),'QC_pass':int(sub.sequence_qc_pass.sum()),'mature_ED2_pass':int(sub.get('mature_ED2_pass',pd.Series(dtype=bool)).fillna(False).sum()),'premrna_ED2_pass':int(sub.get('premrna_ED2_pass',pd.Series(dtype=bool)).fillna(False).sum()),'human_ED2_pass':int(sub.get('human_ED2_pass',pd.Series(dtype=bool)).fillna(False).sum())}
  m.update(run_status='SCREEN_COMPLETE',finished_screen_at=now());checkpoint('SCREEN_COMPLETE')
 except Exception as e:m.update(run_status='FAILED',error=repr(e));dump(out/'run_manifest.json',m);raise
 return out

if __name__=='__main__':
 c=json.loads((V2/'config/comparison.json').read_text());a=json.loads((V2/'outputs/acceptance.json').read_text());assert a['all_passed'] and a['source_hashes']==identity() and a['binary_hashes']==binary_hashes(ROOT)
 refs=verify_references();assert refs==a['references'];out=V2/'outputs'/('run_'+now().replace(':','').replace('+','_'));dump(V2/'outputs/active_run.json',{'path':str(out)})
 screen(c,out,{k:Path(v['path']) for k,v in refs.items()});m=json.loads((out/'run_manifest.json').read_text());m['references']=refs;m['acceptance_sha256']=sha256(V2/'outputs/acceptance.json');dump(out/'run_manifest.json',m)
