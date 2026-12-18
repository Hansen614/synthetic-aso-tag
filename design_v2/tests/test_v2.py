from pathlib import Path
import sys,json
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'design_v2/src'));sys.path.insert(0,str(ROOT/'src'))
from v2_loci import blocks_for_interval,footprint,cluster_counts,pareto_mask
from v2_report import wilson
from common import rc,write_fasta

def test_exon_mapping_both_strands_and_splice():
 ex=[(10,15),(30,35)];genome='ACGT'*20
 assert blocks_for_interval(ex,'+',3,8)==[(13,15),(30,33)]
 assert blocks_for_interval(ex,'-',3,8)==[(30,32),(12,15)]
 for strand in ['+','-']:
  tx=''.join(genome[a:b] if strand=='+' else rc(genome[a:b]) for a,b in sorted(ex,reverse=strand=='-'))
  for s in range(10):
   for e in range(s+1,11):
    seq=''.join(genome[a:b] if strand=='+' else rc(genome[a:b]) for a,b in blocks_for_interval(ex,strand,s,e));assert seq==tx[s:e]

def test_clusters_do_not_fill_introns_or_merge_adjacent_or_opposite_strands():
 sites={('chr1','+',((0,3),(100,103))):{'ed':{'mature':3}},('chr1','+',((20,24),)):{'ed':{'premrna':4}},('chr1','+',((3,5),)):{'ed':{'premrna':4}},('chr1','-',((0,3),)):{'ed':{'premrna':4}}}
 assert cluster_counts(sites)=={'le3':1,'le4':4}
 sites[('chr1','+',((1,4),))]={'ed':{'premrna':4}}
 assert cluster_counts(sites)=={'le3':1,'le4':3}
 assert cluster_counts(sites,'mature')=={'le3':1,'le4':1}

def test_dedup_exon_paths_and_tier_minimum():
 assert footprint([(3,5),(0,3)])==((0,5),)
 sites={('c','+',((0,10),)):{'ed':{'mature':4,'premrna':3}},('c','+',((2,9),)):{'ed':{'mature':4}}}
 assert cluster_counts(sites)=={'le3':1,'le4':1};assert cluster_counts(sites,'mature')=={'le3':0,'le4':1}

def test_pareto_ties_and_tradeoffs():
 assert pareto_mask([[1,4,1,4],[1,4,1,4],[2,5,2,5],[0,7,0,7]]).tolist()==[True,True,False,True]

def test_wilson_denominators_and_zero():
 lo,hi=wilson(0,2000);assert lo==0 and 0<hi<.002
 lo,hi=wilson(1000,2000);assert lo<.5<hi and hi-lo<.05
 assert wilson(0,0)==(None,None)

def test_both_lengths_complete_without_stopping_or_top_list(tmp_path):
 from v2_pipeline import screen
 from search_offtargets import build_index
 refs={}
 for kind in ['mature','premrna']:
  p=tmp_path/(kind+'.fa');write_fasta(p,[('FIXTURE_'+kind,'ACGT'*40)])
  build_index(p,p.with_suffix(''),ROOT/'environment/bowtie-1.3.1/bowtie-build',tmp_path/(kind+'.log'));refs[kind]=p
 c=json.loads((ROOT/'design_v2/config/comparison.json').read_text());c['generated_per_length']=40
 out=screen(c,tmp_path/'run',refs,fixture=True);d=pd.read_csv(out/'tables/all_candidates.tsv',sep='\t');passed=pd.read_csv(out/'tables/human_ED2_passers.tsv',sep='\t')
 assert d.groupby('core_length').size().to_dict()=={20:40,22:40}
 assert set(passed.core_length)=={20,22};assert len(passed)==d.sequence_qc_pass.sum()
 assert (passed.ED3_ED4_status=='COMPLETE').all();assert passed.nearfull_ED3_free.all()
 assert not any('accessibility' in c for c in d.columns)
 assert json.loads((out/'run_manifest.json').read_text())['run_status']=='SCREEN_COMPLETE'
