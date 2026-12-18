"""Strand-aware exon mapping and explicit genomic-site deduplication."""
from pathlib import Path
import re,json,sqlite3,csv,sys,collections
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'src'))
from common import rc,dump,sha256
from pyfaidx import Fasta
import pandas as pd

def blocks_for_interval(exons,strand,start,end):
 ordered=sorted(exons,reverse=strand=='-');off=0;out=[]
 for a,b in ordered:
  n=b-a;lo=max(start,off);hi=min(end,off+n)
  if lo<hi:out.append((a+lo-off,a+hi-off) if strand=='+' else (b-(hi-off),b-(lo-off)))
  off+=n
 if sum(b-a for a,b in out)!=end-start:raise ValueError('interval exceeds transcript exon span')
 return out

def footprint(blocks):
 out=[]
 for a,b in sorted(blocks):
  if out and a<=out[-1][1]:out[-1]=(out[-1][0],max(out[-1][1],b))
  else:out.append((a,b))
 return tuple(out)

def cluster_counts(sites,kind=None):
 selected=[(key,v) for key,v in sites.items() if kind is None or kind in v['ed']]
 parent=list(range(len(selected)))
 def find(x):
  while x!=parent[x]:parent[x]=parent[parent[x]];x=parent[x]
  return x
 def union(a,b):parent[find(a)]=find(b)
 tracks=collections.defaultdict(list)
 for i,(key,v) in enumerate(selected):
  for a,b in key[2]:tracks[key[:2]].append((a,b,i))
 for events in tracks.values():
  edge=-1;anchor=None
  for a,b,i in sorted(events):
   if a<edge:union(i,anchor);edge=max(edge,b)
   else:anchor=i;edge=b
 tiers={}
 for i,(key,v) in enumerate(selected):
  ed=v['ed'][kind] if kind else min(v['ed'].values());p=find(i);tiers[p]=min(tiers.get(p,99),ed)
 return {f'le{e}':sum(v<=e for v in tiers.values()) for e in [3,4]}

def pareto_mask(values):
 import numpy as np
 a=np.asarray(values);return np.array([not np.any(np.all(a<=x,axis=1)&np.any(a<x,axis=1)) for x in a])

def build_txmap(needed,gtf,log):
 tx={};n=0
 with Path(gtf).open() as f,Path(log).open('w') as out:
  for line in f:
   if line.startswith('#'):continue
   c=line.rstrip().split('\t')
   if c[2]!='exon':continue
   match=re.search(r'transcript_id "([^"]+)"',c[8])
   if not match or match.group(1) not in needed:continue
   tid=match.group(1);v=tx.setdefault(tid,{'chrom':c[0],'strand':c[6],'exons':[]});assert v['chrom']==c[0] and v['strand']==c[6]
   v['exons'].append((int(c[3])-1,int(c[4])));n+=1
  out.write(f'matched_transcripts={len(tx)} matched_exons={n} requested={len(needed)}\n')
 missing=needed-set(tx)
 if missing:raise ValueError('missing exon annotation: '+str(sorted(missing)[:10]))
 return tx

def analyze(run):
 run=Path(run);df=pd.read_csv(run/'tables/human_ED2_passers.tsv',sep='\t');needed=set()
 con=sqlite3.connect(run/'intermediate/ED4_mature/intervals.sqlite')
 for rid, in con.execute('SELECT DISTINCT rid FROM hits'):needed.add(rid.split('|')[0])
 con.close();tx=build_txmap(needed,ROOT/'data/ref/gencode.v50.chr_patch_hapl_scaff.annotation.gtf',run/'logs/exon_mapping.log')
 genes={g['gene_id']:g for g in csv.DictReader((ROOT/'data/ref/gencode_premrna_gene_spans.genes.tsv').open(),delimiter='\t')}
 mature=Fasta(str(ROOT/'data/ref/gencode_mature_all.fa'),as_raw=True,sequence_always_upper=True);genome=Fasta(str(ROOT/'data/ref/GRCh38.p14.genome.fa'),as_raw=True,sequence_always_upper=True)
 cons={k:sqlite3.connect(run/f'intermediate/ED4_{k}/intervals.sqlite') for k in ['mature','premrna']};results=[];positions=collections.Counter();shapes=collections.Counter();checked=0;checked_tx=set();mapping_rows=[]
 for _,row in df.iterrows():
  cid=row.candidate_id;L=int(row.core_length);sites={};gene_ed={k:{} for k in cons};exact_genes={k:{3:set(),4:set()} for k in cons};features={}
  for kind,con in cons.items():
   fcount=collections.Counter()
   for _,rid,start,end,ed,qs,qe,cov,cigar,target in con.execute('SELECT * FROM hits WHERE cid=? ORDER BY rid,start,end',(cid,)):
    if kind=='mature':
     tid=rid.split('|')[0];g=tx[tid];gid=rid.split('|')[1];blocks=blocks_for_interval(g['exons'],g['strand'],start,end)
     if tid not in checked_tx:
      assert sum(b-a for a,b in g['exons'])==len(mature[rid]),'transcript length mismatch '+tid;checked_tx.add(tid)
    else:
     gg=genes[rid];g={'chrom':gg['chrom'],'strand':gg['strand']};gid=rid;blocks=blocks_for_interval([(int(gg['start'])-1,int(gg['end']))],gg['strand'],start,end)
    seq=''.join(str(genome[g['chrom']][a:b]) if g['strand']=='+' else rc(str(genome[g['chrom']][a:b])) for a,b in blocks)
    if seq!=target:raise ValueError(f'genomic mapping sequence mismatch {cid} {kind} {rid}:{start}-{end}')
    checked+=1;key=(g['chrom'],g['strand'],footprint(blocks));site=sites.setdefault(key,{'ed':{}});site['ed'][kind]=min(site['ed'].get(kind,99),ed)
    gene_ed[kind][gid]=min(gene_ed[kind].get(gid,99),ed);exact_genes[kind][ed].add(gid)
    mode='full' if cov==L else ('trim_left' if qs else 'trim_right');ops=re.findall(r'(\d+)([=XID])',cigar);mis=sum(int(n) for n,o in ops if o=='X');ins=sum(int(n) for n,o in ops if o=='I');dele=sum(int(n) for n,o in ops if o=='D');shapes[(cid,L,kind,ed,mode,mis,ins,dele)]+=1
    fcount[f'ED{ed}_{mode}_intervals']+=1;fcount[f'ED{ed}_'+('bulge_intervals' if ins or dele else 'mismatch_only_intervals')]+=1
    qpos=qs
    for ns,op in ops:
     n=int(ns)
     if op in 'XI':
      for pos in range(qpos,qpos+n):positions[(cid,L,kind,ed,op,pos,min(9,int(pos*10/L)))]+=1
     elif op=='D':positions[(cid,L,kind,ed,op,qpos,min(9,int(qpos*10/L)))]+=n
     if op!='D':qpos+=n
    assert qpos==qe
   features.update({kind+'_'+k:v for k,v in fcount.items()})
  uniongenes={}
  for ge in gene_ed.values():
   for gid,e in ge.items():uniongenes[gid]=min(uniongenes.get(gid,99),e)
  for kind in ['mature','premrna','union']:
   ge=uniongenes if kind=='union' else gene_ed[kind];cl=cluster_counts(sites,None if kind=='union' else kind)
   for e in [3,4]:
    features[f'{kind}_genes_le{e}']=sum(v<=e for v in ge.values());features[f'{kind}_genes_minED{e}']=sum(v==e for v in ge.values());features[f'{kind}_loci_le{e}']=cl[f'le{e}'];features[f'{kind}_exact_genes_ED{e}']=len(set.union(*(x[e] for x in exact_genes.values()))) if kind=='union' else len(exact_genes[kind][e])
   features[kind+'_exact_footprints']=sum(kind=='union' or kind in v['ed'] for v in sites.values())
  for key,v in sites.items():mapping_rows.append({'candidate_id':cid,'chrom':key[0],'strand':key[1],'blocks':json.dumps(key[2],separators=(',',':')),'mature_min_ed':v['ed'].get('mature'),'premrna_min_ed':v['ed'].get('premrna'),'union_min_ed':min(v['ed'].values())})
  results.append({**row.to_dict(),**features});print('MAPPED',cid,'sites',len(sites),flush=True)
  # Append one candidate's exact footprints and release memory.
  path=run/'tables/genomic_footprints.tsv';pd.DataFrame(mapping_rows).to_csv(path,sep='\t',mode='a',header=not path.exists(),index=False);mapping_rows=[]
 result=pd.DataFrame(results)
 for col in result.columns:
  if col.endswith('_intervals'):result[col]=result[col].fillna(0).astype(int)
 objectives=['union_genes_le3','union_genes_le4','union_loci_le3','union_loci_le4'];result['pareto_pooled']=pareto_mask(result[objectives].values);result['pareto_within_length']=False
 for L,g in result.groupby('core_length'):result.loc[g.index,'pareto_within_length']=pareto_mask(g[objectives].values)
 result.to_csv(run/'tables/candidate_orthogonality.tsv',sep='\t',index=False);result[result.pareto_pooled].to_csv(run/'tables/pareto_pooled.tsv',sep='\t',index=False);result[result.pareto_within_length].to_csv(run/'tables/pareto_by_length.tsv',sep='\t',index=False)
 pd.DataFrame([dict(zip(['candidate_id','length','reference','ED','operation','core_position_0based','relative_decile'],k),count=v) for k,v in positions.items()]).to_csv(run/'tables/mismatch_positions.tsv',sep='\t',index=False)
 pd.DataFrame([dict(zip(['candidate_id','length','reference','ED','coverage_mode','mismatches','query_insertions','query_deletions'],k),count=v) for k,v in shapes.items()]).to_csv(run/'tables/alignment_shapes.tsv',sep='\t',index=False)
 dump(run/'tables/mapping_qc.json',{'mapped_windows_sequence_verified':checked,'mature_transcripts_length_verified':len(checked_tx),'unmapped':0,'coordinate_system':'0-based half-open GRCh38.p14 contig coordinates','cluster_rule':'connected overlap of exon blocks on same contig/strand; no intron-span filling','pareto_objectives':objectives})
 for con in cons.values():con.close()
 mature.close();genome.close()
 return result
if __name__=='__main__':analyze(sys.argv[1])
