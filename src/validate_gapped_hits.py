"""Independent exhaustive near-full-length alignment oracle.

For every reference endpoint a Myers bit-vector scan finds any query substring
alignment <=K. Query variants are full core and each one-terminal-base trim.
A terminal trim has coverage L-1 and costs no edit (explicit conservative
interpretation of spec's near-full coverage). Candidate windows are *not*
limited to Pass A hits: a bulge-only target therefore cannot be missed.
C++ scanner streams every record; edlib NW reconstructs every qualifying
start/end interval at flagged endpoints. No seed/hit caps or BLAST heuristics.
Distinct overlapping intervals are retained and counted separately.
"""
import subprocess,edlib,re
from pathlib import Path
from common import fasta,tsv

def intervals(query,target,k=4):
    """Small-data exact oracle; exhaustive starts, lengths, and L/L-1 coverage."""
    best={}
    for trim_left,trim_right in [(0,0),(1,0),(0,1)]:
        q=query[trim_left:len(query)-trim_right if trim_right else None]
        for start in range(len(target)):
            for length in range(max(1,len(q)-k),len(q)+k+1):
                end=start+length
                if end>len(target): continue
                result=edlib.align(q,target[start:end],mode='NW',task='path',k=k)
                d=result['editDistance']
                if d<0: continue
                key=(start,end)
                item={'start':start,'end':end,'edit_distance':d,'query_start':trim_left,'query_end':len(query)-trim_right,'core_coverage':len(q),'cigar':result['cigar'],'alignment_query':q,'alignment_target':target[start:end]}
                if key not in best or (d,-len(q))<(best[key]['edit_distance'],-best[key]['core_coverage']): best[key]=item
    return list(best.values())

def cigar_metrics(cigar):
    counts={c:0 for c in '=XID'}
    for n,c in re.findall(r'(\d+)([=XID])',cigar): counts[c]+=int(n)
    return {'mismatches':counts['X'],'insertions':counts['D'],'deletions':counts['I'],'alignment_length':sum(counts.values())}

def validate(cores,reference,scanner,work,k=4):
    """Native exhaustive endpoint scan, followed by independent edlib alignment."""
    work=Path(work); work.mkdir(parents=True,exist_ok=True)
    qfile=work/'queries.tsv'
    with qfile.open('w') as f:
        for cid,q in cores.items():
            for left,right in [(0,0),(1,0),(0,1)]:
                sub=q[left:len(q)-right if right else None]
                f.write(f'{cid}:{left}:{right}\t{sub}\n')
    endpoints=work/'endpoints.tsv'
    with endpoints.open('w') as o,(work/'scan.log').open('w') as log:
        p=subprocess.run([str(scanner),str(qfile),str(reference),str(k),str(work/'native')],stdout=o,stderr=log)
    if p.returncode: raise RuntimeError('exhaustive gapped scan failed')
    from pyfaidx import Fasta
    ref=Fasta(str(reference),as_raw=True,sequence_always_upper=True)
    best={}
    with endpoints.open() as f:
        for line in f:
            query_id,rid,end_s=line.rstrip().split('\t'); cid,l,r=query_id.rsplit(':',2); l,r=int(l),int(r); end=int(end_s)
            q=cores[cid][l:len(cores[cid])-r if r else None]
            for length in range(max(1,len(q)-k),len(q)+k+1):
                start=end-length
                if start<0: continue
                target=str(ref[rid][start:end])
                result=edlib.align(q,target,mode='NW',task='path',k=k)
                if result['editDistance']<0: continue
                key=(cid,rid,start,end); d=result['editDistance']
                hit={'candidate_id':cid,'reference_sequence_id':rid,'start':start,'end':end,'strand':'+','query_start':l,'query_end':len(cores[cid])-r,'core_coverage':len(q),'edit_distance':d,'alignment_query':q,'alignment_target':target,'cigar':result['cigar'],**cigar_metrics(result['cigar']),'hardfail':d<=2,'central_gap_perfect_match':'NA'}
                if key not in best or (d,-len(q))<(best[key]['edit_distance'],-best[key]['core_coverage']): best[key]=hit
    hits=[best[key] for key in sorted(best)]; tsv(work/'hits.tsv',hits); return hits
