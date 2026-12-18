"""Disk-backed exhaustive interval deduplication; preserves all relevant hits."""
import sqlite3,subprocess,edlib,re
from pathlib import Path
from pyfaidx import Fasta
from validate_gapped_hits import cigar_metrics
from common import dump,sha256
HIT_FIELDS=['candidate_id','reference_type','reference_sequence_id','gene_id','gene_name','feature_type','start','end','strand','alignment_query','alignment_target','mismatches','insertions','deletions','alignment_length','edit_distance','core_coverage','query_start','query_end','cigar','central_gap_perfect_match','hardfail']

def render_alignment(query,target,cigar):
    i=j=0;a=[];b=[]
    for n,op in re.findall(r'(\d+)([=XID])',cigar):
        n=int(n)
        if op in '=X':a.append(query[i:i+n]);b.append(target[j:j+n]);i+=n;j+=n
        elif op=='I':a.append(query[i:i+n]);b.append('-'*n);i+=n
        else:a.append('-'*n);b.append(target[j:j+n]);j+=n
    return ''.join(a),''.join(b)


def build_store(cores,reference,scanner,work,k=4):
    work=Path(work);work.mkdir(parents=True,exist_ok=True);qfile=work/'queries.tsv'
    with qfile.open('w') as f:
        for cid,q in cores.items():
            for left,right in [(0,0),(1,0),(0,1)]:f.write(f'{cid}:{left}:{right}\t{q[left:len(q)-right if right else None]}\n')
    dump(work/'command.json',{'argv':[str(scanner),str(qfile),str(reference),str(k),str(work/'native')],'query_sha256':sha256(qfile),'scanner_sha256':sha256(scanner),'nearfull_policy':'full query and each one-base terminal trim'})
    endpoints=work/'endpoints.tsv'
    with endpoints.open('w') as out,(work/'scan.log').open('w') as log:
        subprocess.run([str(scanner),str(qfile),str(reference),str(k),str(work/'native')],stdout=out,stderr=log,check=True)
    db=work/'intervals.sqlite';con=sqlite3.connect(db)
    con.execute('PRAGMA cache_size=-64000');con.execute('PRAGMA journal_mode=WAL')
    con.execute('CREATE TABLE IF NOT EXISTS hits(cid TEXT,rid TEXT,start INTEGER,end INTEGER,ed INTEGER,qs INTEGER,qe INTEGER,cov INTEGER,cigar TEXT,target TEXT,PRIMARY KEY(cid,rid,start,end)) WITHOUT ROWID')
    sql='INSERT INTO hits VALUES (?,?,?,?,?,?,?,?,?,?) ON CONFLICT(cid,rid,start,end) DO UPDATE SET ed=excluded.ed,qs=excluded.qs,qe=excluded.qe,cov=excluded.cov,cigar=excluded.cigar,target=excluded.target WHERE excluded.ed<hits.ed OR (excluded.ed=hits.ed AND excluded.cov>hits.cov)'
    ref=Fasta(str(reference),as_raw=True,sequence_always_upper=True);buffer=[];n=0
    with endpoints.open() as f,(work/'reconstruction.log').open('w') as log:
        for line in f:
            qid,rid,ends=line.rstrip().split('\t');cid,l,r=qid.rsplit(':',2);l,r=int(l),int(r);end=int(ends);q=cores[cid][l:len(cores[cid])-r if r else None]
            left=max(0,end-len(q)-k);window=str(ref[rid][left:end])
            for length in range(max(1,len(q)-k),min(end,len(q)+k)+1):
                target=window[-length:];result=edlib.align(q,target,mode='NW',task='path',k=k)
                if result['editDistance']>=0:buffer.append((cid,rid,end-length,end,result['editDistance'],l,len(cores[cid])-r,len(q),result['cigar'],target))
            n+=1
            if len(buffer)>=10000:con.executemany(sql,buffer);con.commit();buffer=[]
            if n%100000==0:log.write(f'endpoints_reconstructed={n}\n');log.flush()
        if buffer:con.executemany(sql,buffer);con.commit()
        log.write(f'COMPLETE endpoints_reconstructed={n}\n')
    con.execute('PRAGMA wal_checkpoint(TRUNCATE)');con.close();ref.close();return db

def iter_hits(db,cores,kind):
    con=sqlite3.connect(db)
    for cid,rid,start,end,ed,qs,qe,cov,cigar,target in con.execute('SELECT * FROM hits ORDER BY cid,rid,start,end'):
        parts=rid.split('|');aq,at=render_alignment(cores[cid][qs:qe],target,cigar)
        yield {'candidate_id':cid,'reference_type':kind,'reference_sequence_id':rid,'gene_id':parts[1] if kind=='mature' and len(parts)>1 else parts[0],'gene_name':parts[5] if kind=='mature' and len(parts)>5 else 'see_gene_span_metadata','feature_type':'mature_transcript' if kind=='mature' else 'gene_span_exon_intron_unresolved','start':start,'end':end,'strand':'+','alignment_query':aq,'alignment_target':at,**cigar_metrics(cigar),'edit_distance':ed,'core_coverage':cov,'query_start':qs,'query_end':qe,'cigar':cigar,'central_gap_perfect_match':'NA','hardfail':ed<=2}
    con.close()

def summaries(db,cores):
    result={cid:{'minimum':5,'n3':0,'n4':0,'strict_fail':False} for cid in cores};con=sqlite3.connect(db)
    for cid,minimum,n3,n4 in con.execute('SELECT cid,min(ed),sum(ed=3),sum(ed=4) FROM hits GROUP BY cid'):result[cid].update(minimum=minimum,n3=n3,n4=n4)
    for cid,cov in con.execute('SELECT DISTINCT cid,cov FROM hits WHERE ed<=3'):
        if cov==len(cores[cid]):result[cid]['strict_fail']=True
    con.close();return result
