"""GENCODE ALL gene spans, strand-oriented, with exact span validation."""
import gzip,re,random
from pathlib import Path
from pyfaidx import Fasta
from common import fasta,rc,sha256,tsv,write_fasta,now,dump

def genes(gtf):
    op=gzip.open if str(gtf).endswith('.gz') else open
    with op(gtf,'rt') as f:
        for line in f:
            if line.startswith('#'): continue
            cols=line.rstrip().split('\t')
            if len(cols)!=9: raise ValueError('malformed GTF')
            if cols[2]!='gene': continue
            attrs=dict(re.findall(r'(\w+) "([^"]*)"',cols[8]))
            if cols[6] not in ['+','-']: raise ValueError('invalid strand')
            yield {'gene_id':attrs['gene_id'],'gene_name':attrs.get('gene_name',''),'chrom':cols[0],'start':int(cols[3]),'end':int(cols[4]),'strand':cols[6]}

def build(genome,gtf,out):
    genome=Path(genome); out=Path(out); fa=Fasta(str(genome),as_raw=True,sequence_always_upper=True)
    rows=[]; seen=set()
    with out.open('w') as f:
        for g in genes(gtf):
            if g['gene_id'] in seen: raise ValueError('duplicate gene ID')
            seen.add(g['gene_id'])
            if g['chrom'] not in fa: raise ValueError('GTF/genome chromosome mismatch')
            s=str(fa[g['chrom']][g['start']-1:g['end']]); expected=g['end']-g['start']+1
            if len(s)!=expected: raise ValueError('gene span length mismatch')
            if g['strand']=='-': s=rc(s)
            f.write('>'+g['gene_id']+'\n')
            for i in range(0,len(s),80): f.write(s[i:i+80]+'\n')
            rows.append(dict(g,length=expected,sequence_sha256=__import__('hashlib').sha256(s.encode()).hexdigest()))
    tsv(out.with_suffix('.genes.tsv'),rows)
    # Independent Biopython RC and on-disk re-read for deterministic spot checks.
    from Bio.Seq import Seq
    r=random.Random(20260908); picks=[]
    derived=Fasta(str(out),as_raw=True,sequence_always_upper=True)
    for strand in ['+','-']:
        subset=[x for x in rows if x['strand']==strand]
        if not subset: raise ValueError('no genes on required strand')
        for g in r.sample(subset,min(10,len(subset))):
            raw=str(fa[g['chrom']][g['start']-1:g['end']]); expected=raw if strand=='+' else str(Seq(raw).reverse_complement())
            ok=str(derived[g['gene_id']][:])==expected
            if not ok: raise ValueError('strand spot check failed')
            picks.append(dict(g,spotcheck_pass=ok))
    tsv(out.with_suffix('.spotchecks.tsv'),picks)
    return len(rows)

def reference_qc(path,source,release,assembly):
    if not source or not release or not assembly: raise ValueError('missing provenance metadata')
    n=nt=amb=0
    for _,s in fasta(path): n+=1; nt+=len(s); amb+=sum(s.count(c) for c in 'RYSWKMBDHVN')
    return {'reference_id':Path(path).stem,'file_path':str(Path(path).resolve()),'source':source,'release':release,'assembly':assembly,'sequence_count':n,'total_nt':nt,'ambiguous_nt':amb,'sha256':sha256(path),'created_at':now(),'notes':'IUPAC ambiguity counted; literal mismatches; unknown bases are not certified absent targets'}
