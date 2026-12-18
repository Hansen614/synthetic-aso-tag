"""Pass A: Bowtie1 -a -v 3 --norc, all strata, no hit-count cap.
Queries are TARGET RNA in DNA alphabet, against sense-oriented RNA references.
"""
import subprocess,csv
from pathlib import Path
from common import command,sha256,dump

def build_index(fasta,prefix,bowtie_build,log):
    command([bowtie_build,'--large-index','--threads','4',fasta,prefix],log)
    files=sorted(Path(prefix).parent.glob(Path(prefix).name+'*.ebwtl'))
    if len(files)!=6: raise RuntimeError('incomplete Bowtie index')
    dump(str(prefix)+'.manifest.json',{'reference_sha256':sha256(fasta),'files':{str(p):sha256(p) for p in files}})

def search(query_fa,index,out,bowtie,log,threads=4):
    command([bowtie,'-f','-v','3','-a','--norc','-p',str(threads),index,query_fa,out],log)
    counts={}
    with open(out) as f:
        for line in f:
            cols=line.rstrip('\n').split('\t'); cid=cols[0]
            if cols[1]!='+': raise ValueError('unexpected reverse-strand alignment')
            mm=len(cols[7].split(',')) if len(cols)>7 and cols[7] else 0
            counts.setdefault(cid,[0,0,0,0])[mm]+=1
    return counts
