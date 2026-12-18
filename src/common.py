"""Auditable IO, immutable hashes and strict nucleotide handling."""
import csv, gzip, hashlib, json, os, sys, subprocess
from pathlib import Path
from datetime import datetime, timezone

def now(): return datetime.now(timezone.utc).isoformat()
def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(8<<20),b''): h.update(b)
    return h.hexdigest()
def dump(path,obj):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.tmp'); tmp.write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+'\n'); tmp.replace(path)
def tsv(path,rows,fields=None):
    rows=list(rows); path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w') as f:
        w=csv.DictWriter(f,fieldnames=fields or (list(rows[0]) if rows else ['status']),delimiter='\t',extrasaction='raise'); w.writeheader(); w.writerows(rows)
def fasta(path,allow_marker=False):
    op=gzip.open if str(path).endswith('.gz') else open
    seen=set(); key=None; chunks=[]
    with op(path,'rt') as f:
        for line in f:
            line=line.strip()
            if not line: continue
            if line.startswith('>'):
                if key is not None: yield key,validate(''.join(chunks),allow_marker)
                key=line[1:].split()[0]
                if not key or key in seen: raise ValueError(f'duplicate/empty FASTA ID: {key}')
                seen.add(key); chunks=[]
            else:
                if key is None: raise ValueError('sequence before FASTA header')
                chunks.append(line)
        if key is not None: yield key,validate(''.join(chunks),allow_marker)
    if not seen: raise ValueError(f'empty FASTA: {path}')
def validate(s,allow_marker=False):
    s=s.upper().replace('U','T'); x=s.replace('TAG_INSERT','') if allow_marker else s
    if not x or set(x)-set('ACGTRYSWKMBDHVN'): raise ValueError('invalid nucleotide alphabet')
    return s
def rc(s): return s.upper().replace('U','T').translate(str.maketrans('ACGTRYSWKMBDHVN','TGCAYRSWMKVHDBN'))[::-1]
def write_fasta(path,records):
    with open(path,'w') as f:
        for k,s in records:
            f.write('>'+k+'\n')
            for i in range(0,len(s),80): f.write(s[i:i+80]+'\n')
def command(args,log,cwd=None):
    with open(log,'a') as f:
        f.write(json.dumps({'at':now(),'argv':list(map(str,args)),'cwd':str(cwd)})+'\n'); f.flush()
        subprocess.run(list(map(str,args)),cwd=cwd,stdout=f,stderr=subprocess.STDOUT,check=True)
def tree_hash(root):
    return {str(p.relative_to(root)):sha256(p) for folder in ['src','tests','config'] for p in sorted((Path(root)/folder).rglob('*')) if p.is_file() and '__pycache__' not in str(p)}

def binary_hashes(root):
    root=Path(root)
    names=['environment/vienna-cli/bin/RNAplfold','environment/exhaustive_endpoints','environment/bowtie-1.3.1/bowtie-align-l','environment/bowtie-1.3.1/bowtie-build-l']
    return {name:sha256(root/name) for name in names}

def runtime_versions():
    import importlib.metadata,platform
    return {'python':platform.python_version(),**{k:importlib.metadata.version(k) for k in ['edlib','numpy','pandas','pyfaidx','ViennaRNA','biopython']}}
