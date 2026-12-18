"""Download official ALL-region GENCODE50 files, CRC-check, extract and index.
Run from any directory; partial downloads are never treated as reference FASTA.
"""
import argparse,gzip,shutil,json,subprocess
from pathlib import Path
from common import sha256,dump,now,tsv,command
from build_premrna_reference import build,reference_qc
from search_offtargets import build_index
ROOT=Path(__file__).resolve().parents[1]
BASE='https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/'
FILES={'gencode.v50.transcripts.fa.gz':'gencode_mature_all.fa','gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz':'gencode.v50.chr_patch_hapl_scaff.annotation.gtf','GRCh38.p14.genome.fa.gz':'GRCh38.p14.genome.fa'}
def prepare(download=False,index=True):
    ref=ROOT/'data/ref';logs=ROOT/'outputs/reference_preparation';logs.mkdir(parents=True,exist_ok=True)
    state={'run_status':'INCOMPLETE','started_at':now(),'sources':[]};dump(logs/'run_manifest.json',state)
    try:
        for filename,unpacked in FILES.items():
            compressed=ref/filename;part=ref/(filename+'.part');dest=ref/unpacked
            if not compressed.exists():
                if download:command(['curl','--fail','--location','--retry','3','--continue-at','-','--output',part,BASE+filename],logs/(filename+'.download.log'))
                if not part.exists():raise FileNotFoundError(part)
                # Streaming entire gzip validates CRC and complete EOF before rename.
                with gzip.open(part,'rb') as f:
                    while f.read(8<<20):pass
                part.replace(compressed)
            if not dest.exists():
                with gzip.open(compressed,'rb') as fi,open(str(dest)+'.part','wb') as fo:shutil.copyfileobj(fi,fo,8<<20)
                Path(str(dest)+'.part').replace(dest)
            state['sources'].append({'url':BASE+filename,'compressed_sha256':sha256(compressed),'uncompressed_sha256':sha256(dest),'uncompressed_file':str(dest)})
            dump(logs/'run_manifest.json',state)
        pre=ref/'gencode_premrna_gene_spans.fa'
        if not pre.exists():
            temp=ref/'gencode_premrna_gene_spans.pending.fa';build(ref/'GRCh38.p14.genome.fa',ref/'gencode.v50.chr_patch_hapl_scaff.annotation.gtf',temp)
            temp.replace(pre)
            for ext in ['.genes.tsv','.spotchecks.tsv']:
                temp.with_suffix(ext).replace(pre.with_suffix(ext))
        rows=[reference_qc(ref/'gencode_mature_all.fa',BASE+'gencode.v50.transcripts.fa.gz',50,'GRCh38.p14'),reference_qc(pre,BASE+'gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz + matching ALL genome',50,'GRCh38.p14')]
        tsv(ref/'reference_manifest.tsv',rows)
        if index:
            from concurrent.futures import ThreadPoolExecutor
            def index_one(row):
                path=Path(row['file_path']);prefix=path.with_suffix('')
                indexmanifest=Path(str(prefix)+'.manifest.json')
                if indexmanifest.exists():
                    im=json.loads(indexmanifest.read_text())
                    if im['reference_sha256']==row['sha256'] and len(im['files'])==6 and all(Path(p).exists() and sha256(p)==h for p,h in im['files'].items()):return
                build_index(path,prefix,ROOT/'environment/bowtie-1.3.1/bowtie-build',logs/(path.stem+'.index.log'))
            with ThreadPoolExecutor(max_workers=2) as pool:
                list(pool.map(index_one,rows))
        state.update(run_status='SUCCESS',finished_at=now(),references=rows,indexed=index)
    except Exception as e:
        state.update(run_status='INCOMPLETE',error=repr(e),finished_at=now());raise
    finally:dump(logs/'run_manifest.json',state)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--download',action='store_true');p.add_argument('--no-index',action='store_true');a=p.parse_args();prepare(a.download,not a.no_index)
