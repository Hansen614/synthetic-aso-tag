from pathlib import Path
from common import write_fasta,rc
from search_offtargets import build_index,search
ROOT=Path(__file__).resolve().parents[1]
def test_actual_bowtie_all_strata_and_orientation(tmp_path):
    q='ACGTCAGATGCATCGTACGA';records=[]
    for n in range(4):
        s=list(q)
        for i in [4,9,14][:n]:s[i]={'A':'C','C':'G','G':'T','T':'A'}[s[i]]
        records.append(('m'+str(n),''.join(s)))
    records.append(('wrong_orientation',rc(q)))
    r=tmp_path/'ref.fa';query=tmp_path/'query.fa';write_fasta(r,records);write_fasta(query,[('q',q)])
    build_index(r,tmp_path/'index',ROOT/'environment/bowtie-1.3.1/bowtie-build',tmp_path/'build.log')
    counts=search(query,tmp_path/'index',tmp_path/'hits.tsv',ROOT/'environment/bowtie-1.3.1/bowtie',tmp_path/'align.log')
    assert counts['q']==[1,1,1,1]
    assert 'wrong_orientation' not in (tmp_path/'hits.tsv').read_text()
