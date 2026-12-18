import pytest
from common import rc,fasta
from sequence_qc import qc
from generate_candidates import generate
from motif_qc import scan

def test_orientation():
    target='ACGTCAGATGCATCGTACGA';aso=rc(target)
    assert rc(aso)==target and aso!=target
    assert target in 'TTG'+target+'GGC'
    assert target[::-1] not in 'TTG'+target+'GGC'

def test_determinism():
    assert list(generate(20,20,20260908))==list(generate(20,20,20260908))
    assert [x['core'] for x in generate(20,10,20260908,start=10)]==[x['core'] for x in generate(20,20,20260908)][10:]

@pytest.mark.parametrize('s,reason',[('AAAACGTCAGTGACGTACGT','homopolymer_ge4'),('ACACACACGTCAGTGCATGC','tandem_2mer_ge4'),('ATGATGATGCTACGTCAGCT','tandem_3mer_ge3'),('GCGCGGCCGGCGCCGCGCGC','GC_outside_30_70'),('ACGTN','invalid_alphabet')])
def test_rejection(s,reason):assert reason in qc(s)['reject_reasons']

def test_junction():
    up='GCGCGCAAT';tag='AAACGTCAGT';down='CGAGCATG'
    assert 'AATAAA' not in tag
    assert scan(up,tag,down)['pas_hardfail']
    assert scan('GCGC','ACGTCAGTGCAT','CGCA')['pas_hardfail'] is False

def test_duplicate_id(tmp_path):
    p=tmp_path/'x.fa';p.write_text('>a\nACGT\n>a\nTGCA\n')
    with pytest.raises(ValueError):list(fasta(p))
