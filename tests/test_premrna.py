from build_premrna_reference import build
from common import fasta,rc

def test_plus_minus_introns(tmp_path):
    genome=tmp_path/'genome.fa';s='AACCGTATGTACCGATGCTATCGGATTACG'
    genome.write_text('>chrToy\n'+s+'\n')
    gtf=tmp_path/'genes.gtf'
    gtf.write_text('chrToy\ttest\tgene\t3\t20\t.\t+\t.\tgene_id "plus";\nchrToy\ttest\tgene\t5\t24\t.\t-\t.\tgene_id "minus";\nchrToy\ttest\texon\t3\t6\t.\t+\t.\tgene_id "plus";\nchrToy\ttest\texon\t16\t20\t.\t+\t.\tgene_id "plus";\n')
    out=tmp_path/'pre.fa';build(genome,gtf,out); result=dict(fasta(out))
    assert result['plus']==s[2:20] and len(result['plus'])==18
    assert result['minus']==rc(s[4:24]) and len(result['minus'])==20
    assert s[6:15] in result['plus'] # annotated intervening intron retained
