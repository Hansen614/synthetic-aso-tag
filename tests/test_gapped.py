import random,pytest
from pathlib import Path
from common import write_fasta
from validate_gapped_hits import intervals,validate
ROOT=Path(__file__).resolve().parents[1]
Q='ACGTCAGATGCATCGTACGA'
@pytest.mark.parametrize('n',[0,1,2,3])
def test_substitution_class(n):
    s=list(Q)
    for i in [4,9,14][:n]:s[i]={'A':'C','C':'G','G':'T','T':'A'}[s[i]]
    hits=intervals(Q,''.join(s))
    exact=[h for h in hits if h['start']==0 and h['end']==len(Q) and h['core_coverage']==len(Q)]
    assert exact[0]['edit_distance']==n

@pytest.mark.parametrize('s',[Q[:10]+'A'+Q[10:],Q[:10]+Q[11:],'T'+Q[1:10]+'A'+Q[10:]])
def test_bulges(s):assert any(h['edit_distance']<=2 for h in intervals(Q,s))

def test_native_exhaustive_against_oracle(tmp_path):
    r=random.Random(103)
    for rep in range(8):
        q=''.join(r.choice('ACGT') for _ in range(12)); t=''.join(r.choice('ACGT') for _ in range(45))
        t=t[:10]+q[:5]+'A'+q[5:]+t[10:]
        ref=tmp_path/f'r{rep}.fa';write_fasta(ref,[('target',t)])
        actual=validate({'q':q},ref,ROOT/'environment/exhaustive_endpoints',tmp_path/f'run{rep}',4)
        a={(h['start'],h['end'],h['edit_distance']) for h in actual}
        b={(h['start'],h['end'],h['edit_distance']) for h in intervals(q,t,4)}
        assert a==b

def test_terminal_nearfull(tmp_path):
    ref=tmp_path/'r.fa';write_fasta(ref,[('r',Q[1:])])
    hits=validate({'q':Q},ref,ROOT/'environment/exhaustive_endpoints',tmp_path/'out')
    assert any(h['core_coverage']==len(Q)-1 and h['edit_distance']==0 and h['hardfail'] for h in hits)

@pytest.mark.parametrize('s',[Q[:10]+'A'+Q[10:],Q[:10]+Q[11:],'T'+Q[1:10]+'A'+Q[10:]])
def test_native_detects_bulge_controls(tmp_path,s):
    ref=tmp_path/'r.fa';write_fasta(ref,[('control',s)])
    hh=validate({'q':Q},ref,ROOT/'environment/exhaustive_endpoints',tmp_path/'out')
    assert any(h['hardfail'] and h['insertions']+h['deletions']>0 for h in hh)

@pytest.mark.parametrize('length',[20,22])
def test_production_length_differential(tmp_path,length):
    r=random.Random(884+length)
    for case in range(6):
        q=''.join(r.choice('ACGT') for _ in range(length));target=q
        if case%3==0:target=q[:8]+q[9:]
        if case%3==1:target=q[:7]+'G'+q[7:]
        if case%3==2:target=q[:9]+'N'+q[10:]
        target='TTG'+target+'GGA'
        ref=tmp_path/f'{case}.fa';write_fasta(ref,[('r',target)])
        got=validate({'q':q},ref,ROOT/'environment/exhaustive_endpoints',tmp_path/f'out{case}')
        expected=intervals(q,target)
        assert {(h['start'],h['end'],h['edit_distance']) for h in got}=={(h['start'],h['end'],h['edit_distance']) for h in expected}
