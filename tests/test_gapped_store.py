from pathlib import Path
from common import write_fasta
from validate_gapped_hits import intervals
from gapped_store import build_store,iter_hits,summaries
ROOT=Path(__file__).resolve().parents[1]
def test_disk_store_matches_exhaustive_intervals(tmp_path):
    q='ACGTCAGATGCATCGTACGA';t='AGC'+q[:8]+'G'+q[8:]+'GATTAC';ref=tmp_path/'r.fa';write_fasta(ref,[('r',t)])
    db=build_store({'q':q},ref,ROOT/'environment/exhaustive_endpoints',tmp_path/'store')
    hh=list(iter_hits(db,{'q':q},'mature'));oracle=intervals(q,t)
    assert {(h['start'],h['end'],h['edit_distance']) for h in hh}=={(h['start'],h['end'],h['edit_distance']) for h in oracle}
    summary=summaries(db,{'q':q})['q'];assert summary['minimum']<=1 and summary['n3']==sum(h['edit_distance']==3 for h in hh)

def test_alignment_rendering_retains_both_sequences():
    from gapped_store import render_alignment
    q='ACGT';t='ACAGT';a,b=render_alignment(q,t,'2=1D2=')
    assert a=='AC-GT' and b=='ACAGT' and a.replace('-','')==q and b.replace('-','')==t
