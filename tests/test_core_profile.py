from pathlib import Path
import yaml,pandas as pd,numpy as np,pytest
from core_pipeline import preflight,rank_profile
ROOT=Path(__file__).resolve().parents[1]
def test_missing_reporter_is_allowed_in_current_profile():
    c=yaml.safe_load((ROOT/'tests/fixtures/core_fixture.yaml').read_text());c['contexts']['reporter']=None;c['contexts']['editor']=None
    preflight(c,fixture=True)
def test_profile_guard_rejects_real_fixture_references():
    c=yaml.safe_load((ROOT/'tests/fixtures/core_fixture.yaml').read_text());c['references']['mature']='data/ref/gencode_mature_all.fa'
    with pytest.raises(ValueError,match='real reference prohibited'):preflight(c,fixture=True)

def test_profile_output_does_not_impute_context_metrics():
    import json
    m=json.loads((ROOT/'outputs/core_fixture_validation.json').read_text());df=pd.read_csv(Path(m['output_directory'])/'tables/human_screened_candidates.tsv',sep='\t')
    assert df[['final_score','accessibility_score','context_robustness']].isna().all().all()
    assert df.human_sequence_eligible.all() and not df.synthesis_ready.any()
    assert set(df.context_optimization_status)=={'DEFERRED'}

def test_two_length_profile_preserves_raw_qc_rows(tmp_path):
    import json
    from core_pipeline import run
    c=yaml.safe_load((ROOT/'tests/fixtures/core_fixture.yaml').read_text());c['aso_design']['core_lengths_to_test']=[20,22];c['profile_policy']['pilot_shortlist_20nt']=1
    p=tmp_path/'two_lengths.yaml';p.write_text(yaml.safe_dump(c));out=run(p,fixture=True)
    raw=pd.read_csv(out/'tables/core_sequence_qc.tsv',sep='\t');m=json.loads((out/'run_manifest.json').read_text())
    assert len(raw)==160 and set(raw.core_length)=={20,22}
    assert 'mature_sub_ED3' not in raw.columns
    assert m['length_escalations'][0]['from']==20 and m['run_status']=='VALIDATION_SUCCESS'
