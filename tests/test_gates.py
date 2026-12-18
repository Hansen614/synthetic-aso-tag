from pathlib import Path
import yaml,pytest,copy
from pipeline import preflight,frozen_config
ROOT=Path(__file__).resolve().parents[1]
def test_missing_reporter_blocks_before_generation():
    c=yaml.safe_load((ROOT/'config/config_v0.1.yaml').read_text());c['contexts']['reporter']=None
    with pytest.raises(ValueError,match='missing real context: reporter'):preflight(c)
def test_hard_threshold_drift_is_rejected():
    c=yaml.safe_load((ROOT/'config/config_v0.1.yaml').read_text());c['offtarget']['hardfail_max_edit_distance']=1
    with pytest.raises(ValueError,match='hard-filter drift'):frozen_config(c)
def test_fixture_cannot_use_production_refs():
    c=yaml.safe_load((ROOT/'tests/fixtures/fixture.yaml').read_text());c['references']['mature']='data/ref/gencode_mature_all.fa'
    with pytest.raises(ValueError,match='real reference prohibited'):preflight(c,fixture=True)
