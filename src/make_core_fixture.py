from pathlib import Path
import yaml,json
from common import dump
from core_pipeline import run
ROOT=Path(__file__).resolve().parents[1]
def make():
    c=yaml.safe_load((ROOT/'config/config_v0.1.yaml').read_text());old=yaml.safe_load((ROOT/'tests/fixtures/fixture.yaml').read_text())
    c['project']['name']='validation_fixture';c['references'].update({k:old['references'][k] for k in ['mature','premrna']});c['candidate_generation'].update(initial_candidates_per_length=80,max_candidates_per_length=80,batch_size=80);c['shortlist'].update(target=8,minimum=6);c['aso_design']['core_lengths_to_test']=[20];c['flanks']['flank_pairs_per_core']=8;c['profile_policy'].update(pilot_shortlist_20nt=8,max_gapped_cores_per_batch_22nt=8)
    config=ROOT/'tests/fixtures/core_fixture.yaml';config.write_text(yaml.safe_dump(c,sort_keys=False));out=run(config,fixture=True);dump(ROOT/'outputs/core_fixture_validation.json',json.loads((out/'run_manifest.json').read_text()))
if __name__=='__main__':make()
