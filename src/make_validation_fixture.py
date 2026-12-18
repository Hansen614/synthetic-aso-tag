"""Explicitly artificial reference/context data; never a real design run."""
from pathlib import Path
import yaml,json
from common import write_fasta,dump
from search_offtargets import build_index
ROOT=Path(__file__).resolve().parents[1]
def make():
    folder=ROOT/'tests/fixtures';folder.mkdir(parents=True,exist_ok=True)
    c=yaml.safe_load((ROOT/'config/config_v0.1.yaml').read_text());c['project']['name']='validation_fixture';c['candidate_generation'].update(initial_candidates_per_length=80,max_candidates_per_length=80,batch_size=80);c['shortlist'].update(target=8,minimum=6);c['aso_design']['core_lengths_to_test']=[20];c['flanks']['flank_pairs_per_core']=8
    # Deliberately small artificial references, explicitly prefixed FIXTURE.
    for kind,s in [('mature','ACGTCAGATGCATCGTACGATCAGTAGCATCGATCG'),('premrna','CATGACTGATCGTAGCTACGTAGCATGCTAGCATCG'),('system','CGTACTGACTGACGTACGATCGTAGCTAGCTACGTA')]:
        p=folder/(kind+'.fa');write_fasta(p,[('FIXTURE_'+kind,s)]);c['references'][kind]=str(p.relative_to(ROOT));build_index(p,p.with_suffix(''),ROOT/c['software']['bowtie_build'],folder/(kind+'.build.log'))
    for name,up,down in [('reporter','GCATAGCTACGATCGACTGAC'*6,'TACGATGCAGTCGATACGTC'*6),('editor','CGTAGACTGCATCGATGCAT'*6,'CGATGACTAGCTACGTAGCA'*6)]:
        p=folder/(name+'.fa');write_fasta(p,[('FIXTURE_'+name,up+'TAG_INSERT'+down)]);c['contexts'][name]=str(p.relative_to(ROOT))
    config=folder/'fixture.yaml';config.write_text(yaml.safe_dump(c,sort_keys=False))
    from pipeline import run
    out=run(config,fixture=True);m=json.loads((out/'run_manifest.json').read_text());m['output_directory']=str(out);dump(ROOT/'outputs/fixture_validation.json',m)
if __name__=='__main__':make()
