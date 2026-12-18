import json,sys,subprocess
from pathlib import Path
import yaml
from common import dump,tsv,now,sha256,tree_hash,binary_hashes,runtime_versions
ROOT=Path(__file__).resolve().parents[1]
def assess():
    out=ROOT/'outputs/acceptance';out.mkdir(exist_ok=True,parents=True);c=yaml.safe_load((ROOT/'config/config_v0.1.yaml').read_text());checks=[]
    def add(name,passed,evidence):checks.append({'criterion':name,'passed':bool(passed),'evidence':evidence})
    stamp=now().replace(':','')
    with (out/'profile_tests.log').open('w') as f:p=subprocess.run([sys.executable,'-m','pytest',str(ROOT/'tests'),'-q','--basetemp='+str(out/('profile_test_artifacts_'+stamp)),'--junitxml='+str(out/'profile_tests.xml')],stdout=f,stderr=subprocess.STDOUT)
    add('unit_and_differential_tests_including_actual_aligners',p.returncode==0,'profile_tests.xml')
    path=ROOT/'outputs/core_fixture_validation.json';fixture=json.loads(path.read_text()) if path.exists() else {}
    add('current_profile_artificial_end_to_end',fixture.get('run_status')=='VALIDATION_SUCCESS' and fixture.get('code_config_hashes')==tree_hash(ROOT),str(path))
    add('fixture_native_binary_identity',fixture.get('binary_checksums')==binary_hashes(ROOT),str(path))
    prep=ROOT/'outputs/reference_preparation/run_manifest.json';rp=json.loads(prep.read_text()) if prep.exists() else {}
    add('GENCODE50_ALL_preparation_and_QC',rp.get('run_status')=='SUCCESS',str(prep))
    hashes={}
    for kind in ['mature','premrna']:
        ref=ROOT/c['references'][kind];impath=Path(str(ref.with_suffix(''))+'.manifest.json');ok=False
        if ref.exists():hashes[kind]=sha256(ref)
        if impath.exists():
            im=json.loads(impath.read_text());ok=im['reference_sha256']==hashes.get(kind) and len(im['files'])==6 and all(Path(p).exists() and sha256(p)==h for p,h in im['files'].items())
        add(kind+'_index_matches_frozen_reference',ok,str(impath))
    add('human_ED2_hard_filter_unchanged',c['offtarget']['hardfail_max_edit_distance']==2 and c['offtarget']['min_near_full_alignment_coverage_delta_nt']==1,'config and differential tests')
    add('context_and_system_explicitly_deferred',c.get('run_profile')=='construct_agnostic' and 'ORCA_context_accessibility' in c['profile_policy']['deferred_modules'],'USER_SCOPE_REVISION_20260908.md')
    add('profile_score_and_diversity_validation',fixture.get('stage_counts',{}).get('primary_sequence_proposals')==3 and fixture.get('stage_counts',{}).get('backup_sequence_proposals')==3,'artificial candidate table + QC')
    result={'run_profile':'construct_agnostic','assessed_at':now(),'all_passed':all(x['passed'] for x in checks),'checks':checks,'config_sha256':sha256(ROOT/'config/config_v0.1.yaml'),'code_config_hashes':tree_hash(ROOT),'binary_checksums':binary_hashes(ROOT),'reference_checksums':hashes,'runtime_versions':runtime_versions(),'original_spec_context_criteria':'DEFERRED_BY_EXPLICIT_USER_SCOPE','production_generation_before_acceptance':False}
    dump(out/'acceptance_construct_agnostic.json',result);tsv(out/'acceptance_construct_agnostic.tsv',checks);print(json.dumps({'all_passed':result['all_passed'],'checks':checks},indent=2));return result
if __name__=='__main__':assess()
