"""Functional tests + separate real-reference/context acceptance gates.
Synthetic tests never satisfy the requirement for real reporter/editor inputs.
"""
import json,subprocess,sys,platform,traceback
from pathlib import Path
import yaml,RNA
from common import dump,tsv,sha256,tree_hash,now,fasta,binary_hashes
ROOT=Path(__file__).resolve().parents[1]

def assess():
    out=ROOT/'outputs/acceptance';out.mkdir(parents=True,exist_ok=True);c=yaml.safe_load((ROOT/'config/config_v0.1.yaml').read_text());checks=[]
    def add(key,passed,evidence):checks.append({'criterion':key,'passed':bool(passed),'evidence':evidence})
    with (out/'unit_tests.log').open('w') as log:
        proc=subprocess.run([sys.executable,'-m','pytest',str(ROOT/'tests'),'-q','--basetemp='+str(out/('test_artifacts_'+now().replace(':',''))),'--junitxml='+str(out/'unit_tests.xml')],stdout=log,stderr=subprocess.STDOUT)
    add('orientation_mismatch_indel_determinism_explicit_reasons_junction_coordinates',proc.returncode==0,'unit_tests.xml; a failure blocks production')
    fixture=ROOT/'outputs/fixture_validation.json';f=json.loads(fixture.read_text()) if fixture.exists() else {}
    add('full_fixture_pipeline_and_weight_sensitivity_and_diversity',f.get('run_status')=='VALIDATION_SUCCESS' and f.get('code_config_hashes')==tree_hash(ROOT),str(fixture))
    refman=ROOT/'data/ref/reference_manifest.tsv';prep=ROOT/'outputs/reference_preparation/run_manifest.json';r=json.loads(prep.read_text()) if prep.exists() else {}
    add('GENCODE50_ALL_constructed_checksummed',r.get('run_status')=='SUCCESS' and refman.exists(),str(prep))
    hashes={}
    for kind in ['mature','premrna','system']:
        path=ROOT/c['references'][kind];m=Path(str(path.with_suffix(''))+'.manifest.json');ok=False
        if path.exists():hashes[kind]=sha256(path)
        if m.exists():
            im=json.loads(m.read_text());ok=im['reference_sha256']==hashes.get(kind) and len(im['files'])==6 and all(Path(p).exists() and sha256(p)==h for p,h in im['files'].items())
        add(kind+'_reference_indexed',ok,str(m))
    constructs=ROOT/'data/input/construct_manifest.json';cm=json.loads(constructs.read_text()) if constructs.exists() else {}
    add('synthetic_system_complete_supplied_construct_inventory',cm.get('status')=='SUCCESS',str(constructs))
    context_hashes={}
    for context in ['reporter','editor']:
        path=c['contexts'].get(context);ok=False
        if path and (ROOT/path).exists():
            rec=list(fasta(ROOT/path,allow_marker=True));ok=len(rec)==1 and rec[0][1].count('TAG_INSERT')==1
            if context=='reporter':ok=ok and cm.get('reporter_present',False)
            context_hashes[context]=sha256(ROOT/path)
        add('real_'+context+'_context_available_and_identity_verified',ok,path or 'MISSING')
    add('ViennaRNA_fixed_2.7.2',RNA.__version__=='2.7.2',RNA.__version__)
    add('RNaseH_method_labeled',True,'heuristic_v0.1, uncalibrated; gap localization unknown')
    add('manifest_versions_hashes_seed_fixture_evidence',f.get('run_status')=='VALIDATION_SUCCESS' and bool(f.get('seed')) and bool(f.get('code_config_hashes')),str(fixture))
    result={'all_passed':all(x['passed'] for x in checks),'assessed_at':now(),'checks':checks,'code_config_hashes':tree_hash(ROOT),'config_sha256':sha256(ROOT/'config/config_v0.1.yaml'),'reference_checksums':hashes,'context_checksums':context_hashes,'binary_checksums':binary_hashes(ROOT),'production_candidates_generated':any(json.loads(p.read_text()).get('stage_counts',{}).get('generated_cores',0)>0 for p in (ROOT/'outputs/run_').glob('*/run_manifest.json'))}
    dump(out/'acceptance.json',result);tsv(out/'acceptance.tsv',checks)
    print(json.dumps({'all_passed':result['all_passed'],'passed':sum(x['passed'] for x in checks),'total':len(checks)},indent=2))
    return result
if __name__=='__main__':assess()
