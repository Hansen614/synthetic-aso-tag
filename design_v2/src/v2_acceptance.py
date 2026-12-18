from pathlib import Path
import sys,json,subprocess
from v2_pipeline import ROOT,V2,identity,verify_references
sys.path.insert(0,str(ROOT/'src'));from common import dump,sha256,binary_hashes,runtime_versions,now
out=V2/'outputs';out.mkdir(exist_ok=True)
files=['test_core.py','test_bowtie.py','test_gapped.py','test_gapped_store.py','test_premrna.py','test_rank.py','test_accessibility.py']
args=[sys.executable,'-m','pytest',*[str(ROOT/'tests'/p) for p in files],str(V2/'tests'),'-q','--basetemp='+str(out/('acceptance_tests_'+now().replace(':',''))),'--junitxml='+str(out/'tests.xml')]
with (out/'tests.log').open('w') as f:p=subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,cwd=ROOT)
assert p.returncode==0,'validation failed; see tests.log'
refs=verify_references();mapping={}
old=json.loads((ROOT/'outputs/reference_preparation/run_manifest.json').read_text())
for x in old['sources']:
 dest=ROOT/'data/ref'/Path(x['uncompressed_file']).name
 assert sha256(dest)==x['uncompressed_sha256'];mapping[str(dest)]=x['uncompressed_sha256']
c=json.loads((V2/'config/comparison.json').read_text());assert c['lengths']==[20,22] and c['shortlist_cap'] is None and c['generated_per_length']==2000 and c['human_hardfail_ed']==2
result={'all_passed':True,'assessed_at':now(),'source_hashes':identity(),'binary_hashes':binary_hashes(ROOT),'runtime_versions':runtime_versions(),'references':refs,'mapping_inputs':mapping,'checks':['legacy_active_kernels_actual_tools_and_v2_tests','both_lengths_artificial_end_to_end','equal_scale_no_survivor_cap_no_early_length_stop','relocated_reference_and_index_hashes','GTF_genome_hashes_match_v1','unchanged_ED2_nearfull_QC_kernels','mapping_strand_splice_overlap_and_Pareto_controls'],'out_of_scope':'v1 historical absolute-path fixture gates and full-context production gates; original evidence remains preserved'}
dump(out/'acceptance.json',result);print(json.dumps({'all_passed':True,'checks':result['checks']},indent=2))
