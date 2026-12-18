"""End-to-end auditable runner. Production is impossible without live acceptance."""
import argparse,sys,json,random,math,traceback,subprocess,platform,importlib.metadata
from pathlib import Path
import pandas as pd,yaml,RNA
from common import dump,tsv,now,sha256,tree_hash,fasta,write_fasta,rc,binary_hashes
from generate_candidates import generate
from sequence_qc import qc,quality,warnings
from search_offtargets import search,build_index
from validate_gapped_hits import validate
from design_flanks import flanks,check
from accessibility import evaluate
from rank_candidates import accessibility_scores,percentile,rank
from rnaseh_score import score
from select_diverse_leads import select
ROOT=Path(__file__).resolve().parents[1]

def resolve(p):return ROOT/p

def frozen_config(c):
    hard={'min_gc_hard':.30,'max_gc_hard':.70,'max_homopolymer':3,'max_dinucleotide_repeats':3,'max_trinucleotide_repeats':2}
    for k,v in hard.items():
        if c['core_qc'][k]!=v:raise ValueError('hard-filter drift: '+k)
    for k,v in {'hardfail_max_edit_distance':2,'strict_mode_max_edit_distance':3,'min_near_full_alignment_coverage_delta_nt':1,'report_edit_distance_up_to':4}.items():
        if c['offtarget'][k]!=v:raise ValueError('hard-filter drift: '+k)
    # Current version supports the frozen sequence-first architecture only.
    if c['aso_design']['gap_length_if_known'] is not None:raise ValueError('fixed chemistry requires gap-aware implementation review; v0.1 run uses unspecified chemistry')
    for key,value in {'upstream_context_nt':120,'downstream_context_nt':120,'temperature_C':37,'epsilon':1e-12,'median_weight':.7,'worst_weight':.3}.items():
        if c['accessibility'][key]!=value:raise ValueError('unsupported configuration change: '+key)

def load_contexts(c):
    result={}
    for name in ['reporter','editor']:
        path=c['contexts'].get(name)
        if not path:raise ValueError('missing real context: '+name)
        rec=list(fasta(resolve(path),allow_marker=True))
        if len(rec)!=1 or rec[0][1].count('TAG_INSERT')!=1:raise ValueError('one insertion marker required')
        up,down=rec[0][1].split('TAG_INSERT')
        if set(up+down)-set('ACGT'):raise ValueError('ambiguous construct context')
        result[name]=(up,down)
    return result

def preflight(c,fixture=False):
    frozen_config(c);contexts=load_contexts(c)
    if fixture:
        if c['project']['name']!='validation_fixture':raise ValueError('fixture mode requires artificial fixture configuration')
        for k in ['mature','premrna','system']:
            path=resolve(c['references'][k])
            if not path.is_relative_to(ROOT/'tests/fixtures'):raise ValueError('real reference prohibited in fixture mode')
            records=list(fasta(path))
            if any(not rid.startswith('FIXTURE_') for rid,_ in records) or sum(len(s) for _,s in records)>10000:raise ValueError('fixture reference identity/size guard failed')
        if c['candidate_generation']['max_candidates_per_length']>1000:raise ValueError('fixture generation cap exceeded')
    if RNA.__version__!='2.7.2':raise ValueError('ViennaRNA version mismatch')
    for key in ['bowtie','bowtie_build','exhaustive_scanner']:
        if not resolve(c['software'][key]).exists():raise FileNotFoundError(key)
    for key in ['mature','premrna','system']:
        p=resolve(c['references'][key]);idx=p.with_suffix('');m=Path(str(idx)+'.manifest.json')
        if not m.exists():raise ValueError('reference not indexed: '+key)
        im=json.loads(m.read_text())
        if im['reference_sha256']!=sha256(p):raise ValueError('reference index checksum mismatch')
        for path,digest in im['files'].items():
            if sha256(path)!=digest:raise ValueError('index file checksum mismatch')
    if not fixture:
        acceptance=json.loads((ROOT/'outputs/acceptance/acceptance.json').read_text())
        if not acceptance['all_passed']:raise ValueError('acceptance criteria not all passed')
        if acceptance.get('reference_checksums')!={k:sha256(resolve(c['references'][k])) for k in ['mature','premrna','system']}:raise ValueError('reference changed after acceptance')
        if acceptance.get('context_checksums')!={k:sha256(resolve(c['contexts'][k])) for k in ['reporter','editor']}:raise ValueError('context changed after acceptance')
        if acceptance.get('binary_checksums')!=binary_hashes(ROOT):raise ValueError('binary changed after acceptance')
        if acceptance['code_config_hashes']!=tree_hash(ROOT):raise ValueError('code/config changed after acceptance')
        if acceptance['config_sha256']!=sha256(resolve('config/config_v0.1.yaml')):raise ValueError('acceptance configuration mismatch')
    return contexts

def off_features(cid,hits):
    out={};allhits=[h for h in hits if h['candidate_id']==cid]
    for kind in ['mature','premrna','system']:
        hh=[h for h in allhits if h['reference_type']==kind];mined=min([h['edit_distance'] for h in hh],default=5)
        out[kind+'_min_edit_distance']=str(mined) if mined<=4 else '>4'
        out[kind+'_min_ed_capped5']=mined
        for ed in [3,4]:out[f'n_{kind}_ED{ed}']=sum(h['edit_distance']==ed for h in hh)
    out['standard_mode_pass']=not any(h['hardfail'] for h in allhits)
    out['strict_mode_pass']=out['standard_mode_pass'] and not any(h['edit_distance']==3 and h['query_start']==0 and h['query_end']==h['core_coverage'] and h.get('full_core_length',h['core_coverage'])==h['core_coverage'] for h in allhits)
    out['n_human_ED3']=out['n_mature_ED3']+out['n_premrna_ED3'];out['n_human_ED4']=out['n_mature_ED4']+out['n_premrna_ED4']
    out['O_raw']=min(out[k+'_min_ed_capped5'] for k in ['mature','premrna','system'])-2*math.log1p(out['n_human_ED3']+out['n_system_ED3'])-.5*math.log1p(out['n_human_ED4']+out['n_system_ED4'])
    return out

def run(config_path,fixture=False):
    if not fixture and Path(config_path).resolve()!=ROOT/'config/config_v0.1.yaml':raise ValueError('production requires the exact accepted configuration')
    c=yaml.safe_load(Path(config_path).read_text());stamp=now().replace(':','').replace('+','_');out=ROOT/'outputs'/('fixture_' if fixture else 'run_')/stamp
    for name in ['tables','figures','intermediate','logs']: (out/name).mkdir(parents=True,exist_ok=True)
    manifest={'run_status':'INCOMPLETE','run_kind':'VALIDATION_FIXTURE' if fixture else 'PRODUCTION','started_at':now(),'config_sha256':sha256(config_path),'seed':c['candidate_generation']['random_seed'],'command_line':sys.argv,'software_versions':{'python':platform.python_version(),'ViennaRNA':RNA.__version__,'bowtie':'1.3.1','packages':{k:importlib.metadata.version(k) for k in ['numpy','pandas','biopython','edlib','pyfaidx','matplotlib','pyyaml']}},'code_config_hashes':tree_hash(ROOT),'stage_counts':{},'reference_checksums':{},'binary_checksums':binary_hashes(ROOT)}
    git=subprocess.run(['git','rev-parse','HEAD'],cwd=ROOT,capture_output=True,text=True);manifest['git_commit']=git.stdout.strip() if git.returncode==0 else None
    dump(out/'run_manifest.json',manifest)
    try:
        contexts=preflight(c,fixture);counts=manifest['stage_counts'];refs={k:resolve(c['references'][k]) for k in ['mature','premrna','system']}
        manifest['reference_checksums']={k:sha256(v) for k,v in refs.items()};raw=[];qualified=[];allhits=[];seen=set()
        # 20nt primary; 22nt fallback only if insufficient passing cores.
        for length in c['aso_design']['core_lengths_to_test']:
            rng=random.Random(c['candidate_generation']['random_seed']+length);total=0;batch=0
            while total<c['candidate_generation']['max_candidates_per_length']:
                batch+=1;n=min(c['candidate_generation']['batch_size'],c['candidate_generation']['max_candidates_per_length']-total)
                generated=list(generate(length,n,c['candidate_generation']['random_seed']+length,start=total,rng=rng,batch=batch));total+=n
                eligible=[]
                for row in generated:
                    row.update(qc(row['core']));row['aso_sequence_5to3']=rc(row['core']);row['target_core_rna_5to3']=row['core'].replace('T','U');row['duplicate']=row['core'] in seen;seen.add(row['core'])
                    # Duplicates retain QC status; only unique sequences enter expensive search.
                    if row['sequence_qc_pass'] and not row['duplicate']:eligible.append(row)
                raw.extend(dict(x) for x in generated);tsv(out/'tables/core_sequence_qc.tsv',raw)
                counts['generated_cores']=len(raw);counts['sequence_pass_unique_cores']=sum(x['sequence_qc_pass'] and not x['duplicate'] for x in raw)
                for kind,ref in refs.items():
                    qfa=out/f'intermediate/L{length}_B{batch}_{kind}.fa';write_fasta(qfa,[(x['candidate_id'],x['core']) for x in eligible])
                    if not eligible:break
                    matches=search(qfa,ref.with_suffix(''),out/f'intermediate/L{length}_B{batch}_{kind}.bowtie.tsv',resolve(c['software']['bowtie']),out/'logs/bowtie.log')
                    kept=[];decisions=[]
                    for row in eligible:
                        ct=matches.get(row['candidate_id'],[0]*4);row[kind+'_sub_ED3']=ct[3]
                        fail=sum(ct[:3])>0;decisions.append({'candidate_id':row['candidate_id'],'reference_type':kind,'sub_ED0':ct[0],'sub_ED1':ct[1],'sub_ED2':ct[2],'sub_ED3':ct[3],'hardfail':fail})
                        if not fail:kept.append(row)
                    tsv(out/f'tables/passA_L{length}_B{batch}_{kind}.tsv',decisions);eligible=kept
                    counts[f'L{length}_B{batch}_{kind}_passA_cores']=len(eligible)
                eligible.sort(key=lambda x:(sum(x.get(k+'_sub_ED3',0) for k in refs),-quality(x['core']),x['candidate_id']))
                # Validate ranked chunks independently; replenish after gapped rejections.
                for offset in range(0,len(eligible),c['shortlist']['target']):
                    chunk=eligible[offset:offset+c['shortlist']['target']];hh=[]
                    for kind,ref in refs.items():
                        h=validate({x['candidate_id']:x['core'] for x in chunk},ref,resolve(c['software']['exhaustive_scanner']),out/f'intermediate/gapped_L{length}_B{batch}_C{offset}_{kind}',4)
                        for x in h:
                            x['reference_type']=kind;x['full_core_length']=length;x['gene_id']=x['reference_sequence_id'].split('|')[1] if kind=='mature' and '|' in x['reference_sequence_id'] else (x['reference_sequence_id'] if kind=='premrna' else 'NA');x['gene_name']='NA';x['feature_type']='mature_transcript' if kind=='mature' else ('gene_span_exon_intron_unresolved' if kind=='premrna' else 'engineered_transcript')
                        hh.extend(h)
                    allhits.extend(hh)
                    for row in chunk:
                        row.update(off_features(row['candidate_id'],hh))
                        if row['standard_mode_pass']:qualified.append(row)
                    tsv(out/'tables/gapped_core_decisions.tsv',[{k:v for k,v in x.items() if k!='core'} for x in eligible if 'standard_mode_pass' in x])
                    if len(qualified)>=c['shortlist']['target']:break
                counts['gapped_qualified_cores']=len(qualified);dump(out/'run_manifest.json',manifest)
                if len(qualified)>=c['shortlist']['target']:break
            if len(qualified)>=c['shortlist']['minimum']:break
        if len(qualified)<c['shortlist']['minimum']:raise ValueError('insufficient cores after maximum generation; hard filters unchanged')
        tsv(out/'tables/offtarget_hits.tsv',allhits)
        qualified=sorted(qualified,key=lambda x:(-x['O_raw'],-quality(x['core']),x['candidate_id']))[:c['shortlist']['target']]
        for row,o in zip(qualified,percentile([x['O_raw'] for x in qualified])):row['orthogonality_score']=o
        tsv(out/'tables/qualified_cores.tsv',qualified);counts['shortlisted_cores']=len(qualified)
        designs=[];flankqc=[];long=[]
        for core in qualified:
            for d in flanks(core['candidate_id'],core['core'],c['candidate_generation']['random_seed'],c['flanks']['flank_pairs_per_core'],c['flanks']['left_length'],c['flanks']['right_length']):
                q,m=check(d,contexts);pas=any(x['pas_hardfail'] for x in m.values());flankqc.append(dict(d,**{('tag_gc' if k=='core_gc' else k):v for k,v in q.items()},pas_hardfail=pas,motif_details=json.dumps(m),eligible=q['sequence_qc_pass'] and not pas))
                if not q['sequence_qc_pass'] or pas:continue
                base={**core,**d,**warnings(core['core']),**score(core['core'])};base.update(eligible=True,pas_hardfail=False,sequence_quality_score=max(0,quality(core['core'])-.05*sum(x['ARE_count'] for x in m.values())),manual_review_status='PENDING',notes='Chemistry unspecified; synthesis and biological interpretation require review.')
                designs.append(base)
                for context,(up,down) in contexts.items():
                    for setting in c['accessibility']['parameter_grid']:
                        long.append(evaluate(d,context,up,down,setting,out/f'intermediate/folding/{d["candidate_id"]}/{context}_W{setting["W"]}_L{setting["L"]}'))
            tsv(out/'tables/flank_sequence_qc.tsv',flankqc);tsv(out/'tables/accessibility_long.tsv',long)
        counts['generated_flank_designs']=len(flankqc);counts['motif_sequence_pass_designs']=len(designs)
        if not designs:raise ValueError('no flank designs survive')
        asc,ld=accessibility_scores(pd.DataFrame(long));ld.to_csv(out/'tables/accessibility_long.tsv',sep='\t',index=False)
        df=pd.DataFrame(designs).merge(asc,on='candidate_id');df=rank(df)
        # Only one flank variant per core enters final diversity selection.
        df.to_csv(out/'tables/all_ranked_flank_designs.tsv',sep='\t',index=False)
        best=df.drop_duplicates('core_id').copy();best=rank(best)
        final=select(best,**{'n_primary':c['lead_selection']['n_primary'],'n_backup':c['lead_selection']['n_backup'],'min_distance':c['lead_selection']['min_pairwise_core_hamming_distance']})
        final['target_core_rna_5to3']=final.core.str.replace('T','U');final['aso_sequence_5to3']=final.core.map(rc);final['tag_sequence_5to3']=final.tag;final['tag_gc']=final.tag.map(lambda s:(s.count('G')+s.count('C'))/len(s))
        # Numerical shortlist is not an approved wet-lab ordering list.
        final.to_csv(out/'tables/final_candidates.tsv',sep='\t',index=False)
        counts['primary_proposals']=sum(final.lead_group=='primary');counts['backup_proposals']=sum(final.lead_group=='backup')
        from qc_plots import plots
        plots(out/'figures',counts,pd.DataFrame(raw),final,ld,fixture)
        manifest.update(run_status='VALIDATION_SUCCESS' if fixture else 'INCOMPLETE',reason='fixture only' if fixture else 'Computational stages finished; top20 manual review and chemistry feasibility review pending',finished_at=now())
    except Exception as e:
        manifest.update(run_status='FAILED' if fixture else 'INCOMPLETE',error=repr(e),finished_at=now());(out/'logs/error.log').write_text(traceback.format_exc());raise
    finally:dump(out/'run_manifest.json',manifest)
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--config',default=str(ROOT/'config/config_v0.1.yaml'));p.add_argument('--fixture',action='store_true');a=p.parse_args();print(run(a.config,a.fixture))
