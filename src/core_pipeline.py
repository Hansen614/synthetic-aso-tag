"""User-authorized construct-agnostic production profile, 2026-09-08.
Human hard filters unchanged. Context/system metrics are explicitly deferred.
"""
import sys,json,random,math,platform,subprocess,traceback,importlib.metadata,csv
from pathlib import Path
import pandas as pd,yaml,numpy as np
from common import dump,tsv,now,sha256,tree_hash,binary_hashes,fasta,write_fasta,rc,runtime_versions
from generate_candidates import generate
from sequence_qc import qc,quality,warnings
from search_offtargets import search
from validate_gapped_hits import validate
from design_flanks import flanks
from motif_qc import scan
from rnaseh_score import score
from rank_candidates import percentile
from select_diverse_leads import distance
ROOT=Path(__file__).resolve().parents[1]
PROFILE='construct_agnostic'

def preflight(c,fixture=False):
    from pipeline import frozen_config
    frozen_config(c)
    if c.get('run_profile')!=PROFILE:raise ValueError('profile mismatch')
    if c['profile_policy']['human_screen_weights']!=[.7,.2,.1]:raise ValueError('unsupported profile weight change; review required')
    if c['candidate_generation']['initial_candidates_per_length']!=c['candidate_generation']['batch_size']:raise ValueError('initial and subsequent batch size must match in current implementation')
    for kind in ['mature','premrna']:
        p=ROOT/c['references'][kind]
        if fixture:
            if not p.is_relative_to(ROOT/'tests/fixtures'):raise ValueError('real reference prohibited in fixture profile')
            rec=list(fasta(p))
            if sum(len(s) for _,s in rec)>10000 or any(not rid.startswith('FIXTURE_') for rid,_ in rec):raise ValueError('invalid fixture reference')
        im=json.loads(Path(str(p.with_suffix(''))+'.manifest.json').read_text())
        if im['reference_sha256']!=sha256(p) or len(im['files'])!=6:raise ValueError('reference/index mismatch')
        if any(sha256(path)!=h for path,h in im['files'].items()):raise ValueError('index checksum mismatch')
    if fixture:
        if c['project']['name']!='validation_fixture' or c['candidate_generation']['max_candidates_per_length']>1000:raise ValueError('invalid fixture configuration')
    else:
        a=json.loads((ROOT/'outputs/acceptance/acceptance_construct_agnostic.json').read_text())
        if not a['all_passed'] or a['run_profile']!=PROFILE:raise ValueError('current profile acceptance failed')
        if a['code_config_hashes']!=tree_hash(ROOT) or a['binary_checksums']!=binary_hashes(ROOT):raise ValueError('source/binary changed after acceptance')
        if a.get('runtime_versions')!=runtime_versions():raise ValueError('runtime changed after acceptance')
        if a['config_sha256']!=sha256(ROOT/'config/config_v0.1.yaml'):raise ValueError('config changed after acceptance')
        if a['reference_checksums']!={k:sha256(ROOT/c['references'][k]) for k in ['mature','premrna']}:raise ValueError('references changed after acceptance')

def features(cid,hits,length):
    hh=[x for x in hits if x['candidate_id']==cid];d={}
    for kind in ['mature','premrna']:
        h=[x for x in hh if x['reference_type']==kind];minimum=min([x['edit_distance'] for x in h],default=5)
        d[kind+'_min_edit_distance']=str(minimum) if minimum<5 else '>4';d[kind+'_min_ed_capped5']=minimum
        for e in [3,4]:d[f'n_{kind}_ED{e}']=sum(x['edit_distance']==e for x in h)
    d['standard_mode_pass']=not any(x['hardfail'] for x in hh)
    d['strict_mode_pass']=d['standard_mode_pass'] and not any(x['edit_distance']<=3 and x['core_coverage']==length for x in hh)
    d['n_human_ED3']=d['n_mature_ED3']+d['n_premrna_ED3'];d['n_human_ED4']=d['n_mature_ED4']+d['n_premrna_ED4']
    d['O_raw']=min(d['mature_min_ed_capped5'],d['premrna_min_ed_capped5'])-2*math.log1p(d['n_human_ED3'])-.5*math.log1p(d['n_human_ED4'])
    return d

def rank_profile(df):
    df=df.copy();cols=['orthogonality_score','sequence_quality_score','rnaseh_score']
    if not np.isfinite(df[cols].to_numpy(dtype=float)).all():raise ValueError('nonfinite evaluated profile feature')
    for label,w in [('default',[.7,.2,.1]),('specificity_heavy',[.85,.1,.05]),('sequence_heavy',[.6,.3,.1])]:
        df['human_screen_score_'+label]=df[cols].mul(w).sum(axis=1)
        df['rank_'+label]=df['human_screen_score_'+label].rank(ascending=False,method='min')
    df['human_screen_score']=df.human_screen_score_default;df['rank_stability']=df[['rank_default','rank_specificity_heavy','rank_sequence_heavy']].max(axis=1)-df[['rank_default','rank_specificity_heavy','rank_sequence_heavy']].min(axis=1)
    df=df.sort_values(['human_screen_score','candidate_id'],ascending=[False,True]);df['lead_group']='not_selected';selected=[]
    for idx,row in df.iterrows():
        if all(distance(row.core,s)>=5 for s in selected):df.loc[idx,'lead_group']='primary_sequence_proposal' if len(selected)<3 else 'backup_sequence_proposal';selected.append(row.core)
        if len(selected)==6:break
    if len(selected)<6:raise ValueError('fewer than six diverse sequence proposals')
    return df

def run(config,fixture=False):
    config=Path(config)
    if not fixture and config.resolve()!=ROOT/'config/config_v0.1.yaml':raise ValueError('production requires accepted config file')
    c=yaml.safe_load(config.read_text());out=ROOT/'outputs'/('fixture_core' if fixture else 'human_screen')/now().replace(':','').replace('+','_')
    for x in ['tables','figures','intermediate','logs']:(out/x).mkdir(parents=True,exist_ok=True)
    m={'run_status':'INCOMPLETE','run_profile':PROFILE,'run_kind':'VALIDATION_FIXTURE' if fixture else 'PRODUCTION','started_at':now(),'random_seed':c['candidate_generation']['random_seed'],'seed':c['candidate_generation']['random_seed'],'config_sha256':sha256(config),'code_config_hashes':tree_hash(ROOT),'binary_checksums':binary_hashes(ROOT),'command_line':sys.argv,'software_versions':{'python':platform.python_version(),'bowtie':'1.3.1',**{k:importlib.metadata.version(k) for k in ['ViennaRNA','edlib','biopython','numpy','pandas','pyfaidx']}},'stage_counts':{},'reference_checksums':{},'deferred_modules':c['profile_policy']['deferred_modules'],'full_spec_status':'CONTEXT_OPTIMIZATION_DEFERRED'}
    g=subprocess.run(['git','rev-parse','HEAD'],cwd=ROOT,capture_output=True,text=True);m['git_commit']=g.stdout.strip() if g.returncode==0 else None
    def checkpoint(stage):m['current_stage']=stage;dump(out/'run_manifest.json',m);print(stage,flush=True)
    checkpoint('PREFLIGHT')
    try:
        preflight(c,fixture);refs={k:ROOT/c['references'][k] for k in ['mature','premrna']};m['reference_checksums']={k:sha256(v) for k,v in refs.items()};counts=m['stage_counts'];raw=[];passed=[];allhits=[];decisions=[];seen=set()
        for length in c['aso_design']['core_lengths_to_test']:
            rng=random.Random(c['candidate_generation']['random_seed']+length);total=0;batch=0
            while total<c['candidate_generation']['max_candidates_per_length']:
                batch+=1;n=min(c['candidate_generation']['batch_size'],c['candidate_generation']['max_candidates_per_length']-total)
                checkpoint(f'GENERATE_L{length}_B{batch}')
                gen=list(generate(length,n,c['candidate_generation']['random_seed']+length,start=total,rng=rng,batch=batch));total+=n;eligible=[]
                for x in gen:
                    x.update(qc(x['core']));x['aso_sequence_5to3']=rc(x['core']);x['target_core_rna_5to3']=x['core'].replace('T','U');x['duplicate']=x['core'] in seen;seen.add(x['core'])
                    if x['sequence_qc_pass'] and not x['duplicate']:eligible.append(x)
                raw.extend(dict(x) for x in gen);tsv(out/'tables/core_sequence_qc.tsv',raw);counts[f'L{length}_B{batch}_generated']=n;counts[f'L{length}_B{batch}_sequence_pass']=len(eligible);counts['generated_cores']=len(raw)
                for kind,ref in refs.items():
                    checkpoint(f'PASS_A_{kind}_L{length}_B{batch}');qfa=out/f'intermediate/L{length}_B{batch}_{kind}.fa';write_fasta(qfa,[(x['candidate_id'],x['core']) for x in eligible])
                    if not eligible:break
                    mm=search(qfa,ref.with_suffix(''),out/f'intermediate/L{length}_B{batch}_{kind}.bowtie.tsv',ROOT/c['software']['bowtie'],out/'logs/bowtie.log',threads=8);kept=[];dr=[]
                    for x in eligible:
                        ct=mm.get(x['candidate_id'],[0]*4);x[kind+'_sub_ED3']=ct[3];bad=sum(ct[:3])>0
                        dr.append({'candidate_id':x['candidate_id'],'reference_type':kind,**{f'sub_ED{j}':ct[j] for j in range(4)},'hardfail':bad,'reason':'human_substitution_ED_le2' if bad else ''})
                        if not bad:kept.append(x)
                    tsv(out/f'tables/passA_L{length}_B{batch}_{kind}.tsv',dr);eligible=kept;counts[f'L{length}_B{batch}_{kind}_passA']=len(eligible)
                eligible.sort(key=lambda x:(sum(x.get(k+'_sub_ED3',0) for k in refs),-quality(x['core']),x['candidate_id']))
                cap=c['profile_policy']['pilot_shortlist_20nt'] if length==20 else c['profile_policy']['max_gapped_cores_per_batch_22nt'];pool=eligible[:cap]
                for offset in range(0,len(pool),c['shortlist']['target']):
                    chunk=pool[offset:offset+c['shortlist']['target']];active={x['candidate_id']:x['core'] for x in chunk};rejected=set()
                    from gapped_store import build_store,iter_hits,summaries,HIT_FIELDS
                    for kind,ref in refs.items():
                        if not active:break
                        checkpoint(f'GAPPED_ED2_{kind}_L{length}_B{batch}_C{offset}')
                        db=build_store(active,ref,ROOT/c['software']['exhaustive_scanner'],out/f'intermediate/gapped_ED2_L{length}_B{batch}_C{offset}_{kind}',2)
                        sm=summaries(db,active);bad={cid for cid,v in sm.items() if v['minimum']<=2};rejected|=bad
                        # Keep all hard-filter evidence on disk; no ED3/4 burden needed for rejected cores.
                        with (out/f'tables/hard_hits_L{length}_B{batch}_C{offset}_{kind}.tsv').open('w') as f:
                            writer=csv.DictWriter(f,fieldnames=HIT_FIELDS,delimiter='\t');writer.writeheader()
                            for hit in iter_hits(db,active,kind):writer.writerow(hit)
                        active={cid:q for cid,q in active.items() if cid not in bad}
                    summaries_by_kind={}
                    for kind,ref in refs.items():
                        if not active:break
                        checkpoint(f'GAPPED_ED4_{kind}_L{length}_B{batch}_C{offset}')
                        db=build_store(active,ref,ROOT/c['software']['exhaustive_scanner'],out/f'intermediate/gapped_ED4_L{length}_B{batch}_C{offset}_{kind}',4)
                        sm=summaries(db,active);summaries_by_kind[kind]=sm
                        if any(v['minimum']<=2 for v in sm.values()):raise ValueError('ED2/ED4 exhaustive scan inconsistency')
                        hp=out/'tables/offtarget_hits.tsv';has_header=hp.exists() and hp.stat().st_size>0
                        with hp.open('a') as f:
                            writer=csv.DictWriter(f,fieldnames=HIT_FIELDS,delimiter='\t')
                            if not has_header:writer.writeheader()
                            for hit in iter_hits(db,active,kind):writer.writerow(hit)
                    for x in chunk:
                        cid=x['candidate_id']
                        if cid in active:
                            ff={'standard_mode_pass':True,'strict_mode_pass':not any(summaries_by_kind[k][cid]['strict_fail'] for k in refs)}
                            for kind in refs:
                                v=summaries_by_kind[kind][cid];minimum=v['minimum'];ff[kind+'_min_edit_distance']=str(minimum) if minimum<5 else '>4';ff[kind+'_min_ed_capped5']=minimum;ff[f'n_{kind}_ED3']=v['n3'];ff[f'n_{kind}_ED4']=v['n4']
                            ff['n_human_ED3']=ff['n_mature_ED3']+ff['n_premrna_ED3'];ff['n_human_ED4']=ff['n_mature_ED4']+ff['n_premrna_ED4'];ff['O_raw']=min(ff['mature_min_ed_capped5'],ff['premrna_min_ed_capped5'])-2*math.log1p(ff['n_human_ED3'])-.5*math.log1p(ff['n_human_ED4'])
                            x.update(ff);passed.append(x)
                        else:x.update(standard_mode_pass=False,strict_mode_pass=False)
                        decisions.append({'candidate_id':cid,'core_length':length,'standard_mode_pass':cid in active,'rejection_reason':'' if cid in active else 'human_gapped_nearfull_ED_le2'})
                    counts['gapped_cores_evaluated']=len(decisions);counts['human_hard_pass_cores']=len(passed);tsv(out/'tables/gapped_core_decisions.tsv',decisions);checkpoint('GAPPED_CHUNK_COMPLETE')
                    if len(passed)>=c['shortlist']['minimum']:break
                if len(passed)>=c['shortlist']['minimum']:break
                if length==20:
                    m.setdefault('length_escalations',[]).append({'from':20,'to':22,'reason':'fewer than minimum survivors among prespecified 20nt pilot shortlist','evaluated_20nt':sum(x['core_length']==20 for x in decisions),'passing_20nt':sum(x['core_length']==20 for x in passed)});break
            if len(passed)>=c['shortlist']['minimum']:break
        if len(passed)<c['shortlist']['minimum']:raise ValueError('insufficient human-qualified cores under frozen batch/length policy; no filter relaxation')
        passed=sorted(passed,key=lambda x:(-x['O_raw'],-quality(x['core']),x['candidate_id']))[:c['shortlist']['target']]
        for x,o in zip(passed,percentile([x['O_raw'] for x in passed])):x['orthogonality_score']=float(o)
        checkpoint('CONSTRUCT_AGNOSTIC_FLANKS');flankrows=[];best=[]
        for core in passed:
            candidates=[]
            for d in flanks(core['candidate_id'],core['core'],c['candidate_generation']['random_seed'],c['flanks']['flank_pairs_per_core'],c['flanks']['left_length'],c['flanks']['right_length']):
                q=qc(d['tag']);mot=scan('',d['tag'],'');passed_tag=q['sequence_qc_pass'] and not mot['pas_hardfail'];Q=max(0,.5*quality(core['core'])+.5*quality(d['tag'])-.05*mot['ARE_count'])
                flankrows.append({**d,**{('tag_gc' if k=='core_gc' else k):v for k,v in q.items()},'core_gc':core['core_gc'],'pas_hardfail':mot['pas_hardfail'],'ARE_count':mot['ARE_count'],'pass_current_profile':passed_tag,'sequence_quality_score':Q,'motif_scan_scope':'tag only; external junctions deferred'})
                if passed_tag:candidates.append({**core,**d,**warnings(core['core']),**score(core['core']),'sequence_quality_score':Q,'pas_hardfail':False,'ARE_count':mot['ARE_count'],'tag_gc':(d['tag'].count('G')+d['tag'].count('C'))/len(d['tag'])})
            if candidates:best.append(sorted(candidates,key=lambda x:(-x['sequence_quality_score'],x['candidate_id']))[0])
        tsv(out/'tables/flank_sequence_qc.tsv',flankrows);counts['flank_pairs_generated']=len(flankrows);counts['flank_pairs_pass']=sum(x['pass_current_profile'] for x in flankrows);counts['cores_with_passing_tag']=len(best)
        if len(best)<6:raise ValueError('fewer than six tag designs after unchanged sequence/PAS hard filters')
        final=rank_profile(pd.DataFrame(best));final['target_core_rna_5to3']=final.core.str.replace('T','U');final['aso_sequence_5to3']=final.core.map(rc);final['tag_sequence_5to3']=final.tag;final['human_sequence_eligible']=True
        for field in ['final_score','accessibility_score','context_robustness','reporter_Punpaired_median','editor_Punpaired_median','system_min_edit_distance']:final[field]=np.nan
        final['context_optimization_status']='DEFERRED';final['system_offtarget_status']='DEFERRED';final['external_junction_PAS_status']='DEFERRED';final['manual_review_status']='PENDING_SEQUENCE_ONLY_REVIEW';final['synthesis_ready']=False
        final.to_csv(out/'tables/human_screened_candidates.tsv',sep='\t',index=False)
        counts['primary_sequence_proposals']=sum(final.lead_group=='primary_sequence_proposal');counts['backup_sequence_proposals']=sum(final.lead_group=='backup_sequence_proposal')
        from core_qc_plots import plots
        plots(out/'figures',counts,pd.DataFrame(raw),final,fixture)
        m.update(run_status='VALIDATION_SUCCESS' if fixture else 'COMPUTATION_COMPLETE_REVIEW_PENDING',finished_at=now(),output_directory=str(out),candidates_sha256=sha256(out/'tables/human_screened_candidates.tsv'))
        checkpoint('DONE')
    except Exception as e:m.update(run_status='FAILED',error=repr(e),finished_at=now());(out/'logs/error.log').write_text(traceback.format_exc());raise
    finally:dump(out/'run_manifest.json',m)
    return out
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--config',default=str(ROOT/'config/config_v0.1.yaml'));p.add_argument('--fixture',action='store_true');a=p.parse_args();print(run(a.config,a.fixture))
