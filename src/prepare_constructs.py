"""Extract supplied constructs without relabeling editor constructs as reporters."""
from pathlib import Path
from Bio import SeqIO
from common import write_fasta,sha256,dump,tsv
ROOT=Path(__file__).resolve().parents[1]

def prepare():
    definitions=[('editor_gfa',ROOT.parent/'GFA+MRE/终版质粒（替换CMV为gfaABC1D+4×6T盒）.dna',820,4062,3346,980,1113,5177,6134,6544,7405),('editor_cmv',ROOT.parent/'Reporter/S3/9# genewiz-PUF12 R123 R567 R567 R678 in 10-R137C.dna',729,3423,3255,889,1022,4538,5495,5905,6766)]
    out=ROOT/'data/input'; records=[]; manifests=[]; features=[]
    for name,path,start,end,insert,istart,iend,neo_start,neo_end,amp_start,amp_end in definitions:
        r=SeqIO.read(path,'snapgene');s=str(r.seq).upper()
        assert s[insert-3:insert] in ['TAA','TAG','TGA']
        pre=s[start:end]; mature=s[start:istart]+s[iend:end]; mpos=insert-start-(iend-istart)
        write_fasta(out/(name+'_transcript.fa'),[(name,mature[:mpos]+'TAG_INSERT'+mature[mpos:])])
        records.extend([(name+'_primary_premrna',pre),(name+'_primary_mature',mature),(name+'_NeoR_region',s[neo_start:neo_end]),(name+'_AmpR_CDS',s[amp_start:amp_end])])
        manifests.append({'context':name,'biological_role':'editor','source_path':str(path),'source_sha256':sha256(path),'plasmid_length':len(s),'primary_span_0based_halfopen':[start,end],'removed_intron_0based_halfopen':[istart,iend],'tag_insert_boundary_0based':insert,'insert_after_base_1based':insert,'stop_codon':s[insert-3:insert],'upstream_120':s[insert-120:insert],'downstream_120':s[insert:insert+120],'rationale':'Immediately after annotated editor STOP; before existing downstream MRE/polyA region. No WPRE annotation in supplied construct.','limitations':'Transcript boundaries inferred from promoter end and polyA feature extent; exact TSS and cleavage site not experimentally mapped. AmpR only CDS annotated; bacterial UTR unknown. No reporter present.'})
        for f in r.features: features.append({'construct':name,'type':f.type,'location':str(f.location),'label':';'.join(f.qualifiers.get('label',[]))})
        SeqIO.write(r,out/(name+'.gb'),'genbank')
    write_fasta(out/'synthetic_system_transcripts.fa',records)
    dump(out/'construct_manifest.json',{'constructs':manifests,'reporter_present':False,'status':'INCOMPLETE','supplied_constructs_extracted':True,'inventory_scope':'the two user-supplied constructs; reporter missing','unresolved':['true reporter construct missing']})
    tsv(out/'construct_features.tsv',features)
if __name__=='__main__':prepare()
