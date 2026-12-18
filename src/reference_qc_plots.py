from pathlib import Path
import os
ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'environment/matplotlib-cache'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np

def make():
    out=ROOT/'outputs/reference_preparation/figures';out.mkdir(exist_ok=True,parents=True)
    r=pd.read_csv(ROOT/'data/ref/reference_manifest.tsv',sep='\t');labels=['Mature transcripts','Gene spans (pre-mRNA)']
    fig,axes=plt.subplots(1,2,figsize=(10,4))
    axes[0].bar(labels,r.sequence_count,color=['#227d91','#e7a54c']);axes[0].set_ylabel('Sequences')
    axes[1].bar(labels,r.total_nt/1e9,color=['#227d91','#e7a54c']);axes[1].set_ylabel('Reference size (billion nt)')
    fig.suptitle('GENCODE 50 ALL / GRCh38.p14 — observed reference QC');fig.tight_layout()
    for ext in ['png','svg']:fig.savefig(out/('reference_inventory.'+ext),dpi=180,bbox_inches='tight')
    plt.close(fig)
    genes=pd.read_csv(ROOT/'data/ref/gencode_premrna_gene_spans.genes.tsv',sep='\t');fig,ax=plt.subplots(figsize=(8,4))
    for strand,color in [('+','#227d91'),('-','#e7a54c')]:ax.hist(np.log10(genes[genes.strand==strand].length),bins=50,alpha=.55,label='Genomic '+strand+' strand',color=color)
    ax.set_xlabel('log10 gene-span length (nt)');ax.set_ylabel('Genes');ax.legend();fig.suptitle('Strand-oriented gene spans; all extracted lengths checked');fig.tight_layout()
    for ext in ['png','svg']:fig.savefig(out/('gene_span_lengths.'+ext),dpi=180,bbox_inches='tight')
    plt.close(fig);genes.groupby('strand').length.agg(['count','sum','min','median','max']).to_csv(out.parent/'gene_span_summary.tsv',sep='\t')
if __name__=='__main__':make()
