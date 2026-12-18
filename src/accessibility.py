"""ViennaRNA 2.7.2 local partition-function accessibility.
Native callback follows RNAplfold end-coordinate convention; alternative
pfl_fold_up wrapper also returns END coordinates in 2.7.2 despite its
start-coordinate docstring. Tests use the actual independent RNAplfold CLI.
"""
import RNA,math,json
from pathlib import Path
from common import tsv,dump

def matrix(sequence,W,L,u,temperature=37):
    if RNA.__version__!='2.7.2': raise RuntimeError('unexpected ViennaRNA version')
    if not 1<=u<=W or not 1<=L<=W: raise ValueError('invalid W/L/u')
    if set(sequence.upper())-set('ACGTU'): raise ValueError('ambiguous folding context')
    md=RNA.md();md.window_size=W;md.max_bp_span=L;md.temperature=temperature
    fc=RNA.fold_compound(sequence.replace('T','U'),md,RNA.OPTION_WINDOW); rows={}
    def collect(v,v_size,i,maxsize,kind,data):
        if kind & RNA.PROBS_WINDOW_UP:
            rows[i]=[None]+[float(v[j]) if j<=v_size and v[j] is not None else None for j in range(1,u+1)]
    if not fc.probs_window(u,RNA.PROBS_WINDOW_UP,collect): raise RuntimeError('local partition function failed')
    return rows

def extract(rows,core_start_0based,length):
    end=core_start_0based+length; p=rows[end][length]
    singles=[rows[i][1] for i in range(core_start_0based+1,end+1)]
    if p is None or any(x is None or not math.isfinite(x) or not 0<=x<=1.000001 for x in [p]+singles): raise ValueError('invalid probability or coordinates')
    return {'P_unpaired_core':p,'mean_base_unpaired':sum(singles)/length,'min_base_unpaired':min(singles),'accessibility_penalty':-math.log10(p+1e-12)}

def evaluate(design,context,up,down,setting,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    uctx,dctx=up[-120:],down[:120];sequence=uctx+design['tag']+dctx
    length=len(design['core']);start=len(uctx)+len(design['left_flank'])
    W,L=setting['W'],setting['L'];rows=matrix(sequence,W,L,length)
    meta={'candidate_id':design['candidate_id'],'context':context,'upstream_nt':len(uctx),'downstream_nt':len(dctx),'context_truncated':len(uctx)<120 or len(dctx)<120,'W':W,'L':L,'u':length,'temperature_C':37,'core_start_0based':start,'core_end_1based':start+length,'sequence':sequence,'backend':'ViennaRNA 2.7.2 fold_compound.probs_window'}
    dump(out/'context.json',meta)
    with (out/'context_lunp').open('w') as f:
        f.write('# RNAplfold-compatible end-coordinate matrix; produced via RNAlib 2.7.2\n')
        for i,vals in sorted(rows.items()): f.write(str(i)+'\t'+'\t'.join('NA' if v is None else format(v,'.12g') for v in vals[1:])+'\n')
    return {k:v for k,v in meta.items() if k not in ['sequence','backend']}|extract(rows,start,length)
