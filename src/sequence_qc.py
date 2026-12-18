import re
from common import rc

def gc(s): return (s.count('G')+s.count('C'))/len(s)
def homopolymer(s): return max((len(m.group()) for m in re.finditer(r'(.)\1*',s)),default=0)
def self_complementarity(s):
    # Longest complementary substring; a warning, not an inferred structure.
    r=rc(s)
    return max((k for k in range(1,len(s)+1) if any(s[i:i+k] in r for i in range(len(s)-k+1))),default=0)
def qc(s):
    s=s.upper().replace('U','T'); reasons=[]
    if not s or set(s)-set('ACGT'): reasons.append('invalid_alphabet')
    if homopolymer(s)>=4: reasons.append('homopolymer_ge4')
    if not s or not .30<=gc(s)<=.70: reasons.append('GC_outside_30_70')
    for width,reps in [(2,4),(3,3)]:
        if any(s[i:i+width]*reps==s[i:i+width*reps] for i in range(len(s)-width*reps+1)): reasons.append(f'tandem_{width}mer_ge{reps}')
    return {'sequence_qc_pass':not reasons,'reject_reasons':';'.join(reasons),'core_gc':gc(s) if s else 0,'homopolymer_max':homopolymer(s)}
def quality(s): return max(0,1-max(0,abs(gc(s)-.5)-.1)/.2)
def warnings(s):
    a=rc(s)
    return {'target_G_run':max((len(x) for x in re.findall('G+',s)),default=0),'aso_G_run':max((len(x) for x in re.findall('G+',a)),default=0),'target_self_complementarity':self_complementarity(s),'aso_self_complementarity':self_complementarity(a),'aso_CpG_count':a.count('CG')}
