def score(core,gap_length=None):
    """Explicit uncalibrated RNA-orientation motif heuristic, never a hard filter.
    Unknown chemistry: CA|AG anywhere internal; no claim of gap localization.
    Known centered ASO gap maps to the symmetric target interval.
    """
    if gap_length is not None:
        if gap_length>len(core) or gap_length<1: raise ValueError('invalid gap length')
        start=(len(core)-gap_length)//2; end=start+gap_length
    else: start,end=0,len(core)
    sites=[i+2 for i in range(len(core)-3) if core[i:i+4]=='CAAG' and start<i+2<end]
    value=max((.75+.25*core[max(0,p-6):p-2].count('G')/max(1,len(core[max(0,p-6):p-2])) for p in sites),default=0.)
    return {'rnaseh_score':value,'rnaseh_score_method':'heuristic_v0.1','cleavage_sites_0based':sites,'gap_localization':'unknown' if gap_length is None else 'centered_assumption'}
