PAS=('AATAAA','ATTAAA')
def scan(up,tag,down):
    s=up[-20:]+tag+down[:20]
    hits=[{'motif':m,'start_0based':i} for m in PAS for i in range(len(s)-len(m)+1) if s[i:i+len(m)]==m]
    return {'pas_hardfail':bool(hits),'pas_hits':hits,'ARE_count':s.count('ATTTA'),'junction_sequence':s}
