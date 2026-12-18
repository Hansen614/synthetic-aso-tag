import random

def generate(length,count,seed,start=0,rng=None,batch=1):
    r=rng or random.Random(seed)
    if rng is None:
        for _ in range(start*length): r.choice('ACGT')
    for i in range(start,start+count):
        s=''.join(r.choice('ACGT') for _ in range(length))
        yield {'candidate_id':f'CORE{length}_{i+1:07d}','core':s,'core_length':length,'batch':batch,'seed':seed}
