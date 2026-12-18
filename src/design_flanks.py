import random, hashlib
from sequence_qc import qc
from motif_qc import scan

def flanks(core_id,core,seed,n,left=7,right=7):
    # Independent deterministic per-core RNG; immune to batch/worker scheduling.
    r=random.Random(int.from_bytes(hashlib.sha256(f'{seed}:{core_id}:flanks'.encode()).digest(),'big'))
    for i in range(n):
        l=''.join(r.choice('ACGT') for _ in range(left)); rr=''.join(r.choice('ACGT') for _ in range(right))
        yield {'candidate_id':f'{core_id}_F{i+1:04d}','core_id':core_id,'core':core,'left_flank':l,'right_flank':rr,'tag':l+core+rr,'flank_event':i+1}

def check(design,contexts):
    q=qc(design['tag']); results={k:scan(up,design['tag'],down) for k,(up,down) in contexts.items()}
    return q,results
