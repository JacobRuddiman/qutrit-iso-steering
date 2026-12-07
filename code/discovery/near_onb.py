# FLOAT: coarse parent on generic near-ONB frames: A = expm(eps K)[:, :3], K random anti-Hermitian n x n
import numpy as np, sys, json, time
from scipy.linalg import expm
import coarse as c
def near_onb(n,eps,seed):
    rng=np.random.default_rng(seed); K=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); K=(K-K.conj().T)/2
    K/=np.linalg.norm(K,2)
    A=expm(eps*K)[:,:3]; r=A.conj(); nr=np.linalg.norm(r,axis=1)
    return r/nr[:,None], nr**2/3
if __name__=="__main__":
    des=sys.argv[1]; n=int(sys.argv[2]); starts=int(sys.argv[3])
    G=c.cells(*c.DES[des]())
    for eps in [0.05,0.1,0.2,0.4]:
        for seed in [0,1]:
            phi,p=near_onb(n,eps,seed); t0=time.time()
            tI=c.lp_t(G,phi,p)[0]
            # local search from identity plus random starts
            t,th=c.best_U(G,phi,p,starts=starts,seed=seed)
            rec=dict(des=des,n=n,eps=eps,seed=seed,p=[round(float(x),4) for x in p],t_identity=tI,t_best=t,sec=time.time()-t0)
            print(json.dumps(rec),flush=True)
            open('near_onb.jsonl','a').write(json.dumps(rec)+'\n')
