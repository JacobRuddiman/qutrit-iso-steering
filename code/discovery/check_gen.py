# FLOAT, no time step. Verifies the stationarity identity  E_gamma[f - L f] = sigma(f)  for the tilted pair-normal chain
# (gamma = standard complex Gaussian on C^3, sigma = births on the pair planes with density c0 + c2 R + a(X_j+X_k)),
# for test functions f = q^2, exp(-q), q exp(-q/2), q = <z|H|z> with random Hermitian PSD H, and f = Re(<v,z><z,v'>) |<v'',z>|^2.
# L f = sum_u pi_u [ D_{-(kappa/2) P_u z} f + (v_u/2) D^2_{tau_u} f ],  tau_u = i u w_u/|w_u|.
import numpy as np, sys, json
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from frames import all_frames, onb_split, haar
def unit(v): return v/np.linalg.norm(v)
def ccross(a,b): return np.conj(np.cross(a,b))
def cg(rng,shape): return (rng.normal(size=shape)+1j*rng.normal(size=shape))/np.sqrt(2)
def run(nm,phi,p,kappa,a,N,seed):
    rng=np.random.default_rng(seed); n=len(p); C=np.abs(phi.conj()@phi.T)**2
    pairs=[(j,k) for j in range(n) for k in range(j+1,n) if 1-C[j,k]>1e-12]
    pw=np.array([3*p[j]*p[k]*(1-C[j,k]) for j,k in pairs]); U=np.array([unit(ccross(phi[j],phi[k])) for j,k in pairs])
    J=np.array([j for j,k in pairs]); K=np.array([k for j,k in pairs])
    c2=(kappa-2*a)/3; c0=1-2*(kappa+a)/3
    A=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)); H=A@A.conj().T/3
    # test functions: value, first directional derivative D_t f, second D_t^2 f, given q, Dq=2Re(t^dag H z), D2q=2 t^dag H t
    tests={'q^2':(lambda q:q*q, lambda q:2*q, lambda q:2+0*q),
           'exp(-q)':(lambda q:np.exp(-q), lambda q:-np.exp(-q), lambda q:np.exp(-q)),
           'q exp(-q/2)':(lambda q:q*np.exp(-q/2), lambda q:(1-q/2)*np.exp(-q/2), lambda q:(-1+q/4)*np.exp(-q/2)),
           'q':(lambda q:q, lambda q:1+0*q, lambda q:0*q)}
    z=cg(rng,(N,3)); Hz=z@H.T; q=np.real(np.einsum('ij,ij->i',z.conj(),Hz))
    r=(np.abs(z)**2).sum(1); X=np.abs(z@phi.conj().T)**2; W=z@U.conj().T
    Lf={k:np.zeros(N) for k in tests}
    for iu,u in enumerate(U):
        w=W[:,iu]; v=c0+c2*r+a*(X[:,J[iu]]+X[:,K[iu]])
        d=-(kappa/2)*w[:,None]*u[None,:]                      # drift direction -(kappa/2) P_u z
        tau=(1j*w/np.abs(w))[:,None]*u[None,:]
        Dq_d=2*np.real(np.einsum('ij,ij->i',d.conj(),Hz)); Dq_t=2*np.real(np.einsum('ij,ij->i',tau.conj(),Hz))
        D2q_t=2*np.real(u.conj()@H@u)*np.ones(N)
        for k,(f,f1,f2) in tests.items():
            Lf[k]+=pw[iu]*(f1(q)*Dq_d+(v/2)*(f2(q)*Dq_t**2+f1(q)*D2q_t))
    # births
    Nb=N; idx=rng.choice(len(pairs),size=Nb,p=pw); j=J[idx]; k=K[idx]
    Ej=phi[J]; Ejp=np.array([unit(ccross(U[i],phi[J[i]])) for i in range(len(pairs))])
    y=cg(rng,Nb)[:,None]*Ej[idx]+cg(rng,Nb)[:,None]*Ejp[idx]          # plane standard Gaussian; weight by the tilt
    R=(np.abs(y)**2).sum(1); Xj=np.abs(np.einsum('ij,ij->i',phi[j].conj(),y))**2; Xk=np.abs(np.einsum('ij,ij->i',phi[k].conj(),y))**2
    wt=c0+c2*R+a*(Xj+Xk); qy=np.real(np.einsum('ij,ij->i',y.conj(),y@H.T))
    out={}
    for kk,(f,f1,f2) in tests.items():
        lhs=f(q)-Lf[kk]; rhs=wt*f(qy)
        se=np.sqrt(lhs.var()/N+rhs.var()/Nb)
        out[kk]=dict(lhs=float(lhs.mean()),rhs=float(rhs.mean()),z=float((lhs.mean()-rhs.mean())/se))
    out['birth_mass']=float(wt.mean())
    return out
if __name__=="__main__":
    F=all_frames(); F['ONBsplit10deg']=onb_split(10.0)
    kappa,a=float(sys.argv[1]),float(sys.argv[2]); N=int(sys.argv[3])
    for nm in ['Haar n=5','Pe+trine','tetra4','ONBsplit10deg','Haar n=7','SIC9']:
        phi,p=F[nm]
        for seed in (0,1):
            o=run(nm,phi,p,kappa,a,N,seed)
            print(nm,seed,'birth mass %.4f'%o['birth_mass'],' | '.join('%s: %.4f vs %.4f (z=%+.1f)'%(k,v['lhs'],v['rhs'],v['z']) for k,v in o.items() if k!='birth_mass'),flush=True)
            open('check_gen.jsonl','a').write(json.dumps(dict(frame=nm,seed=seed,kappa=kappa,a=a,N=N,**o))+'\n')
