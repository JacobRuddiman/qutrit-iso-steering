# FLOAT check of the tilted pair-normal chain (candidate general construction; derivation in RESULT.md).
#  pair {j,k} with prob pi_jk = 3 p_j p_k (1-c_jk); kicks along u_jk: tangential noise variance rate pi_jk * v_jk,
#  v_jk = c0 + c2|z|^2 + a (X_j + X_k), contraction -(kappa/2) pi_jk P_u z; killing rate 1.
#  births: plane span(phi_j,phi_k), density (c0 + c2 R + a (X_j+X_k)) x plane Gaussian; label j w.p. (1+alpha sgn(X_j-X_k))/2,
#  alpha = (1 - w1 c)/sqrt(1-c), w1 = 11a/(3+kappa+a).  c2 = (kappa-2a)/3, c0 = 1-2(kappa+a)/3.
#  Prediction: Z standard Gaussian, P(label a)=p_a, E[ZZ^dag | a] = (7/12) I + (5/4) P_a for every tight frame (kappa=1, a=0.4).
import numpy as np, sys, json, time, os
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from frames import all_frames, onb_split, haar
from scipy import stats
def unit(v): return v/np.linalg.norm(v)
def ccross(a,b): return np.conj(np.cross(a,b))
def cg(rng,N): return (rng.normal(size=N)+1j*rng.normal(size=N))/np.sqrt(2)
def sim(phi,p,kappa,a,N,dt,seed,alpha_mode='lin'):
    rng=np.random.default_rng(seed); n=len(p); C=np.abs(phi.conj()@phi.T)**2
    pairs=[(j,k) for j in range(n) for k in range(j+1,n) if 1-C[j,k]>1e-12]
    pw=np.array([3*p[j]*p[k]*(1-C[j,k]) for j,k in pairs]); assert abs(pw.sum()-1)<1e-9
    U=np.array([unit(ccross(phi[j],phi[k])) for j,k in pairs])
    c2=(kappa-2*a)/3; c0=1-2*(kappa+a)/3; assert c2>=-1e-12 and c0>=-1e-12
    w1=11*a/(3+kappa+a)
    cjk=np.array([C[j,k] for j,k in pairs])
    alpha=(1-w1*cjk)/np.sqrt(1-cjk) if alpha_mode=='lin' else np.ones(len(pairs))
    assert np.abs(alpha).max()<=1+1e-9, alpha
    J=np.array([j for j,k in pairs]); K=np.array([k for j,k in pairs])
    idx=rng.choice(len(pairs),size=N,p=pw); j=J[idx]; k=K[idx]
    # in-plane orthonormal bases adapted to phi_j and to phi_k
    Ej=phi[J]; Ejp=np.array([unit(ccross(U[i],phi[J[i]])) for i in range(len(pairs))])
    Ek=phi[K]; Ekp=np.array([unit(ccross(U[i],phi[K[i]])) for i in range(len(pairs))])
    comp=rng.random(N); y=np.zeros((N,3),complex)
    # mixture: c0 plain | 2 c2 R-tilted | a X_j-tilted | a X_k-tilted
    m0=comp<c0; m1=(comp>=c0)&(comp<c0+2*c2); m2=(comp>=c0+2*c2)&(comp<c0+2*c2+a); m3=comp>=c0+2*c2+a
    def plane_dir(M):
        g1=cg(rng,M.sum()); g2=cg(rng,M.sum()); v=g1[:,None]*Ej[idx[M]]+g2[:,None]*Ejp[idx[M]]; return v/np.linalg.norm(v,axis=1)[:,None]
    y[m0]=plane_dir(m0)*np.sqrt(rng.gamma(2,size=m0.sum()))[:,None]
    y[m1]=plane_dir(m1)*np.sqrt(rng.gamma(3,size=m1.sum()))[:,None]
    for M,E,Ep in ((m2,Ej,Ejp),(m3,Ek,Ekp)):
        s=M.sum(); ph1=np.exp(2j*np.pi*rng.random(s)); ph2=np.exp(2j*np.pi*rng.random(s))
        y[M]=(np.sqrt(rng.gamma(2,size=s))*ph1)[:,None]*E[idx[M]]+(np.sqrt(rng.exponential(size=s))*ph2)[:,None]*Ep[idx[M]]
    z=y
    Xj=np.abs(np.einsum('ij,ij->i',phi[j].conj(),z))**2; Xk=np.abs(np.einsum('ij,ij->i',phi[k].conj(),z))**2
    win=np.where(Xj>=Xk,j,k); lose=np.where(Xj>=Xk,k,j)
    lab=np.where(rng.random(N)<(1+alpha[idx])/2,win,lose)
    life=rng.exponential(size=N); nsteps=np.ceil(life/dt).astype(int); alive=np.arange(N); step=0
    PhiC=phi.conj().T
    while len(alive):
        zz=z[alive]; W=zz@U.conj().T; r=(np.abs(zz)**2).sum(1); X=np.abs(zz@PhiC)**2     # X: len x n
        d=np.minimum(dt,life[alive]-step*dt)
        v=c0+c2*r[:,None]+a*(X[:,J]+X[:,K])
        xi=rng.normal(size=W.shape)
        aW=np.abs(W); tiny=aW<1e-9
        dirn=np.where(tiny,np.exp(2j*np.pi*rng.random(W.shape)),W/np.maximum(aW,1e-300))   # entrance from the plane: uniform phase
        coef=(-(kappa/2)*pw[None,:]*d[:,None])*W+np.sqrt(pw[None,:]*v*d[:,None])*xi*1j*dirn
        z[alive]=zz+coef@U
        step+=1; alive=alive[nsteps[alive]>step]
    return lab,z,w1
if __name__=="__main__":
    nm=sys.argv[1].replace('_',' '); kappa=float(sys.argv[2]); a=float(sys.argv[3]); N=int(sys.argv[4]); dt=float(sys.argv[5]); seed=int(sys.argv[6])
    mode=sys.argv[7] if len(sys.argv)>7 else 'lin'
    F=all_frames(); F['ONBsplit10deg']=onb_split(10.0); F['ONBsplit25deg']=onb_split(25.0)
    for nn in (4,5,6):
        for s in (1,2): F['Haar n=%d s%d'%(nn,s)]=haar(nn,s)
    phi,p=F[nm]; t0=time.time(); n=len(p)
    lab,z,w1=sim(phi,p,kappa,a,N,dt,seed,mode)
    Ezz=z.T@z.conj()/N
    out=dict(frame=nm,kappa=kappa,a=a,N=N,dt=dt,seed=seed,mode=mode,w1=w1,ver=3,Ezz_dev=float(np.abs(Ezz-np.eye(3)).max()))
    out['ks_r']=float(stats.kstest((np.abs(z)**2).sum(1),'gamma',args=(3,)).pvalue)
    out['ks_x']=[float(stats.kstest(np.abs(z@phi[b].conj())**2,'expon').pvalue) for b in range(min(n,4))]
    rng=np.random.default_rng(99); dirs=[unit(rng.normal(size=3)+1j*rng.normal(size=3)) for _ in range(3)]
    out['ks_rand']=[float(stats.kstest(np.abs(z@d.conj())**2,'expon').pvalue) for d in dirs]
    dev=[];own=[];mass=[];se=[]
    Fa=lambda b: sum(p[k]*abs(phi[b].conj()@phi[k])**2*np.outer(phi[k],phi[k].conj()) for k in range(n))
    for b in range(n):
        m=lab==b; M=(z[m].T@z[m].conj())/N/p[b]; mass.append(float(m.mean()/p[b]))
        P=np.outer(phi[b],phi[b].conj()); tgt=7/12*np.eye(3)+5/4*P
        dev.append(float(np.abs(M-tgt).max())); own.append(float(np.real(phi[b].conj()@M@phi[b])))
        xb=np.abs(z[m]@phi[b].conj())**2; se.append(float(xb.std()/np.sqrt(max(m.sum(),1))))
    from tilt_pred import predict
    afn=(lambda c:(1-w1*c)/np.sqrt(1-c)) if mode=='lin' else (lambda c:1.0)
    pred=predict(phi,p,kappa,a,afn); devp=[];ownp=[]
    for b in range(n):
        m=lab==b; M=(z[m].T@z[m].conj())/N/p[b]; devp.append(float(np.abs(M-pred[b]).max())); ownp.append(float(np.real(phi[b].conj()@pred[b]@phi[b])))
    # z-scores of all entries of E[zz^dag 1_a] against the prediction (per-sample standard errors)
    maxz=[];chi=[]
    for b in range(n):
        m=(lab==b).astype(float); zs=[]
        for i in range(3):
            for jj in range(i,3):
                for part in ((np.real,) if i==jj else (np.real,np.imag)):
                    x=part(z[:,i]*z[:,jj].conj())*m/p[b]; t=part(pred[b][i,jj]); zs.append((x.mean()-t)/(x.std()/np.sqrt(N)))
        maxz.append(float(np.max(np.abs(zs)))); chi.append(float(np.sum(np.square(zs))))
    out.update(maxz=maxz,chi2_9=chi)
    out.update(mass_ratio=mass,dev_vs_target=dev,dev_vs_pred=devp,own=own,own_pred=ownp,own_se=se,own_target=1.8333333,sec=time.time()-t0)
    print(json.dumps(out),flush=True); open('tilt_sim.jsonl','a').write(json.dumps(out)+'\n')
