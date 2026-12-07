# Closed-form prediction for the tilted pair-normal chain with arbitrary in-plane softness alpha_jk (HAND formula):
#  (1+kappa/3) M + a D(M) - (c0 m + (c2+a) tr M) I/3 = S,   S_a/p_a = (g'/2) I + (g'/2 + a/2) P_a + (3g'/4) sum_k p_k alpha_ak sqrt(1-c_ak)(P_a-P_k) - (3a/2) F_a
import numpy as np
def predict(phi,p,kappa,a,alpha_fn):
    n=len(p); C=np.abs(phi.conj()@phi.T)**2; c2=(kappa-2*a)/3; c0=1-2*(kappa+a)/3; gp=1+kappa/3+a/3
    P=[np.outer(f,f.conj()) for f in phi]; out=[]
    for b in range(n):
        Fb=sum(p[k]*C[b,k]*P[k] for k in range(n))
        S=gp/2*np.eye(3)+(gp/2+a/2)*P[b]-1.5*a*Fb
        for k in range(n):
            if k!=b and 1-C[b,k]>1e-12: S=S+0.75*gp*p[k]*alpha_fn(C[b,k])*np.sqrt(1-C[b,k])*(P[b]-P[k])
        op=lambda M:(1+kappa/3)*M+a*sum(p[j]*P[j]@M@P[j] for j in range(n))-(c2+a)*np.trace(M)*np.eye(3)/3
        B=[]
        for i in range(9):
            E=np.zeros((3,3),complex); E.flat[i]=1; B.append(op(E).ravel())
        A=np.array(B).T
        out.append(np.linalg.solve(A,(S+c0*np.eye(3)/3).ravel()).reshape(3,3))
    return out
if __name__=="__main__":
    import sys
    sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
    from frames import all_frames, onb_split, haar
    from near_onb import near_onb
    F=all_frames(); F['ONBsplit10deg']=onb_split(10.0); F['ONBsplit40deg']=onb_split(40.0)
    for nn in (4,5,6,8,12,20):
        for s in (1,2,3): F['Haar n=%d s%d'%(nn,s)]=haar(nn,s)
    for nn,eps,s in [(4,0.1,0),(5,0.3,1),(6,1.0,2),(9,2.0,3)]: F['nearONB n=%d eps%g'%(nn,eps)]=near_onb(nn,eps,s)
    kappa,a=1.0,0.4; w1=11*a/(3+kappa+a); worst=0
    for nm,(phi,p) in F.items():
        M=predict(phi,p,kappa,a,lambda c:(1-w1*c)/np.sqrt(1-c))
        d=max(np.abs(M[b]-(7/12*np.eye(3)+5/4*np.outer(phi[b],phi[b].conj()))).max() for b in range(len(p)))
        Mh=predict(phi,p,kappa,a,lambda c:1.0)
        own_h=[np.real(phi[b].conj()@Mh[b]@phi[b]) for b in range(len(p))]
        worst=max(worst,d); print('%-22s n=%2d  |M - target|max = %.2e   (hard-rule control: own %.4f .. %.4f)'%(nm,len(p),d,min(own_h),max(own_h)))
    print('worst deviation over frames',worst)
