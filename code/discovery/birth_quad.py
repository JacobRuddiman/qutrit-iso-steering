# Deterministic check (Gauss-Legendre quadrature on the Bloch sphere of each pair plane, polar axis = contest axis) of
#  S_a = sum_{pairs} pi_jk E[ y y^dag (c0 + c2 R + a (X_j+X_k)) r_a(y) ]  against the closed form used in the proof,
# and of the full chain of identities: (1+kappa/3) M_a + a D(M_a) - (c0 p_a + (c2+a) tr M_a) I/3 = S_a  for M_a = p_a[(7/12) I + (5/4) P_a].
import numpy as np, sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from frames import all_frames, haar, onb_split
from near_onb import near_onb
def run(phi,p,kappa,a,Nz=20,Nphi=8):
    n=len(p); C=np.abs(phi.conj()@phi.T)**2; P=[np.outer(f,f.conj()) for f in phi]
    c2=(kappa-2*a)/3; c0=1-2*(kappa+a)/3; w1=11*a/(3+kappa+a)
    g,w=np.polynomial.legendre.leggauss(Nz); zz=np.concatenate([(g+1)/2,(g-1)/2]); ww=np.concatenate([w/2,w/2])/2   # z in [0,1] and [-1,0]; total weight 1
    ph=(np.arange(Nphi)+0.5)*2*np.pi/Nphi
    S=[np.zeros((3,3),complex) for _ in range(n)]; mass=np.zeros(n)
    for j in range(n):
        for k in range(j+1,n):
            c=C[j,k]
            if 1-c<1e-12: continue
            pi=3*p[j]*p[k]*(1-c); alpha=(1-w1*c)/np.sqrt(1-c); assert abs(alpha)<=1+1e-12
            ev,V=np.linalg.eigh(P[j]-P[k]); vp=V[:,np.argmax(ev)]; vm=V[:,np.argmin(ev)]     # eigenvalues +-sqrt(1-c), 0
            for z,wz in zip(zz,ww):
                for f in ph:
                    y=np.sqrt((1+z)/2)*vp+np.sqrt((1-z)/2)*np.exp(1j*f)*vm
                    xj=abs(phi[j].conj()@y)**2; xk=abs(phi[k].conj()@y)**2
                    assert (xj-xk)*z>=-1e-12
                    rad2=2*c0+6*c2+6*a*(xj+xk); rad0=c0+2*c2+2*a*(xj+xk)      # E[R tau], E[tau] at fixed direction
                    rj=(1+alpha*np.sign(z))/2; Y=np.outer(y,y.conj())*wz/Nphi*pi
                    S[j]+=Y*rad2*rj; S[k]+=Y*rad2*(1-rj); mass[j]+=wz/Nphi*pi*rad0*rj; mass[k]+=wz/Nphi*pi*rad0*(1-rj)
    D=lambda M: sum(p[i]*P[i]@M@P[i] for i in range(n))
    e1=e2=0
    for b in range(n):
        M=p[b]*(7/12*np.eye(3)+5/4*P[b])
        lhs=(1+kappa/3)*M+a*D(M)-(c0*p[b]+(c2+a)*np.trace(M).real)*np.eye(3)/3
        e1=max(e1,np.abs(lhs-S[b]).max()/p[b]); e2=max(e2,abs(mass[b]/p[b]-1))
    return e1,e2
if __name__=="__main__":
    F=all_frames(); F['ONBsplit40deg']=onb_split(40.0); F['Haar n=5 s2']=haar(5,2); F['nearONB n=5']=near_onb(5,0.3,1)
    for (kappa,a) in [(0.75,0.375),(1.0,0.4)]:
        for nm in ['ONB','tetra4','Pe+trine','ONBsplit5deg','ONBsplit40deg','Haar n=5','nearONB n=5','Haar n=6']:
            e1,e2=run(*F[nm],kappa,a)
            print('kappa=%.4f a=%.4f %-14s max|stationarity residual|/p_a = %.2e   max|mass/p_a - 1| = %.2e'%(kappa,a,nm,e1,e2),flush=True)
