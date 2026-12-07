# FLOAT. "Renner-type" class: a FIXED finite coarse-graining {C_s} of the Haar parent on CP^2 (cells = x-triangle x phase box),
# frame rotated by an ADAPTED unitary U; best post-processing q(a|s) by LP; maximise t.
#   sum_s q(a|s) G_s = p_a[(1-t) I/3 + t U^dag P_a U],  G_s = int_{C_s} lam lam^dag  (sum_s G_s = I/3)
import numpy as np, sys, json, time, itertools
from scipy.optimize import linprog, minimize
from scipy.linalg import expm
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from frames import all_frames, onb_split, haar
def tri_quad(V,m=120):
    # Gauss-Legendre (Duffy) on triangle with vertices V (3x3 barycentric coords); returns pts (M,3), wts (area measure, total simplex mass 1)
    g,w=np.polynomial.legendre.leggauss(m); g=(g+1)/2; w=w/2
    u,v=np.meshgrid(g,g,indexing='ij'); wu,wv=np.meshgrid(w,w,indexing='ij')
    b0=1-u; b1=u*(1-v); b2=u*v; jac=u
    pts=b0[...,None]*V[0]+b1[...,None]*V[1]+b2[...,None]*V[2]
    # area of triangle relative to full simplex (uniform prob. measure): |det| of barycentric coords
    area=abs(np.linalg.det(V))
    return pts.reshape(-1,3),(wu*wv*jac).reshape(-1)*2*area
def phase_mean(a,b):
    return (np.exp(1j*b)-np.exp(1j*a))/(1j*(b-a))
def cells(xtris,boxes):
    G=[]
    for V in xtris:
        if np.array(V).ndim==3:
            pw=[tri_quad(np.array(v,float)) for v in V]; pts=np.concatenate([a for a,b in pw]); w=np.concatenate([b for a,b in pw])
        else: pts,w=tri_quad(np.array(V,float))
        mass=w.sum(); S=np.sqrt(np.maximum(pts,0))
        D=np.array([(w*pts[:,i]).sum() for i in range(3)])
        O={(i,j):(w*S[:,i]*S[:,j]).sum() for i in range(3) for j in range(3) if i<j}
        for (a2,b2,a3,b3) in boxes:
            frac=(b2-a2)*(b3-a3)/(4*np.pi**2)
            e=[1.0,phase_mean(a2,b2),phase_mean(a3,b3)]
            M=np.zeros((3,3),complex)
            for i in range(3): M[i,i]=D[i]
            for (i,j),o in O.items():
                M[i,j]=o*e[i]*np.conj(e[j]); M[j,i]=np.conj(M[i,j])
            G.append(frac*M)
    G=np.array(G); assert np.abs(G.sum(0)-np.eye(3)/3).max()<1e-6, np.abs(G.sum(0)-np.eye(3)/3).max()
    return G
def order_tris():
    c=[1/3,1/3,1/3]; T=[]
    for perm in itertools.permutations(range(3)):
        i,j,k=perm  # x_i>x_j>x_k
        v1=[0,0,0]; v1[i]=1
        v2=[0,0,0]; v2[i]=.5; v2[j]=.5
        T.append([v1,v2,c])
    return T
def argmax_tris():
    c=[1/3,1/3,1/3]; T=[]
    for i in range(3):
        j,k=[x for x in range(3) if x!=i]
        v1=[0,0,0]; v1[i]=1
        v2=[0,0,0]; v2[i]=.5; v2[j]=.5
        v3=[0,0,0]; v3[i]=.5; v3[k]=.5
        T.append([v1,v2,c]); T.append([v1,v3,c])
    return T
def split_tris(T,levels=1):
    for _ in range(levels):
        N=[]
        for V in T:
            V=np.array(V,float); m01=(V[0]+V[1])/2; m12=(V[1]+V[2])/2; m02=(V[0]+V[2])/2
            N+= [[V[0],m01,m02],[m01,V[1],m12],[m02,m12,V[2]],[m01,m12,m02]]
        T=N
    return T
def boxes(k,off=0.0):
    e=np.linspace(0,2*np.pi,k+1)+off
    return [(e[a],e[a+1],e[b],e[b+1]) for a in range(k) for b in range(k)]
def hv(M): return np.array([M[0,0].real,M[1,1].real,M[2,2].real,M[0,1].real,M[0,1].imag,M[0,2].real,M[0,2].imag,M[1,2].real,M[1,2].imag])
def lp_t(G,phi,p,U=None):
    K=len(G); n=len(p)
    if U is not None: phi=phi@U.T   # rotate frame vectors
    Gv=np.array([hv(g) for g in G])   # K x 9
    nv=n*K+1
    A=np.zeros((9*n+K,nv)); b=np.zeros(9*n+K)
    for a in range(n):
        P=np.outer(phi[a],phi[a].conj())
        A[9*a:9*a+9,a*K:(a+1)*K]=Gv.T
        A[9*a:9*a+9,-1]=-p[a]*(hv(P)-hv(np.eye(3)/3))
        b[9*a:9*a+9]=p[a]*hv(np.eye(3)/3)
    for s in range(K):
        A[9*n+s,s:n*K:K]=1; b[9*n+s]=1
    c=np.zeros(nv); c[-1]=-1
    r=linprog(c,A_eq=A,b_eq=b,bounds=[(0,None)]*(n*K)+[(None,None)],method='highs')
    if r.status!=0: return -1.0,None
    return r.x[-1],r.x[:-1].reshape(n,K)
GM=None
def gellmann():
    L=[]
    for i in range(3):
        for j in range(i+1,3):
            M=np.zeros((3,3),complex); M[i,j]=1; M[j,i]=1; L.append(M)
            M=np.zeros((3,3),complex); M[i,j]=-1j; M[j,i]=1j; L.append(M)
    L.append(np.diag([1,-1,0]).astype(complex)); L.append(np.diag([1,1,-2]).astype(complex)/np.sqrt(3))
    return L
def Uof(th):
    H=sum(t*M for t,M in zip(th,gellmann())); return expm(1j*H)
def best_U(G,phi,p,starts=12,seed=0,maxiter=400,verbose=False):
    rng=np.random.default_rng(seed); best=(-1,None)
    f=lambda th: -lp_t(G,phi,p,Uof(th))[0]
    for s in range(starts):
        th0=rng.normal(size=8)*(0.0 if s==0 else 1.5)
        r=minimize(f,th0,method='Nelder-Mead',options=dict(maxiter=maxiter,xatol=1e-4,fatol=1e-7,initial_simplex=None))
        if -r.fun>best[0]: best=(-r.fun,r.x)
        if verbose: print('  start',s,-r.fun,flush=True)
    return best
def amax(): T=argmax_tris(); return [[T[0],T[1]],[T[2],T[3]],[T[4],T[5]]]
DES={'A3':lambda:(argmax_tris(),boxes(1)),'A3k4':lambda:(amax(),boxes(4)),'A3k6':lambda:(amax(),boxes(6)),'A3k8':lambda:(amax(),boxes(8)),'A3k12':lambda:(amax(),boxes(12)),'O6k5':lambda:(order_tris(),boxes(5)),'O6k8':lambda:(order_tris(),boxes(8)),'O6k12':lambda:(order_tris(),boxes(12)),'O6k6h':lambda:(order_tris(),boxes(6,np.pi/6)),
     'O6k2':lambda:(order_tris(),boxes(2)),'O6k3':lambda:(order_tris(),boxes(3)),'O6k4':lambda:(order_tris(),boxes(4)),
     'O6k4h':lambda:(order_tris(),boxes(4,np.pi/4)),'O6k6':lambda:(order_tris(),boxes(6)),
     'O24k4':lambda:(split_tris(order_tris(),1),boxes(4)),'O24k6':lambda:(split_tris(order_tris(),1),boxes(6)),
     'O96k4':lambda:(split_tris(order_tris(),2),boxes(4)),'O24k8':lambda:(split_tris(order_tris(),1),boxes(8))}
if __name__=="__main__":
    des=sys.argv[1]; names=sys.argv[2].split(','); starts=int(sys.argv[3]) if len(sys.argv)>3 else 8
    G=cells(*DES[des]()); F=all_frames(); F['ONBsplit10deg']=onb_split(10.0)
    import os
    done=set()
    if os.path.exists('coarse.jsonl'):
        for l in open('coarse.jsonl'):
            d=json.loads(l); done.add((d['des'],d['frame'],d['starts']))
    for nm in names:
        nm=nm.replace('_',' ')
        if (des,nm,starts) in done: continue
        phi,p=F[nm]; t0=time.time()
        tI=lp_t(G,phi,p)[0]
        t,th=best_U(G,phi,p,starts=starts)
        rec=dict(des=des,K=len(G),frame=nm,t_identity=tI,t_best=t,theta=list(map(float,th)),starts=starts,sec=time.time()-t0)
        print(json.dumps(rec),flush=True)
        with open('coarse.jsonl','a') as f: f.write(json.dumps(rec)+'\n')
