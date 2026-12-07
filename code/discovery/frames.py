import numpy as np
def norm(v): return v/np.linalg.norm(v)
def check(phi,p,d=3):
    S=sum(pj*np.outer(f,f.conj()) for pj,f in zip(p,phi))
    assert abs(sum(p)-1)<1e-12 and np.abs(S-np.eye(d)/d).max()<1e-12, np.abs(S-np.eye(d)/d).max()
def onb():
    return np.eye(3,dtype=complex), np.ones(3)/3
def sic9():
    w=np.exp(2j*np.pi/3); f=np.array([0,1,-1],dtype=complex)/np.sqrt(2)
    X=np.roll(np.eye(3),1,axis=0); Zm=np.diag([1,w,w**2])
    phi=[np.linalg.matrix_power(X,a)@np.linalg.matrix_power(Zm,b)@f for a in range(3) for b in range(3)]
    return np.array(phi), np.ones(9)/9
def tetra4():
    v=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],dtype=complex)/np.sqrt(3)
    return v, np.ones(4)/4
def ico6():
    g=(1+5**.5)/2
    v=np.array([[0,1,g],[0,1,-g],[1,g,0],[1,-g,0],[g,0,1],[-g,0,1]],dtype=complex)
    v/=np.linalg.norm(v,axis=1)[:,None]
    return v, np.ones(6)/6
def pe_trine():
    phi=[np.array([0,0,1],dtype=complex)]
    for k in range(3):
        t=np.pi*k/3  # trine of lines: angles 0,60,120 deg in real plane
        phi.append(np.array([np.cos(t),np.sin(t),0],dtype=complex))
    return np.array(phi), np.array([1/3,2/9,2/9,2/9])
def onb_split(deg=5.0):
    dl=np.deg2rad(deg); c,s=np.cos(dl),np.sin(dl)
    w=1/(6*c*c)
    phi=np.array([[1,0,0],[0,1,0],[s,0,c],[-s,0,c]],dtype=complex)
    p=np.array([1/3-2*w*s*s,1/3,w,w])
    return phi,p
def haar(n,seed):
    rng=np.random.default_rng(seed)
    A=rng.normal(size=(n,3))+1j*rng.normal(size=(n,3))
    Q,_=np.linalg.qr(A)   # n x 3 orthonormal columns
    r=Q.conj()            # rows r_j: sum_j r_j r_j^dag = I
    nr=np.linalg.norm(r,axis=1)
    return r/nr[:,None], nr**2/3
def all_frames():
    F={'ONB':onb(),'SIC9':sic9(),'tetra4':tetra4(),'ico6':ico6(),'Pe+trine':pe_trine(),
       'ONBsplit2deg':onb_split(2.0),'ONBsplit5deg':onb_split(5.0)}
    for n in range(4,10): F['Haar n=%d'%n]=haar(n,100+n)
    for k,(phi,p) in F.items(): check(phi,p)
    return F
