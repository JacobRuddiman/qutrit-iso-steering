import numpy as np, sys, glob
from analyze import agg, readframe, D
for fr,m,h in [('ONB',0,'0.05'),('tetra4',0,'0.05'),('haar4',0,'0.05'),('split2',0,'0.05'),('tetra4',0,'0.1'),('tetra4',0,'0.025'),('haar4',0,'0.1'),('haar7',0,'0.05'),('SIC9',0,'0.05'),('tetra4',0,'0.0125'),('haar4',0,'0.0125')]:
    tot,nf=agg(D+'/out/%s_m%d_h%s_c*.txt'%(fr,m,h))
    if tot is None: continue
    p,phi,pr,ks=readframe(fr); n=len(p); N=tot['N']
    r3=[];r2=[];b0=[]
    for a in range(len(pr)):
        v=tot['probe_%d'%a]; r3.append(v[0]/(N*(1-np.exp(-1e-3)))); r2.append(v[1]/(N*(1-np.exp(-1e-2)))); b0.append(v[2]/(N/40))
    f=lambda x:' '.join('%.3f'%y for y in x)
    print(fr,h,'N=%.2e'%N,'se3=%.3f se2=%.3f'%(1/np.sqrt(N*1e-3),1/np.sqrt(N*1e-2)))
    print('  ratio X<1e-3: frame:',f(r3[:n]),'| normals:',f(r3[n:-5]),'| random:',f(r3[-5:]))
    print('  ratio X<1e-2: frame:',f(r2[:n]),'| normals:',f(r2[n:-5]),'| random:',f(r2[-5:]))
