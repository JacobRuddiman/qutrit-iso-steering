import json, numpy as np, collections
D=collections.defaultdict(list)
for l in open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'genmc.jsonl')):
    r=json.loads(l)
    for k,v in r['res'].items(): D[(r['frame'],k)].append(v)
zmax=0; zs=[]; ze=[]
for (fr,k),v in sorted(D.items()):
    v=np.array(v); nb=len(v)
    if k=='mass_Beps': print('%-8s mass of B_eps: %.5f +- %.5f'%(fr,v[:,0].mean(),np.sqrt((v[:,1]**2).sum())/nb)); continue
    d=v[:,2].mean(); se=np.sqrt((v[:,3]**2).sum())/nb; d2=v[:,4].mean(); se2=np.sqrt((v[:,5]**2).sum())/nb
    zs.append(d/se); ze.append(d2/se2)
    print('%-8s %-32s batches %2d  E_g[f-Lf] %+.5f  sigma(f) %+.5f  diff %+.5f se %.5f z %+.2f | smoothed: E_g[f-L_eps f-f B_eps] %+.5f se %.5f z %+.2f | (size of E_g[-Lf]: %+.4f)'%(fr,k,nb,v[:,0].mean(),v[:,1].mean(),d,se,d/se,d2,se2,d2/se2,v[:,6].mean()))
zs=np.array(zs); ze=np.array(ze)
print('singular chain: %d tests, max|z| %.2f, sum z^2 %.1f ; smoothed chain: max|z| %.2f, sum z^2 %.1f'%(len(zs),np.abs(zs).max(),(zs**2).sum(),np.abs(ze).max(),(ze**2).sum()))
