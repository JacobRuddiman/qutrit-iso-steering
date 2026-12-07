# job list: frame mode hmax chunk ; each chunk 250000 particles
J=[]
def add(fr,mode,h,nch,start=0):
    for c in range(start,start+nch): J.append((fr,mode,h,c))
# round 1: 5e6 per frame at hmax 0.05, theorem mode
for c in range(20):
    for fr in ['ONB','tetra4','split2','haar4']: J.append((fr,0,0.05,c))
for c in range(20):
    for fr in ['haar7','SIC9']: J.append((fr,0,0.05,c))
    # controls and step-size study interleaved
    J.append(('haar4',1,0.05,c)); J.append(('haar4',2,0.05,c)); J.append(('haar4',3,0.05,c)); J.append(('tetra4',1,0.05,c))
    J.append(('tetra4',0,0.1,c)); J.append(('tetra4',0,0.025,c)); J.append(('split2',0,0.1,c)); J.append(('haar4',0,0.1,c))
open('jobs.txt','w').write('\n'.join('%s %d %g %d'%j for j in J)+'\n'); print(len(J))
