import pickle,sys
b=int(sys.argv[1]); HS,INFO,DS=pickle.load(open(f'ex{b}.pkl','rb'))
small={2,b-1}; zero=set(range(4,b-3)) | ({4} if b>=7 else set()) | ({b-3} if b>=8 else set())
noneN=sum(1 for n in INFO if INFO[n] is None); print('steps not additive',noneN)
from collections import Counter
bad=0; minbig=9; maxsmall=0; cnt=Counter()
for n,L in INFO.items():
    if not L: continue
    big=[v for r,v in L if r not in small and r not in zero]
    sm=[v for r,v in L if r in small]
    z=[v for r,v in L if r in zero and v!=0]
    assert not z
    if big:
        minbig=min(minbig,min(big)); 
        if min(big)<=0: cnt['bigneg']+=1
        if sum(big)<=sum(abs(v) for v in sm): bad+=1
        maxsmall=max(maxsmall,float(sum(abs(v) for v in sm)))
    else: cnt['onlysmall']+=1
print('minbig',float(minbig),'max sum|small| when big',maxsmall,'bad',bad,cnt)
