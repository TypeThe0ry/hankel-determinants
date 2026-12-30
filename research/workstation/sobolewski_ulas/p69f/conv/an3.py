import pickle,sys
b=int(sys.argv[1]); thr=float(sys.argv[2]); HS,INFO,DS=pickle.load(open(f'ex{b}.pkl','rb'))
def rep(n):
    s=''
    while n: s='0123456789ab'[n%b]+s; n//=b
    return s or '0'
rows=[]
for n,(h,s) in HS.items():
    if s!=0 and h!=0 and abs(h/s)<thr:
        L=INFO.get(n)
        rows.append((rep(n-1), float(h/s), ' '.join(f'{r}:{float(x):.4g}' for r,x in L) if L else 'NA'))
rows.sort()
print(len(rows))
for r in rows[:int(sys.argv[3])]: print(*r)
