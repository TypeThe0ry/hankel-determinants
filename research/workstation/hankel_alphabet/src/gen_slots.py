# write slot sequences for driver variants: drivers/<name>.slots  (line1: J S ; line2: J ints)
J=3400
def pf(L):
    lam=[0]*L
    for k in range(L): lam[k]=(1 if (k//2)%2==0 else -1) if k%2==0 else lam[(k-1)//2]
    return lam
def rs(L):
    r=[1]*L
    for n in range(1,L): r[n]= r[n//2] if n%2==0 else ((-1)**(n//2))*r[n//2]
    return r
def tm(L): return [bin(n).count('1')%2 for n in range(L)]
def pd(L):
    out=[]
    for n in range(L):
        m=n+1; v=0
        while m%2==0: m//=2; v+=1
        out.append(v%2)
    return out
N=J+8
D={'RS':rs(N),'PD':pd(N),'TM':tm(N),'PF':pf(N)}
def write(name,keys):
    ids={}; seq=[ids.setdefault(k,len(ids)) for k in keys]
    with open('drivers/%s.slots'%name,'w') as f:
        f.write('%d %d\n'%(len(seq),len(ids))); f.write(' '.join(map(str,seq))+'\n')
    print(name,'slots',len(ids))
for nm,d in D.items():
    write(nm+'_A4',[(j//4%2,d[j//4],j%4) for j in range(J)])               # (r%2, D_r, pos), L=4
    write(nm+'_B4',[(j//4%2,d[j//4],d[j//4+1],j%4) for j in range(J)])     # (r%2, D_r, D_r+1, pos), L=4
    write(nm+'_C2',[(j//2%2,d[j//2],d[j//2+1],j%2) for j in range(J)])     # (r%2, D_r, D_r+1, pos), L=2
lam=D['PF']
write('PF_orig16',[(j//4%2,lam[j//4+1],j%4) for j in range(J)])            # control: brief's frame
write('PF_8blk',[(j//4%2,lam[j//4+1],lam[j//4+2],j%4) for j in range(J)])  # (r%2, lam_r+1, lam_r+2, pos 0..3)
write('PF_2blk',[(j//2%4,lam[j//2+1],j%2) for j in range(J)])              # (r%4, lam_r+1, pos 0..1)
