import subprocess,sys
exec(open('rec43.py').read().split("def dcl")[0].replace("N=int(sys.argv[1])","N=200000").replace("print(","(lambda *a,**k:None)("))
def digs(m):
    s=[]
    while m: s.append(m%4); m//=4
    return s[::-1]
def pred(n):
    m=n-1
    if m==0: return True
    D=digs(m)
    if D[0]==1: return True
    return D[0]==2 and all(x in (1,2) for x in D)
bad=[n for n in range(1,N+1) if (HS[n][0]==0)!=pred(n)]
print('N',N,'bad',len(bad),bad[:10])
