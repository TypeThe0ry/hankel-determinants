s={1:(1,2),2:(2,3),3:(1,4),4:(3,2)}
first=lambda c:s[c][0]; second=lambda c:s[c][1]
def sig(u): return tuple(y for c in u for y in s[c])
# L_2 as least fixed point of Phi_2 starting from {12}
T={(1,2)}
while True:
    N=set(T)
    for u in list(T):  # even-start length 2 : sigma(u0)
        N.add(s[u[0]])
        N.add((s[u[0]][1],s[u[1]][0]))
    # even-start 2-factors = sigma(L_1) ; L_1 letters = letters of T
    for c in {x for u in T for x in u}: N.add(s[c])
    if N==T: break
    T=N
L={1:{(c,) for c in range(1,5)},2:T}
def Phi(m):
    j1=(m+1)//2; j2=m//2+1
    E={sig(u)[:m] for u in L[j1]}
    O={sig(u)[1:1+m] for u in L[j2]}
    return E,O
EO={}
for m in range(3,300):
    E,O=Phi(m); L[m]=E|O; EO[m]=(E,O)
# check L_2 closure consistent: E,O for m=2
E2={sig(u)[:2] for u in L[1]};O2={sig(u)[1:3] for u in L[2]}
assert E2|O2==L[2]
# compare with prefix
a=[1]
while len(a)<1<<19: a=[y for x in a for y in s[x]]
a=tuple(a)
for m in range(1,40):
    assert L[m]=={a[i:i+m] for i in range(len(a)-m)},m
print("L ok; p:",[len(L[m]) for m in range(1,16)])
print("E4&O4",EO[4][0]&EO[4][1], "disjoint all m>=4:",all(not(EO[m][0]&EO[m][1]) for m in range(4,300)))
print("not disjoint m=3:",EO[3][0]&EO[3][1])
for m in range(1,15):
    R={};Lf={}
    for w in L[m+1]:
        R.setdefault(w[:-1],set()).add(w[-1]); Lf.setdefault(w[1:],set()).add(w[0])
    print(m,"has{1,3}right:",any({1,3}<=e for e in R.values()),"has{1,4}left:",any({1,4}<=e for e in Lf.values()))
print(all(len(L[m])==7*m-7 for m in range(5,300)))
# first occurrence
fo={}
for m in range(1,300):
    d={}
    for i in range(len(a)-m):
        d.setdefault(a[i:i+m],i)
    assert len(d)==len(L[m]); fo[m]=max(d.values())
print([ (m,fo[m]) for m in range(1,12)])
for A in range(1,60):
    if all(fo[m]<=A*m-(2*A+1) for m in range(5,9)): print("A",A, all(fo[m]<=A*m-(2*A+1) for m in range(5,300)));break
