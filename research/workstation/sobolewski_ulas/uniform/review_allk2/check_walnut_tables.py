# Compare Walnut tables (rdd, rgg, rtt, rhh for a,b<=60) with direct evaluation of interval definitions.
import re,sys
def inI(x,l,kind):
    L=3**(l-1); r=x%(3**l)
    lo,hi={'D':(L+1,2*L-1),'G':(L,2*L-1),'T':(L+1,2*L),'H':(L+2,2*L-1)}[kind]
    return lo<=r<=hi
def pred(a,b,kind):
    return any(inI(a,l,kind) and inI(b,l,kind) for l in range(1,8))
txt=open('walnut_rv.out').read()
blocks=txt.split('def a=0..60')[0]
# tables appear in order after the defs; parse all "a=N:" blocks
tabs=[];cur=None
lines=txt.splitlines()
i=0
while i<len(lines):
    m=re.match(r"^(?:\[Walnut\]\$ )?a=(\d+):$",lines[i].strip())
    if m:
        a=int(m.group(1))
        if a==0: cur={}; tabs.append(cur)
        vals=list(map(int,lines[i+2].split()))
        cur[a]=vals; i+=3; continue
    i+=1
print('tables',len(tabs))
bad=0
for tab,kind in zip(tabs,'DGTH'):
    for a,vals in tab.items():
        for b,v in enumerate(vals):
            if bool(v)!=pred(a,b,kind): bad+=1; print('mismatch',kind,a,b,v)
print('mismatches',bad)
