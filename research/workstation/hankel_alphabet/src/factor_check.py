import sys
def load(n):
    f=open('drivers/%s.slots'%n); J,S=map(int,f.readline().split()); return list(map(int,f.readline().split()))
frames={n:load(n) for n in ['PF_orig16','PF_A4']}
def factors(seq,fr):
    m={}; return all(m.setdefault(u,v)==v for u,v in zip(fr,seq))
for fn in sys.argv[1:]:
    v=fn.split('/')[-1].split('_p')[0]; sl=load(v); tot=0; hit={k:0 for k in frames}
    for l in open(fn):
        p,pi,c,vals=l.split(); val=list(map(int,vals.split(','))); seq=[val[s] for s in sl]; tot+=1
        for k,fr in frames.items(): hit[k]+=factors(seq,fr)
    print(fn,tot,'factor through:',hit)
