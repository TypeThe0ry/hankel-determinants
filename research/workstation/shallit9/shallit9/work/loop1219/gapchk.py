from gapfull import *
import ast
if __name__=='__main__':
    R=dict(Pool(40).map(G,range(0,257),chunksize=1))
    R.update(dict(ast.literal_eval(open('gapfull_out.txt').read().strip().split('\n')[-1])))
    bad=[(r,R[r],R[(r+1)//2]) for r in range(1,514) if R[r]>2*R[(r+1)//2]+2]
    tight=[(r,R[r],R[(r+1)//2]) for r in range(1,514) if R[r]>=2*R[(r+1)//2]]
    print('violations',bad); print('near-tight count',len(tight),tight[:8])
    print('G(2^j+1):',[R[2**j+1] for j in range(1,10)])
