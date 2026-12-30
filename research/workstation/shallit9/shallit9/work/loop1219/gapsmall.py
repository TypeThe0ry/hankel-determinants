from gapfull import *
if __name__=='__main__':
    R=Pool(40).map(G,range(0,257),chunksize=1)
    assert None not in R
    w=max(R,key=lambda t:t[1]/(t[0]+1)); print('worst G/(r+1), r<=256:',w,w[1]/(w[0]+1))
