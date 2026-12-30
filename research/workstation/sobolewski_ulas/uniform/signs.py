import os,sys
os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t_ in range(0,60): F['W%d'%t_]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t_)
for m_ in range(1,60): F['H%d'%m_]=(lambda mm:(lambda i,j:s(i+j+mm)))(m_)
sg=lambda v: '+' if v>0 else ('-' if v<0 else '0')
print('T^(k)_n sign, rows k, cols n=1..40')
for k in range(1,20): print('%2d'%k,''.join(sg(DS('H%d'%k,n)[1]) for n in range(1,41)))
print('D^(t)_n sign')
for t in range(0,19): print('%2d'%t,''.join(sg(DS('W%d'%t,n)[0]) for n in range(1,41)))
