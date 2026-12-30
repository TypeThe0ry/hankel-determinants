import os; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
F['H7']=lambda i,j:s(i+j+7)
for m in range(1,4):
    h,T=DS('H7',m); print(m,h,T,Q(h,T) if T else None)
