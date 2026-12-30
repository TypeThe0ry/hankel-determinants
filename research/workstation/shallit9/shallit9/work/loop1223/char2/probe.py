exec(open('rank2.py').read().split('for b,e in')[0])
for b in (16,32,64):
    print(b,[run(b,e,0x1234567)[1] for e in range(1,12)])
