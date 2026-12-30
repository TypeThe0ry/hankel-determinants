# q=3u+1, u in D: level-u expressions (T1_u=1, D_u=1 normalisation), c=2
import sympy as sp
thu,dl,r,De,om,su,s1u=sp.symbols('theta_u delta r Delta omega sigma_u s1u',real=True)
c=2
g=sp.sqrt(dl*De)            # sign of g irrelevant: enters as g^2 or via omega=g*gamma
gam=om/g
TA=c*dl*r                   # T1_{u+1}
thA=thu-om**2/(c*dl**2*De*r)   # theta1_{u+1} from gamma^2=T_u T_{u+1}(th_u-th_{u+1})
hA=thA*TA; hu=thu
Du1=dl; v=g/dl
s_u1=su+De
x=2+s1u/2
lam=x-1-s_u1/2              # lambda for S=H1_{u+1}+lam U  (Kmu B with p=u+1)
detS=hA+lam*TA
# theta2 values
lamq=x-1-su/2               # for order 3u+1 (P^1_u with lambda=x-1-sigma_u/2)
P1=(hA+lamq*TA)+c*dl*(hu+lamq*1)-2*g*gam-g**2*1     # P^1_u(x)/D_u
Phiu=TA+c*dl*1
th2q=P1/Phiu                 # theta2_{3u+1}
th2A=thA+lam                 # theta2_{3u+2}= theta1_{u+1}+1+(s1u - s_{u+1})/2
# [H2_{3u+2}^{-1}]_{ll}
Hll=sp.Rational(1,2)*(1/Du1)+((v**2/4)*TA - v*gam + hu+lam*1)/detS
hq1_over_hq=1/Hll            # h2_{q+1}/h2_q
D1ll=-(v**2)/(1+2*s_u1+s1u)
dl1=1/D1ll
r1=hq1_over_hq*(th2q/th2A)/(c*dl1)
r1s=sp.simplify(r1)
print('r1 =',sp.factor(r1s))
# omega1 sign: g1*gamma2*T2_q
g1=-1/v
gam2_over_h2A=(-(v/2)*TA+gam)/detS
# T2_q = h2_q/th2q ; h2_q = h2A*Hll  -> omega1 = g1*gam2*T2_q = g1*(gam2/h2A)*h2A^2*Hll/th2q
om1_over_h2A2=sp.simplify(g1*gam2_over_h2A*Hll/th2q)
print('omega1/h2A^2 =',sp.factor(om1_over_h2A2))
import pickle; pickle.dump((r1s,om1_over_h2A2),open('sym3.pkl','wb'))
