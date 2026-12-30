"""Every displayed identity of proof.md sections 6-7, checked symbolically; plus shapes (b),(c) numerically."""
from sympy import *
J,m,b,g,c,t=symbols('J m b g c t',real=True); R=Rational; ok=[]
E=lambda g:R(7,12)-g/12-R(5,6)/g
ok.append(('E_g',simplify(-R(1,4)+g/8-R(5,24)*(g-2)**2/g-E(g))==0))
ok.append(('e_g',simplify(R(1,24)-E(g)-((2*g-13)/24+R(5,6)/g))==0))
beta=R(1,4)-4/(R(72,5)+24/(5+6*J)); ok.append(('beta_J',simplify(beta-(5-3*J)/(12*(9*J+10)))==0 and simplify(R(1,24)-beta-5*J/(8*(9*J+10)))==0))
gam=R(1,4)-4/(12+4/(1+J)); ok.append(('gamma_J',simplify(gam+J/(4*(3*J+4)))==0 and simplify(R(1,24)-gam-(9*J+4)/(24*(3*J+4)))==0))
q=R(75,4)*J*(J+4)-(9*J+10)*(R(28,15)*J+R(49,60)); print('shape (b), x(9J+10):',expand(q))
q=R(5,4)*(9*J+4)*(J+4)-(3*J+4)*(R(28,15)*J+R(139,60)); print('shape (c), x(3J+4):',expand(q))
q=expand((30*c*((2*g-13)/24+R(5,6)/g)-R(29,12)*g+R(23,4)-(c-4)/30*(R(16,3)*g-10)-R(2,5))); print('g>=5: ',collect(q,c)); print('   at c=g:',expand(simplify(q.subs(c,g))),'  c=7,g=5:',q.subs({c:7,g:5}),' c=7,g=6:',q.subs({c:7,g:6}))
eps0,eps1=symbols('e0 e1')
P=lambda M,ep:(6*J+1)*M**2-60*(J+1)*(4*J+9)*M+72*(4*J+9)*(3*J**2+R(45,4)*J+R(95,8)-ep)
ok.append(('P at 36c-1',expand(P(36*J+143,(6*J+19)/24)-(5784*J**2+12330*J-49589))==0))
ok.append(('dP/dm at 36c-1',expand(diff(P(m,0),m).subs(m,36*J+143)-(192*J**2+1008*J-254))==0))
ok.append(('dP/dm at 36c-31',expand(diff(P(m,0),m).subs(m,36*J+113)-(192*J**2+648*J-314))==0))
print('P(36c-31,eps=0)  =',expand(P(36*J+113,0))); print('P(36c-30,eps max)=',expand(P(36*J+114,(6*J+19)/24)))
lo=lambda M:expand(P(M,0)+72*(4*J+9)*((4*J+9)/16+R(5,12))); print('P+rounding at 30c   =',lo(30*J+120)); print('P+rounding at 36c-39=',lo(36*J+105))
for j,mm in ((0,527),(1,207),(2,216)):
    ep=max(R(6*j+19,24),R(5,6)); f=P(m,ep).subs(J,j); print('J=%d: P(m) roots'%j,[N(x,7) for x in solve(f,m)])
III=m/24-R(5,3)*J-R(35,12)+(6*J**2+27*J+R(271,8)-(6*J+19)/24)/m; print('I-III at 36c-31, times m:',expand(simplify((III*m).subs(m,36*J+113))))
print(all(x[1] for x in ok),ok)
# shapes (b),(c): exact D for random loop lengths versus the bounds
import numpy as np
from asym import fast
rng=np.random.default_rng(1); w={'b':9e9,'c':9e9}
for jj in range(0,5):
    for sh in 'bc':
        if sh=='b' and jj==0: continue
        Ed=[(i,i) for i in range(4)]; nxt=4; prev=0; br=[]
        for k in range(jj): Ed.append((nxt,nxt)); br.append((prev,nxt)); prev=nxt; nxt+=1
        if sh=='b': v1,v2=nxt,nxt+1; nxt+=2; br+=[(prev,v1),(1,v1),(v1,v2),(2,v2),(3,v2)]
        else: v=nxt; nxt+=1; br+=[(prev,v),(1,v),(2,v),(3,v)]
        Et=Ed+br; Rm,h,_=fast(nxt,Et)
        for _ in range(4000):
            a=rng.integers(3,rng.choice([6,40,400]),4); 
            if rng.random()<.3: a[1]=a[2]=a[3]=rng.integers(3,200)
            l=np.concatenate([a,[3]*jj,[1]*len(br)]).astype(float); M=l.sum()
            if M<12*jj: continue
            D=l@Rm@l/M+h@l-M*(jj+4+5)/4
            if sh=='b': B=max(M*float((5-3*jj)/(12*(9*jj+10))),-M/36)-7-1.5*(jj+1)-.75*jj-4/3*(jj**3-jj)/M
            else: B=max(-M*jj/(4*(3*jj+4)),-M/12)-7-2.25*jj-4/3*(jj**3-jj)/M
            w[sh]=min(w[sh],B-D)
print('min slack of bounds for shapes b, c:',w)
