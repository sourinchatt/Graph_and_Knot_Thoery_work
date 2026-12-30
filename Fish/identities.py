"""Exact checks (sympy, rational arithmetic) of the polynomial identities and of the one-variable polynomial inequalities in the
hand proofs of Sections 2-5 and 8 and of the tangent directions in Section 6.  Not needed for the proofs, which can be checked by hand."""
import sympy as sp
R=sp.Rational; ok=True
def chk(name,e):
    global ok
    v=sp.simplify(sp.together(sp.expand(e)))==0; ok&=bool(v); print(('ok   ' if v else 'FAIL ')+name,flush=True)
def pos(name,f,v,a,b):
    """polynomial f > 0 on [a,b] (Sturm's theorem and one value)"""
    global ok
    P=sp.Poly(sp.expand(f),v); t=P.count_roots(a,b)==0 and P.eval((sp.Rational(a)+sp.Rational(b))/2)>0; ok&=bool(t); print(('ok   ' if t else 'FAIL ')+name,flush=True)
q,z,X,r,w,W,k,g,s,d,t,u,x=sp.symbols('q z X r w W k g s d t u x'); p=1-q; K=sp.Symbol('kappa')
def xy(A,e,m):
    """8 F_2 and 48 F_3 of a block graph: adjacency matrix (diagonal 1: P, 0: R), signs, masses"""
    n=len(e); v=[e[i]*m[i] for i in range(n)]; h=[sum(A[i][j]*v[j] for j in range(n)) for i in range(n)]
    return sp.expand(sum(v[i]*h[i] for i in range(n))),sp.expand(3*sum(v[i]*h[i]**2 for i in range(n))-sum(A[i][j]*A[j][l]*A[i][l]*v[i]*v[j]*v[l] for i in range(n) for j in range(n) for l in range(n)))
print('--- Section 2: formulas for the block graphs')
for m in (1,2,3,4):
    A=[[0]+[1]*m]+[[1]+[int(i==j) for j in range(m)] for i in range(m)]; a,b=xy(A,[1]+[-1]*m,[1-q]+[q/m]*m); chk('star with %d leaves'%m,(a-((2+R(1,m))*q**2-2*q))**2+(b-(3*p*q*(q-p)+R(3,m)*p*q**2-R(2,m*m)*q**3))**2)
a_,b_,c_=sp.symbols('a b c'); XH,YH=xy([[1,0,0],[0,0,1],[0,1,0]],[1,1,-1],[a_,b_,c_]); chk('eta',(XH-(a_**2-2*b_*c_))**2+(YH-(2*a_**3+3*b_*c_*(c_-b_)))**2)
P_,s_,v_=sp.symbols('P s v'); XB,YB=xy([[0,1,0,0],[1,1,1,0],[0,1,0,1],[0,0,1,0]],[1,1,1,-1],[u,P_,v_,s_]); chk('beta',(XB.subs(v_,u)-(4*u*P_-2*u*s_+P_**2))**2+(YB.subs(v_,u)-(2*P_**3+12*u*P_**2+12*u**2*P_-6*u*P_*s_+3*u*s_**2-3*u**2*s_))**2)
a,b=xy([[1,1],[1,0]],[1,1],[1-r,r]); chk('rho',(a-(1-r**2))**2+(b-(3*(1-r**2)-1+r**3))**2)
a,b=xy([[1,0],[0,1]],[1,-1],[(1+s)/2,(1-s)/2]); chk('Ymin',(a-(1+s**2)/2)**2+(b-s*(3+s**2)/2)**2)
print('--- Section 3: stars')
f=3*p*q*(q-p)+3*z*p*q**2-2*z**2*q**3; F=q*(1-q)*(8*q-5)-5*(1-q)*X-2*X**2/q; Xq=(2+z)*q**2-2*q; B=(6-13*z-2*z**2)*q**2+8*z*q-3; T=(2+z)*q; Lam=(3*T-4)*B+(6-8*z*q)*(T-1)
chk('elimination of z',f.subs(z,(X+2*q-2*q**2)/q**2)-F); chk('dF/dq = -B',sp.diff(F,q).subs(X,Xq)+B)
qz=-q**2/(2*(T-1)); chk('dq/dz',q**2+2*(T-1)*qz); fz=q**2*B/(2*(T-1)); chk('df/dz',-B*qz-fz); chk('mixed derivative',sp.diff(fz,q)/(2*(T-1))-q*Lam/(4*(T-1)**3))
chk('B at 1/sqrt2',B.subs(q,1/sp.sqrt(2))+z*(R(13,2)-4*sp.sqrt(2)+z)); chk('B at 1',B.subs(q,1)-(1-2*z)*(3+z)); chk('B for z>1/2',B+(1-q)*(3-q)-(z-R(1,2))*q*(8-(14+2*z)*q))
wz=2*w**2+(13*q-8)*w-(6*q**2-3); chk('w=zq',B+wz.subs(w,z*q)); chk('w<=1/2',wz.subs(w,R(1,2))-(1-q)*(6*q-R(1,2)))
wq=(12*q-13*w)/(4*w+13*q-8); chk('dw/dq',sp.diff(wz,q)+sp.diff(wz,w)*wq); zq=(q*wq-w)/q**2-(6-8*w)/(q**2*(4*w+13*q-8)); chk('dz/dq',sp.rem(sp.Poly(sp.numer(sp.together(zq)),q),sp.Poly(wz,q),q).as_expr())
print('--- Section 4: left part')
D0=(t**2-s**2)/4; q0,p0,q1,p1=(1+s)/2,(1-s)/2,(1+t)/2,(1-t)/2; xi=sp.Symbol('xi'); b1=2*p1*q1-xi
chk('comparison',8*(3*p1*q1*t+3*p1*b1-3*p0*q0*s-(6*p0-3*q0)*D0-3*p0*b1)-(t-s)*(12*xi-3*(1-s)*(s+t)))
c1=p0+R(3,2)*q0; chk('c1',c1-(5+s)/4); chk('c1-theta, s>=0',c1-R(11,20)*(R(213,250)-s)-(39+40*s)/50-(R(7814,10000)-R(78,100)))
gs=3-R(37,5)*s+R(121,4)*(1+s)**2/(39+40*s); th=R(11,20)*d; kk=d+2*s
chk('Phi, s>=0',R(33,20)-3*(1-s)*kk+4*th*kk-8*th**2*q0**2*50/((39+40*s)*d)-(R(11,5)*d**2-gs*d+R(33,20)-6*s+6*s**2))
D=R(160943,400)-R(63419,20)*s+R(1076513,200)*s**2+R(456017,20)*s**3+R(221711,16)*s**4
chk('D(s)',(R(44,5)*(R(33,20)-6*s+6*s**2)-gs**2)*(39+40*s)**2-D); pos('D(s) > 0 on [0,1]',D,s,0,1); chk('s^3 bound',s**3-(R(3,10)*s**2-R(9,400)*s)-s*(s-R(3,20))**2); pos('quadratic bound for D',402-3684*s+12222*s**2,s,-1,1)
qg,pg=(1-g)/2,(1+g)/2; lam=(17-5*g)/(30*(1-g)); chk('lambda, s<0',(5-g)/4-3*lam*qg-R(2,5)); chk('admissible',(17-5*g)*(1+g)-60*g*(1-g)-(55*g**2-48*g+17))
Ph=R(33,20)-(R(7,5)+3*g)*k-R(32,5)*(1-g)**2/((17-5*g)*(k+2*g)); chk('Phi, s<0',R(33,20)-3*(1+g)*k+R(8,5)*k-8*R(4,25)*qg**2/(((5-g)/4-R(2,5))*(k+2*g))-Ph)
E1=R(457,250)+R(55,2)*g+R(848,25)*g**2-R(44,5)*g**3-R(32,5)*g**4; E2=R(138803,625000)+R(1881224,10**6)*g+R(2003856,10**5)*g**2+44*g**3-15*g**4
chk('E1',Ph.subs(k,11/(20*(1+g)))*(1+g)*(17-5*g)*(R(11,20)+2*g+2*g**2)-E1); chk('E2',Ph.subs(k,R(213,250)-g)*(17-5*g)*(R(213,250)+g)-E2); pos('E1 > 0',E1,g,0,R(1,2)); pos('E2 > 0',E2,g,0,R(1,2)); pos('g < 1/2',R(11,20)-(1+g)*(R(213,250)-g),g,R(1,2),1)
j,l,h=sp.symbols('j l h'); Q=j*l+h; dd=2*Q-1; Psi=3*(1-Q)*Q*dd+3*(1-Q)*(j*l**2+h**2)-2*(j*l**3+h**3); XX=j*l**2+h**2-2*(1-Q)*Q; N=2*Q**2-1-2*dd*(l+h)+(j-1)*l**2+(l-h)**2; vl,vh=-2*(dd+h),2*j*(dd+l)
chk('leaves: x is constant',sp.diff(XX,l)*vl+sp.diff(XX,h)*vh); chk('leaves: q increases',sp.diff(Q,l)*vl+sp.diff(Q,h)*vh-2*j*(l-h)); chk('leaves: derivative',sp.diff(Psi,l)*vl+sp.diff(Psi,h)*vh+6*j*(l-h)*N)
chk('leaves: derivative of N',sp.diff(N,l)*vl+sp.diff(N,h)*vh+4*((j-1)*dd**2+dd*(3*j*l-(2+j)*h)-j*(2*j-3)*l*(l-h)+h*(j*l-h)))
print('--- Section 5: right part')
Th=r**3-6*q*r**2+12*q**2-8*q**3; chk('Theta',3*(1-r**2)*2*q-1+(1-2*q)**3+r**3-Th)
nb,ze,y=sp.symbols('nbar zeta y'); phi=lambda v:R(3,2)*W**2*v-v**3/2; bd=lambda a,b:R(3,2)*a*W**2-a**3/2+R(3,2)*a*b**2+b**3
chk('(L1)',phi(nb+ze)-bd(nb,ze)-R(3,2)*ze*(W**2-(nb+ze)**2)); chk('(L2)',W**3-bd(W-k,k-y)-W*(2*k*y-y**2)-y*(W*(k-y/2)-y*(R(3,2)*k-y))); chk('(L2), W=k',k*(k-y/2)-y*(R(3,2)*k-y)-(k-y)**2)
chk('case 1',Th.subs(r,R(4,5))-p**3-3*p*q**2-(-4*q**3+6*q**2-R(21,25)*q-R(61,125)))
G=(r-w)**2*(2*r+w)/2+q*(3*w+R(9,4)*w**2-6*r**2)+9*q**2-R(23,4)*q**3; UB=R(3,2)*w*(r**2-4*p*q)-w**3/2+q*(3*(w+q)*(p-w)+R(3,4)*(w+q)**2-R(3,2)*w*q)
chk('G',Th-UB-G); chk('dG/dr',sp.diff(G,r)-3*r*(r-w-4*q)); Gk=R(3,4)*r*(4-5*r)+R(3,2)*(K-3)*(r*K-2)*q-(2*K**3-9*K**2+23)*q**2/4; chk('G/q',G.subs(w,r-K*q)/q-Gk)
chk('kappa=4',Gk.subs(K,4)-(R(3,4)*r*(4-5*r)+(6*r-3)*q-R(7,4)*q**2)); chk('kappa=4, q=r/4',Gk.subs(K,4).subs(q,r/4)-r*(144-151*r)/64)
c0,c12=R(3,2)*(K-3)*(r*K-2),-(2*K**3-9*K**2+23)/4
chk('r0=39/50, constant',Gk.subs(q,0).subs(r,R(39,50))-R(117,2000)); chk('r0=39/50, q=0',c0.subs(r,R(39,50))-(R(117,100)*(K-R(217,78))**2-R(289,5200))); h0=(4-K)*(K-R(9,4))**2/4+R(17,100)*K**2-R(1191,1600)*K+R(17,16); chk('r0=39/50, q=1/2',(c0+c12/2).subs(r,R(39,50))-h0); pos('its positivity',R(17,100)*K**2-R(1191,1600)*K+R(17,16),K,0,4)
h1=(4-K)*(K-R(9,4))**2/4+K**2/5-R(267,320)*K+R(17,16); chk('r0=4/5, q=1/2',(c0+c12/2).subs(r,R(4,5))-h1); pos('its positivity',K**2/5-R(267,320)*K+R(17,16),K,0,4)
chk('r0=4/5, q=4/(5(3+kappa))',(c0+c12*R(4,5)/(3+K)).subs(r,R(4,5))-R(2,5)*(2*(K-R(8,3))**2*(K+R(23,6))+R(40,27)-K/3)/(3+K))
mu=sp.Symbol('mu'); V=W**3-R(3,2)*mu*(W**2-r**2+4*p*q)+q*(3*(mu+q)*(p-W)+R(3,4)*(mu+q)**2-R(3,2)*mu*q); ms=2*(1+W-q)-(r**2-W**2)/q
P0=3*r**2*(K-1/r-R(1,2))**2+R(3,4)*r*(4-5*r); P1=3*(K-1)*(K-1-r*(K**2-K-1)); P2=R(3,4)*K**4-2*K**3+3*K-R(11,4)
chk('dV/dmu',sp.diff(V,mu).subs(mu,ms)); chk('Theta-V = q Psi',((Th-V).subs(mu,ms)/q-(P0+P1*q+P2*q**2).subs(K,(r-W)/q))); chk('Psi_0, other form',P0-(3*(1+r/2-r*K)**2+R(3,4)*r*(4-5*r)))
chk('dPsi_2',sp.diff(P2,K)-3*(K-1)*(K**2-K-1)); ph=(1+sp.sqrt(5))/2; chk('Psi_2 at the golden ratio',P2.subs(K,ph)-(5*ph-13)/4); chk('Psi_1 at r=4/5',P1.subs(r,R(4,5))+R(3,5)*(K-1)*(4*K**2-9*K+1))
chk('Psi_1-3/5 at r=4/5',P1.subs(r,R(4,5))-R(3,5)-R(3,5)*K*(4*K-5)*(2-K))
pos('last estimate, d<=5/47',R(9,5)*(d+R(21,100))**2-R(32,1000),d,0,R(5,47)); pos('last estimate, d>=5/47',R(9,5)*(d+R(21,100))**2-R(32,1000)-R(1536,10000)*(R(47,5)*d-1),d,R(5,47),R(3,5))
print('--- Section 6: tangent directions')
S1=1-a_-b_; tau=[b_-c_,-a_-b_,a_+c_]; zz=[a_,b_,c_]; dd_=lambda F,z,t:sum(sp.diff(F,v)*e for v,e in zip(z,t))
chk('eta: sum of tau',sum(tau)); chk('eta: dF_2(tau)',dd_(XH,zz,tau)); chk('eta: d(48F_3)(tau)',(dd_(YH,zz,tau)+3*((5*a_+1)*b_**2-(1+4*a_-a_**2)*b_+a_*(1-a_**2))).subs(c_,S1))
zz=[u,P_,v_,s_]; rel=P_**2-(1+u)*P_+u-u**2; S2=1-2*u-P_; at=lambda e:sp.expand(e).subs(v_,u).subs(s_,S2)
for nm,tau,rhs in (('tau_1',[3*u+P_,-s_,-3*u-P_,s_],3*s_*rel),('tau_2',[3*u+P_,s_-2*u-2*P_,3*u+P_,-4*u-s_],3*(P_-2*u-1)*rel)):
    chk('beta: sum of '+nm,sum(tau)); chk('beta: dF_2('+nm+')',at(dd_(XB,zz,tau))); chk('beta: d(48F_3)('+nm+')',at(dd_(YB,zz,tau)-rhs))
print('--- Section 8: the gap')
S=sp.Symbol('S'); f8=R(3,2)*(1+s**2)*S-S**3-R(3,4)*(1-S)*(S**2-s**2); chk('difference',f8-s*(3+s**2)/2-(S-s)*(R(3,2)*(1+s**2)-(S**2+S*s+s**2)-R(3,4)*(1-S)*(S+s))); fac=R(3,2)*(1+s**2)-(S**2+S*s+s**2)-R(3,4)*(1-S)*(S+s); chk('derivative of the factor',sp.diff(fac,S)+S/2+s/4+R(3,4)); chk('factor at S=1',fac.subs(S,1)-(1-s)**2/2)
n=sp.Symbol('n'); chk('T(2,n) and the constant (n-1)/48',2*(n**3-n)-(24*n*(n**2-1)/8-n**3+1)-(n-1))
print('ALL IDENTITIES HOLD' if ok else 'SOME IDENTITY FAILS'); raise SystemExit(0 if ok else 1)
