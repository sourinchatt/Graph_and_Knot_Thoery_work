from sharp import IIe,Ie,J
from sympy import expand,symbols
for k in range(1,9):
    m=36*J+113-k; X2=16*J+60-k//2; print('k=%d  b1+b2=16J+%d  24m(D_II-D_I) = %s'%(k,60-k//2,expand(IIe(m,X2,(k//2)%2)-Ie(m,(-k)%4))))
