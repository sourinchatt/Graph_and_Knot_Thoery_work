# Identify composite knots from d1 = Delta(T1)*Delta(1/T1) mod p (p=2^61-1), primes up to 8 crossings.
MP=(1<<61)-1;T1=123456789012345
PR={"3_1":[-1,1],"4_1":[3,-1],"5_1":[1,-1,1],"5_2":[-3,2],"6_1":[5,-2],"6_2":[-3,3,-1],"6_3":[5,-3,1],"7_1":[-1,1,-1,1],"7_2":[-5,3],"7_3":[3,-3,2],"7_4":[-7,4],"7_5":[5,-4,2],"7_6":[-7,5,-1],"7_7":[9,-5,1],
"8_1":[7,-3],"8_2":[3,-3,3,-1],"8_3":[9,-4],"8_4":[-5,5,-2],"8_5":[5,-4,3,-1],"8_6":[-7,6,-2],"8_7":[-5,5,-3,1],"8_8":[9,-6,2],"8_9":[7,-5,3,-1],"8_10":[-7,6,-3,1],"8_11":[-9,7,-2],"8_12":[13,-7,1],"8_13":[11,-7,2],"8_14":[-11,8,-2],"8_15":[11,-8,3],"8_16":[-9,8,-4,1],"8_17":[11,-8,4,-1],"8_18":[13,-10,5,-1],"8_19":[1,0,-1,1],"8_20":[3,-2,1],"8_21":[-5,4,-1]}
ti=pow(T1,MP-2,MP)
def ev(a):
    s=0
    for k,c in enumerate(a): s+=c*(1 if k==0 else pow(T1,k,MP)+pow(ti,k,MP))
    return s%MP
D={k:pow(ev(a),2,MP) for k,a in PR.items()}
for k,a in PR.items(): assert abs(a[0]+2*sum(a[1:]))==1,k
inv3=pow(D["3_1"],MP-2,MP)
TAB={1:()}
names=[k for k in PR if k!="3_1"]
# products of up to 4 non-trefoil primes; prefer few factors and low crossing number; skip those Alexander-equivalent to composites
lev=[((),1)]
for depth in range(4):
    new=[]
    for t,v in lev:
        st=names.index(t[-1]) if t else 0
        for i in range(st,len(names)):
            if depth>=2 and i>7: break
            if depth==1 and i>14: break
            w=v*D[names[i]]%MP;u=t+(names[i],);new.append((u,w))
            if w not in TAB: TAB[w]=u
    lev=new
def decompose(d1):
    v=d1
    best=None
    for k in range(60):
        if v in TAB:
            c=("3_1",)*k+TAB[v]
            if best is None or len([x for x in c if x not in("3_1","4_1")])<len([x for x in best if x not in("3_1","4_1")]): best=c
            if all(x in("3_1","4_1") for x in c): return c
        v=v*inv3%MP
    return best
