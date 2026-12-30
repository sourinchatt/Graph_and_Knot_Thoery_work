"""kernels of the named families, as canonical forms (kenum.canon)"""
from kenum import canon
def chain(c,left,right):
    """left/right in {'S','Y'} : S = one lollipop end, Y = trivial vertex with two lollipops; Q's in between"""
    E=[];nv=0
    def new(): 
        nonlocal nv; nv+=1; return nv-1
    def lol(v):
        s=new(); E.append((s,s)); E.append((v,s))
    nQ=c-{'S':1,'Y':2}[left]-{'S':1,'Y':2}[right]
    if nQ<0: return None
    ends=[]
    for side in (left,right):
        if side=='S': s=new(); E.append((s,s)); ends.append(s)
        else: w=new(); lol(w); lol(w); ends.append(w)
    prev=ends[0]
    for i in range(nQ):
        q=new(); E.append((q,q)); E.append((prev,q)); prev=q
    E.append((prev,ends[1]))
    return canon(nv,E)
def star(c):
    E=[];nv=1
    for i in range(c): E+=[(0,nv),(nv,nv)]; nv+=1
    return canon(nv,E)
def names(c):
    d={}
    if c>=2: d[chain(c,'S','S')]='III'
    if c>=4: d[chain(c,'S','Y')]='II'; d[chain(c,'Y','Y')]='I'
    if c>=3: d.setdefault(star(c),'STAR')
    return d
