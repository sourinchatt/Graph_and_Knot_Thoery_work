"""build G_I, G_II explicitly and compare the closed formula with the trace of the fundamental matrix"""
from nbk import KE; import networkx as nx
from thresh import I24,II24,III24
def lolli(G,v,a):
    c=[object() for _ in range(a)]; nx.add_cycle(G,c); G.add_edge(v,c[0])
def GI(n,c):
    A=n-3*c+10; J=c-4; a=[A//4]*4
    for i in {0:[],1:[0],2:[0,2],3:[0,1,2]}[A%4]: a[i]+=1
    G=nx.path_graph(J+2)
    for i in range(1,J+1): nx.add_cycle(G,[i,('t',i,1),('t',i,2)])
    for v,x in ((0,a[0]),(0,a[1]),(J+1,a[2]),(J+1,a[3])): lolli(G,v,x)
    G=nx.convert_node_labels_to_integers(G); assert len(G)==n and G.number_of_edges()==n+c-1 and min(dict(G.degree()).values())==2; return G
w=0
for c,n in ((4,14),(4,15),(4,16),(4,17),(4,60),(5,40),(6,51),(7,62),(9,90),(12,120)):
    m=n+c-1; f=(c+9)*m/4-.5+I24(m,c)/(24*m); w=max(w,abs(f-KE(GI(n,c))))
    eps={0:0,1:(6*c-5)/24,2:5/6,3:(6*c-5)/24}[(n-3*c+10)%4]; J=c-4
    g=(6*c+55)*m/24-(47*c-75)/12-(4/3*J**3+6*J**2+61/6*J+27/8+eps)/m; w=max(w,abs(f-g))
print('G_I formula vs trace, max error',w)
