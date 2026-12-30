from nbk import KE; from kern import *; import random
random.seed(5); worst=0; cnt=0
while cnt<150:
    nv=random.randint(1,6); m=nv-1+random.randint(2,5)
    E=[(random.randrange(nv),random.randrange(nv)) for _ in range(m)]
    if min(degs(nv,E))<3 or not connected(nv,E): continue
    lens=[random.randint(3,6) if u==v else random.randint(2,5) for u,v in E]
    G=build(nv,E,lens); f=KE_kernel(nv,E,lens); worst=max(worst,abs(float(f)-KE(G))); cnt+=1
print('150 random kernels with random subdivisions: max |kernel formula - trace| =',worst)
