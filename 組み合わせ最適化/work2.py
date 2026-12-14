import numpy as np
import random
def V(n):
    return [i for i in range(n)]

def E(V,p):
    n = len(V)
    if p == 50:
        m=int(n*(n-1)/2)
    elif p == 70:
        m= int(np.floor(7*n*(n-1)/10))
    E_all = []
    for i in range(n):
        for j in range(n):
            if i != j:
                E_all.append([i,j])
    R = random.sample(range(0, n*(n-1)),m)
    E = [E_all[r] for r in R]
    return E
    

def G(n,p):
    V_=V(n)
    return (V_,E(V_,p))

def d_path(P):
    sum = 0
    for p in P:
        sum+=d[tuple(p)]
    return sum

def OutputShortestPath(s,t,G_):
    n = len(G_[0])
    if [s,t] in G_[1]: 
        return [[s,t]]
    else:
        AdjacentPoints =[]
        for i in range(n):
            if [i,t] in G_[1]:
                AdjacentPoints.append(i)
        a_min = min(AdjacentPoints, key=lambda a: (d_path(OutputShortestPath(s,a,G_)) + d[(a,t)]))
        return OutputShortestPath(s,a_min,G_) + [[a_min,t]]

for n in range(5,14):
    for p in [50, 70]:
        V_, E_ = G_ = G(n,p)
        a,b = -5,20
        d = {}
        for e in E_:
            d[tuple(e)] = random.randint(a,b)
        print(n, p, OutputShortestPath(0, n-1, G_))

