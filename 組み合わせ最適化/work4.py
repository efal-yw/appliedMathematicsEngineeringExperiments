import numpy as np
import random
import time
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
    if P is None:
        return float('inf')
    sum = 0
    for p in P:
        sum+=d[tuple(p)]
    return sum

def MakesCycle(a, visited):
    return a in visited

def OutputShortestPath(s,t,G_,visited=[]):
    global node_count
    node_count += 1
    visited = visited + [t]
    n = len(G_[0])
    if [s,t] in G_[1]:
        return [[s,t]]
    else:
        AdjacentPoints =[]
        for i in range(n):
            if [i,t] in G_[1] and not MakesCycle(i, visited):
                AdjacentPoints.append(i)
        try:
            a_min = AdjacentPoints[0]
            P_min = OutputShortestPath(s,a_min,G_,visited) + [[a_min,t]]
            sum_min = d_path(P_min)
            AdjacentPoints -= [a_min]
            for a in AdjacentPoints:
                sum = d[(a,t)]
                if sum < sum_min:
                   P= OutputShortestPath(s,a_min,G_,visited) + [[a_min,t]]  
                   sum += d_path(P)
                   if sum < sum_min:
                       sum_min = sum
                       P_min = P
                       a_min = a 
        except ValueError:
            return None

        if P is None:
            return None
        return P + [[a_min,t]]

results = []
for n in range(5,14):
    for p in [50, 70]:
        counts = []
        times = []
        for _ in range(5):
            V_, E_ = G_ = G(n,p)
            a,b = -5,20
            d = {}
            for e in E_:
                d[tuple(e)] = random.randint(a,b)
            node_count = 0
            start = time.perf_counter()
            P = OutputShortestPath(0, n-1, G_)
            end = time.perf_counter()
            counts.append(node_count)
            times.append(end - start)
        results.append([n, p, np.mean(counts), np.std(counts), np.mean(times), np.std(times)])

print()
print(f"{'n':>3} {'p':>3} {'ノード数 平均':>14} {'ノード数 標準偏差':>16} {'時間[s] 平均':>14} {'時間[s] 標準偏差':>16}")
for r in results:
    print(f"{r[0]:>3} {r[1]:>3} {r[2]:>14.1f} {r[3]:>16.1f} {r[4]:>14.6f} {r[5]:>16.6f}")

