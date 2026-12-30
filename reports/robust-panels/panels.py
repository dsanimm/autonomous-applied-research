"""Open review draft. Exact signed responses and costs for small causal trees."""
from itertools import combinations, combinations_with_replacement, product, islice
from fractions import Fraction
from functools import lru_cache
from math import ceil

def tree(n,code):
    deg = [1 + code.count(v) for v in range(n)]
    edges = []
    for v in code:
        u = deg.index(1)
        edges.append((u,v))
        deg[u] -= 1
        deg[v] -= 1
    edges.append(tuple(i for i,x in enumerate(deg) if x))
    return edges

def graph(n,edges):
    g = [[] for _ in range(n)]
    for i,(u,v) in enumerate(edges):
        g[u].append((v,i))
        g[v].append((u,i))
    return g

def optimize(edges,cost,b,d,unsplit=False):
    """Tree DP, full demand on every supplied edge. Root at 0."""
    g = graph(len(cost),edges)
    choices = (0,d) if unsplit else range(d+1)
    @lru_cache(None)
    def visit(u,parent,load):
        states = {(load,load):0}
        for v,_ in g[u]:
            if v==parent: continue
            new = {}
            for (total,peak),price in states.items():
                for x in choices:
                    key = total+x,max(peak,x)
                    new[key] = min(new.get(key,float("inf")),price+visit(v,u,d-x))
            states = new
        return min(price + cost[u]*max(peak,(total+b-1)//b)
                   for (total,peak),price in states.items())
    return visit(0,-1,0)

def exhaustive(edges,cost,b,d):
    """All splits. Actually distribute each set of copies cyclically to bins."""
    best = whole = float("inf")
    for split in product(range(d+1),repeat=len(edges)):
        jobs = [[] for _ in cost]
        for i,((u,v),x) in enumerate(zip(edges,split)):
            jobs[u].extend([i]*x)
            jobs[v].extend([i]*(d-x))
        price = 0
        for c,j in zip(cost,jobs):
            if not j: continue
            k = ceil(len(j)/b)
            while any(len(set(j[t::k]))<len(j[t::k]) for t in range(k)):
                k += 1
            price += c*k
        best = min(best,price)
        if all(x in (0,d) for x in split):
            whole = min(whole,price)
    return best,whole

def distance_check(n,edges):
    """Generate responses via structural equations for every root, compare code distances."""
    g = graph(n,edges)
    panels = [(u,sub) for u in range(n) for k in (1,2) for sub in combinations(g[u],k)]
    responses, queries = [], []
    for root in range(n):
        parent = {root:None}
        order = [root]
        for u in order:
            for v,i in g[u]:
                if v not in parent:
                    parent[v] = (u,Fraction((-1)**i,i+2))
                    order.append(v)
        derivatives = []
        for x in range(n):
            h = [0]*n
            for u in order:
                if u==x: h[u]=1
                elif u!=root:
                    p,a=parent[u]
                    h[u]=a*h[p]
            derivatives.append(h)
        responses.append([tuple(derivatives[u][v] for v,_ in sub) for u,sub in panels])
        queries.append([derivatives[u][v] for u,v in edges])
    pairs = list(combinations(range(n),2))
    tests = 0
    for k in range(4):
        for design in combinations_with_replacement(range(len(panels)),k):
            covered = [0]*len(edges)
            for j in design:
                for _,i in panels[j][1]: covered[i]+=1
            dist = [sum(responses[u][j]!=responses[v][j] for j in design) for u,v in pairs]
            for mask in range(1,1<<len(edges)):
                wanted = [i for i in range(len(edges)) if mask>>i&1]
                actual = min(h for (u,v),h in zip(pairs,dist)
                             if any(queries[u][i]!=queries[v][i] for i in wanted))
                assert actual == min(covered[i] for i in wanted)
                tests += 1
    return tests

def run():
    for n in range(2,7):
        costs = [2+i%3 for i in range(n)]
        count = strict = checks = total = rival = repeated = 0
        first = None
        for code in islice(product(range(n),repeat=n-2),0,None,37 if n==6 else 1):
            edges = tree(n,code)
            if n<=4: checks += distance_check(n,edges)
            cover = min(sum(c for i,c in enumerate(costs) if m>>i&1)
                        for m in range(1<<n) if all((m>>u|m>>v)&1 for u,v in edges))
            assert optimize(edges,costs,n,1)==cover
            a,b = exhaustive(edges,costs,2,3)
            r = 3*optimize(edges,costs,2,1)
            assert a==optimize(edges,costs,2,3)<=b==optimize(edges,costs,2,3,True)<=r
            total+=a
            rival+=b
            repeated+=r
            count+=1
            if a<b:
                strict+=1
                if first is None: first=code,edges,a,b,r
        print(n,count,"strict",strict,"split unsplit repeated",total,rival,repeated,
              "distance checks",checks,"first",first)

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O or -OO so the checks are active.")
    run()
    star = [(1, 0), (1, 2), (1, 3)]
    prices = [2, 3, 4, 2]
    assert exhaustive(star, prices, 2, 3) == (14, 15)
    assert optimize(star, prices, 2, 3) == 14
    assert 3*optimize(star, prices, 2, 1) == 15
    print("priced star: joint 14, unsplit 15, repeated 15")
