"""Independent re-check (shares no code with the search). Reads data.json. Exit code 1 on any failure."""
import json,os,random,sys,time
D=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'data.json'))); t0=time.time()
def need(c,m):
    if not c: print('FAIL',m); sys.exit(1)
def is_1f(F,n):
    return len(F)==n-1 and all(sorted(v for e in X for v in e)==list(range(n)) for X in F) and len({frozenset(e) for X in F for e in X})==n*(n-1)//2
class T:
    """timetable as opponent table; position = (round, team)"""
    def __init__(s,R,n):
        s.n=n;s.k=len(R);s.opp=[[None]*n for _ in R];meet={}
        for r,X in enumerate(R):
            for a,b in X: s.opp[r][a]=b;s.opp[r][b]=a;meet.setdefault(frozenset((a,b)),[]).append(r)
        need(all(len(v)==2 for v in meet.values()) and len(meet)==n*(n-1)//2,'each two teams meet twice')
        s.oth=[[sum(meet[frozenset((a,s.opp[r][a]))])-r for a in range(n)] for r in range(s.k)]
    def solve(s,pairs,flip=()):
        """2-colour positions; returns colouring or None. flip: teams that must swap between round i and i+k/2"""
        mate={};h=s.k//2
        for a,b in pairs: mate[a]=b;mate[b]=a
        col={}
        for r0 in range(s.k):
            for v0 in range(s.n):
                if (r0,v0) in col: continue
                col[r0,v0]=0;st=[(r0,v0)]
                while st:
                    r,v=st.pop();c=col[r,v];nb=[(r,s.opp[r][v]),(s.oth[r][v],v)]
                    if v in mate: nb.append((r,mate[v]))
                    if v in flip: nb.append(((r+h)%s.k,v))
                    for y in nb:
                        if y not in col: col[y]=1-c;st.append(y)
                        elif col[y]==c: return None
        return col
    def check(s,pairs,col):
        return all(col[r,v]!=col[r,s.opp[r][v]] and col[r,v]!=col[s.oth[r][v],v] for r in range(s.k) for v in range(s.n)) and all(col[r,a]!=col[r,b] for r in range(s.k) for a,b in pairs)
    def some_pairing(s):
        """search all perfect pairings, cutting a branch once the chosen pairs are already inconsistent; also max number of pairs"""
        def rec(free,ch):
            if not free: return ch
            a=free[0]
            for w in free[1:]:
                c=ch+[(a,w)];x=s.solve(c)
                if x is not None:
                    need(s.check(c,x),'assignment check')
                    z=rec([v for v in free if v not in(a,w)],c)
                    if z: return z
        return rec(list(range(s.n)),[])
def matchings(vs):
    if not vs: yield []; return
    a=vs[0];yield from matchings(vs[1:])
    for w in vs[1:]:
        for m in matchings([v for v in vs[1:] if v!=w]): yield [(a,w)]+m
def circle(n):
    k=n-1;return [[(k,r)]+[((r+i)%k,(r-i)%k) for i in range(1,n//2)] for r in range(k)]
# controls: Wallis's three 6-team timetables (his Table 1) must be solvable, with his pairing; repeated single round robins too
tab=["12 13 14 15 16 21 31 41 51 61/34 52 62 42 32 43 25 26 24 23/56 46 35 63 54 65 64 53 36 45",
"12 13 14 51 61 21 31 41 15 16/34 52 62 24 23 43 26 25 32 42/56 46 35 36 45 65 54 63 64 53",
"12 21 31 13 14 41 51 15 16 61/34 35 24 62 52 26 23 42 32 25/56 64 65 45 36 53 46 63 54 43"]
for s in tab:
    rows=[x.split() for x in s.split('/')]; t=T([[(int(r[j][0])-1,int(r[j][1])-1) for r in rows] for j in range(10)],6)
    need(t.solve([(0,1),(2,3),(4,5)]) is not None,'Wallis Table 1')
for n in (4,8,10,12): need(T(circle(n)*2,n).some_pairing(),'repeated round robin control')
# smallest case: every 6-team double round robin (any 10 perfect matchings covering each pair of teams twice) is solvable
PM6=[m for m in matchings(list(range(6))) if len(m)==3];cnt=[0]
def six(i,ch,c):
    if len(ch)==10: cnt[0]+=1;need(T(ch,6).some_pairing(),'six teams');return
    if i==15: return
    for k in (0,1,2):
        d=dict(c)
        for e in PM6[i]: d[e]=d.get(e,0)+k
        if max(d.values())<=2: six(i+1,ch+[PM6[i]]*k,d)
six(0,[],{(a,b):0 for a in range(6) for b in range(a+1,6)});print('n=6: all',cnt[0],'labelled double round robins solvable')
# 1. explicit timetables
for n in (8,10,12,14):
    R=D['R%d'%n];need(is_1f(R[:n-1],n) and is_1f(R[n-1:],n),'halves are single round robins %d'%n)
    t=T(R,n);need(t.some_pairing() is None,'n=%d'%n)
    best=0;E=[(a,b) for a in range(n) for b in range(a+1,n)]
    def grow(i,ch,used):
        global best
        best=max(best,len(ch))
        if len(ch)+(n-len(used))//2<=best: return
        for j in range(i,len(E)):
            if not used&set(E[j]) and t.solve(ch+[E[j]]) is not None: grow(j+1,ch+[E[j]],used|set(E[j]))
    grow(0,[],set());print('n=%d: no complete pairing; most pairs that can share at once: %d of %d'%(n,best,n//2),round(time.time()-t0,1),flush=True)
# 2. block lemma, by computation and by the printed walks and case table
t8=T(D['R8'],8);Ms=list(matchings(list(range(8))));need(len(Ms)==764,'764')
for Q in Ms: need(t8.solve(Q,[v for v in range(8) if all(v not in e for e in Q)]) is None,'block lemma')
rot=lambda v:{1:2,2:3,3:1,5:6,6:7,7:5}.get(v,v)
S=[{frozenset(e) for e in X} for X in D['R8']];im=[S.index({frozenset(rot(v) for v in e) for e in X}) for X in S]
need(all(im[i]<7 and im[i+7]==im[i]+7 for i in range(7)),'rotation symmetry')
closed=set()
for c,w in D['certs']:
    L=[tuple(l) for l in c];need(len(w)%2==0 and w[0][1]==w[-1][1],'closed odd walk')
    for (_,(r,v)),(k,(q,u)) in zip(w,w[1:]):
        ok={'m':q==r and u==t8.opp[r][v],'g':u==v and q==t8.oth[r][v],'p':q==r and tuple(sorted((u,v))) in L,'u':u==v and abs(q-r)==7 and (v,) in L}[k];need(ok,'walk step')
    for _ in range(3): closed.add(frozenset(L));L=[tuple(sorted(rot(v) for v in l)) for l in L]
def walk_tree(node,ch,free):
    v,kids=node;need(sorted(tuple(o) for o,_ in kids)==sorted([(v,)]+[tuple(sorted((v,w))) for w in free if w!=v]),'case split complete')
    for o,x in kids:
        o=tuple(o)
        if x and isinstance(x[0],list):
            f=frozenset(tuple(l) for l in x);need(f in closed and f<=set(ch+[o]),'leaf')
        else: walk_tree(x,ch+[o],[w for w in free if w not in o])
walk_tree(D['tree'],[],list(range(8)));print('block lemma: 764 matchings, %d walks, case table OK'%len(D['certs']),round(time.time()-t0,1))
# 3. extension to n>=16 built as in proof.md; halves checked, sampled pairings checked
def extend(n,rng):
    N=n-8;C=[list(map(tuple,X)) for X in circle(N)];one=C[:7];cl=[set(X) for X in C[7:]]+[set() for _ in range(N-len(C)+7)]
    while True:
        cl.sort(key=len)
        if len(cl[-1])-len(cl[0])<2: break
        a,b=cl[0],cl[-1];adj={}
        for X in(a,b):
            for e in X:
                for v in e: adj.setdefault(v,[]).append(e)
        seen=set()
        for v in list(adj):
            if v in seen or len(adj[v])!=1: continue
            comp=[];x=v;last=None
            while True:
                seen.add(x);nx=[e for e in adj[x] if e!=last]
                if not nx: break
                last=nx[0];comp.append(last);x=last[0]+last[1]-x
            if sum(e in b for e in comp)>sum(e in a for e in comp):
                cs=set(comp);a2=a^cs;b2=b^cs;a.clear();a.update(a2);b.clear();b.update(b2);break
        else: need(False,'balance')
    miss=[[v for v in range(N) if all(v not in e for e in X)] for X in cl];need(all(len(m)==8 for m in miss),'miss 8')
    asg=[{} for _ in range(N)]
    for w in range(8):   # peel a perfect matching rounds->missing outsiders
        m={}
        def aug(r,s):
            for v in miss[r]:
                if v not in asg[r].values() and v not in s:
                    s.add(v)
                    if v not in m or aug(m[v],s): m[v]=r;return True
            return False
        for r in range(N): need(aug(r,set()),'matching')
        for v,r in m.items(): asg[r][w]=v
    sh=lambda X:[(a+8,b+8) for a,b in X]
    tail=[sh(cl[r])+[(w,v+8) for w,v in asg[r].items()] for r in range(N)];R8=[[tuple(e) for e in X] for X in D['R8']]
    F=[R8[i]+sh(one[i]) for i in range(7)]+tail;G=[R8[7+i]+sh(one[i]) for i in range(7)]+tail
    need(is_1f(F,n) and is_1f(G,n),'extension halves');return F+G
rng=random.Random(1)
for n in range(16,42,2):
    R=extend(n,rng);t=T(R,n)
    for X in R: need(t.solve(X) is None,'round as pairing')
    for _ in range(150):
        p=list(range(n));rng.shuffle(p);need(t.solve(list(zip(p[::2],p[1::2]))) is None,'sampled pairing')
print('extension n=16..40 OK',round(time.time()-t0,1))
# 4. nine clubs with a bye (team 9 = bye): exactly one club of a pair at home whenever both play
R=D['R9_bye'];need(is_1f(R[:9],10) and is_1f(R[9:],10),'nine')
opp=[{v:w for e in X for v,w in(tuple(e),tuple(e)[::-1])} for X in R]
def nine(pairs):
    mate={v:w for e in pairs for v,w in(e,e[::-1])};col={}
    for r0 in range(18):
        for v0 in range(9):
            if (r0,v0) in col or opp[r0][v0]==9: continue
            col[r0,v0]=0;st=[(r0,v0)]
            while st:
                r,v=st.pop();o=opp[r][v];nb=[(r,o),(next(q for q in range(18) if q!=r and opp[q][v]==o),v)]
                if v in mate and opp[r][mate[v]]!=9: nb.append((r,mate[v]))
                for y in nb:
                    if y not in col: col[y]=1-col[r,v];st.append(y)
                    elif col[y]==col[r,v]: return False
    return True
c=0
for Q in matchings(list(range(9))):
    if len(Q)==4: c+=1;need(not nine(Q),'nine pairing')
need(c==945,'945');print('n=9 with byes, exactly one of a pair at home whenever both play: none of 945 choices works')
# weaker rule: the two clubs of a pair are never both at home (both may be away). One Boolean per two clubs = smaller club's home bit
# at their first meeting; "not both home" gives implications; solvable iff no Boolean implies its negation and conversely (2-SAT).
home=[];met=set()
for X in R:
    h={}
    for e in X:
        a,b=sorted(e)
        if b<9: s=(a,b) in met;met.add((a,b));h[a]=(a,b,s);h[b]=(a,b,not s)
    home.append(h)
def weak(pairs):
    no=lambda l:(l[0],l[1],not l[2]);adj={}
    for h in home:
        for a,b in pairs:
            if a in h and b in h: adj.setdefault(h[a],[]).append(no(h[b]));adj.setdefault(h[b],[]).append(no(h[a]))
    def leads(s,t):
        seen={s};st=[s]
        while st:
            for y in adj.get(st.pop(),()):
                if y not in seen: seen.add(y);st.append(y)
        return t in seen
    return not any(leads((a,b,True),(a,b,False)) and leads((a,b,False),(a,b,True)) for a,b in met)
c=sum(weak(Q) for Q in matchings(list(range(9))) if len(Q)==4)
need(c==541,'541');print('n=9 with byes, only never both at home: 541 of 945 choices work');print('ALL OK',round(time.time()-t0,1))
