"""Explicit rule: hold the worst unit; lead with the best, partner = second worst. O(N^2)."""
def rule_cost(q):
    """q any order. State = sorted units i..j (inclusive) plus the worst unit z."""
    q=sorted(q,reverse=True); n=len(q); one=q[0]/q[0]
    if n==0: return 0*one
    z=q[-1]; m=n-1
    # T[i][j]: units i..j-1 plus z
    T=[[None]*(m+1) for _ in range(m+2)]
    for i in range(m,-1,-1):
        T[i][i]=one
        for j in range(i+1,m+1):
            a=q[i]
            if j==i+1: T[i][j]=2*one-a*z+(one-a)*one
            else: T[i][j]=2*one-a*q[j-1]+a*T[i+1][j-1]+(one-a)*T[i+1][j]
    return T[0][m]
def sorted_cost(q):
    q=sorted(q,reverse=True); n=len(q); t=[0.0]*(n+2); t[n-1]=1.0
    for i in range(n-2,-1,-1): t[i]=2-q[i]*q[i+1]+q[i]*t[i+2]+(1-q[i])*t[i+1]
    return t[0]
