"""Cone domination certificate for Q(c0,c1,b1,b2,b3,b4) >= 0 on {0 <= c0 <= b1, b4 ; 0 <= c1 <= b2, b3}
(i.e. c2..c5 >= 0). Monomial n <= monomial p on the cone if p arises from n by replacing some c0 by b1 or b4 and some
c1 by b2 or b3. Greedy exact integer transport from negative to positive coefficients; returns True if every negative
coefficient is fully covered (a valid certificate: Q = sum of a_np (p - n) + nonneg remainder). Exponent order (c0,c1,b1,b2,b3,b4)."""
def dominated(n,p):
    if p[0]>n[0] or p[1]>n[1]: return False
    if p[2]<n[2] or p[5]<n[5] or p[3]<n[3] or p[4]<n[4]: return False
    return (p[2]-n[2])+(p[5]-n[5])==n[0]-p[0] and (p[3]-n[3])+(p[4]-n[4])==n[1]-p[1]
def certify(Q):
    pos={e:c for e,c in Q.items() if c>0}; negs=sorted(((e,-c) for e,c in Q.items() if c<0),key=lambda t:-t[1])
    for n,need in negs:
        cands=[p for p in pos if pos[p]>0 and dominated(n,p)]
        cands.sort(key=lambda p:-pos[p])
        for p in cands:
            take=min(need,pos[p]); pos[p]-=take; need-=take
            if need==0: break
        if need>0: return False
    return True
