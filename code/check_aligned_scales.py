#!/usr/bin/env python3
"""Rational two-actor aligned-scale fixture for the vector path-batch test.

Actor action = (side, scale). States Gk, Bk1, Bk2, Dk all have prior 1/8
for k=0,1. Each state prescribes scale k for each actor. Dk prescribes
lower and all others upper. Gk and Dk are charged. Bk1 and Bk2 are not.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product

# Exact rational routines, copied from check_boundaries.py so that this program is self-contained.
from itertools import combinations


def qrow(row):
    return list(map(Q,row))


def rref(matrix, ncols):
    """Reduce columns 0..ncols-1, preserving any augmented entries."""
    a=[qrow(r) for r in matrix]
    piv=[]
    for col in range(ncols):
        i=len(piv)
        j=next((j for j in range(i,len(a)) if a[j][col]),None)
        if j is None:
            continue
        a[i],a[j]=a[j],a[i]
        p=a[i][col]
        a[i]=[z/p for z in a[i]]
        for j in range(len(a)):
            if j != i and a[j][col]:
                w=a[j][col]
                a[j]=[v-w*u for v,u in zip(a[j],a[i])]
        piv.append(col)
        if len(piv)==len(a):
            break
    return a,piv


def average_vertices(columns,rhs):
    """Return rational witness positive on every usable variable."""
    if not columns:
        return None
    m=len(columns)
    rows=[list(row)+[b] for row,b in zip(zip(*columns),rhs)]
    rr,pr=rref(rows,m)
    t=len(pr)
    if any(z for row in rr[t:] for z in row):
        return None
    if t==0:
        return [Q(0)]*m
    reduced=rr[:t]
    total=[Q(0)]*m
    count=0
    for basis in combinations(range(m),t):
        sq=[[row[j] for j in basis]+[row[-1]] for row in reduced]
        rowred,ps=rref(sq,t)
        if len(ps)<t:
            continue
        weights=[row[-1] for row in rowred]
        if min(weights)<0:
            continue
        witness=[Q(0)]*m
        for j,w in zip(basis,weights):
            witness[j]=w
        assert [sum(v*c for v,c in zip(witness,row)) for row in zip(*columns)]==list(rhs)
        for j,w in zip(basis,weights):
            total[j]+=w
        count+=1
    if count==0:
        return None
    mean=[w/count for w in total]
    assert [sum(v*c for v,c in zip(mean,row)) for row in zip(*columns)]==list(rhs)
    return mean


P=Q(1,8)
Z=(Q(0),)*4
SINK=4


def margin(s,i,k):
    """Raw v(own prescribed scale)-v(other scale), without bonus."""
    assert int(s[1]) == k
    if s[0] in 'GD':
        return Q(1)
    return -Q(i==int(s[2])-1)


def strategic(s,i,rival):
    side,scale=rival
    k=int(s[1])
    if s[0]=='D':
        return Q(-1)
    if s[0]=='G':
        return Q(1) if i==0 else -1+side*(2+Q(scale-k,2))
    return -2+side*(3+Q(scale-k,2))


def vec(s,i,prev):
    k=int(s[1]); v=list(Z)
    v[2*i]=strategic(s,i,(int(prev!=0),k))
    v[2*i+1]=margin(s,i,k)
    return tuple(v)


def atom(s,S,seq):
    T=S; g=list(Z)
    for i in seq:
        assert not (T>>i)&1
        g=[a+b for a,b in zip(g,vec(s,i,T))]
        T|=1<<i
    return (s,S,T,tuple(g))


def paths(s):
    stop=(s,0 if s[0]=='D' else 3,SINK,Z)
    if s[0]=='D':
        yield (stop,)
        return
    for i,j in ((0,1),(1,0)):
        p=(atom(s,0,(i,)),atom(s,1<<i,(j,)),stop)
        if s[0]=='G':
            # Static strategic sum globally 0 only if every G unit follows
            # this best order. This restriction is an exact exposure, not
            # a guessed support condition.
            assert sum(g[3][0]+g[3][2] for g in p)==(2 if i==0 else 0)
            if i==0:
                yield p
        else:
            assert sum(g[3][0]+g[3][2] for g in p)==-1
            yield p
            yield (atom(s,0,(i,j)),stop)


def vadd(path):
    return tuple(sum(e[3][r] for e in path) for r in range(4))


def static(states):
    options=[(s,pa) for s in states for pa in paths(s)]
    cols=[tuple(int(t==s) for t in states)+vadd(pa) for s,pa in options]
    sol=average_vertices(cols,(P,)*len(states)+Z)
    assert sol is not None
    acts=defaultdict(Q)
    for w,(_,pa) in zip(sol,options):
        if not w:
            continue
        for e in pa:
            acts[e]+=w
    assert all(w>0 for w in acts.values())
    for r in range(4):
        assert sum(e[3][r]*w for e,w in acts.items())==0
    return acts


def closure(acts,states,reverse):
    inp,out=(2,1) if reverse else (1,2)
    old={(s,SINK if reverse else 0) for s in states}
    while True:
        avail=[e for e in acts if (e[0],e[inp]) in old]
        m=average_vertices([(1,)+e[3] for e in avail],(Q(1),)+Z) if avail else None
        new=old|{(e[0],e[out]) for e,w in zip(avail,m) if w} if m else old
        if new==old:
            return new
        old=new


def macro_check(states):
    g,b1,b2,d=states
    f=static(states)
    endpoints={(s,m) for s,a,b,_ in f for m in (a,b)}
    forward=closure(f,states,False)
    backward=closure(f,states,True)
    # The maximal LP may admit viable moments with unreachable internal
    # places, so the proof only requires an explicit winning support.
    u01=(0,1); u10=(1,0)
    moves=[
        [(atom(g,0,(0,)),P),(atom(b1,0,u01),2*P/3),(atom(b1,0,u10),P/3)],
        [(atom(g,1,(1,)),P),(atom(b2,0,u01),P/3),(atom(b2,0,u10),2*P/3)],
        [((s,0 if s[0]=='D' else 3,SINK,Z),P) for s in states]
    ]
    store=defaultdict(Q,{(s,0):P for s in states})
    for row in moves:
        post=store.copy()
        assert tuple(sum(e[3][r]*w for e,w in row) for r in range(4))==Z
        assert all(e in f for e,w in row)
        for (s,a,b,v),w in row:
            post[s,a]-=w
            assert post[s,a]>=0 and store[s,a]>0
        for (s,a,b,v),w in row:
            post[s,b]+=w
        store=post
    assert {p:w for p,w in store.items() if w}=={(s,SINK):P for s in states}
    used={(s,x) for row in moves for (s,a,b,v),w in row for x in (a,b)}
    assert used<=forward&backward<=endpoints
    # Prune all endpoint-pair classes using the two maximal closures.
    retained={e for e in f if (e[0],e[1]) in forward&backward and
                               (e[0],e[2]) in forward&backward}
    assert len(retained)==len({e for row in moves for e,w in row})
    return len(retained),len(forward),len(backward)


def chart(k,N,sides=(Q(1,5),Q(1,4))):
    g,b1,b2,d=(x.replace('k',str(k)) for x in ('Gk','Bk1','Bk2','Dk'))
    states=(g,b1,b2,d)
    print('scale %d: 4-row atom/closure certificate %s' % (k,macro_check(states)))
    lo=(k,9,0)
    nom={s:defaultdict(Q) for s in states}
    for m,n in product(range(1,N+1),repeat=2):
        nom[g][((k,0,m),(k,1,n))]+=P/(N*N)
    for m in range(1,N+1):
        for s,t in [(b1,0),(b2,1)]:
            a=(k,t,m); b=(k,t,m+1)
            nom[s][a,b]+=P*(2-t)/(3*N)
            nom[s][b,a]+=P*(1+t)/(3*N)
    nom[d][lo,lo]=P

    def bills(pmf,bonus):
        result=defaultdict(lambda: [Q(0),Q(0)])
        for s,law in pmf.items():
            for (a,b),w in law.items():
                for i,lab in enumerate((a,b)):
                    rival=(b,a)[i]
                    # All labels below lo are planned to cross. At inactive
                    # lo use terminal rival action, not raw timestamp.
                    side = int(rival!=lo and (lab==lo or rival[1:]<lab[1:]))
                    bonus_i=bonus[i] if s==g else 0
                    rr=strategic(s,i,(side,rival[0]))
                    ss=margin(s,i,lab[0])
                    row=result[i,lab]
                    row[0]+=w*(rr+bonus_i)
                    row[1]+=w*(ss+bonus_i)
        return result

    raw=bills(nom,(Q(0),Q(0)))
    for i,t,m in product(range(2),range(2),range(2,N+1)):
        assert raw[i,(k,t,m)]==[0,0]
    assert all(raw[i,lo]==[-P,P] for i in range(2))
    tau=Q(1,10)
    pmf={s:dict(law) for s,law in nom.items()}
    pmf[g]={a:(1-tau)*v for a,v in pmf[g].items()}
    pre=bills(pmf,sides)
    reservoir=P*tau/2
    true_cohorts=[]
    for i in range(2):
        eligible=[(l,v) for (j,l),v in pre.items() if j==i and l!=lo]
        funded={}
        other=(k,8,0) if i==0 else (k,-1,0)
        for lab,v in eligible:
            assert min(v[0]-raw[i,lab][0],v[1]-raw[i,lab][1])>=0
            gp=strategic(g,i,(int(i==1),k))+sides[i]
            sp=margin(g,i,k)+sides[i]
            need=max(Q(0),-v[0]/gp,-v[1]/sp)
            funded[lab]=need+reservoir/(8*len(eligible))
        remain=reservoir-sum(funded.values())
        assert remain>0
        funded[k,2,i]=remain
        true_cohorts.append((i,other,funded))
        for lab,w in funded.items():
            pair=(lab,other) if i==0 else (other,lab)
            pmf[g][pair]=pmf[g].get(pair,Q(0))+w
    assert all(sum(law.values())==P for law in pmf.values())
    assert all(tuple(l==(k,9,0) for l in pair)==(state==d,)*2 and
               tuple(l[0] for l in pair)==(k,k) and w>0
               for state,law in pmf.items() for pair,w in law.items())
    tot=bills(pmf,sides)
    for (i,l),row in tot.items():
        assert (row==[-P,P]) if l==lo else min(row)>0
    # Exact reserve product mixture: nominal independent uniforms, and
    # each recipient distribution times a Dirac at safe predecessor/successor.
    recon=defaultdict(Q)
    for m,n in product(range(1,N+1),repeat=2):
        recon[(k,0,m),(k,1,n)]+=P*(1-tau)/(N*N)
    for i,other,funded in true_cohorts:
        assert sum(funded.values())==reservoir
        for l,v in funded.items():
            recon[(l,other) if i==0 else (other,l)]+=v
    assert dict(recon)==pmf[g]
    # If only strategic bonus is given and k==1, positive target-active
    # labels would all require strictly positive scale-1 advantage. Summing
    # all rows before weights are split is impossible: the margin is zero.
    for i in range(2):
        agg=sum(P*margin(s,i,k) for s in (g,b1,b2))
        assert agg==0
    print('scale %d: exact strict threshold/scale rows; charged G support 3, D support 1' % k)


if __name__=='__main__':
    bonuses=(Q(1,6),Q(1,7))
    chart(0,64,bonuses)
    chart(1,80,bonuses)
    # Same bonus vector in both reserve states. As the class is part of
    # each player's own label, joining the two exact PMFs does not change
    # any conditional incentives.
    actions=tuple(product(range(2),repeat=2))
    for k,t,i in product(range(2),('G','D','B'),range(2)):
        state=t+str(k)+('1' if t=='B' else '')
        values=[strategic(state,i,a) for a in actions]
        assert values==sorted(values)
    assert strategic('G1',1,(0,1))==-1
    assert sum(P*margin(s,0,1) for s in ('G1','B11','B12'))==0
    print('strategic-only bonus impossible: active upper scale-1 rows must be strictly positive but sum to zero')
