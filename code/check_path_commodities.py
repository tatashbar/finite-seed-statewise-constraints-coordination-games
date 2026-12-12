#!/usr/bin/env python3
"""Exact small fixtures for arbitrary signed gains in uncharged states.

The fixture oracle enumerates two-actor source/terminal paths and all permissible
path-atom segmentations. Fraction-based vertex enumeration decides actual
support and normalized macro reachability. An independent explicit PMF check
verifies micro-order jitter, reserve strictification, and charged support.
The production theorem uses commodity arc LPs rather than enumeration.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations, product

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


# Atom = (state, initial subset, terminal subset or sink, vector of signed gains).
SINK = -1
ZERO = (Q(0), Q(0))
MODES = ((0, 1), (1, 0))


def gain(state, predecessor):
    if state.startswith('B'):
        return Q(-2 if predecessor == 0 else 1)
    if state == 'G':
        return Q(1)
    if state == 'D':
        return Q(-1)
    raise AssertionError(state)


def atom(s, A, order):
    S = A
    g = list(ZERO)
    for i in order:
        assert not S & (1 << i)
        g[i] = gain(s, S)
        S |= 1 << i
    return (s, A, S, tuple(g))


def plans(s, charge):
    stop = (s, 0 if s == 'D' else 3, SINK, ZERO)
    if s == 'D':
        yield (stop,)
        return
    for i, j in MODES:
        yield (atom(s, 0, (i,)), atom(s, 1 << i, (j,)), stop)
        if s not in charge:
            yield (atom(s, 0, (i, j)), stop)


def endpoints(e):
    s, A, T, _ = e
    return (s, A), (s, T)


def solve_static(priors, charge, allowed):
    states = tuple(priors)
    col, tags = [], []
    for s in states:
        for path in plans(s, charge):
            if not all(e[:3] in allowed for e in path):
                continue
            v = tuple(sum(a[3][i] for a in path) for i in range(2))
            assert sum(v) == (2 if s == 'G' else 0 if s == 'D' else -1)
            col.append(tuple(int(s == other) for other in states) + v)
            tags.append(path)
    # Full adoption in B/G and no adoption in D force total actor gain zero.
    assert 2*priors['G'] == sum(m for s, m in priors.items() if s.startswith('B'))
    sol = average_vertices(col, tuple(priors.values()) + ZERO)
    if sol is None:
        return None
    flow = defaultdict(Q)
    for w, path in zip(sol, tags):
        if w:
            assert w > 0
            for e in path:
                flow[e] += w
    return flow


def closure(flow, mark, reverse=False):
    src, dst = (1, 0) if reverse else (0, 1)
    while True:
        atoms = [e for e in flow if endpoints(e)[src] in mark]
        moments = [(1,) + a[-1] for a in atoms]
        # Columns are normalized to total macro count one. Its nonnegative
        # fiber is bounded and either empty or has vertices. All maximal
        # supported coordinates are positive in the average of its vertices.
        z = average_vertices(moments, (Q(1),) + ZERO) if atoms else None
        extra = {endpoints(e)[dst] for e,w in zip(atoms,z) if w} if z else set()
        if extra <= mark:
            return mark
        mark |= extra


def ledger_state(flow, priors):
    marking = defaultdict(Q)
    gs = [Q(0), Q(0)]
    for e,w in flow.items():
        a,b = endpoints(e)
        marking[a] += w
        marking[b] -= w
        for i in range(2):
            gs[i] += w*e[-1][i]
    assert {p:x for p,x in marking.items() if x} == {
        **{(s,0):m for s,m in priors.items()}, **{(s,SINK):-m for s,m in priors.items()}}
    assert tuple(gs) == ZERO


def decide(priors, charge):
    allowed = {e[:3] for s in priors for p in plans(s, charge) for e in p}
    passes = []
    while True:
        flow = solve_static(priors, charge, allowed)
        if flow is None:
            return False, passes
        ledger_state(flow,priors)
        forward = closure(flow, {(s,0) for s in priors})
        backward = closure(flow, {(s,SINK) for s in priors}, True)
        keep = {a for a in allowed if (a[0],a[1]) in forward & backward and
                                      (a[0],a[2]) in forward & backward}
        passes.append((len(flow),len(forward),len(backward),len(keep)))
        if keep == allowed:
            assert all(p in forward & backward for e in flow for p in endpoints(e))
            return True, passes
        allowed = keep


def check_joint_statewise():
    priors = dict.fromkeys(('B1','B2','G','D'), Q(1,4))
    for charge, truth in [(set(),True),({'B1','D'},True),({'B2','D'},True),
                          ({'B1','B2','D'},False)]:
        result, stats = decide(priors, charge)
        assert result == truth
        print('charge=%s: %s %s' % (','.join(sorted(charge)) or '-',result,stats))
    priors = {'B':Q(1,2), 'G':Q(1,4),'D':Q(1,4)}
    assert decide(priors,{'D'})[0] and not decide(priors,{'B','D'})[0]
    print('one mixed-sign uncharged state works; treating it as charged fails')


def check_finite_chart(K, bonuses, chosen):
    """Actual signals in the two-bad-state separation.

    Nominal macro schedule: first half of charged order pays -1/4 per actor,
    full G grants +1/4; second halves return +1/8 per actor and B uncharged
    whole paths pay -1/8. Charged micros are independent even across actors;
    uncharged atoms share a jitter draw. G reserve is an ordinary product.
    Labels are increasing tuples (macro,micro). (9,0) is the genuine low label.
    """
    other = 'B1' if chosen == 'B2' else 'B2'
    p = Q(1,4)
    priors = dict.fromkeys(('B1','B2','G','D'),p)
    low = (9,0)
    prior_pmf = {s:defaultdict(Q) for s in priors}
    charged_components = []
    for order in MODES:
        i,j = order
        for x,y in product(range(1,K+1), repeat=2):
            labels = [None,None]
            labels[i], labels[j] = (0,x),(1,y)
            prior_pmf[chosen][tuple(labels)] += p/(2*K*K)
        charged_components.append(order)
        for x in range(1,K+1):
            labels=[None,None]
            labels[i], labels[j] = (1,x),(1,x+1)
            prior_pmf[other][tuple(labels)] += p/(2*K)
            labels[i], labels[j] = (0,x),(0,x+1)
            prior_pmf['G'][tuple(labels)] += p/(2*K)
    prior_pmf['D'][(low,low)] = p

    def rows(pmf, bonuses):
        sums = defaultdict(Q)
        for state, table in pmf.items():
            for pair,m in table.items():
                for i in range(2):
                    j=1-i
                    g=gain(state, int(pair[j]<pair[i])*(1<<j))
                    sums[i,pair[i]] += m*(g+(bonuses[i] if state=='G' else 0))
        return sums

    nom = rows(prior_pmf,ZERO)
    # At every interior micro step, both macro bills really are zero.
    for i,t,micro in product(range(2),range(2),range(2,K+1)):
        assert nom[i,(t,micro)] == 0
    assert all(nom[i,low] == -p for i in range(2))
    tau = min(bonuses)/(4*(1+max(bonuses)))
    reserve = p*tau
    prior_pmf['G'] = {pair:(1-tau)*m for pair,m in prior_pmf['G'].items()}
    bills = rows(prior_pmf, bonuses)
    for i in range(2):
        for label,val in [(lab,val) for ((j,lab),val) in bills.items() if j==i and lab!=low]:
            assert val >= nom[i,label]
    marg = []
    for i in range(2):
        active = [lab for ((j,lab),v) in bills.items() if j==i and lab!=low]
        masses = {l:(max(Q(0),-bills[i,l])+reserve/(4*len(active)))/(1+bonuses[i]) for l in active}
        remain = reserve-sum(masses.values())
        assert remain > 0
        masses[(2,0)] = remain
        marg.append(masses)
    for ((la,ma),(lb,mb)) in product(*[list(m.items()) for m in marg]):
        prior_pmf['G'][la,lb] = prior_pmf['G'].get((la,lb),Q(0))+ma*mb/reserve
    assert all(sum(prior_pmf[s].values())==p for s in priors)
    for s,table in prior_pmf.items():
        for pair,v in table.items():
            assert v>0 and (tuple(x==low for x in pair)==(s=='D',s=='D'))
    for (i,lab),b in rows(prior_pmf, bonuses).items():
        assert b == -p if lab == low else b>0
    # Rebuild each charged component independently from its marginals.
    ref = defaultdict(Q)
    for i,j in charged_components:
        m1 = {(i, k):Q(1,K) for k in range(1,K+1)}
        m2 = {(j, k):Q(1,K) for k in range(1,K+1)}
        for (_,x),w1 in m1.items():
            for (_,y),w2 in m2.items():
                label = [None,None]
                label[i], label[j] = (0,x),(1,y)
                ref[tuple(label)] += p*w1*w2/2
    assert dict(ref)==dict(prior_pmf[chosen])
    print('%s charged: K=%d, bonuses=%s, charged seed 2, exact strict adoption in B1/B2/G' %
          (chosen,K,','.join(map(str,bonuses))))


def check_weak_reserve():
    """One i-specific G product computation, genuinely negative empty gain.
    Safe order 0,1: actor 0 gains 0 always, actor 1 gains -2 then +1.
    Own micro-label law arbitrary; collateral counterpart deterministic."""
    tau=Q(1,50)
    bonuses=(Q(1,40),Q(1,30))
    for i in range(2):
        g_i=[]
        # first/last labels are specific to the reservoir cohort.
        for middle,p in [(3,Q(1,5)),(4,Q(2,5)),(5,Q(2,5))]:
            labels=(middle,9) if i==0 else (1,middle)
            assert labels[0]<labels[1]
            g_i.append(tau*p/2*((0,1)[i]+bonuses[i]))
        assert sum(g_i)==tau/2*((0,1)[i]+bonuses[i]) and min(g_i)>0
    assert -2+bonuses[1]<0 # later actor needs the established predecessor
    print('weak-safe G repair works with genuinely negative empty-set gain')


def arcs(order):
    S=0
    for i in order:
        assert not (S>>i)&1
        T=S|(1<<i)
        yield S,T,i
        S=T
    assert S==15


def check_commodity_recombination():
    # One endpoint commodity; the two hidden paths share intermediate subset
    # {0,1}. Their sum does not intrinsically identify the original path pair.
    supplied=((0,1,2,3),(1,0,3,2))
    F=defaultdict(Q)
    for path in supplied:
        for edge in arcs(path):
            F[edge]+=Q(1,2)

    def balance(f):
        B=defaultdict(Q)
        for (s,t,i),w in f.items():
            assert not(s>>i)&1 and t==s|(1<<i) and w>=0
            B[s]+=w; B[t]-=w
        return {s:w for s,w in B.items() if w}

    assert balance(F)=={0:1,15:-1}
    support={p for p in permutations(range(4)) if all(F.get(e,0)>0 for e in arcs(p))}
    assert support==set(supplied)|{(0,1,3,2),(1,0,2,3)}
    extracted=support-set(supplied)
    for p in extracted:
        for e in arcs(p):
            F[e]-=Q(1,2)
    assert all(w==0 for w in F.values())
    # Commodity only consumes its start, not the internal visit to subset 3.
    assert any(3 in [t for _,t,_ in arcs(p)] for p in extracted)
    print('one loopless 4-actor commodity supports four orders, including two implicit recombinations')


def check_sharp_macro_threshold():
    # B mass q, each B cohort exits at charges (-a,+b) in some order.
    # Symmetric orientation halves: all actor amounts are identical, so
    # the aggregate ledger suffices for each actor individually.
    a,b,q=Q(2),Q(1),Q(1,2)
    for u,expect in [(q/16,4),(q/16-Q(1,1024),5),(q/2,1),(q,0)]:
        charge=q-u
        first=0
        prev=0
        left_un=u
        k=0
        available=(a-b)*q
        while first < charge:
            # Available G credit initially, then second-mover credit. Spend
            # unused credit on full uncharged opposite-order pairs.
            x=min(charge-first,available/a)
            y=(available-a*x)/(a-b)
            assert 0<=y<=left_un
            left_un -= y
            first += x
            prev=x
            available=b*prev
            k += 1
        if k == 0:
            assert left_un==q and available==(a-b)*q
        assert available==(a-b)*left_un
        assert k==expect
        assert charge<=q*(1-(b/a)**k)
        if k:
            assert charge>q*(1-(b/a)**(k-1))
    print('sharp geometric macro-date thresholds verified at endpoints and just across a boundary')


if __name__=='__main__':
    check_commodity_recombination()
    check_joint_statewise()
    check_finite_chart(64,(Q(1,5),Q(1,4)),'B1')
    check_finite_chart(100,(Q(1,8),Q(1,6)),'B2')
    check_weak_reserve()
    check_sharp_macro_threshold()
