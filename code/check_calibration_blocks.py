"""Exact checks for the lower-endpoint calibration and the side-only tie."""
from fractions import Fraction as F

# One actor, two distinct lower endpoints and a common intended upper action.
prior = {0: F(1, 2), 1: F(1, 4), 2: F(1, 4)}
rows = {0: (F(1), F(1), -F(1), -F(2)),
        1: (F(0), F(0), F(2), F(1)),
        2: (F(0), F(0), F(2), F(1))}
for s in [F(1, 10), F(1, 1000), F(1, 10**6)]:
    tau = s / 10
    v = dict(rows)
    v[1] = (s, F(0), 2 + 2*s, F(1))
    v[2] = (F(0), s, 2 + 2*s, F(1))
    for l in [0, 1]:
        nominal = [prior[0]/2, prior[1]*(1-tau)/2, prior[2]*(1-tau)/2]
        assert sum(nominal[t]*(v[t][l]-v[t][1-l]) for t in [0,1,2]) == 0
        actual = nominal.copy()
        actual[l+1] += prior[l+1]*tau
        assert sum(actual[t]*(v[t][l]-v[t][1-l]) for t in [0,1,2]) == s*tau/4
        assert sum(actual[t]*(v[t][2]-v[t][l]) for t in [0,1,2]) > 0
        assert sum(actual[t]*(v[t][2]-v[t][3]) for t in [0,1,2]) > 0
    for t in [0, 1, 2]:
        p_labels = [F(1,2),F(1,2)] if t==0 else [
            (1-tau)/2+tau*(l==t-1) for l in [0,1]]
        assert sum(p_labels)==1 and min(p_labels)>0
    print(f"s={s}: exact upper action 2 in all states; strict lower, upper and threshold rows")

# With aligned menus and scale margin -1,+1, upper scale 1 everywhere
# implies aggregate side score zero. Strict preference over scale 0 in
# each used label would give a strictly positive aggregate instead.
assert -F(1,2)+F(1,2)==0
assert -F(1,2)+F(1,2)*(1+F(1,100))>0
print("PASS: clone cancellation, strict repaired rows, and the strategic-only side tie")
