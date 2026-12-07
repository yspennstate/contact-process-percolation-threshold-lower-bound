"""Exact transfer-row counts and upper bounds on skeleton growth."""
from collections import Counter

STEPS = [(v,w) for v in range(-3,4) for w in range(-3,4)
         if max(abs(v),abs(w))==3 and min(abs(v),abs(w))<=2]


def add(p,q):
    return p[0]+q[0], p[1]+q[1]


def separated(p,q):
    return max(abs(p[0]-q[0]),abs(p[1]-q[1]))>=3


if __name__=="__main__":
    print("previous transverse offset 0,1,2 versus new transverse offset:")
    matrix = []
    for k in range(3):
        cur=(3,k)
        allowed = [w for w in STEPS if separated((0,0),add(cur,w))]
        counts = Counter(min(abs(x),abs(y)) for x,y in allowed)
        matrix.append([counts[i] for i in range(3)])
        print(matrix[-1])
    # Integer Collatz bound from the ratio of adjacent matrix powers.
    v = [1,1,1]
    for _ in range(12):
        new=[sum(x*y for x,y in zip(row,v)) for row in matrix]
        v=new
    new=[sum(x*y for x,y in zip(row,v)) for row in matrix]
    from fractions import Fraction
    bound=max(Fraction(n,old) for n,old in zip(new,v))
    print("exact upper bound on Perron root", bound, "sufficient p <",float(1/bound))
