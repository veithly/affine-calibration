"""Exact closest probability weights on a tiny rational point cloud."""
from fractions import Fraction
from itertools import combinations

def _exact(v):
    if isinstance(v, bool) or not isinstance(v, (Fraction, int)):
        raise TypeError("coordinates must be integers or Fraction objects")
    return Fraction(v)

def _dot(a, b):
    return sum((u*v for u, v in zip(a,b,strict=True)), Fraction())

def _project(rows, rhs, hint):
    # Orthogonalize the linear equations (including their right sides).
    # Columns of rows correspond to free observations on this face.
    basis = []
    for row, target in zip(rows,rhs,strict=True):
        r = row
        for u, t, norm in basis:
            f = _dot(u,r)/norm
            r = [x-f*y for x,y in zip(r,u)]
            target -= f*t
        norm = _dot(r,r)
        if norm:
            basis.append((r,target,norm))
        elif target:
            return None
    out = list(hint)
    for u, t, norm in basis:
        a = (t-_dot(u,hint))/norm
        out = [x+a*y for x,y in zip(out,u)]
    return out

def calibrate(points, target, prior=None, *, max_faces=4095):
    """Return closest nonnegative weights in Euclidean distance or None.

    If the full-space projection is invalid, smaller supports are searched
    exhaustively. An insufficient face budget raises RuntimeError and never
    returns an unverified result. We do not coerce floats to rational numbers.
    """
    if isinstance(max_faces,bool) or not isinstance(max_faces,int) or max_faces<1:
        raise ValueError("max_faces must be a positive integer")
    x = tuple(tuple(map(_exact,p)) for p in points)
    y = tuple(map(_exact,target))
    n = len(x)
    if n == 0 or any(len(p)!=len(y) for p in x):
        raise ValueError("provide matching point and target dimensions")
    q = (Fraction(1,n),)*n if prior is None else tuple(map(_exact,prior))
    if len(q) != n:
        raise ValueError("one prior weight per observation is required")
    rows = [(Fraction(1),)*n, *zip(*x)]
    rhs = [Fraction(1), *y]
    best = None
    value = None
    count = 0
    for size in range(n,0,-1):
        for face in combinations(range(n),size):
            count += 1
            if count>max_faces:
                raise RuntimeError("search budget exhausted")
            f = _project([[row[i] for i in face] for row in rows],rhs,
                         [q[i] for i in face])
            if f is None:
                if size==n:
                    return None
                continue
            if min(f)<0:
                continue
            w = [Fraction()]*n
            for i,u in zip(face,f):
                w[i]=u
            if size==n:
                return tuple(w)
            cost = sum((a-b)**2 for a,b in zip(w,q))
            if value is None or cost<value:
                best, value = tuple(w),cost
    return best
