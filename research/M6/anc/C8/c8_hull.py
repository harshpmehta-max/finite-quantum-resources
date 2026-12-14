"""Exact normalized volume of a polytope contained in the all-one certificate chamber."""
from itertools import combinations
import sympy as s
import numpy as np
from scipy.spatial import ConvexHull
r=s.Rational
points=[(1,0,0,0),(0,0,1,0),(0,0,0,1),(2,1,3,2),(4,1,2,2)]
for v in (r(1,3),r(1,2),r(2,3)):
    points.append(((1+v)/v,1,1,2/(1-v)))
w=[s.Matrix([r(x)/sum(t) for x in t[:3]]) for t in points]
src=sum(w,s.zeros(3,1))/len(w)
simplices=ConvexHull(np.array([list(x) for x in w],float)).simplices
planes=set();edges={};vol=0
for i,j,k in simplices:
    n=(w[j]-w[i]).cross(w[k]-w[i]);h=[n.dot(x-w[i]) for x in w]
    assert any(h) and (min(h)>=0 or max(h)<=0)
    planes.add(tuple(i for i,q in enumerate(h) if q==0))
    for e in combinations(sorted([i,j,k]),2):edges[e]=edges.get(e,0)+1
    vol+=abs(n.dot(src-w[i]))
actual=set()
for i,j,k in combinations(range(len(w)),3):
    n=(w[j]-w[i]).cross(w[k]-w[i]);h=[n.dot(x-w[i]) for x in w]
    if any(h) and (min(h)>=0 or max(h)<=0):actual.add(tuple(i for i,q in enumerate(h) if q==0))
assert planes==actual and set(edges.values())=={2}
# Independent volume using planar convex-hull polygon cross sections on each face.
vol2=0
for face in actual:
    pts=[w[i] for i in face]
    f=sum(pts,s.zeros(3,1))/len(pts)
    for i,j in combinations(range(len(pts)),2):
        n=(pts[j]-pts[i]).cross(f-pts[i])
        if n==s.zeros(3,1):continue
        hs=[n.dot((pts[j]-pts[i]).cross(q-pts[i])) for q in pts]
        if min(hs)<0 and max(hs)>0:continue
        zeros=[k for k,h in enumerate(hs) if not h]
        if any((pts[k]-pts[i]).dot(pts[k]-pts[j])>0 for k in zeros):continue
        vol2+=abs(n.dot(f-src))
assert vol2==vol and vol>r(101,648)
print('normalized certified hull volume',vol,'facets',actual)
