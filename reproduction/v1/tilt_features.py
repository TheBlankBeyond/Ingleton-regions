"""Symmetric valid mean-zero posterior features, supporting scalar/array/Jet inputs.

Inputs u,v are posterior signed means and a,b are their binary entropy deficits.
At a fair-bit midpoint E[u]=E[v]=0 and E[a]=E[b]=1/2, with independent u,v.
Only features 0,1,2 have nonzero constrained expectation, equal to 1,1,1/4.
"""
def features(u,v,a,b):
 return [1+0*a,a+b,a*b,u*v,u*v*(a+b),(a-.5)*v*v+(b-.5)*u*u,(a-.5)*v**4+(b-.5)*u**4,u*v*(a*a+b*b),(a-.5)*v**6+(b-.5)*u**6,(a-.5)*v**8+(b-.5)*u**8,u*v*(a**3+b**3),u*v*(a**4+b**4),(a-.5)*v**10+(b-.5)*u**10,u*v*(a**5+b**5)] + [(a-.5)*b**k+(b-.5)*a**k for k in range(2,9)]
