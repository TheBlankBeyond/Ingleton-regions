"""Exact rational interval verification of three negative directions.

Benchmarks have lambda=mu=1/2 and K1/K0=1.  The square-mask prior
is generally not fair. No floating computation is used in the verification;
All candidate vectors are hard-coded and checked with fractions and
inclusion-preserving interval operations; no numerical library is required.
"""
from fractions import Fraction as F

class I:
 def __init__(self,a,b=None): self.a=F(a); self.b=self.a if b is None else F(b); assert self.a<=self.b
 def __add__(x,y):
  if not isinstance(y,I): y=I(y)
  return I(x.a+y.a,x.b+y.b)
 __radd__=__add__
 def __neg__(x): return I(-x.b,-x.a)
 def __sub__(x,y): return x+(-y if isinstance(y,I) else -F(y))
 def __rsub__(x,y): return -x+y
 def __mul__(x,y):
  if not isinstance(y,I): y=I(y)
  t=(x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b);return I(min(t),max(t))
 __rmul__=__mul__
 def __truediv__(x,y):
  if not isinstance(y,I): y=I(y)
  assert y.a>0 or y.b<0
  return x*I(1/y.b,1/y.a)
 def scale_down(x,den=10**24):
  a=x.a.numerator*den//x.a.denominator; b=-(-x.b.numerator*den//x.b.denominator)
  return I(F(a,den),F(b,den))
 def __repr__(x):return f'[{float(x.a):.12g}, {float(x.b):.12g}]'

def atan_interval(n,terms):
 z=F(1,n); s=F(0)
 for j in range(terms):s+=(-1)**j*z**(2*j+1)/F(2*j+1)
 t=(-1)**terms*z**(2*terms+1)/F(2*terms+1)
 return I(min(s,s+t),max(s,s+t))

pi=16*atan_interval(5,25)-4*atan_interval(239,8)
# Taylor remainder bracket; all angles lie in [0,pi/2].
def series(x,which,terms):
 s=F(0); k=0 if which=='sin' else 1
 # each term x^(2j+1)/(2j+1)! for sine or x^(2j)/(2j)! for cosine
 import math
 for j in range(terms):
  d=2*j+(which=='sin');s+=(-1)**j*x**d/F(math.factorial(d))
 d=2*terms+(which=='sin'); t=(-1)**terms*x**d/F(math.factorial(d))
 return I(min(s,s+t),max(s,s+t))

def trig(mult,den,which):
 if mult==0:return I(0 if which=='sin' else 1)
 if 2*mult==den:return I(1 if which=='sin' else 0)
 x=pi*F(mult,den)
 if which=='sin': return I(series(x.a,which,20).a,series(x.b,which,20).b).scale_down()
 return I(series(x.b,which,20).a,series(x.a,which,20).b).scale_down()

def test(family,m):
 L=2*m if family=='rect' else 2*m+1
 n=m+1; nc=m if family=='rect' else m+1
 # delta = pi/(2L), alpha_i=2i delta, beta_j=(2j−1)delta.
 P=[];A=[]
 for i in range(n):
  for jj in range(nc):
   j=jj+1; a=int(j<=i);A.append(a)
   row=F(1,L) if i==0 or (family=='rect' and i==m) else F(2,L)
   col=F(1,L) if family=='square' and j==m+1 else F(2,L)
   alpha=trig(i,L,'sin' if a else 'cos')
   beta=trig(2*j-1,2*L,'cos' if a else 'sin')
   P.append((row*col*L*trig(1,2*L,'sin')*alpha*beta).scale_down())
 assert all(v.a>0 for v in P)
 N=len(A);row=[i for i in range(n) for j in range(nc)];col=[j for i in range(n) for j in range(nc)]
 partitions=[]
 for labels in (row,col,[2*row[z]+A[z] for z in range(N)],[2*col[z]+A[z] for z in range(N)]):
  partitions.append([[z for z in range(N) if labels[z]==a] for a in sorted(set(labels))])
 directions={
 ('square',2): [[301518,-237003,243624],[570916,-4977,192230],[0,-339541,0],[-288343,125278,635370],[0,823501,0],[-570916,-4977,-192230],[0,-250556,0],[288343,125278,-635370],[-301518,-237003,-243624]],
 ('rect',3): [[-131155,184511,-174222],[-378225,204584,22482],[-158135,275725,-371661],[374855,-138290,-110502],[-109986,-344723,559730],[402647,-458387,74172],[402647,458387,74172],[-109986,344723,559730],[374854,138290,-110501],[-158135,-275725,-371661],[-378225,-204584,22482],[-131156,-184511,-174221]],
 ('square',3): [[-154512,130212,-132890],[-384173,211699,-29504],[-385538,61711,-406691],[0,300173,0],[201148,-218249,13471],[-181420,-203787,450667],[0,-699842,0],[385538,61711,406691],[326380,127978,-335842],[0,265743,0],[181420,-203787,-450667],[384173,211699,29504],[0,-85201,0],[-326380,127978,335842],[-201148,-218249,-13471],[154512,130211,132890]]}
 W=directions[family,m]
 assert len(W)==N
 for k in range(3):
  for a in (0,1): assert sum(W[z][k] for z in range(N) if A[z]==a)==0
 def gram(x,y):
  out=I(0)
  for z in range(N):out+=I(F(int(x[z])*int(y[z])))/P[z]
  for part in partitions:
   for inds in part:
    v=sum(int(x[i]) for i in inds);w=sum(int(y[i]) for i in inds)
    out-=I(F(v*w,2))/sum((P[i] for i in inds),I(0))
  return out*F(1,10**12)
 # Negative definiteness of Gram via positive definiteness of -Gram.
 G=[[-gram([w[i] for w in W],[w[j] for w in W]) for j in range(3)] for i in range(3)]
 d1=G[0][0];d2=G[0][0]*G[1][1]-G[0][1]*G[1][0]
 d3=G[0][0]*(G[1][1]*G[2][2]-G[1][2]*G[2][1])-G[0][1]*(G[1][0]*G[2][2]-G[1][2]*G[2][0])+G[0][2]*(G[1][0]*G[2][1]-G[1][1]*G[2][0])
 bounds={('square',2):('1.4318','.8836','.3225'),('rect',3):('1.6128','1.1484','.5654'),('square',3):('2.3038','2.2364','1.4076')}
 assert all(d.a>F(bound) for d,bound in zip((d1,d2,d3),bounds[family,m])),(d1,d2,d3)
 print('\n',family,m, 'size',n,nc, 'prior1',sum((P[i] for i in range(N) if A[i]),I(0)), 'three principal minors',d1,d2,d3)
 print('integer directions (columns), divided by 1000000:')
 for w in W: print(w)

for family,m in [('square',2),('rect',3),('square',3)]:test(family,m)
