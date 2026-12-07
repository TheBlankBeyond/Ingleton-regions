"""Interval proof of failure of the calibrated single-parameter score family.

Requires python-flint. Tested with python-flint 0.9.0; if the campaign's
installation is available, run with
python score_obstruction.py.
"""
from flint import arb, ctx

ctx.prec = 192
O=arb(1); H=O/2; ln2=arb(2).log()
alpha=arb(199)/200; beta=arb(501)/1000
q0=O-H/beta; r0=O-H/alpha

def deficit(q):
    if q==0 or q==1: return O if q==1 else O
    return O+(q*q.log()+(O-q)*(O-q).log())/ln2

def ddef(q): return (q/(O-q)).log()/ln2

aq=deficit(q0); ar=deficit(r0)
ma=O-beta+beta*aq; mb=O-alpha+alpha*ar
joint=[arb(3)/2-alpha-beta,alpha-H,beta-H,H]
product=[(O-beta)*(O-alpha),(O-beta)*alpha,beta*(O-alpha),beta*alpha]
lr=[(a/b).log() for a,b in zip(joint,product)]
N=lr[0]+lr[3]-lr[1]-lr[2]
D0=(((O-q0)*(O-r0))/(q0*r0)).log()
D1=-(2*q0-O)-(2*r0-O)
assert N>0 and D0>0 and D1>0

def base(q,r,j):
    return 2*(q if j else O-q)*(r if j else O-r)

def J(q,r,j):
    return (2*q-O)*(j-q)+(2*r-O)*(j-r)

def residual(t,axis,probe):
    # t=1/(1+d); s and v=d*s have continuous limits at t=0.
    den=D0*t+D1*(O-t)
    s=N*t/den; v=N*(O-t)/den
    cu=(lr[0]-lr[2]-s*(base(O,O,1).log()-base(q0,O,1).log())
        -v*(J(O,O,1)-J(q0,O,1)))/(O-aq)
    cv=(lr[0]-lr[1]-s*(base(O,O,1).log()-base(O,r0,1).log())
        -v*(J(O,O,1)-J(O,r0,1)))/(O-ar)
    def K(q,r,j):
        return (s*base(q,r,j).log()+v*J(q,r,j)+cu*(deficit(q)-ma)+cv*(deficit(r)-mb)).exp()
    def Kprime(q,r,j,axis):
        w=q if axis==0 else r
        c=cu if axis==0 else cv
        return K(q,r,j)*(s*(j/w-(1-j)/(O-w))+v*(2*j+1-4*w)+c*ddef(w))
    if axis==0:
        a=q0
        def F(z):
            return (O-alpha)*K(z,O,1)+alpha*K(z,r0,int(z+r0>1))
        val=F(a); at1=F(O)
        der=(O-alpha)*Kprime(a,O,1,0)+alpha*Kprime(a,r0,0,0)
    else:
        a=r0
        def F(z):
            return (O-beta)*K(O,z,1)+beta*K(q0,z,int(q0+z>1))
        val=F(a); at1=F(O)
        der=(O-beta)*Kprime(O,a,1,1)+beta*Kprime(q0,a,0,1)
    A=deficit(a); Ad=ddef(a)
    lam=(at1-val-(O-a)*der)/(O-A-(O-a)*Ad)
    return val+(probe-a)*der+lam*(deficit(probe)-A-(probe-a)*Ad)-F(probe)

def certify(axis,probe,lo,hi,level):
    todo=[(lo,hi,0)]
    checked=0
    maxlevel=0
    while todo:
        left,right,k=todo.pop()
        t=arb((left+right)/2,(right-left)/2)
        v=residual(t,axis,probe)
        if not v<0:
            if k>=level:
                print('failed box',axis,'t=',t,'residual=',v)
                return False
            mid=(left+right)/2
            todo.extend([(left,mid,k+1),(mid,right,k+1)])
        else:
            checked+=1
            maxlevel=max(maxlevel,k)
    print('certified axis',axis,'probe',probe,'range',lo,hi,'boxes',checked,'maxlevel',maxlevel)
    return True

if __name__=='__main__':
    # d>=3: axis 0, q=1/10; 0<=d<=3: axis 1, r=24/25.
    assert certify(0,O/10,arb(0),O/4,24)
    assert certify(1,arb(24)/25,O/4,O,24)
