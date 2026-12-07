"""Exploratory high-precision examples of the exact-entropy AND and OR tables."""
import mpmath as mp

mp.mp.dps = 235

def entropy(x):
    return -mp.fsum(t*mp.log(t) for t in (x, 1-x) if t)

def inverse_increasing(function, target, lo, hi):
    for _ in range(730):
        mid=(lo+hi)/2
        if function(mid)<target:
            lo=mid
        else:
            hi=mid
    return (lo+hi)/2

def information(c,d,joint):
    actual=(joint,c-joint,d-joint,1-c-d+joint)
    products=(c*d,c*(1-d),(1-c)*d,(1-c)*(1-d))
    return mp.fsum(x*mp.log(x/y) for x,y in zip(actual,products) if x)

threshold=inverse_increasing(entropy,1/mp.e,mp.mpf('0'),mp.mpf('.5'))
print("Lower first-order threshold",mp.nstr(threshold,25))
for p in (mp.mpf(10)**-k for k in (5,20,80,160)):
    for theta in (mp.mpf('.05'),threshold,mp.mpf('.2'),mp.mpf('.5')):
        h=entropy(p)
        a,b=(inverse_increasing(lambda t:t*entropy(p/t),s*h,p,mp.mpf(1)) for s in (theta,1-theta))
        f,g=(inverse_increasing(lambda t:entropy(p*t)-p*entropy(t),s*h,mp.mpf(0),mp.mpf(1)) for s in (1-theta,theta))
        print(*(mp.nstr(x,15) for x in (p,theta,information(a,b,p)/p,information(p*f,p*g,p*(f+g-1))/p,min(entropy(theta),1/mp.e))))
