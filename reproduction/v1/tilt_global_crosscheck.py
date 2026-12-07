"""Independent Arb cover using a cubic transform and the class-one wedge."""
from collections import Counter
from functools import lru_cache

from flint import arb, ctx

from matched_contact_arb import verify_local_features
from tilt_candidate import simple_candidate
from tilt_exact import default_features, deficit

ONE = arb(1)
ZERO = arb(0)


def q_at(t):
    return t**3/(t**3+(1-t)**3)


def log_times_square(x, left, right):
    # The lower bound when left=0 uses -t log(t) <= 1.
    if left == 0:
        return (-right).union(ZERO)
    return x*x*x.log()


def positive_power(endpoint0, endpoint1, exponent):
    low = ZERO if endpoint0 == 0 else endpoint0**exponent
    high = ZERO if endpoint1 == 0 else endpoint1**exponent
    return low.union(high)


def crosscheck(tilt, beta, radii):
    corner, mixed, interior = map(arb,radii)
    s,c,d = tilt.power,tilt.entropy_coefficient,tilt.class_coefficient
    scale = 2**s*(-c).exp()
    if not (3*s > 1 and d>=0):
        raise ArithmeticError("Endpoint derivative or wedge condition failed")

    @lru_cache(maxsize=50000)
    def cell_axis(index, level, is_midpoint=False):
        n = 2**level
        left,right = arb(index)/n,arb(index+1)/n
        if is_midpoint:
            left = right = (left+right)/2
        t = left.union(right)
        v = (1-right).union(1-left)
        denom = t**3+v**3
        qlo,qhi = q_at(left),q_at(right)
        q = qlo.union(qhi)
        rem = (1-qhi).union(1-qlo)
        f = deficit(qlo).union(deficit(qhi))
        if left<ONE/2 and right>ONE/2:
            f = f.union(ZERO)
        qp = 3*(t*v)**2/denom**2
        fp = 9*(v**2*log_times_square(t,left,right)
                -t**2*log_times_square(v,1-right,1-left))/(denom**2*arb.const_log2())
        u,up = 2*q-1,2*qp
        root = positive_power(left,right,3*s)/denom**s
        rootp = 3*s*positive_power(left,right,3*s-1)*v**2/denom**(s+1)
        log_factor = s*d*u*rem+c*f
        factor = log_factor.exp()
        factorp = factor*(s*d*(up*rem-u*qp)+c*fp)
        values = ONE,f,u,u*f,f-ONE/2,u*u,u**4,u*f*f,root*factor
        derivatives = ZERO,fp,up,up*f+u*fp,fp,2*u*up,4*u**3*up,up*f*f+2*u*f*fp,rootp*factor+root*factorp
        return qlo,qhi,values,derivatives

    def bilinear(x,y):
        return (beta[0]*x[0]*y[0]
                +beta[1]*(x[1]*y[0]+x[0]*y[1])
                +beta[2]*x[1]*y[1]
                +beta[3]*x[2]*y[2]
                +beta[4]*(x[3]*y[2]+x[2]*y[3])
                +beta[5]*(x[4]*y[5]+x[5]*y[4])
                +beta[6]*(x[4]*y[6]+x[6]*y[4])
                +beta[7]*(x[7]*y[2]+x[2]*y[7])
                -scale*x[8]*y[8])

    def enclosed(q0,q1,r0,r1):
        t = tilt.q0
        if q0>=1-corner and r0>=1-corner:
            return True
        if r0>=1-mixed and q0>=t-mixed and q1<=t+mixed:
            return True
        return q0>=1-t-interior and q1<=1-t+interior and r0>=1-t-interior and r1<=1-t+interior

    stack = [(i,j,4,4) for i in range(16) for j in range(16)]
    count = Counter()
    top = 0
    while stack:
        i,j,lx,ly = stack.pop()
        nx,ny = 2**lx,2**ly
        if i*ny >= (j+1)*nx or (i+1)*ny+(j+1)*nx <= nx*ny:
            count["outside"] += 1
            continue
        top = max(top,lx,ly)
        q0,q1,X,DX = cell_axis(i,lx)
        r0,r1,Y,DY = cell_axis(j,ly)
        if enclosed(q0,q1,r0,r1):
            count["local"] += 1
            continue
        if bilinear(X,Y)>0:
            count["interval"] += 1
            continue
        x_mid = cell_axis(i,lx,True)[2]
        y_mid = cell_axis(j,ly,True)[2]
        midpoint_gap = bilinear(x_mid,y_mid)
        loss = bilinear(DX,Y).abs_upper()/(2*nx)+bilinear(X,DY).abs_upper()/(2*ny)
        if midpoint_gap>loss:
            count["mean_value"] += 1
            continue
        if min(lx,ly)>=45:
            raise ArithmeticError(f"Unverified rectangle {i,j,lx,ly}")
        count["split"] += 1
        if lx<=ly:
            stack.extend(((2*i,j,lx+1,ly),(2*i+1,j,lx+1,ly)))
        else:
            stack.extend(((i,2*j,lx,ly+1),(i,2*j+1,lx,ly+1)))
    print("Independent class-one wedge coverage:",dict(count),"max depth",top,flush=True)
    return count


if __name__ == "__main__":
    ctx.prec = 160
    tilt, beta = simple_candidate()
    radii = ("0.0005","0.005","0.005")
    if not all(x[0] for x in verify_local_features(tilt,beta,radii,default_features).values()):
        raise ArithmeticError("Local obligations failed")
    crosscheck(tilt,beta,radii)
