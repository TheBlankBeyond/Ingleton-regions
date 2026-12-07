"""Rigorously recheck any negative floating-point gaps using exact decimals and Arb."""
import argparse
from collections import Counter
from decimal import Decimal
from fractions import Fraction
import json
from pathlib import Path

from flint import arb, ctx, fmpq

MASK_LENGTHS = {'2x3': (1,2), '3x3': (0,1,2), '3x4': (1,2,3), '4x4': (0,1,2,3)}


def entropy(values):
    return -sum((v*v.log() for v in values if not v.is_zero()), arb(0))


def coordinate(mu):
    return entropy((arb(1)/2,mu))-entropy((arb(1)/2+mu,))


def invert(value):
    lo, hi = fmpq(0), fmpq(1,2)
    for _ in range(ctx.prec-15):
        mid = (lo+hi)/2
        x = coordinate(arb(mid))
        if x < value:
            lo = mid
        elif x > value:
            hi = mid
        else:
            break
    return arb(lo).union(arb(hi))


def certified_gap(data):
    lengths = MASK_LENGTHS[data['mask']]
    source = [[Fraction(str(value)) for value in row] for row in data['table']]
    tot = [sum((value for i,row in enumerate(source) for j,value in enumerate(row)
                if (j<lengths[i])==a), Fraction(0)) for a in (False,True)]
    table = []
    for i,row in enumerate(source):
        cells = []
        for j,value in enumerate(row):
            q = value / (2*tot[j<lengths[i]])
            cells.append(arb(fmpq(q.numerator,q.denominator)))
        table.append(cells)
    parts = [[[value if (j<lengths[i])==a else arb(0) for j,value in enumerate(row)]
              for i,row in enumerate(table)] for a in (False,True)]
    rows = [sum(row) for row in table]
    cols = list(map(sum, zip(*table)))
    x = entropy(sum(row) for part in parts for row in part) - entropy(rows)
    y = entropy(sum(col) for part in parts for col in zip(*part)) - entropy(cols)
    z = entropy(rows)+entropy(cols)-entropy(value for row in table for value in row)
    mu, nu = map(invert, (x,y))
    a, b = arb(1)/2+mu, arb(1)/2+nu
    if a*b > arb(1)/2:
        return 'zero-plateau',z
    if not a*b < arb(1)/2:
        return 'frontier-unresolved',None
    witness = entropy((a,1-a))+entropy((b,1-b))-entropy((arb(1)/2,mu,nu,arb(1)/2-mu-nu))
    gap = z-witness
    tag = ('positive' if gap>0 else 'NEGATIVE' if gap<0 else 'sign-unresolved')
    return tag,gap


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs',nargs='+',type=Path)
    parser.add_argument('--bits',type=int,default=512)
    args = parser.parse_args()
    ctx.prec = args.bits
    counts = Counter()
    for path in args.inputs:
        for number,line in enumerate(path.open(),1):
            data = json.loads(line,parse_float=Decimal)
            if data.get('gap',0)>=0:
                continue
            tag,gap = certified_gap(data)
            counts[tag]+=1
            print(path.name,number,data['profile'],data['index'],tag,str(gap),flush=True)
    print('TOTAL',dict(counts),flush=True)


if __name__ == '__main__':
    main()
