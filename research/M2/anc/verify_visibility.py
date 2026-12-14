"""Independently certify the visibility with integers and rational enclosures.

Run with Python 3.8+ alongside factor.json. The cone witness is independent
of the algebraic four-unitary proof. No search or SDP solver is needed.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import json

def inverse(word):
    return tuple(-x for x in reversed(word))

def trace_word(word):
    reduced = []
    for x in word:
        if reduced and reduced[-1] == -x:
            reduced.pop()
        else:
            reduced.append(x)
    while reduced and reduced[0] == -reduced[-1]:
        reduced = reduced[1:-1]
    return min((tuple(reduced[i:] + reduced[:i]) for i in range(len(reduced))), default=())

def trace_variable(word):
    a, b = trace_word(word), trace_word(inverse(word))
    return (a, 1) if a <= b else (b, -1)

scale = 10**65
sqrt_low = F(isqrt(2*scale**2), scale)
sqrt_high = sqrt_low + F(1,scale)
assert sqrt_low**2 < 2 < sqrt_high**2

def interval(a,b):
    ends = [a+b*x for x in (sqrt_low,sqrt_high)]
    return min(ends), max(ends)

def cubic(t):
    return interval(t**3-4*t*t+4, t**3-2*t)

def decimal(x, places, upper=False):
    scale = 10**places
    n = -((-x.numerator*scale)//x.denominator) if upper else (x.numerator*scale)//x.denominator
    return f"{n//scale}.{n%scale:0{places}d}"

low, high = F(89,100), F(9,10)
assert cubic(low)[0]>0 and cubic(high)[1]<0
for _ in range(140):
    mid = (low+high)/2
    left,right = cubic(mid)
    if left>0:
        low=mid
    else:
        assert right<0
        high=mid
print("Cubic enclosure:",decimal(low,32),decimal(high,32,True))

letters = (-3,-2,-1,1,2,3)
words = [()] + [(x,) for x in letters] + [(x,y) for x,y in product(letters,repeat=2) if x!=-y]
factor = json.loads(Path(__file__).with_name("factor.json").read_text())
assert len(factor)==len(words)==37 and all(len(row)==33 for row in factor)
assert all(type(a) is int and type(b) is int for row in factor for a,b in row)

# Coefficients of the real and imaginary parts of each unknown normalized trace.
coeff = defaultdict(lambda:[0,0])
for i, a in enumerate(words):
    for j,b in enumerate(words):
        key,orient = trace_variable(inverse(a)+b)
        real=imag=0
        for (x,y),(u,v) in zip(factor[j],factor[i]):
            real += x*u+y*v
            imag += y*u-x*v
        coeff[key][0] += real
        coeff[key][1] -= orient*imag
constant,unused=coeff.pop(())
assert unused==0 and constant>0
# Twice the ray slope = rational_part + radical_part * sqrt(2).
# For each entry list real ordinary/radical and imaginary ordinary/radical.
measured = [((1,),0,0,0,0),((2,),0,1,0,0),((3,),0,0,0,1),
            ((-1,2),0,1,0,0),((-1,3),0,1,0,0),((-2,3),1,0,1,0)]
rational_part=radical_part=0
for word, r0,r1,i0,i1 in measured:
    key,orient=trace_variable(word)
    a,b=coeff.pop(key)
    rational_part+=a*r0+b*i0*orient
    radical_part+=a*r1+b*i1*orient
slack=sum(abs(a)+abs(b) for a,b in coeff.values())
slope_high=interval(rational_part,radical_part)[1]/2
assert slope_high<0
dual_upper=(constant+slack)/(-slope_high)
assert high < dual_upper < F("0.893866118273")
print("Integer Gram factor: 37 words, 33 columns")
print("Independent 37-word tracial upper bound:",decimal(dual_upper,16,True))

# Endpoints for the elementary phases in the explicit attaining measure.
wlow=low**2*(2+sqrt_low)/4
whigh=high**2*(2+sqrt_high)/4
assert F(1,2)<wlow<whigh<1 and high**2*(2-sqrt_low) < 8*(1-whigh)**2
print("Weight enclosure:",decimal(wlow,30),decimal(whigh,30,True))

# Irreducibility of the primitive weight polynomial modulo 5 (Rabin criterion).
def trim(a):
    while a and a[-1]%5==0:
        a.pop()
    return [x%5 for x in a]
def rem(a,b):
    a=trim(a[:])
    while len(a)>=len(b):
        c=a[-1]*pow(b[-1],-1,5)%5
        for j,t in enumerate(b):
            a[len(a)-len(b)+j]-=c*t
        a=trim(a)
    return a
def mul(a,b,mod):
    c=[0]*(len(a)+len(b))
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j]+=x*y
    return rem(c,mod)
def power_x(n,mod):
    x=[0,1]; out=[1]
    while n:
        if n%2: out=mul(out,x,mod)
        x=mul(x,x,mod); n//=2
    return out
def gcd(a,b):
    while b:
        a,b=b,rem(a,b)
    return trim([c*pow(a[-1],-1,5) for c in a])
mod=trim([1,-20,106,-204,156,-40,2])
assert power_x(5**6,mod)==[0,1]
for k in (2,3):
    a=power_x(5**k,mod); a+= [0]*max(0,2-len(a));a[1]-=1
    assert gcd(mod,trim(a))==[1]
print("Primitive weight polynomial: degree six, irreducible modulo five")

