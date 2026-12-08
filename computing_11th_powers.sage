# FIRST, WE COMPUTE 11th POWERS UP TO LARGE n
from sage.all import *

def get_sequence_coeffs(p):
    K = QuadraticField(5, 'a'); a = K.gen()
    Z5 = K.order(a)
    u = (1 + a)/2          # fundamental unit, norm -1
    eps = 2 + a            # u^3, in Z[sqrt5], norm -1
    
    if p % 5 not in (1, 4):
        raise ValueError(f"{p} does not split in Q(sqrt5)")
    
    g = K.primes_above(p)[0].gens_reduced()[0]
    for k in range(3):                 # u^k mod 2 cycles through F_4^*, so <= 3 tries
        h = g * u^k
        if h in Z5:
            break
    if h.norm() < 0:
        h *= eps                       # make the norm +p
    # reduce y using the norm-1 unit eps^2 = 9 + 4*sqrt5
    s = eps^2
    for m in (s, s^-1):
        while abs((h*m).list()[1]) < abs(h.list()[1]):
            h *= m
    x, y = h.list()
    return abs(ZZ(x)), abs(ZZ(y))

a,b = get_sequence_coeffs(-1559)
R = BinaryRecurrenceSequence(1,1,a,b)
result = R.pthpowers(11, 10**300)
with open("result.txt", "w") as f:
    f.write(str(result))
print(result)