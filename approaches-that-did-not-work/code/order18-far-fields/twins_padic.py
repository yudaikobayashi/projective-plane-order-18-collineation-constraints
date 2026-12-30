# PM1 check: primes q = 18 mod p^k give Desarguesian twins with the same fixed structure (p=7: Singer C7; p=19: norm-1 torus C19, antiflag).
from sympy import isprime
for p, ks in ((7, (1, 2, 3, 4)), (19, (1, 2, 3, 4))):
    for k in ks:
        M = p**k; q = 18
        while not (q > 18 and isprime(q)): q += M
        extra = (q*q + q + 1) % p if p == 7 else (q + 1) % p
        print(f"p={p} k={k}: smallest prime q = 18 mod {M}: {q}  check({'q^2+q+1' if p==7 else 'q+1'} mod p) = {extra}")
print("243 mod 25 =", 243 % 25, " 243 mod 125 =", 243 % 125)
# brute check of the fixed structure on the smallest p=7 / p=19 twins of level k=1 (q=67? no: 67=18+49) -- small direct check for p=19, q=37 (=18 mod 19)
