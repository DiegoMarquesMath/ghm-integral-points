#!/usr/bin/env python3
"""Exact check for Section 8. Python 3, no third-party modules.
python3 -I -S verify.py --workers 4 --output repeat.json
All numerical decisions use integers or exact rational numbers.
"""
import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import isqrt
from pathlib import Path

LIMITE = 5_000_000
BLOCO = 50_000


def exigir(condicao, dados):
    if not condicao:
        raise ArithmeticError(dados)


@lru_cache(None)
def constantes(k):
    """U=2^k. Enclose U*pi by the Machin formula."""
    U = 1 << k

    def atan_inverso(x):
        y, soma, j = F(1, x), F(0), 1
        while abs(y.numerator)*U*100 > y.denominator:
            soma += y/j
            y /= -x*x
            j += 2
        return soma  # alternating remainder <= 1/(100 U)

    p = (16*atan_inverso(5) - 4*atan_inverso(239))*U
    return U, int(p)-1, int(p)+2


def integral(a, x, U):
    """Integer bounds on U times the integral over [0,1] after t=x/z²."""
    if a >= 1000:
        # 1+alpha/10-beta/14+alpha^2/24. Bound the mixed term, beta^2 and tail.
        h = U + U*a*a//(10*x*x) - U//(56*x**3) + U*a**4//(24*x**4)
        lo = h - 2 - (U*a*a//(4*x**5)+1)
        hi = h + 3 + (2*U//(a**18)+1) + (U//(16*x**6)+1)
        return lo, hi

    alfa, menos_beta = F(a*a, x*x), F(-1, 4*x**3)
    valor, p, n = F(1), F(1), 0
    while True:
        n += 1
        p *= alfa
        if 2*U*p < 1:  # positive tail bounded by 2 alfa^n
            break
        c = p
        for h in range(n):
            c *= F(2*h+1, 2*h+2)
        for j in range(n+1):
            valor += c/(4*n+2*j+1)
            c *= F(n-j, j+1)*menos_beta/alfa
    v = int(valor*U)
    return v, v+2


def aproximacoes(a, k, C):
    """Return integers within one unit of C*u1,C*u2."""
    U, p, q = constantes(k)
    # Middle root of the scaled cubic. Iterate t -> t³+1/(4a³).
    c = U//(4*a**3)
    t, u = c, 2*c+2
    while u-t > 3:
        t = c + ((t*t*t) >> (2*k))
        u = c + 2 + ((u*u*u) >> (2*k))
    exigir(0<t<u<U//2 and 4*a**3*t*(U*U-t*t)<U**3<4*a**3*u*(U*U-u*u),(a,"root bracket"))
    d = isqrt(4*U*U-3*u*u)
    D = isqrt(4*U*U-3*t*t)+1
    # AGM inputs lie in [al,ah]/U and [bl,bh]/U.
    # Propagate both pairs separately, rounding outwards.
    al, ah = isqrt(a*U*d), isqrt(a*U*D)+1
    bl, bh = isqrt(a*U*(d-3*u)//2), isqrt(a*U*(D-3*t)//2)+1
    for _ in range(10):
        al, bl = (al+bl)//2, isqrt(al*bl)
        ah, bh = (ah+bh+1)//2, isqrt(ah*bh)+1
    baixo, alto = min(al,bl), max(ah,bh)
    exigir(0 < al <= ah and 0 < bl <= bh, (a, "AGM endpoints"))
    exigir(0 < baixo <= alto and alto-baixo <= 100_000, (a, "AGM"))

    def obter(x):
        y = isqrt(x*U*U)
        l, r = integral(a, x, U)
        num, den = C*baixo*l, q*(y+1)
        v = (num+den//2)//den
        exigir((v-1)*den < num and C*alto*r < (v+1)*p*y, (a, x, "interval"))
        return v

    return -obter(a**4), obter(4*a**4-2*a)


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]


def sub(a, b, k):
    return a[0]-k*b[0], a[1]-k*b[1], a[2]-k*b[2]


def perto(v, d):
    return (v+(d >> 1))//d


def reduzir(x, y, C):
    """Find a candidate basis. Its certificate is checked separately."""
    a, b, c = (1, 0, x), (0, 1, y), (0, 0, C)
    A = dot(a, a)
    while True:
        B = dot(b, b)
        if B < A:
            a, b = b, a
            A, B = B, A
        z = dot(a, b)
        if 2*abs(z) > A:
            b = sub(b, a, perto(z, A))
            continue
        n = A*B-z*z
        k = perto(A*dot(c, b)-z*dot(c, a), n)
        if k:
            c = sub(c, b, k)
        k = perto(dot(a, c), A)
        if k:
            c = sub(c, a, k)
        if 4*(A*dot(c, c)-dot(a, c)**2) < 3*n:
            b, c = c, b
            continue
        return a, b, c


def pequenos(a, x, y, C):
    """Here m,n are the original coefficients and k is odd."""
    total = 0
    for m in range(-46, 47, 2):
        for n in range(1, 48, 2):
            if (m, n) == (0, 1):
                continue
            d = abs((m*x+n*y) % (2*C)-C)-abs(m)-n
            M = max(abs(m), n)
            exigir(d > 0 and ((100*d)**2*a > (93*C)**2
                              or d**10*a**(3*M*M-5) > (2*C)**10),
                   (a, m, n, "odd period coefficient"))
            total += 1
    exigir(total == 1127, (a, "pair count"))
    return total


def verificar(a, X, C, k):
    x, y = aproximacoes(a, k, C)
    base = reduzir(x, y, C)
    i, j, m = base
    cruz = (i[1]*j[2]-i[2]*j[1], i[2]*j[0]-i[0]*j[2], i[0]*j[1]-i[1]*j[0])
    d, g = dot(i, i), dot(cruz, cruz)
    exigir(abs(dot(m, cruz)) == C and all((u*x+v*y-w) % C == 0 for u, v, w in base),
           (a, "invalid lattice basis"))
    z = min(d, g//d, C*C//g)
    exigir(z > 9*X*X, (a, z, "Gram"))
    return z, pequenos(a, x, y, C) if a <= 15 else 0


def bloco(intervalo):
    lo, hi = intervalo
    if hi < 1000:
        X, C, k = 10**21, 10**82, 336
    else:
        exigir(lo >= 1000, intervalo)
        X, C, k = 15*10**9, 10**50, 208
    menor, pares = None, 0
    for a in range(lo, hi+1):
        z, total = verificar(a, X, C, k)
        if menor is None or z < menor[0]:
            menor = z, a
        pares += total
    return dict(inicio=lo, fim=hi, total=hi-lo+1, X=str(X), C=str(C), k=k,
                minimo_piso_GS2=str(menor[0]), parametro_do_minimo=menor[1],
                limiar_estrito=str(9*X*X), pares=pares)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inicio", type=int, default=2)
    ap.add_argument("--fim", type=int, default=LIMITE)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    lo, hi = args.inicio, args.fim
    exigir(2 <= lo <= hi <= LIMITE and args.workers >= 1, "arguments")
    intervalos = [(lo, min(hi, 999))] if lo < 1000 else []
    for b in range((lo-1)//BLOCO*BLOCO, hi, BLOCO):
        x, y = max(lo, b+1, 1000), min(hi, b+BLOCO)
        if x <= y:
            intervalos.append((x, y))
    registros, cursor, inicio = [], lo, time.monotonic()
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        for r in executor.map(bloco, intervalos):
            exigir(r["inicio"] == cursor and r["fim"]+1 == cursor+r["total"],
                   "lacuna no interval")
            registros.append(r)
            cursor = r["fim"]+1
            print(f"Through {cursor-1} in {time.monotonic()-inicio:.2f} s",
                  file=sys.stderr, flush=True)
    pares = sum(e["pares"] for e in registros)
    exigir(cursor == hi+1 and pares == 1127*max(0, min(hi, 15)-lo+1), "coverage")
    resultado = dict(inicio=lo, fim=hi, total=hi-lo+1, pares=pares,
                     sha256_programa=sha256(Path(__file__).read_bytes()).hexdigest(),
                     blocos=registros)
    texto = json.dumps(resultado, ensure_ascii=False, indent=2)+"\n"
    if args.output:
        args.output.write_text(texto, encoding="utf-8")
    else:
        print(texto, end="")


if __name__ == "__main__":
    main()
