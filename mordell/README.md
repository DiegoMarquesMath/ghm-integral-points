# Comparison on a fixed curve

Section 5 compares Theorem 5.1 with the calculation of Stroeker–Tzanakis for Mordell's equation

$$
6Y^2=(X+1)(X^2-X+6).
$$

With $x=6X$ and $y=36Y$, the auxiliary elliptic curve is

$$
y^2=x^3+180x+1296.
$$

Using the logarithms of $5P$ and $4Q$, the proof obtains an initial coefficient bound $M<10^{11}$. One lattice reduction at scale $10^{38}$ then gives $M<20$. This example illustrates the quantitative use of the theorem on a different elliptic curve. The integral solutions were already known.

[mordell.py](mordell.py) uses integer and rational arithmetic to check the local obstructions, height-box enumeration, period and logarithm enclosures, lattice basis and the final enumeration. It reproduces the ten integral abscissae of the auxiliary curve and the seven solution pairs of the original equation with $Y\geq0$.

From the repository root:

```sh
python3 -I -S mordell/mordell.py
```

The seven pairs are

$$
(-1,0),\ (0,1),\ (2,2),\ (7,8),\ (15,24),\ (74,260),\ (767,8672).
$$

## Details of the height and period estimates

Take $P=(-3,27)$, $Q=(10,64)$ and $T_0=(-6,0)$, as in
Stroeker–Tzanakis (1994, Section 6, Example 1). The latter work proves
that these points generate the rational group.
For $x=U/D^2$ in lowest terms write $H=\max(|U|,D^2)$.
The duplication polynomials $f=x^4-360x^2-10368x+32400$ and
$g=4(x^3+180x+1296)$ satisfy

$$
4(x^2+240)f+(-x^3+300x+11664)g=91570176.
$$

Thus the common factor after homogenisation divides this integer
and is prime to $D$. For $x\geq-6$, the quotient
$\max(|f|,|g|)/\max(1,|x|)^4$ lies between $1/16$ and $43129$.
For the lower bound use $f$ on $[-6,-5]$ and $[60,\infty)$ and $g$
in between. Telescoping gives
$-3.6<\widehat h(R)-\tfrac12\log H<2$.
The integer parts of $\log_2 H$ at $64P,64Q,64(P-Q)$ are
$10380,8277,6523$, yielding the height intervals in Section 5.

Write $c=288^{1/4}$. The real period and the primitive imaginary
period divided by $i$ are

$$
\omega_1=\frac{\pi}{c\,\operatorname{AGM}(1,\sqrt{(1-9/c^2)/2})},
\qquad
\omega'=\frac{\pi}{c\,\operatorname{AGM}(1,\sqrt{(1+9/c^2)/2})}.
$$

Use $t=\omega'/(2\omega_1)$ and the substitution $x/v^2$ in the
elliptic integrals for $5P,4Q$. The binomial series through degree 19
has error below $10^{-60}$ on the rescaled interval $[0,1]$.
The supplied script encloses the periods and logarithms and
checks the height and lattice computations. These reproduce the
comparison in Section 5, independently of the new application
in Appendix B.

The reference to Appendix B in the original script's docstring
reflects an earlier version of the paper. We retain the calculation
and the additional enumeration here for reference.

[Back to the computational supplement](../README.md)
