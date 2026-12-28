# A second application of the lower bound

Appendix B applies Theorem 5.1 to Mordell's equation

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

See Appendix B for the mathematical argument justifying the finite searches and the comparisons with Stroeker–Tzanakis.

[Back to the computational supplement](../README.md)
