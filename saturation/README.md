# Saturation

The computation in Section 7 concerns the discriminant

$$
\Delta(a)=64a^6-27,
\qquad
s=\Delta_2^*(a)=\prod_{\substack{p\geq5\\v_p(\Delta)\geq2}}
p^{v_p(\Delta)}.
$$

The sieve uses the factorisation $b^3-27=(b-3)(b^2+3b+9)$, with $b=4a^2$. After removing the powers of 3, it sieves the residue classes for each factor. The bounds in the paper ensure that the residual cofactors have at most two prime factors counted with multiplicity.

[gamma_check.cpp](gamma_check.cpp) tests $s^3>\Delta$ for every $2\leq a\leq10^6$. The test is equivalent to $\gamma^*(a)>1/3$. The five exceptions and their recorded square roots are below.

| $a$ | $s$ | $\sqrt{s}$ |
| ---: | ---: | ---: |
| 5 | 169 | 13 |
| 3,861 | 1,747,825,249 | 41,807 |
| 14,757 | 360,361,290,601 | 600,301 |
| 110,641 | 432,136,631,641 | 657,371 |
| 316,251 | 781,631,041,801 | 884,099 |

The repeated-prime exponents are also checked in the exceptional cases. The separate criterion in Section 7 handles the four entries other than $a=5$. The argument in the paper establishes saturation throughout the range, except at 5. Equality with the full group additionally requires rank two.

## Reproduce

From the repository root, using GCC or Clang with signed 128-bit integer support:

```sh
c++ -std=c++17 -O3 saturation/gamma_check.cpp -o /tmp/ghm-gamma-check
/tmp/ghm-gamma-check > /tmp/ghm-gamma.txt
cmp saturation/gamma.txt /tmp/ghm-gamma.txt
```

[gamma.txt](gamma.txt) contains precisely the three columns of the table, in decimal integer notation. Do not define `NDEBUG`.

[Back to the computational supplement](../README.md)
