# Finite verification

Section 6 treats the class $P_2+2\mathcal T$. By Corollary 5.2, it suffices to check $a\leq4\,446\,116$. We verify the entire interval $2\leq a\leq5\,000\,000$.

## Method

The verifier encloses the two normalised elliptic logarithms using integer square roots, outward rounding of the arithmetic–geometric mean and rational bounds for the integral series. It obtains integers $N_i$ satisfying $|Cu_i-N_i|<1$ and constructs the lattice

$$
\Gamma_C=\{(v_1,v_2,w)\in\mathbb Z^3:
w\equiv v_1N_1+v_2N_2\pmod C\}.
$$

For each $a$, the program checks the congruence of every basis vector, the absolute determinant $C$ and the three squared Gram–Schmidt lengths. The strict lower bound $9X^2$ for these lengths excludes the short vector required by an extra integral point with $M\geq48$. The remaining cases $M<48$ require only $2\leq a\leq15$ and are checked by integer inequalities using the parity of the period coefficient.

The parameters are those of Section 6.1.

| Range | Coefficient bound $X$ | Scale $C$ | Binary precision $K$ |
| --- | ---: | ---: | ---: |
| 2–999 | $10^{21}$ | $10^{82}$ | 336 |
| 1,000–5,000,000 | $1.5\cdot10^{10}$ | $10^{50}$ | 208 |

## Programs and output

- [verify.py](verify.py) — the complete verifier. All exclusion tests use integer or exact rational arithmetic.
- [finite.json](finite.json) — the reproducible output of the full computation.

Run these commands from the repository root.

```sh
# A single parameter
python3 -I -S finite/verify.py --inicio 957 --fim 957

# Complete interval
python3 -I -S finite/verify.py --workers 4 --output repeat.json
cmp finite/finite.json repeat.json
```

The output contains 101 blocks covering 4,999,999 parameters and 15,778 small coefficient pairs. The progress messages and elapsed times are written separately to standard error. They do not enter the certificate.

## Reading the certificate

The original field names are retained to preserve the reproducible record.

| Field | Meaning |
| --- | --- |
| `inicio`, `fim` | Inclusive endpoints of the interval |
| `total` | Number of parameters in the interval |
| `pares` | Number of small coefficient pairs checked |
| `sha256_programa` | SHA-256 digest of `verify.py` |
| `blocos` | Consecutive block records |
| `X`, `C`, `k` | Coefficient bound, lattice scale and binary precision |
| `minimo_piso_GS2` | Minimum of the integer parts of the three squared Gram–Schmidt lengths over the block |
| `parametro_do_minimo` | First parameter attaining this minimum |
| `limiar_estrito` | Strict threshold $9X^2$ |

Large integers are stored as decimal strings to preserve their exact values. Every recorded minimum exceeds its strict threshold. The complete verification recomputes these minima from the logarithmic enclosures and the lattice bases, so no numerical claim depends solely on the stored summary.

The reference to Section 8 in the verifier's original docstring reflects an earlier numbering of the manuscript. This is the program used in the current Section 6.

[Back to the computational supplement](../README.md)
