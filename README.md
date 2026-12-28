# Integral points on elliptic curves

Computational supplement to *Product of terms in arithmetic progression and integral points on elliptic curves*, by Hemar Godinho, Marc Hindry and Diego Marques.

The main calculation concerns the class $P_2+2\mathcal T$ on $E_a: y^2+y=x^3-a^2x$. Corollary 5.2 bounds the parameter of any additional integral point in this class by 4,446,116. The computation in Section 6 covers every integer from 2 through 5,000,000.

## Reproduce the finite verification

Run from the root with Python 3.10 or later. Only the standard library is needed. Keep assertions enabled.

```sh
python3 -I -S finite/verify.py --workers 4 --output repeat.json
cmp finite/finite.json repeat.json
```

A successful comparison produces no output. For a single case, run
`python3 -I -S finite/verify.py --inicio 957 --fim 957`.

The record covers **4,999,999 parameters and 15,778 small coefficient pairs** in 101 consecutive blocks. Each block gives its inclusive endpoints, the minimum integer part of a squared Gram–Schmidt length, the first parameter attaining it and the strict threshold. The file includes the SHA-256 digest of the program. Recomputing the blocks verifies the exclusions. A checksum alone verifies only file integrity.

## Other calculations

| Paper | Directory | Contents |
| --- | --- | --- |
| §5 and Appendix A | [bounds](bounds/) | Selected rational inequalities and the cutoff in Corollary 5.2 |
| §7 | [saturation](saturation/) | Sieve through one million, including the exceptional case at 5 |
| §10 | [ranks](ranks/) | Rank bounds for 2 through 400 and field certification inputs |
| §10 | [examples](examples/) | Additional points and the combinations for 127 |
| Appendix B | [mordell](mordell/) | Local obstructions, height box, elliptic logarithms, lattice and seven solutions |

Run `sh check.sh` for these checks, excluding the PARI descent. This requires Python and a C++17 compiler with 128-bit integer support. The script checks the stored finite record against the bounds. Run the separate commands above to regenerate it. The numerical inequalities in Appendix A presuppose the mathematical lemmas in the text. The searches in Section 10 exhibit examples without claiming completeness.

## Rank calculations

The standard-library check verifies 399 lower bounds using rational points and quadratic characters. To reproduce the descent, install cypari 2.5.7 with PARI 2.15.4. The program uses the internal structure of `ellrankinit`. From the repository root run

```sh
cd ranks
python3 ranks.py --workers 2
python3 ranks.py --certify --workers 2 $(cat certify.txt)
python3 -I -S compare_ranks.py
```

The first run writes `results/`. The second runs `bnfcertify` before `ellrank` and writes `certs/` for the 55 rank-two cases through 200, including 5. For the other rows only the lower bounds are used unconditionally. The comparison allows different choices of rational points. The rank calculations are independent of Section 6.

To check the archive, run `sha256sum -c SHA256SUMS` or `shasum -a 256 -c SHA256SUMS` on macOS.
