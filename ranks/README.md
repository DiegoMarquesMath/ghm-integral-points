# Ranks and certified descents

Section 10 gives rank computations for the curves $E_a$ with $2\leq a\leq400$. The records distinguish the elementary certificates of lower bounds from the rank intervals returned by the PARI/GP descent.

| File | Contents |
| --- | --- |
| [ranks.json](ranks.json) | 399 records, including rational points and quadratic-character witnesses |
| [check_points.py](check_points.py) | Exact verification of the lower bounds |
| [ranks.py](ranks.py) | PARI/GP descent, with optional number field certification |
| [certify.txt](certify.txt) | Parameters of the 55 field certifications |
| [compare_ranks.py](compare_ranks.py) | Comparison of freshly computed rank intervals and certification flags |

## Exact lower bounds

The verifier checks the rational point equations and the independence witnesses obtained by evaluating quadratic characters at good primes. It uses only Python's standard library.

From the repository root:

```sh
cd ranks
python3 -I -S check_points.py
```

Expected output: `399 lower bounds verified.`

## Full descent

Use PARI/GP 2.15.4 via cypari 2.5.7, the versions used for the recorded computations. The program accesses the internal data structure returned by `ellrankinit`. Run from `ranks/`:

```sh
python3 ranks.py --workers 2
python3 ranks.py --certify --workers 2 $(cat certify.txt)
python3 -I -S compare_ranks.py
```

The first invocation writes `results/`. The second invokes `bnfcertify` before `ellrank` and writes `certs/`. It verifies the number field data for the 55 rank-two cases through 200, including 5. These certification runs can take substantially longer.

The fields `lower`, `upper` and `s` record the first three outputs of `ellrank`. The point coordinates are rational strings, and each entry of `witnesses` is a prime/root pair as described in Section 10.1. The field `certified_field` records whether the original number field certification succeeded. That flag alone does not establish a certified upper bound. Repeating the descent with certification verifies the designated cases. For the other rows, only the lower bounds are claimed unconditionally.

The rank calculations play no role in the finite verification for Theorem 1.1.

[Back to the computational supplement](../README.md)
