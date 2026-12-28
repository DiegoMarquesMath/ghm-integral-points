# Explicit inequalities

[check_bounds.py](check_bounds.py) checks selected numerical inequalities used in Section 5 and Appendix A by exact rational arithmetic.

In particular, it checks the estimates in the two parameter ranges of Corollary 5.2, the degree and multiplicity comparisons in the interpolation argument, and the final determinant comparison. The cutoff is obtained by the exact inequality

$$
64(4\,446\,116)^3
<25(1.5\cdot10^{10})^2
<64(4\,446\,117)^3.
$$

The script also checks that the stored finite record has the expected counts, thresholds, block count and program digest.

From the repository root:

```sh
python3 -I -S bounds/check_bounds.py
```

Expected final line:

```text
Section 5 and Appendix A: selected inequalities passed.
```

The checks concern the numerical comparisons. The geometric multiplicity lemmas and analytic estimates themselves are proved in Appendix A of the paper. The full finite record is regenerated separately by [the finite verifier](../finite/README.md).

[Back to the computational supplement](../README.md)
