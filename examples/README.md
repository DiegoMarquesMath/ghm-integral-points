# Additional integral points

These computations illustrate the examples in the introduction and Section 10. They exhibit points outside the standard list, and do not claim to exhaust the integral points of the full rational group.

[examples.py](examples.py) uses the discriminant of the quadratic equation in $y$, namely $1+4x(x^2-a^2)$, to find additional integral points. Its output [examples.txt](examples.txt) gives the parameter, the number of displayed points and their coordinates.

For $a=127$, [combos.py](combos.py) expresses all 31 displayed points as integer combinations of the six points used in Section 10.5. It uses the exact group law and verifies the equations of the resulting points. [combos.txt](combos.txt) records the abscissa, ordinate and six coefficients, using the representative with nonnegative ordinate.

From the repository root:

```sh
python3 -I -S examples/examples.py > /tmp/ghm-examples.txt
cmp examples/examples.txt /tmp/ghm-examples.txt
python3 -I -S examples/combos.py > /tmp/ghm-combos.txt
cmp examples/combos.txt /tmp/ghm-combos.txt
```

[Back to the computational supplement](../README.md)
