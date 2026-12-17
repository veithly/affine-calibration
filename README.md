# affine-calibration

Find exact nonnegative weights that sum to one and reproduce a target
weighted average. Among all feasible weights, choose the closest to the
specified prior under squared Euclidean distance. Defaults to a uniform
prior. Python 3.10+, no dependencies.

```python
>>> from affine_calibration import calibrate
>>> calibrate([(0,), (1,), (2,)], [1])
(Fraction(1, 3), Fraction(1, 3), Fraction(1, 3))
>>> calibrate([(0,), (1,), (2,)], [0])
(Fraction(1, 1), Fraction(0, 1), Fraction(0, 1))
>>> calibrate([(1,), (3,)], [5]) is None
True

```

Coordinates and prior values are integers or fractions.Fraction. Tiny
clouds only: after a failed unrestricted projection the algorithm can
visit every nonempty support. The default limit is 4095 supports; hitting
the budget raises RuntimeError rather than returning an uncertified
answer. None means infeasible, not unknown.

For each support, orthogonalize the affine equations with rational
arithmetic and project the prior onto their affine intersection.
Every constrained optimum lies in the relative interior of its positive
support, so its unrestricted affine projection on that support is the
optimum. Enumerating supports and comparing costs therefore suffices.
Repeated points and redundant equations are allowed.

Run `python -m unittest` and `python -m doctest README.md`. MIT license.
