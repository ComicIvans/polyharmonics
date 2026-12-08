"""Input validation of the public functions (error paths and accepted input types)."""

import numpy as np
import pytest
import sympy

from polyharmonics import associated_legendre, legendre, spherical_harmonic


def _sh(n, m=0, eval=None):
    """Spherical harmonic with ``eval`` used as both angles (or symbolic if None)."""
    if eval is None:
        return spherical_harmonic(n, m)
    return spherical_harmonic(n, m, th=eval, phi=eval)


# Each public function as f(n, m, eval) (legendre ignores m).
FUNCS = {
    "legendre": lambda n, m=0, eval=None: legendre(n, eval=eval),
    "associated_legendre": lambda n, m=0, eval=None: associated_legendre(n, m, eval=eval),
    "associated_legendre-polar": lambda n, m=0, eval=None: associated_legendre(
        n, m, polar=True, eval=eval
    ),
    "spherical_harmonic": _sh,
}
ALL = pytest.mark.parametrize("fun", list(FUNCS.values()), ids=list(FUNCS))
WITH_M = pytest.mark.parametrize(
    "fun",
    [FUNCS["associated_legendre"], FUNCS["spherical_harmonic"]],
    ids=["associated_legendre", "spherical_harmonic"],
)

# Evaluation-point arguments of each function (the angles for spherical_harmonic).
POINT_ARGS = {
    "legendre-eval": lambda v: legendre(3, eval=v),
    "legendre-polar-eval": lambda v: legendre(3, polar=True, eval=v),
    "associated_legendre-eval": lambda v: associated_legendre(3, 1, eval=v),
    "associated_legendre-polar-eval": lambda v: associated_legendre(
        3, 1, polar=True, eval=v
    ),
    "spherical_harmonic-th": lambda v: spherical_harmonic(3, 1, th=v, phi=0.3),
    "spherical_harmonic-phi": lambda v: spherical_harmonic(3, 1, th=0.3, phi=v),
}
POINTS = pytest.mark.parametrize("call", list(POINT_ARGS.values()), ids=list(POINT_ARGS))


# --------------------------------------------------------------------------------------
# Degree n
# --------------------------------------------------------------------------------------


@ALL
@pytest.mark.parametrize(
    "n",
    [2.7, 2.0, np.float64(2.0), True, False, np.bool_(True), "2", None, 2 + 0j, [2]],
    ids=[
        "2.7",
        "2.0",
        "np.float64",
        "True",
        "False",
        "np.bool_",
        "str",
        "None",
        "complex",
        "list",
    ],
)
def test_degree_wrong_type(fun, n):
    with pytest.raises(TypeError, match="n must be an integer"):
        fun(n)
    with pytest.raises(TypeError, match="n must be an integer"):
        fun(n, eval=0.5)


@ALL
@pytest.mark.parametrize("n", [-1, -10, np.int64(-1)], ids=["-1", "-10", "np.int64(-1)"])
def test_degree_negative(fun, n):
    with pytest.raises(ValueError, match="n must be greater than or equal to 0"):
        fun(n)
    with pytest.raises(ValueError, match="n must be greater than or equal to 0"):
        fun(n, eval=0.5)


@ALL
@pytest.mark.parametrize(
    "n",
    [
        np.int8(3),
        np.int16(3),
        np.int32(3),
        np.int64(3),
        np.uint8(3),
        np.uint64(3),
        sympy.Integer(3),
    ],
    ids=["int8", "int16", "int32", "int64", "uint8", "uint64", "sympy.Integer"],
)
def test_degree_integral_types_accepted(fun, n):
    assert fun(n) == fun(3)
    assert fun(n, m=1, eval=0.5) == fun(3, m=1, eval=0.5)


# --------------------------------------------------------------------------------------
# Order m
# --------------------------------------------------------------------------------------


@WITH_M
@pytest.mark.parametrize(
    "m",
    [1.0, 1.5, True, np.bool_(False), "1", None, 1j],
    ids=["1.0", "1.5", "True", "np.bool_", "str", "None", "complex"],
)
def test_order_wrong_type(fun, m):
    with pytest.raises(TypeError, match="m must be an integer"):
        fun(3, m)
    with pytest.raises(TypeError, match="m must be an integer"):
        fun(3, m, eval=0.5)


@WITH_M
@pytest.mark.parametrize("m", [np.int64(-2), np.int8(2), np.uint16(1)], ids=str)
def test_order_integral_types_accepted(fun, m):
    assert fun(3, m) == fun(3, int(m))
    assert fun(3, m, eval=0.5) == fun(3, int(m), eval=0.5)


@WITH_M
@pytest.mark.parametrize("m", [-4, 4, -1000, 10**30], ids=str)
def test_order_any_integer_accepted(fun, m):
    assert fun(3, m) == 0
    assert fun(3, m, eval=0.5) == 0


# --------------------------------------------------------------------------------------
# Evaluation points
# --------------------------------------------------------------------------------------


@POINTS
@pytest.mark.parametrize(
    "value",
    [0.5j, 0.5 + 0j, np.complex128(0.5), np.complex64(1j), [0.5 + 1j], [[0.1, 0.2j]]],
    ids=["complex", "complex-real", "np.complex128", "np.complex64", "list", "nested"],
)
def test_points_complex_rejected(call, value):
    with pytest.raises(TypeError, match="real number"):
        call(value)


@POINTS
@pytest.mark.parametrize(
    "value",
    [
        pytest.param(np.array([0.5 + 1j]), id="ndarray"),
        pytest.param(np.array(0.5j), id="0-d"),
        pytest.param(np.array([0.5 + 0j]), id="ndarray-zero-imag"),
    ],
)
def test_points_complex_ndarray_rejected(call, value):
    with pytest.raises(TypeError, match="real number"):
        call(value)


@POINTS
@pytest.mark.parametrize(
    "value",
    ["0.5", b"0.5", ["a"], [object()], [[0.1], [0.2, 0.3]], {0.1, 0.2}],
    ids=["str", "bytes", "str-list", "object-list", "ragged", "set"],
)
def test_points_wrong_type(call, value):
    with pytest.raises(TypeError, match="real number"):
        call(value)


@POINTS
@pytest.mark.parametrize(
    "value",
    [
        pytest.param(["0.5", "0.1"], id="numeric-str-list"),
        pytest.param(np.array(["0.5"]), id="numeric-str-ndarray"),
        pytest.param([None], id="None-list"),
    ],
)
def test_points_non_numeric_array_rejected(call, value):
    with pytest.raises(TypeError, match="real number"):
        call(value)


@POINTS
def test_points_python_bool_rejected(call):
    with pytest.raises(TypeError, match="real number"):
        call(True)


@POINTS
@pytest.mark.parametrize(
    "value",
    [
        pytest.param(np.bool_(True), id="np.bool_"),
        pytest.param(np.array([True]), id="bool-array"),
    ],
)
def test_points_numpy_bool_rejected(call, value):
    with pytest.raises(TypeError, match="real number"):
        call(value)


@POINTS
@pytest.mark.parametrize(
    "value",
    [
        0.25,
        np.float16(0.25),
        np.int32(0),
        __import__("fractions").Fraction(1, 4),
        __import__("decimal").Decimal("0.25"),
        sympy.Rational(1, 4),
        sympy.Float(0.25),
        sympy.pi / 4,
        sympy.sqrt(2) / 2,
        sympy.E / 4,
    ],
    ids=[
        "float",
        "float16",
        "int32",
        "Fraction",
        "Decimal",
        "sympy.Rational",
        "sympy.Float",
        "sympy.pi/4",
        "sympy.sqrt(2)/2",
        "sympy.E/4",
    ],
)
def test_points_real_scalars_accepted(call, value):
    got = call(value)
    assert type(got) in (float, complex)
    assert got == call(float(value))


@pytest.mark.parametrize("m", [1, -1, 3, -3], ids=str)
@pytest.mark.parametrize(
    "value",
    [1.0000001, -1.5, [0.0, 2.0], np.array([[-3.0]]), np.inf, -np.inf],
    ids=["1+eps", "-1.5", "list", "2d", "inf", "-inf"],
)
def test_associated_legendre_domain(m, value):
    with pytest.raises(ValueError, match=r"\[-1, 1\]"):
        associated_legendre(3, m, eval=value)
    if np.all(np.isfinite(value)):
        # Any angle is valid in polar coordinates, and m = 0 is a polynomial.
        assert np.all(np.isfinite(associated_legendre(3, m, polar=True, eval=value)))
        assert np.all(np.isfinite(associated_legendre(3, 0, eval=value)))


# --------------------------------------------------------------------------------------
# Spherical harmonic angles
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "kwargs",
    [
        {"th": 0.1},
        {"phi": 0.1},
        {"th": [0.1, 0.2]},
        {"phi": np.zeros(3)},
        {"th": 0.1, "phi": None},
    ],
    ids=["th-only", "phi-only", "th-array-only", "phi-array-only", "phi-None"],
)
def test_spherical_harmonic_needs_both_angles(kwargs):
    with pytest.raises(ValueError, match="both"):
        spherical_harmonic(2, 1, **kwargs)


def test_spherical_harmonic_angles_positional():
    assert spherical_harmonic(2, 1, 0.3, 0.4) == spherical_harmonic(2, 1, th=0.3, phi=0.4)


# --------------------------------------------------------------------------------------
# Keyword-only arguments
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "call",
    [
        lambda: legendre(1, 0),
        lambda: legendre(1, True),
        lambda: legendre(1, False, 0.3),
        lambda: associated_legendre(1, 0, False),
        lambda: associated_legendre(1, 0, True, 0.5),
        lambda: spherical_harmonic(1, 0, 0.1, 0.2, 0.3),
    ],
    ids=[
        "legendre(1, 0)",
        "legendre(1, True)",
        "legendre(1, False, 0.3)",
        "associated_legendre(1, 0, False)",
        "associated_legendre(1, 0, True, 0.5)",
        "spherical_harmonic-5-positional",
    ],
)
def test_keyword_only_arguments(call):
    with pytest.raises(TypeError):
        call()


def test_unknown_keyword_rejected():
    with pytest.raises(TypeError):
        legendre(1, evaluate=0.3)
    with pytest.raises(TypeError):
        associated_legendre(1, 0, x=0.3)
    with pytest.raises(TypeError):
        spherical_harmonic(1, 0, theta=0.3, phi=0.2)


@POINTS
@pytest.mark.parametrize(
    "value",
    [sympy.I, sympy.Symbol("a"), [sympy.Symbol("a")], [1 + sympy.I]],
    ids=["I", "symbol", "symbol-list", "complex-list"],
)
def test_points_non_real_sympy_rejected(call, value):
    with pytest.raises(TypeError, match="real number"):
        call(value)


@POINTS
def test_points_sympy_real_list_accepted(call):
    got = call([sympy.pi / 4, 0.25])
    np.testing.assert_allclose(got, call([float(sympy.pi / 4), 0.25]))
