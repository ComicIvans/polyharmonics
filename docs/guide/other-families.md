# Gegenbauer, Jacobi and Legendre Q

These families follow the same style as the core functions: exact SymPy expressions
without points, stable three-term recurrences with `at=`, and `polar=True` for
$x = \cos\theta$.

## Gegenbauer polynomials

$C_n^{\lambda}(x)$ with generating function $(1 - 2xt + t^2)^{-\lambda} = \sum_n
C_n^\lambda(x)\, t^n$ (DLMF 18.3). Special cases: $C_n^{1/2} = P_n$, $C_n^1 = U_n$
(Chebyshev of the second kind), and $C_n^{(d-2)/2}$ is the zonal polynomial of
$S^{d-1}$. The parameter can be rational (`"1/2"`, exact) or symbolic:

```python
>>> from sympy import Symbol
>>> from polyharmonics import (gegenbauer, gegenbauer_norm_squared, gegenbauer_roots,
...                            jacobi, jacobi_norm_squared, jacobi_roots, legendre)
>>> gegenbauer(2, 1)
4*x**2 - 1
>>> gegenbauer(3, "1/2") == legendre(3)
True
>>> gegenbauer(2, Symbol("a"))
-a + x**2*(2*a**2 + 2*a)
>>> gegenbauer(2, 0.5, at=0.5)
-0.125
>>> gegenbauer_norm_squared(2, 1)
pi/2
>>> gegenbauer_roots(2, 1)
(array([-0.5,  0.5]), array([0.78539816, 0.78539816]))

```

## Jacobi polynomials

$P_n^{(\alpha,\beta)}(x)$ with $P_n^{(\alpha,\beta)}(1) = \binom{n+\alpha}{n}$ and
$P_n^{(0,0)} = P_n$, orthogonal with the weight $(1-x)^\alpha (1+x)^\beta$ for
$\alpha, \beta > -1$:

```python
>>> jacobi(1, 1, 0)
3*x/2 + 1/2
>>> jacobi(3, "3/2", "1/2")
7*x**3 + 21*x**2/8 - 21*x/8 - 7/16
>>> jacobi(3, 1.5, 0.5, at=0.3)
-0.79975
>>> jacobi_norm_squared(0, "-1/2", "-1/2")
pi
>>> jacobi_roots(2, 0, 0)
(array([-0.57735027,  0.57735027]), array([1., 1.]))

```

`polyharmonics.jacobi_polynomials` also has `legendre_rodrigues` (Rodrigues' formula) and
`associated_legendre_jacobi`, which builds $P_n^m$ from
$P_{n-m}^{(m,m)}$ without the Condon-Shortley phase:

```python
>>> from polyharmonics import associated_legendre, associated_legendre_jacobi
>>> associated_legendre_jacobi(2, 1) == associated_legendre(2, 1)
True

```

## Legendre functions of the second kind

$Q_n$ and $Q_n^m$ are the second, non-polynomial solutions of the Legendre equation.
`branch_cut=2` (default) gives the real Ferrers functions on $(-1, 1)$, with
$Q_0(x) = \operatorname{atanh} x$ and $Q_n^m = (1-x^2)^{m/2} \frac{d^m}{dx^m} Q_n$
(again without the Condon-Shortley phase). `branch_cut=3` gives the Hobson functions on
the complex plane cut along $[-1, 1]$, which decay like $z^{-n-1}$ at infinity:

```python
>>> from polyharmonics import associated_legendre_q, legendre_q
>>> legendre_q(1)
x*log((x + 1)/(1 - x))/2 - 1
>>> legendre_q(1, at=0.5)
-0.7253469278329725
>>> associated_legendre_q(0, 1, polar=True)
1/sin(θ)
>>> legendre_q(2, at=2.0, branch_cut=3)
(0.021183793837301654+0j)
>>> legendre_q(40, at=10.0, branch_cut=3).real
1.4011994810847716e-54

```

`polyharmonics.legendre_second_kind.check_wronskian(n, m)` checks the Wronskian of
$P_n^m$ and $Q_n^m$ exactly.
