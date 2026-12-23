"""Derivatives of splines of degree > 5.

The FITPACK routine behind scipy splev derivatives (splder.f) has room for only
6 basis values, so it returns noisy derivatives, without any warning, when
degree - der > 5.  SeaFreeze ice V and VI are degree 7 in temperature.
"""

import numpy as np
import pytest
from scipy.interpolate import make_interp_spline

from mlbspline.eval import evalMultivarSpline

X = np.linspace(0., 3., 61)
Y = np.linspace(-1., 1., 41)


def _spline(kx, ky):
    """Tensor-product interpolant of sin(x)*exp(y), in the mlbspline format."""
    bx = make_interp_spline(X, np.sin(X), k=kx)
    by = make_interp_spline(Y, np.exp(Y), k=ky)
    knots = np.empty(2, object)
    knots[0], knots[1] = bx.t, by.t
    return {'knots': knots, 'coefs': np.outer(bx.c, by.c),
            'order': np.array([kx + 1, ky + 1]),
            'number': np.array([bx.c.size, by.c.size])}


@pytest.mark.parametrize('kx,ky', [(3, 5), (5, 7), (7, 5), (7, 7)])
@pytest.mark.parametrize('der', [[0, 0], [1, 0], [0, 1], [1, 1], [0, 2], [2, 0]])
def test_derivatives_match_analytic(kx, ky, der):
    x = np.empty(2, object)
    x[0], x[1] = np.linspace(0.3, 2.7, 23), np.linspace(-0.8, 0.8, 17)
    fx = [np.sin, np.cos, lambda v: -np.sin(v)][der[0]](x[0])
    out = evalMultivarSpline(_spline(kx, ky), x, der)
    # a cubic interpolant is itself only accurate to ~h^4, h^3, h^2
    atol = [1e-6, 1e-4, 3e-3][der[0]] if kx == 3 else 1e-6
    np.testing.assert_allclose(out, np.outer(fx, np.exp(x[1])), rtol=0, atol=atol)
