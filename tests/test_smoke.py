import padic_lattices


def test_package_imports():
    assert padic_lattices.__version__.startswith("0.1.0")


def test_sage_is_available():
    from sage.all import Qp

    assert Qp(5, 10)(25).valuation() == 2