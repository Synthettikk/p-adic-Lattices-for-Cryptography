import random
from fractions import Fraction
 
import pytest
 
from padic_lattices import NormValue
 
P = 3
REPRESENTATIVES = {0: Fraction(1), 1: Fraction(3, 2), 2: Fraction(2)}  # in [1, 3)
 
 
def real(value):
    return REPRESENTATIVES[value.cls] * Fraction(P) ** value.exponent
 
 
def random_value(rng):
    return NormValue(rng.randint(-4, 4), rng.randrange(3))
 
 
def test_order_matches_the_real_order():
    rng = random.Random(0)
    for _ in range(2000):
        a, b = random_value(rng), random_value(rng)
        assert (a < b) == (real(a) < real(b))
        assert (a == b) == (real(a) == real(b))
        assert (a >= b) == (real(a) >= real(b))
 
 
def test_zero_is_the_smallest_value():
    zero = NormValue.zero()
    assert zero.is_zero() and zero == NormValue.zero()
    assert zero < NormValue(-100, 0)
    assert max([NormValue(-5, 1), zero]) == NormValue(-5, 1)
    assert not zero.commensurable(NormValue(0, 0))
    assert zero.scale(3).is_zero()
    with pytest.raises(ValueError):
        zero.exponent
 
 
def test_scale_and_log_ratio():
    rng = random.Random(1)
    for _ in range(500):
        a, j = random_value(rng), rng.randint(-5, 5)
        assert real(a.scale(j)) == real(a) * Fraction(P) ** j
        assert a.scale(j).log_ratio(a) == j
        assert a.commensurable(a.scale(j))
    assert not NormValue(0, 0).commensurable(NormValue(0, 1))
    with pytest.raises(ValueError):
        NormValue(0, 0).log_ratio(NormValue(0, 1))
 
 
def test_ceil_log_ratio_is_exact():
    rng = random.Random(2)
    for _ in range(2000):
        a, b = random_value(rng), random_value(rng)
        ratio = real(a) / real(b)
        expected = -20
        while Fraction(P) ** expected < ratio:
            expected += 1
        assert a.ceil_log_ratio(b) == expected
 
 
def test_hash_and_sorting():
    values = [NormValue(1, 0), NormValue(0, 2), NormValue(0, 0), NormValue.zero()]
    assert sorted(values) == [NormValue.zero(), NormValue(0, 0),
                              NormValue(0, 2), NormValue(1, 0)]
    assert len({NormValue(1, 0), NormValue(1, 0), NormValue(1, 1)}) == 2
