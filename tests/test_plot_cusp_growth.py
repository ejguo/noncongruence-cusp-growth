import mpmath as mp
import numpy as np

from plot_cusp_growth import (
    divisor_counts,
    parse_complex_approximation,
    parse_q_series,
    split_top_level_list,
)


def test_complex_approximation() -> None:
    value = parse_complex_approximation("0.500000? - 1.25?*I")
    assert mp.almosteq(value.real, mp.mpf("0.5"))
    assert mp.almosteq(value.imag, mp.mpf("-1.25"))


def test_split_top_level_list() -> None:
    source = "[q_7 + (1/2)*q_7^2 + O(q_7^3), q_7^2 + ((v + 1)*u)*q_7^3 + O(q_7^4)]"
    pieces = split_top_level_list(source)
    assert len(pieces) == 2
    assert pieces[0].startswith("q_7")
    assert pieces[1].startswith("q_7^2")


def test_parse_q_series() -> None:
    width, coefficients = parse_q_series(
        "q_7 + ((-v + 1)*u^2)*q_7^3 - 2*q_7^4 + O(q_7^5)",
        v=mp.mpc("0.5", "-1.0"),
        u=mp.mpc(2),
    )
    assert width == 7
    assert coefficients[1] == 1
    assert coefficients.get(2, 0) == 0
    assert abs(coefficients[3] - complex(2, 4)) < 1e-12
    assert coefficients[4] == -2


def test_parse_q_series_with_extension_generator() -> None:
    width, coefficients = parse_q_series(
        "q_3 - 6*w*q_3^2 + O(q_3^3)",
        v=mp.mpc(1),
        u=mp.mpc(1),
        w=mp.mpc("-0.5", "-0.8660254037844386"),
    )
    assert width == 3
    assert abs(coefficients[2] - complex(3, 5.196152422706632)) < 1e-12


def test_divisor_counts() -> None:
    np.testing.assert_array_equal(divisor_counts(6), [0, 1, 2, 2, 3, 2, 4])
