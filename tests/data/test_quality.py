"""Decoding of fill values, units and quality flags, on synthetic data."""

import numpy as np
import pytest
import xarray as xr

from arctic_proj.data.quality import (
    FILL_VALUE,
    decode_sss,
    decode_status_flag,
    flag_frequencies,
    fraction_to_percent,
    mask_fill_and_range,
)

FLAG_ATTRS = {
    "flag_masks": np.array([1, 2, 4, 8, 16, 32, 64, 128]),
    "flag_meanings": (
        "land lake open_water_filtered land_spill_over high_t2m "
        "spatial_interp temporal_interp max_ice_climo"
    ),
}


def sss_dataset(sos, error, ice) -> xr.Dataset:
    def var(values, units):
        return xr.DataArray(
            np.array(values, dtype="float32"), dims="x", attrs={"units": units}
        )

    return xr.Dataset(
        {
            "sos": var(sos, ".001"),
            "sos_error": var(error, "0.001"),
            "sea_ice_fraction": var(ice, "percent"),
        }
    )


# --- Fill values and ranges -------------------------------------------------------


def test_leftover_fill_values_become_missing_and_are_not_counted() -> None:
    da = xr.DataArray([FILL_VALUE, 30.0, -40000.0])

    out = mask_fill_and_range(da, 0.0, 42.0)

    assert out.isnull().values.tolist() == [True, False, True]
    assert out.attrs["n_out_of_range"] == 0


def test_out_of_range_values_become_missing_and_are_counted() -> None:
    da = xr.DataArray([-0.5, 0.0, 30.0, 42.0, 55.0], attrs={"units": ".001"})

    out = mask_fill_and_range(da, 0.0, 42.0)

    assert out.isnull().values.tolist() == [True, False, False, False, True]
    assert out.attrs["n_out_of_range"] == 2
    assert out.attrs["units"] == ".001"


def test_existing_missing_values_are_not_counted_as_out_of_range() -> None:
    out = mask_fill_and_range(xr.DataArray([np.nan, 31.0]), 0.0, 42.0)

    assert out.attrs["n_out_of_range"] == 0


# --- Ice fraction unit ------------------------------------------------------------


def test_fraction_is_converted_to_percent() -> None:
    da = xr.DataArray(
        [0.0, 0.15, 1.0], name="sea_ice_fraction", attrs={"units": "percent"}
    )

    out = fraction_to_percent(da)

    np.testing.assert_allclose(out, [0.0, 15.0, 100.0])
    assert out.attrs["units"] == "%"
    assert "unit_note" in out.attrs


def test_values_already_in_percent_are_refused() -> None:
    da = xr.DataArray([0.0, 15.0, 100.0], name="sea_ice_fraction")

    with pytest.raises(ValueError, match="already looks like percent"):
        fraction_to_percent(da)


def test_decode_sss_applies_all_steps() -> None:
    ds = sss_dataset(
        sos=[FILL_VALUE, 50.0, 28.5],
        error=[0.3, 0.2, 0.4],
        ice=[0.0, 0.5, 1.0],
    )

    out = decode_sss(ds)

    assert out["sos"].isnull().values.tolist() == [True, True, False]
    assert out["sos"].attrs["n_out_of_range"] == 1
    np.testing.assert_allclose(out["sea_ice_fraction"], [0.0, 50.0, 100.0])
    assert out["sea_ice_fraction"].attrs["units"] == "%"
    # The input is left unchanged.
    assert ds["sea_ice_fraction"].attrs["units"] == "percent"


# --- Status flag bits -------------------------------------------------------------


def test_status_flag_bits_are_decoded_separately() -> None:
    # 0 nominal, 1 land, 20 = open water filter (4) + high 2 m temperature (16).
    flag = xr.DataArray([0.0, 1.0, 20.0, np.nan], dims="x", attrs=FLAG_ATTRS)

    out = decode_status_flag(flag)

    assert out["land"].values.tolist() == [False, True, False, False]
    assert out["open_water_filtered"].values.tolist() == [False, False, True, False]
    assert out["high_t2m"].values.tolist() == [False, False, True, False]
    assert out["lake"].values.tolist() == [False, False, False, False]
    assert out["flag_missing"].values.tolist() == [False, False, False, True]
    assert out["high_t2m"].attrs["flag_mask"] == 16


def test_status_flag_with_undescribed_bits_is_refused() -> None:
    flag = xr.DataArray([256.0], dims="x", attrs=FLAG_ATTRS)

    with pytest.raises(ValueError, match="does not describe"):
        decode_status_flag(flag)


def test_flag_attributes_must_be_consistent() -> None:
    bad_length = {**FLAG_ATTRS, "flag_masks": np.array([1, 2])}
    not_a_bit = {**FLAG_ATTRS, "flag_masks": np.array([1, 2, 4, 8, 16, 32, 64, 3])}

    with pytest.raises(ValueError, match="different lengths"):
        decode_status_flag(xr.DataArray([0.0], dims="x", attrs=bad_length))
    with pytest.raises(ValueError, match="single bit"):
        decode_status_flag(xr.DataArray([0.0], dims="x", attrs=not_a_bit))


def test_flag_frequencies_ignore_missing_samples() -> None:
    flag = xr.DataArray([0.0, 4.0, 4.0, 24.0, np.nan], dims="x", attrs=FLAG_ATTRS)

    shares = flag_frequencies(decode_status_flag(flag))

    assert shares["open_water_filtered"] == pytest.approx(0.5)
    assert shares["land_spill_over"] == pytest.approx(0.25)
    assert shares["high_t2m"] == pytest.approx(0.25)
    assert "flag_missing" not in shares
