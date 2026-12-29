# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""Read the rectangular two-sample test sea with a C-order HDF5 reader."""

import sys

import h5py
import numpy as np


with h5py.File(sys.argv[1]) as native, h5py.File(sys.argv[2]) as hosm:
    nx, ny = native["domain/sizes"][:]
    lx, ly = native["domain/lengths"][:]
    x, y = np.meshgrid(np.arange(nx) * (lx / nx), np.arange(ny) * (ly / ny), indexing="ij")
    np.testing.assert_array_equal(hosm["grid/x"][:], x)
    np.testing.assert_array_equal(hosm["grid/y"][:], y)
    t = native["state/time"][:]
    np.testing.assert_array_equal(hosm["spatial_fields/time"][:], t)
    for field in ("eta", "psi"):
        state = native["state"]
        z = state[field + "_real"][:] + 1j * state[field + "_imag"][:]
        assert z.shape == (len(t), nx // 2 + 1, ny)
        physical = np.fft.irfftn(z, s=(ny, nx), axes=(2, 1), norm="forward")
        values = hosm["spatial_fields/" + field][:]
        assert values.shape == (len(t), nx, ny)
        np.testing.assert_allclose(values, physical, rtol=0, atol=2e-15)
    assert hosm["spatial_fields/phi_z0"].shape == (len(t), nx, ny)
    print(f"h5py read two spectra and three physical fields on {nx} by {ny} nodes at {len(t)} times")
