"""Test geocode.py on a small synthetic dataset."""

import re

import h5py
import numpy as np

from mintpy.cli import geocode
from mintpy.utils import writefile

LENGTH, WIDTH, NUM_DATE = 20, 30, 3
DATES = np.array([b'20200101', b'20200113', b'20200125'])


def _write_radar_geometry(path):
    """Write a lookup table in radar coordinates over a small lat/lon area."""
    lat = np.linspace(35.1, 35.0, LENGTH, dtype=np.float32)
    lon = np.linspace(-118.0, -117.85, WIDTH, dtype=np.float32)
    lon2d, lat2d = np.meshgrid(lon, lat)
    meta = {'FILE_TYPE': 'geometry', 'LENGTH': LENGTH, 'WIDTH': WIDTH}
    writefile.write({'latitude': lat2d, 'longitude': lon2d}, out_file=str(path), metadata=meta, print_msg=False)


def _write_timeseries(path, data, dates):
    meta = {'FILE_TYPE': 'timeseries', 'LENGTH': LENGTH, 'WIDTH': WIDTH, 'REF_DATE': '20200101'}
    writefile.write({'date': dates, 'timeseries': data}, out_file=str(path), metadata=meta, print_msg=False)


def _geocode(in_file, geom_file, out_dir, lalo_step, extra_args=()):
    geocode.main([
        str(in_file),
        '-l', str(geom_file),
        '--lalo', str(-lalo_step), str(lalo_step),
        '--outdir', str(out_dir),
        *extra_args,
    ])
    with h5py.File(out_dir / f'geo_{in_file.name}', 'r') as f:
        return f['timeseries'][:]


def _check_4d_covariance(tmp_path, lalo_step=0.01, extra_args=()):
    """
    Geocode a 4D covariance file and compare it with the same data as 3D.

    The covariance (date, date, row, col) differs at every pixel. It is compared with the
    same data geocoded as an ordinary 3D time-series of NUM_DATE**2 layers.
    """
    geom_file = tmp_path / 'geometryRadar.h5'
    _write_radar_geometry(geom_file)
    rng = np.random.default_rng(0)
    cov = rng.random((NUM_DATE, NUM_DATE, LENGTH, WIDTH), dtype=np.float32)

    cov_file = tmp_path / 'timeseriesDecorCov.h5'
    _write_timeseries(cov_file, cov, DATES)
    stack_dir = tmp_path / 'as_3d'
    stack_dir.mkdir()
    stack_file = stack_dir / 'timeseriesDecorCov.h5'
    stack_dates = np.array([f'2020{m:02d}01'.encode() for m in range(1, NUM_DATE**2 + 1)])
    _write_timeseries(stack_file, cov.reshape(-1, LENGTH, WIDTH), stack_dates)

    geo_cov = _geocode(cov_file, geom_file, tmp_path, lalo_step, extra_args)
    geo_stack = _geocode(stack_file, geom_file, stack_dir, lalo_step, extra_args)

    assert geo_cov.shape == (NUM_DATE, NUM_DATE) + geo_stack.shape[1:]
    # nearest-neighbour resampling: every geocoded value is one of the input values (all > 0),
    # so an output of fill zeros fails here
    valid = np.isfinite(geo_cov)
    assert valid.any()
    assert np.isin(geo_cov[valid], cov).all()
    np.testing.assert_array_equal(geo_cov, geo_stack.reshape(geo_cov.shape))


def test_geocode_4d_timeseries_covariance(tmp_path):
    """The time-series covariance file is 4D (date, date, row, col) and should be geocoded as is."""
    _check_4d_covariance(tmp_path)


def test_geocode_4d_timeseries_covariance_in_blocks(tmp_path, capsys):
    """Same as above, but with a memory limit small enough to split the output into several blocks."""
    template_file = tmp_path / 'smallbaselineApp.cfg'
    template_file.write_text('mintpy.compute.maxMemory = 0.0000001\n')
    # 0.002 deg pixels give ~50 output rows, enough to split into boxes of >= 10 rows
    _check_4d_covariance(tmp_path, lalo_step=0.002, extra_args=['-t', str(template_file)])
    num_box = [int(n) for n in re.findall(r'into (\d+) boxes', capsys.readouterr().out)]
    assert num_box and min(num_box) > 1, num_box
