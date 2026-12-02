"""Test where save_kmz.py puts the pixels of a geocoded file on the globe.

Each test writes a small file with a few marked pixels, runs save_kmz.py on it, finds the
marks in the overlay image of the KMZ file, and converts their positions into latitude and
longitude with the LatLonBox, as Google Earth does. A mark must land where its pixels are.

The resampling of a UTM grid into latitude and longitude is also compared with gdal.Warp.
"""
import io
import zipfile

import numpy as np
import pytest
from lxml import etree
from matplotlib import pyplot as plt
from pyproj import Transformer
from scipy import ndimage

from mintpy.cli import save_kmz
from mintpy.save_kmz import reproject_utm2latlon
from mintpy.utils import writefile

LENGTH, WIDTH = 240, 300
MARK_SIZE = 3     # size of a mark in pixels, on a side
MARK_VALUE = 0.01 # m/year, shown as 1 cm/year

# upper left pixel of the marks: 3 x 3 marks, from next to the edges to the center
MARKS = [(row, col)
         for row in (2, 118, LENGTH - 2 - MARK_SIZE)
         for col in (2, 148, WIDTH - 2 - MARK_SIZE)]


def _latlon_meta():
    """Metadata of a grid in latitude / longitude, with pixels of about 80 m."""
    return {
        'FILE_TYPE': 'velocity',
        'UNIT'     : 'm/year',
        'LENGTH'   : str(LENGTH),
        'WIDTH'    : str(WIDTH),
        'X_FIRST'  : '-113.2',
        'Y_FIRST'  : '35.5',
        'X_STEP'   : '0.00088',
        'Y_STEP'   : '-0.00072',
        'X_UNIT'   : 'degrees',
        'Y_UNIT'   : 'degrees',
    }


def _utm_meta(utm_zone, epsg, x_first, y_first):
    """Metadata of a grid in UTM with pixels of 80 m, as prep_hyp3.py writes it."""
    meta = _latlon_meta()
    meta['X_FIRST'], meta['Y_FIRST'] = str(x_first), str(y_first)
    meta['X_STEP'], meta['Y_STEP'] = '80.0', '-80.0'
    meta['X_UNIT'] = meta['Y_UNIT'] = 'meters'
    meta['UTM_ZONE'], meta['EPSG'] = utm_zone, str(epsg)
    return meta


GRIDS = {
    'latlon': _latlon_meta(),
    # 4 deg east of the central meridian at 35.4 N: turned by 2.3 deg against the meridians
    'utm_north': _utm_meta('11N', 32611, 850000, 3930000),
    # 2.5 deg west of the central meridian at 23.5 S
    'utm_south': _utm_meta('19S', 32719, 240000, 7410000),
    # across the equator, 1.8 deg east of the central meridian
    'utm_equator': _utm_meta('18N', 32618, 700000, 9600),
}


def _max_offset(meta):
    """Max offset allowed, in pixels of the data matrix.

    A grid in lat/lon is shown as it is, in an image with several pixels per pixel of the
    data matrix. A grid in UTM is resampled first, with the nearest neighbor at about its
    own pixel size, which moves the edges of a mark by up to half a pixel.
    """
    return 0.7 if 'UTM_ZONE' in meta.keys() else 0.2


def _run_save_kmz(tmp_path, meta, marks, ref_yx=None, opts=()):
    """Write a file with the marks, run save_kmz.py on it and read the overlay back.

    Returns: snwe - list of 4 float, south, north, west and east of the LatLonBox
             img  - 3D np.ndarray in size of (img_length, img_width, 4), overlay image in RGBA
    """
    data = np.full((LENGTH, WIDTH), np.nan, dtype=np.float32)
    for row, col in marks:
        data[row:row + MARK_SIZE, col:col + MARK_SIZE] = MARK_VALUE

    meta = {**meta}
    if ref_yx is not None:
        meta['REF_Y'], meta['REF_X'] = str(ref_yx[0]), str(ref_yx[1])

    data_file = str(tmp_path / 'velocity.h5')
    kmz_file = str(tmp_path / 'velocity.kmz')
    writefile.write(data, out_file=data_file, metadata=meta)
    save_kmz.main([data_file, '-o', kmz_file, '--dpi', '200', '--vlim', '0', '2', *opts])

    with zipfile.ZipFile(kmz_file) as fz:
        kml_file = [x for x in fz.namelist() if x.endswith('.kml')][0]
        overlay = etree.fromstring(fz.read(kml_file)).find('.//{*}GroundOverlay')
        box = overlay.find('{*}LatLonBox')
        snwe = [float(box.find('{*}' + x).text) for x in ['south', 'north', 'west', 'east']]
        assert box.find('{*}rotation') is None
        img_file = overlay.find('{*}Icon/{*}href').text
        img = plt.imread(io.BytesIO(fz.read(img_file)), format='png')

    # save_kmz.py leaves its two figures open
    plt.close('all')

    return snwe, img


def _find_blobs(flag, meta, snwe):
    """Find the blobs in the overlay image and locate them in the data matrix.

    Parameters: flag - 2D np.ndarray in bool, pixels of the overlay image to look at
                meta - dict, metadata of the data file
                snwe - list of 4 float, south, north, west and east of the LatLonBox
    Returns:    rows - 1D np.ndarray, row    of the center of each blob in the data matrix
                cols - 1D np.ndarray, column of the center of each blob in the data matrix
                       both in pixels from the upper left corner of the matrix
    """
    # center of the blobs in the image, in pixels from its upper left corner
    label, num_blob = ndimage.label(flag)
    centers = np.array(ndimage.center_of_mass(flag, label, range(1, num_blob + 1))) + 0.5

    # image --> lat/lon: the image is stretched over the LatLonBox
    S, N, W, E = snwe
    lats = N - centers[:, 0] / flag.shape[0] * (N - S)
    lons = W + centers[:, 1] / flag.shape[1] * (E - W)

    # lat/lon --> data matrix
    ys, xs = lats, lons
    if 'UTM_ZONE' in meta.keys():
        xs, ys = Transformer.from_crs(4326, int(meta['EPSG']), always_xy=True).transform(lons, lats)
    rows = (ys - float(meta['Y_FIRST'])) / float(meta['Y_STEP'])
    cols = (xs - float(meta['X_FIRST'])) / float(meta['X_STEP'])

    return rows, cols


@pytest.mark.parametrize('grid', GRIDS.keys())
def test_overlay_position(tmp_path, grid):
    """The marked pixels are shown where they are."""
    meta = GRIDS[grid]
    snwe, img = _run_save_kmz(tmp_path, meta, MARKS, opts=['--noreference'])
    rows, cols = _find_blobs(img[:, :, 3] > 0.5, meta, snwe)
    assert rows.size == len(MARKS)

    # offset of each mark in pixels of the data matrix: the closest blob - the mark
    offsets = []
    for row, col in MARKS:
        d_row = rows - (row + MARK_SIZE / 2)
        d_col = cols - (col + MARK_SIZE / 2)
        ind = np.argmin(np.hypot(d_row, d_col))
        offsets.append([d_row[ind], d_col[ind]])
    offsets = np.array(offsets)

    assert np.abs(offsets).max() < _max_offset(meta), f'offsets in (row, col):\n{offsets}'


@pytest.mark.parametrize('grid', GRIDS.keys())
def test_reference_point_position(tmp_path, grid):
    """The marker of the reference point is shown on the reference pixel."""
    meta = GRIDS[grid]
    # off the NE-SW diagonal, along which a UTM grid placed by its NE and SW corners is right
    ref_yx = (190, 260)
    snwe, img = _run_save_kmz(tmp_path, meta, MARKS[:1], ref_yx=ref_yx)

    # the marker is black, unlike the marks
    flag = (img[:, :, 3] > 0.5) & (img[:, :, :3].max(axis=2) < 0.5)
    rows, cols = _find_blobs(flag, meta, snwe)
    assert rows.size == 1

    offset = np.array([rows[0] - (ref_yx[0] + 0.5), cols[0] - (ref_yx[1] + 0.5)])
    assert np.abs(offset).max() < _max_offset(meta), f'offset in (row, col): {offset}'


@pytest.mark.parametrize('grid', ['latlon', 'utm_north'])
def test_reference_point_outside_subset(tmp_path, grid):
    """No marker for a reference pixel outside of the subset, not even by one pixel.

    Such a marker would reach into the image of a grid in lat/lon, and be right in the image
    of a grid in UTM, in the corner that the turned grid leaves empty.
    """
    meta = GRIDS[grid]
    for ref_yx, opts in [((49, 150), ['--sub-y', '50', '240']),
                         ((239, 150), ['--sub-y', '0', '239']),
                         ((120, 99), ['--sub-x', '100', '300']),
                         ((120, 299), ['--sub-x', '0', '299'])]:
        img = _run_save_kmz(tmp_path, meta, MARKS, ref_yx=ref_yx, opts=opts)[1]
        assert not np.any((img[:, :, 3] > 0.5) & (img[:, :, :3].max(axis=2) < 0.5))


def _row_col_data(length=LENGTH, width=WIDTH):
    """Matrix whose value gives the pixel: row + col / 1000."""
    rows, cols = np.mgrid[0:length, 0:width]
    return rows + cols / 1000


def _find_pixel(meta, lat, lon):
    """Row and column of the pixel at lat/lon, in a grid in lat/lon."""
    row = int(np.floor((lat - float(meta['Y_FIRST'])) / float(meta['Y_STEP'])))
    col = int(np.floor((lon - float(meta['X_FIRST'])) / float(meta['X_STEP'])))
    return row, col


@pytest.mark.parametrize('grid', ['utm_north', 'utm_south', 'utm_equator'])
def test_reproject_utm2latlon_vs_gdal(grid):
    """The resampled matrix is the one gdal.Warp gives on the same grid."""
    gdal = pytest.importorskip('osgeo.gdal')
    osr = pytest.importorskip('osgeo.osr')
    gdal.UseExceptions()

    meta = GRIDS[grid]
    data = np.random.default_rng(0).random((LENGTH, WIDTH), dtype=np.float32)
    out_data, out_meta = reproject_utm2latlon(data, meta)
    out_length, out_width = out_data.shape
    assert (out_length, out_width) == (int(out_meta['LENGTH']), int(out_meta['WIDTH']))
    assert (out_length, out_width) == (int(out_meta['YMAX']) + 1, int(out_meta['XMAX']) + 1)
    assert 'UTM_ZONE' not in out_meta.keys()

    # input matrix as a GDAL dataset
    ds = gdal.GetDriverByName('MEM').Create('', WIDTH, LENGTH, 1, gdal.GDT_Float32)
    ds.SetGeoTransform((float(meta['X_FIRST']), float(meta['X_STEP']), 0,
                        float(meta['Y_FIRST']), 0, float(meta['Y_STEP'])))
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(int(meta['EPSG']))
    ds.SetProjection(srs.ExportToWkt())
    ds.GetRasterBand(1).WriteArray(data)

    # resample onto the output grid, with the exact coordinate conversion
    west, north = float(out_meta['X_FIRST']), float(out_meta['Y_FIRST'])
    east = west + float(out_meta['X_STEP']) * out_width
    south = north + float(out_meta['Y_STEP']) * out_length
    ds_out = gdal.Warp('', ds, format='MEM', dstSRS='EPSG:4326', resampleAlg='near',
                       outputBounds=(west, south, east, north), width=out_width, height=out_length,
                       errorThreshold=0, dstNodata=np.nan)
    np.testing.assert_array_equal(out_data, ds_out.GetRasterBand(1).ReadAsArray())

    # all pixels of the input matrix are within the output one, up to its outermost pixels
    assert np.isfinite(out_data).sum() > 0.98 * LENGTH * WIDTH


def test_reproject_utm2latlon_block_by_block():
    """Converting the coordinates block by block does not change the result."""
    data = _row_col_data().astype(np.float32)
    out_data1, out_meta1 = reproject_utm2latlon(data, GRIDS['utm_north'])
    out_data2, out_meta2 = reproject_utm2latlon(data, GRIDS['utm_north'], max_num_pixel=1000)
    np.testing.assert_array_equal(out_data1, out_data2)
    assert out_meta1 == out_meta2


def test_reproject_utm2latlon_integer():
    """A matrix in integer comes out in float, with NaN outside of it."""
    data = np.ones((LENGTH, WIDTH), dtype=np.int16)
    out_data = reproject_utm2latlon(data, GRIDS['utm_north'])[0]
    assert out_data.dtype == np.float32
    assert np.isnan(out_data[0, 0])                 # the grid is turned clockwise
    assert np.all(out_data[np.isfinite(out_data)] == 1)


def test_reproject_utm2latlon_reference_pixel():
    """REF_Y/X point at the pixel that shows the reference pixel, REF_LAT/LON at its position."""
    ref_yx = (190, 260)
    meta = {**GRIDS['utm_north'], 'REF_Y': str(ref_yx[0]), 'REF_X': str(ref_yx[1])}
    out_data, out_meta = reproject_utm2latlon(_row_col_data(), meta)

    # the value of the matrix gives the pixel of the input matrix
    value = out_data[int(out_meta['REF_Y']), int(out_meta['REF_X'])]
    assert abs(np.floor(value) - ref_yx[0]) <= 1
    assert abs(value % 1 * 1000 - ref_yx[1]) <= 1

    ref_yx_out = _find_pixel(out_meta, float(out_meta['REF_LAT']), float(out_meta['REF_LON']))
    assert ref_yx_out == (int(out_meta['REF_Y']), int(out_meta['REF_X']))

    # a reference pixel outside of the matrix, as after a subset, is not in the output one
    for ref_yx in [(-1, 150), (LENGTH, 150), (120, -1), (120, WIDTH)]:
        meta = {**GRIDS['utm_north'], 'REF_Y': str(ref_yx[0]), 'REF_X': str(ref_yx[1])}
        out_meta = reproject_utm2latlon(_row_col_data(), meta)[1]
        assert 'REF_Y' not in out_meta.keys() and 'REF_X' not in out_meta.keys()


def test_reproject_utm2latlon_antimeridian():
    """A grid across the antimeridian stays in one piece, with the longitude beyond 180 deg."""
    # UTM zone 60N at 52 N: 180 E is 3 deg east of the central meridian, at about 705.6 km
    # with the reference pixel on the east side of it, where pyproj gives a negative longitude
    ref_yx = (120, 280)
    meta = {**_utm_meta('60N', 32660, 695000, 5770000), 'REF_Y': str(ref_yx[0]), 'REF_X': str(ref_yx[1])}
    out_data, out_meta = reproject_utm2latlon(_row_col_data(), meta)

    west = float(out_meta['X_FIRST'])
    east = west + float(out_meta['X_STEP']) * int(out_meta['WIDTH'])
    assert 179.5 < west < 180 < east < 180.5
    assert np.isfinite(out_data).sum() > 0.98 * LENGTH * WIDTH

    # pixels on both sides of the antimeridian are where they belong
    utm2ll = Transformer.from_crs(32660, 4326, always_xy=True)
    for row, col in [(120, 20), (120, 280)]:
        lon, lat = utm2ll.transform(695000 + 80 * (col + 0.5), 5770000 - 80 * (row + 0.5))
        value = out_data[_find_pixel(out_meta, lat, west + (lon - west) % 360)]
        assert abs(np.floor(value) - row) <= 1
        assert abs(value % 1 * 1000 - col) <= 1

    assert 180 < float(out_meta['REF_LON']) < east
    value = out_data[int(out_meta['REF_Y']), int(out_meta['REF_X'])]
    assert abs(np.floor(value) - ref_yx[0]) <= 1
    assert abs(value % 1 * 1000 - ref_yx[1]) <= 1


def test_reproject_utm2latlon_extent():
    """The output matrix covers the whole input one, whose sides are curved in lat/lon."""
    # across the central meridian of the zone, where the northern side reaches the furthest
    # north, about 200 m beyond its two ends for this matrix of 160 km in width
    length, width = 1500, 2000
    meta = _utm_meta('11N', 32611, 420000, 4000000)
    out_meta = reproject_utm2latlon(np.zeros((length, width), dtype=np.float32), meta)[1]

    # center of the pixels along the northern side of the input matrix
    utm2ll = Transformer.from_crs(32611, 4326, always_xy=True)
    lats = utm2ll.transform(420000 + 80 * (np.arange(width) + 0.5), np.full(width, 4000000 - 40.))[1]
    rows = np.floor((lats - float(out_meta['Y_FIRST'])) / float(out_meta['Y_STEP']))
    assert rows.min() == 0
    assert rows.max() > 2
