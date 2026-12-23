import pytest

from mintpy.prep_gamma import extract_metadata4interferogram

DATE1, DATE2 = '20130118', '20130129'

# stand-ins for the GAMMA programs: write what prep_gamma reads from the real ones
GAMMA_PROGRAMS = {
    'create_offset': r"""
test -f "$1" && test -f "$2" || exit 1
printf 'title\n\n\ninterferogram_width: 100\ninterferogram_azimuth_lines: 200\n' > "$3"
""",
    'base_orbit': r"""test -f "$1" && test -f "$2" && printf 'baseline\n' > "$3" """,
    'base_perp': r"""
test -f "$1" && test -f "$2" && test -f "$3" || exit 1
printf ' line  bpara       bperp       blen\n\n'
printf '0 0 0 0 0 0 0 11.5 0\n1 0 0 0 0 0 0 12.5 0\n'
""",
    'SLC_corners': r"""
test -f "$1" || exit 1
printf 'title\n\n'
printf 'latitude (deg.): 31.1 longitude (deg.): 130.1\n'
printf 'latitude (deg.): 32.2 longitude (deg.): 130.2\n'
printf 'latitude (deg.): 33.3 longitude (deg.): 130.3\n'
printf 'latitude (deg.): 34.4 longitude (deg.): 130.4\n'
printf 'center latitude (deg.): 35.5 longitude (deg.): 130.5\n'
""",
}


@pytest.fixture()
def gamma_programs(tmp_path, monkeypatch):
    bin_dir = tmp_path / 'bin'
    bin_dir.mkdir()
    for name, script in GAMMA_PROGRAMS.items():
        exe_file = bin_dir / name
        exe_file.write_text(f'#!/bin/sh\n{script}')
        exe_file.chmod(0o755)
    monkeypatch.setenv('PATH', str(bin_dir), prepend=':')


@pytest.mark.usefixtures('gamma_programs')
@pytest.mark.parametrize('prefix', [
    'TSX_',
    'TSX HDR_',
    'TSX_$(touch injected)_',
    'TSX_;touch injected;_',
])
@pytest.mark.parametrize('has_off_file', [True, False])
def test_extract_metadata4interferogram(tmp_path, monkeypatch, prefix, has_off_file):
    work_dir = tmp_path / 'work'
    ifg_dir = work_dir / 'interferograms' / f'{DATE1}_{DATE2}'
    ifg_dir.mkdir(parents=True)
    monkeypatch.chdir(work_dir)

    unw_file = ifg_dir / f'diff_{DATE1}-{DATE2}_4rlks.unw'
    unw_file.touch()
    for date in [DATE1, DATE2]:
        par_file = ifg_dir / f'{prefix}{date}_4rlks.amp.par'
        par_file.write_text('title\n\n\nrange_samples: 100\nazimuth_lines: 200\n')

    if has_off_file:
        off_file = ifg_dir / f'{prefix}{DATE1}-{DATE2}_4rlks.off'
        off_file.write_text('title\n\n\ninterferogram_width: 100\ninterferogram_azimuth_lines: 200\n')

    # there is no .base_perp or .corner file, so the GAMMA programs are called
    rsc_file = extract_metadata4interferogram(str(unw_file))

    with open(rsc_file) as f:
        atr = dict(line.split() for line in f)
    assert atr['WIDTH'] == '100'
    assert atr['LENGTH'] == '200'
    assert atr['P_BASELINE_TOP_HDR'] == '11.5'
    assert atr['P_BASELINE_BOTTOM_HDR'] == '12.5'
    assert [atr[f'LAT_REF{i}'] for i in range(1, 5)] == ['31.1', '32.2', '33.3', '34.4']
    assert [atr[f'LON_REF{i}'] for i in range(1, 5)] == ['130.1', '130.2', '130.3', '130.4']

    # nothing in the file names was run by a shell
    assert not (work_dir / 'injected').exists()
