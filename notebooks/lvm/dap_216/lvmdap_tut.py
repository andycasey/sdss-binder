"""Light tools for the tutorials of the LVM-DAP 2.1.6 products (MWM-LVM workshop, January 2027).

Only numpy, astropy and matplotlib are needed. The LVM-DAP itself does not have to be installed.

    import lvmdap_tut as lt
    dap = lt.read_dap(lt.get_file('helix'))
    lt.field_map(ax, dap, dap['flux_Halpha_6562.85_best_C01'], log=True)
"""
import os
import re
import shutil
import urllib.request
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table
from cycler import cycler
from matplotlib.collections import PatchCollection
from matplotlib.patches import Circle

HERE = Path(__file__).resolve().parent
# On the SDSS BinderHub only ~/home is kept between sessions. In other computers the files go to data/, beside this file.
BINDER_HOME = Path('~/home').expanduser()
# The files are searched for in these directories, in this order. The last one receives the downloads.
DATA_DIRS = [Path(p).expanduser() for p in (HERE / 'data', BINDER_HOME / 'lvm_tutorial_data' if BINDER_HOME.is_dir() else None,
                                            os.environ.get('LVM_TUTORIAL_DATA')) if p]
# Address of the directory with the files. Empty: the files have to be in one of the directories above.
DATA_URL = os.environ.get('LVM_TUTORIAL_URL', 'https://github.com/sfsanchez72/lvmdap_tutorials/releases/download/data-2.1.6')
FILES = {
    'helix': 'dap-rsp342-sn5-bin-00004297.dap.fits.gz',
    'helix_model': 'dap-rsp342-sn5-bin-00004297.model.fits.gz',
    'm33_south': 'dap-rsp342-sn5-bin-00005511.dap.fits.gz',
    'm33_north': 'dap-rsp342-sn5-bin-00005512.dap.fits.gz',
    'rosette_fibers': 'rosette_fibers.dap.fits.gz',
    'rosette_python': 'rosette_python_seed1.dap.fits.gz',
    'rosette_rust': 'rosette_rust_seed1.dap.fits.gz',
    'rosette_rust_2': 'rosette_rust_seed2.dap.fits.gz',
    'templates': 'desi-d48ts-obs-cl-342_pdf.fits.gz',
}

C_KMS = 299792.458
FIBER_DIAMETER = 35.3                                    # arcsec on the sky
FIBER_AREA = np.pi * (FIBER_DIAMETER / 2) ** 2           # arcsec^2
SEQ, DIV = 'plasma', 'coolwarm'                          # quantities of one sign; velocities and differences
BLUE, CORAL, GREEN, GOLD, PURPLE, GREY = '#4F9BD9', '#F0705A', '#4DB37E', '#F2B134', '#A97FD1', '#B9BDC4'


def set_style():
    """Set the style of the figures: large text and pastel colors of high contrast."""
    plt.rcParams.update({
        'font.size': 20, 'axes.labelsize': 20, 'axes.titlesize': 20, 'xtick.labelsize': 20, 'ytick.labelsize': 20,
        'legend.fontsize': 20, 'legend.frameon': False, 'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.top': True, 'ytick.right': True, 'axes.linewidth': 1.4, 'lines.linewidth': 1.8, 'image.cmap': SEQ,
        'mathtext.default': 'regular', 'figure.constrained_layout.use': True, 'figure.dpi': 55,
        'axes.prop_cycle': cycler(color=[BLUE, CORAL, GREEN, GOLD, PURPLE])})


# ----------------------------------------------------------------------------------------------------- files and tables
def get_file(name):
    """Return the path of one file of the tutorials, and download it if needed.

    Parameters
    ----------
    name : str
        Key of ``FILES``, e.g. ``'helix'``, or the name of any other file.
    """
    filename = FILES.get(name, str(name))
    for folder in DATA_DIRS:
        if (folder / filename).is_file():
            return folder / filename
    if not DATA_URL:
        raise FileNotFoundError(f'{filename} is not in {[str(d) for d in DATA_DIRS]}. '
                                'Copy it there, or set LVM_TUTORIAL_DATA or LVM_TUTORIAL_URL.')
    target = DATA_DIRS[-1] / filename
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_name(f'{target.name}.{os.getpid()}.part')      # two notebooks can download the same file
    print(f'Downloading {filename} ...')
    with urllib.request.urlopen(f'{DATA_URL.rstrip("/")}/{filename}', timeout=60) as source, open(partial, 'wb') as out:
        shutil.copyfileobj(source, out)
    partial.replace(target)
    return target


def _text(column):
    """Return a column of identifiers as an array of text without blanks."""
    array = np.asarray(column)
    return np.char.strip(np.char.decode(array, 'utf-8') if array.dtype.kind == 'S' else array.astype(str))


def read_dap(path, estimators=('best',), components=(1, 2)):
    """Read a DAP file of version 2.1.6 as one table, with one row for each spectrum.

    The extensions are joined by the column ``id``. **The rows keep the order of the extension PT, which is also the order
    of the MODEL file.** The names of the columns are those of the file, with two exceptions: the names of the extension
    ``RSP`` that are also used by the gas end in ``_st``, and ``HVCOR`` is the heliocentric correction of the header.

    Parameters
    ----------
    path : str or Path
        ``LABEL.dap.fits.gz`` file.
    estimators : sequence of str
        Estimators to read: ``'best'``, ``'np'``, ``'pek'`` (and ``'pm'`` in the full profile). Fewer is faster.
    components : sequence of int
        Kinematic components to read.

    Returns
    -------
    astropy.table.Table
    """
    wanted = re.compile('(' + '|'.join(e.upper() for e in estimators) + r')_ELINES_[BRI](_\d+)?_C('
                        + '|'.join(f'{c:02d}' for c in components) + ')')
    with fits.open(path) as hdus:
        header = hdus[0].header
        version = str(header.get('PRODVER') or header.get('DAP_VER'))      # format of the file, the same in Python and Rust
        if not version.startswith('2.1'):
            raise ValueError(f'{path}: format {version}. This function reads the products of version 2.1')
        columns = {name: np.asarray(hdus['PT'].data[name]) for name in hdus['PT'].columns.names}
        columns['id'] = _text(columns['id'])
        row = {name: k for k, name in enumerate(columns['id'])}
        size = len(row)

        def add(name, data, rows):
            """Add one column, with NaN (or False, -1, '') in the spectra that the extension does not contain."""
            if len(rows) == size and np.array_equal(rows, np.arange(size)):
                columns[name] = data.astype(data.dtype.newbyteorder('='))
                return
            empty = {'f': np.nan, 'i': -1, 'u': 0, 'b': False}.get(data.dtype.kind, '')
            full = np.full(size, empty, dtype=data.dtype.newbyteorder('='))
            full[rows] = data
            columns[name] = full

        for hdu in hdus:
            if hdu.name != 'RSP' and not wanted.fullmatch(hdu.name):
                continue
            rows = np.array([row[name] for name in _text(hdu.data['id'])])
            for name in hdu.columns.names:
                if hdu.name == 'RSP' and name.removeprefix('e_') in ('Av', 'z', 'disp', 'flux', 'redshift', 'med_flux', 'sys_vel'):
                    add(name + '_st', np.asarray(hdu.data[name]), rows)
                elif name not in columns and name not in ('ID', 'id_fib'):
                    add(name, np.asarray(hdu.data[name]), rows)
        helio = next((header[k] for k in ('WAVE HELIORV_SCI', 'HELIORV_SCI', 'HVCOR') if k in header), np.nan)
        columns['HVCOR'] = np.full(size, float(helio))
        info = {key: header.get(key) for key in ('OBJECT', 'EXPOSURE', 'DAP_VER', 'DAP_SHA', 'DRPVER', 'MWRESULT', 'MWCOMP')}
        info['FIBERS'] = int(header.get('BINNED') or 1)                    # fibers added in each aperture
    return Table(columns, meta=info, copy=False)


def values(table, name):
    """Return one column as an array of floats, with NaN in the masked values."""
    return np.ma.asarray(table[name], dtype=float).filled(np.nan)


def find_columns(table, *texts):
    """Return the names of the columns that contain all the given texts, without those of the errors."""
    return [name for name in table.colnames if all(text in name for text in texts) and not name.startswith('e_')]


def line_ratio(table, first, second, minimum=3.0, component='C01'):
    """Return the ratio of two emission lines, with NaN where the S/N of one of them is below ``minimum``.

    The names contain the wavelength, e.g. ``'[NII]_6583.45'``. A list of names is the sum of several lines.
    """
    result = []
    for lines in (first, second):
        lines = [lines] if isinstance(lines, str) else lines
        flux = sum(values(table, f'flux_{line}_best_{component}') for line in lines)
        error = np.sqrt(sum(values(table, f'e_flux_{line}_best_{component}') ** 2 for line in lines))
        result.append(np.where((flux > minimum * error) & (error > 0), flux, np.nan))
    return result[0] / result[1]


def integrated_fluxes(table, estimator='best', component='C01'):
    """Return a table with the flux of each emission line added over all the spectra.

    It is the sum of the light collected by the fibers. It is **not** corrected for the gaps between them (see
    ``covered_fraction``). The errors are added in quadrature, i.e., as if they were independent.
    """
    tail = f'_{component}' if estimator == 'np' else f'_{estimator}_{component}'
    rows = []
    for name in table.colnames:
        match = re.fullmatch(r'flux_(.+)_(\d+\.\d+)' + re.escape(tail), name)
        if match:
            flux, error = values(table, name), values(table, 'e_' + name)
            good = np.isfinite(flux) & np.isfinite(error) & (error > 0)
            rows.append((f'{match[1]}_{match[2]}', float(match[2]), flux[good].sum(), np.sqrt((error[good] ** 2).sum()), good.sum()))
    result = Table(rows=rows, names=('line', 'wave', 'flux', 'e_flux', 'n'))
    result['SN'] = np.divide(result['flux'], result['e_flux'], out=np.zeros(len(result)), where=np.asarray(result['e_flux']) > 0)
    return result


# ----------------------------------------------------------------------------------------------- positions and profiles
def offsets(table, center=None):
    """Return the offsets (arcmin) in right ascension and declination, including the factor cos(dec).

    ``center`` is a pair (ra, dec) in degrees. The default is the average of the positions.
    """
    ra, dec = np.asarray(table['ra'], float), np.asarray(table['dec'], float)
    ra0, dec0 = center if center is not None else (np.nanmean(ra), np.nanmean(dec))
    return (ra - ra0) * np.cos(np.radians(dec0)) * 60, (dec - dec0) * 60


def _step(x, y):
    """Return the typical distance between neighbors, in the units of the positions."""
    sample = np.linspace(0, len(x) - 1, min(len(x), 300)).astype(int)
    distance = np.hypot(x[sample, None] - x, y[sample, None] - y)
    distance[np.arange(len(sample)), sample] = np.inf
    # The third neighbor: in a binned frame the incomplete apertures of the edges are closer to the first one.
    return np.median(np.sort(distance, axis=1)[:, 2])


def aperture_area(table):
    """Return the area of each spectrum in arcsec^2: that of one fiber, or that of all the fibers added in a binned frame.

    In a binned frame the flux of the apertures with missing fibers is already corrected to that of a complete one.
    """
    return table.meta.get('FIBERS', 1) * FIBER_AREA


def covered_fraction(table):
    """Return the fraction of the sky covered by the fibers, from the distance between the spectra (hexagonal grid)."""
    return aperture_area(table) / (np.sqrt(3) / 2 * (_step(*offsets(table)) * 60) ** 2)


def radial_profile(table, quantity, center, step=0.5, maximum=16.0, error=None):
    """Return the average of a quantity in circular rings.

    Parameters
    ----------
    table : astropy.table.Table
        Table with ``ra`` and ``dec``.
    quantity : array-like
        Value of each spectrum.
    center : tuple
        Right ascension and declination of the center, in degrees.
    step, maximum : float
        Width of the rings and maximum radius, in arcmin.
    error : array-like
        Error of each spectrum.

    Returns
    -------
    tuple
        Radius (arcmin), average, error of the average, and number of spectra of each ring.
    """
    radius = np.hypot(*offsets(table, center))
    quantity = np.asarray(quantity, float)
    error = np.full(len(quantity), np.nan) if error is None else np.asarray(error, float)
    edges = np.arange(0, maximum + step / 2, step)
    mean, e_mean, number = (np.full(len(edges) - 1, np.nan) for _ in range(3))
    for k, (low, high) in enumerate(zip(edges[:-1], edges[1:])):
        ring = (radius >= low) & (radius < high) & np.isfinite(quantity)
        number[k] = ring.sum()
        if number[k]:
            mean[k] = quantity[ring].mean()
            e_mean[k] = np.sqrt(np.nansum(error[ring] ** 2)) / number[k]
    return (edges[:-1] + edges[1:]) / 2, mean, e_mean, number.astype(int)


# -------------------------------------------------------------------------------------------------------------- spectra
def model_rows(path):
    """Return the rows of the DAP table contained in a reduced MODEL file, in increasing order, or None if it is complete."""
    with fits.open(path) as hdus:
        return np.asarray(hdus['ROWS'].data['row'], int) if 'ROWS' in hdus else None


def write_reduced_model(path, target, rows):
    """Write a MODEL file with only some of the spectra, for the tutorials."""
    rows = np.unique(rows)
    with fits.open(path) as hdus:
        new = fits.HDUList([fits.PrimaryHDU(np.asarray(hdus[0].data[:, rows]), hdus[0].header)])
        for name in ('ERROR', 'MASK'):
            new.append(fits.ImageHDU(np.asarray(hdus[name].data[rows]), hdus[name].header, name=name))
        new.append(fits.BinTableHDU(Table({'row': rows}), name='ROWS'))
        new.writeto(target, overwrite=True)


def read_model(path, rows=None):
    """Read a MODEL file, or only some of its spectra.

    Parameters
    ----------
    path : str or Path
        ``LABEL.model.fits.gz`` file.
    rows : sequence of int
        Rows to read, in the order of the table of ``read_dap``. The default is all of them. The reduced files of the
        tutorials contain only some of the spectra: ``model_rows`` returns which ones.

    Returns
    -------
    tuple
        Wavelength (Angstrom, air, observed frame) and a dictionary ``{name of the plane: spectra}`` in units of
        1e-16 erg/s/cm2/A, with the additional planes ``error`` and ``mask``.
    """
    rows = slice(None) if rows is None else np.atleast_1d(rows)
    available = model_rows(path)
    if available is not None and not isinstance(rows, slice):
        missing = np.setdiff1d(rows, available)
        if len(missing):
            raise ValueError(f'The rows {missing.tolist()} are not in the reduced file {path}. See lt.model_rows')
        rows = np.searchsorted(available, rows)
    with fits.open(path) as hdus:
        header, data = hdus[0].header, hdus[0].data
        wave = header['CRVAL1'] + header['CDELT1'] * (np.arange(header['NAXIS1']) + 1 - header.get('CRPIX1', 1))
        first = np.asarray(data[0][rows], np.float32)
        scale = 1e16 if np.nanmax(np.abs(first)) < 1e-5 else 1.0
        planes = {header[f'NAME{k}'].strip(): np.asarray(data[k][rows], np.float32) * np.float32(scale) for k in range(header['NAXIS3'])}
        planes['error'] = np.asarray(hdus['ERROR'].data[rows], np.float32) * np.float32(scale)
        planes['mask'] = np.asarray(hdus['MASK'].data[rows], bool)
    return wave, planes


# -------------------------------------------------------------------------------------------------------------- figures
def field_map(ax, table, quantity, label='', cmap=None, vmin=None, vmax=None, log=False, center=None, colors=None):
    """Draw a map with one circle, of the size of the distance between them, for each spectrum.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Axes of the map.
    table : astropy.table.Table
        Table with ``ra`` and ``dec``.
    quantity : array-like
        Value of each spectrum. The values that are not finite are drawn in grey.
    label : str
        Text of the color bar.
    cmap : str
        Color map: ``lt.SEQ`` (default) or ``lt.DIV``.
    vmin, vmax : float
        Limits. The default is the percentiles 2 and 98.
    log : bool
        Draw the decimal logarithm.
    center : tuple
        Origin of the offsets (ra, dec), in degrees.
    colors : array-like
        RGB color of each spectrum, instead of ``quantity``.
    """
    x, y = offsets(table, center)
    size = _step(x, y) / 2
    circles = np.array([Circle(position, size) for position in zip(x, y)])
    if colors is not None:
        ax.add_collection(PatchCollection(circles, facecolor=np.asarray(colors), edgecolor='none'))
    else:
        z = np.ma.asarray(quantity, dtype=float).filled(np.nan)
        if log:
            z = np.log10(np.where(z > 0, z, np.nan))
        good = np.isfinite(z)
        ax.add_collection(PatchCollection(circles[~good], facecolor='#E6E8EB', edgecolor='none'))
        if good.any():
            low, high = np.percentile(z[good], [2, 98])
            drawn = PatchCollection(circles[good], cmap=cmap or SEQ, edgecolor='none')
            drawn.set_array(z[good])
            drawn.set_clim(low if vmin is None else vmin, high if vmax is None else vmax)
            ax.add_collection(drawn)
            ax.figure.colorbar(drawn, ax=ax, label=label, shrink=0.85)
    ax.set(xlim=(x.max() + 2 * size, x.min() - 2 * size), ylim=(y.min() - 2 * size, y.max() + 2 * size), aspect='equal',
           xlabel=r'$\Delta$RA (arcmin)', ylabel=r'$\Delta$Dec (arcmin)')


def rgb_map(ax, table, red, green, blue, gamma=0.5, percentile=99, component='C01', center=None):
    """Draw a three-color map with one emission line in each channel (names as ``'[NII]_6583.45'``).

    Each channel is divided by its own ``percentile`` and raised to ``gamma``. Then the colors are qualitative.
    """
    channels = np.stack([values(table, f'flux_{line}_best_{component}') for line in (red, green, blue)], axis=1)
    channels = np.nan_to_num(channels / np.nanpercentile(channels, percentile, axis=0))
    field_map(ax, table, None, colors=np.clip(channels, 0, 1) ** gamma, center=center)
    for height, line, color in ((0.95, red, 'red'), (0.89, green, 'green'), (0.83, blue, 'blue')):
        ax.text(0.03, height, line.split('_')[0].replace('Halpha', r'H$\alpha$'), color=color, transform=ax.transAxes, weight='bold', va='center')
