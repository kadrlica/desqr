#!/usr/bin/env python
import os
import time
import shutil
import itertools
import glob
from collections import OrderedDict as odict
from functools import wraps
import six
import warnings

import numpy as np
import numpy.lib.recfunctions as rfn
from numpy.lib import NumpyVersion
from scipy.stats import median_abs_deviation
import scipy.ndimage as nd

import fitsio
import healpy as hp

# Need to do better with the logging...
from desqr.logger import logger

# Tools for working with the shell
def pwd():
    # Careful, won't work after a call to os.chdir...
    return os.environ['PWD']

def mkdir(path):
    # https://stackoverflow.com/a/600612/4075339
    import errno
    try:
        os.makedirs(path)
    except OSError as exc:  # Python >2.5
        if exc.errno == errno.EEXIST and os.path.isdir(path):
            pass
        else:
            raise
    return path

def mkscratch():
    if os.path.exists('/scratch/'):    
        return(mkdir('/scratch/%s/'%os.environ['USER']))
    elif os.path.exists('/tmp/'):
        return(mkdir('/tmp/%s/'%os.environ['USER']))
    else:
        raise Exception('...')

def set_defaults(kwargs,defaults):
    for k,v in defaults.items():
        kwargs.setdefault(k,v)
    return kwargs
setdefaults=set_defaults

def mr_nice_guy(value=10):
    """ Play nice. """
    nice = os.nice(0)
    os.nice(value-nice)

def multiproc(func, arglist, kwargs={}, processes=20):
    """
    Wrapper around `apply_async` to call `funcs`.

    func      : callable
    arglist   : list of argument tuples
    kwargs    : keyword arguments shared across calls
    processes : number of processes
    """

    nargs = len(arglist)
    results = nargs*[None]
    
    # Use all CPUs [os.cpu_count()]
    if processes <= 0: processes = None
    
    if processes == 1:
        results = [func(*args,**kwargs) for args in arglist]
    else:
        from multiprocessing import Pool
        pool = Pool(maxtasksperchild=1,processes=processes)
        for i,args in enumerate(arglist):
            def callback(result,i=i):
                results[i] = result
            res = pool.apply_async(func,args,kwargs,callback=callback)
        pool.close()
        pool.join()
        del pool

    return results

def found(filename):
    logger.warning("Found %s; skipping..."%filename)

def is_found(filename,force=False):
    """" Return boolean if file is found. """
    if os.path.exists(filename) and not force:
        found(filename)
        return True
    else:
        return False

def which(program):
    # http://stackoverflow.com/q/377017
    def is_exe(fpath):
        return os.path.isfile(fpath) and os.access(fpath, os.X_OK)

    fpath, fname = os.path.split(program)
    if fpath:
        if is_exe(program):
            return program
    else:
        for path in os.environ["PATH"].split(os.pathsep):
            path = path.strip('"')
            exe_file = os.path.join(path, program)
            if is_exe(exe_file):
                return exe_file

    return None

def isstring(obj):
    """Python 2/3 compatible string check"""
    import six
    return isinstance(obj, six.string_types)

# Various utility functions
def bfield(field,band):
    """ Combine a single field and band. """
    return ('%s_%s'%(field,band.strip())).upper()

def bfields(fields,bands):
    """ Create band-by-band fields. """
    if np.isscalar(fields) and np.isscalar(bands):
        return bfield(fields,bands)
    fields = np.atleast_1d(fields)
    bands  = np.atleast_1d(bands)
    out = [bfield(f,b) for f,b in itertools.product(fields,bands)]
    return out

def unique_pair(a,b):
    A = np.vstack([a,b]).T
    B = A[np.lexsort(A.T[::-1])]
    return B[np.concatenate(([True],np.any(B[1:]!=B[:-1],axis=1)))]

def mean_value(value,labels):
    index = np.unique(labels)
    mean_value = ndimage.mean(value,labels=labels,index=index)
    return mean_value

# Dealing with FITS files
def write_fits(filename,data,header=None,force=False):
    if os.path.exists(filename) and not force:
        found(filename)
        return
    fitsio.write(filename,data,header=header,clobber=force)

write = write_fits

def insert_header_key(filename, name, value, comment=None):
    with fitsio.FITS(filename,'rw') as fits:
        fits[1].write_key(name, value, comment="my comment")
        

def insert_columns(filename,data,ext=1,force=False,check=True):
    """
    Insert columns from a recarray into a table in an existing FITS
    file. Input data must have the same length as existing table. By
    default, several corruption checks are run. If column already
    exists and force=True, then the existing column will be
    overwritten inplace.
    
    Parameters:
    -----------
    filename : the FITS file to insert into
    data     : the recarray to insert
    ext      : the FITS extension (name or index)
    force    : overwrite columns if they already exist

    Returns:
    --------
    None
    """
    logger.info("Insert columns: %s"%filename)
    if not os.path.exists(filename):
        msg = "Requested file does not exist."
        raise IOError(msg)

    # ADW: Better to use the context manager

    with fitsio.FITS(filename, 'rw') as fits:
        oldnames = fits[ext].get_colnames()
        olddtype = fits[ext].get_rec_dtype()
        newnames = data.dtype.names
        overlap = np.in1d(oldnames,newnames)
        
        if np.any(overlap) and not force:
            logger.warning("Found overlapping columns; skipping...")
            return
        if len(data) != fits[ext].get_nrows():
            logger.warning("Number of rows does not match; skipping...")
            return
         
        # Test that at least one other column not corrupted during insert
        test = None
        if np.any(~overlap) and check:
            idx = np.where(~overlap)[0][-1]
            test = oldnames[idx]
            orig = fits[ext].read(columns=[test])
         
        for col in newnames:
            if col not in oldnames:
                msg = "  Inserting column %s"%col
                logger.info(msg)
                fits[ext].insert_column(col,data[col])
            else:
                msg = "  Overwriting column %s"%col
                logger.info(msg)

                try:
                    fits[ext].write_column(col,data[col])
                except ValueError as e:
                    colnum = oldnames.index(col)
                    dtype = fits[ext].get_rec_dtype()[0][colnum]
                    msg = "  Casting column to dtype: %s"%dtype
                    logger.warning(msg)
                    fits[ext].write_column(col,data[col].astype(dtype))

    # The file has already been written, but might as well know...
    if test and check:
        new = fitsio.read(filename,ext=ext,columns=[test])
        np.testing.assert_array_equal(new,orig,"Collateral damage: %s"%test)
        
        name = newnames[0]
        new = fitsio.read(filename,ext=ext,columns=[name])
        np.testing.assert_array_equal(new[name],data[name],
                                      "Input/output mismatch: %s"%name)


def insert_index(filename,data,ext=1,force=False):
    d = fitsio.read(filename,columns=['FILENAME','OBJECT_NUMBER'])    
    if np.any(d[['FILENAME','OBJECT_NUMBER']]!=data[['FILENAME','OBJECT_NUMBER']]):
        raise Exception("Mismatch in FILENAME or OBJECT_NUMBER")

    cols = list(data.dtype.names)
    cols.remove('FILENAME')
    cols.remove('OBJECT_NUMBER')
    insert_columns(filename,data[cols],ext,force)

def ccdnum(infile,outfile=None,force=True):
    """ Grab the CCDNUM from the filename.

    Parameters
    ----------
    infile  : input filename D{expnum:08d}_{band}_[c]{ccdnum}...
    outfile : output filename
    force   : overwrite existing CCDNUM column
    
    Returns
    -------
    None
    """
    
    if outfile is None: outfile = infile
    if os.path.exists(outfile) and not force:
        found(outfile)
        return

    f = fitsio.FITS(outfile,'rw')
    names = np.char.upper(f[1].get_colnames()).tolist()

    if outfile != infile: shutil.copy(infile,outfile)

    if 'CCDNUM' in names:
        print('CCDNUM column already found; skipping...')
        f.close()
        return

    if not 'FILENAME' in names:
        msg = 'FILENAME column not found.'
        f.close()
        raise Exception(msg)

    d = f[1].data
    d = f[1].read(columns=['FILENAME','EXPNUM'])
    ccdnum = np.array([a[2].strip('c') for a in np.char.split(d['FILENAME'],'_')],
                      dtype=int)
    idx = names.index('EXPNUM');

    print("Writing %s..."%outfile)
    f[1].insert_column('CCDNUM',ccdnum,colnum=idx+1)
    f.close()

def load(args):
    infile,columns = args
    logger.debug("Loading %s..."%infile)
    try:
        return fitsio.read(infile,columns=columns)
    except Exception as e:
        logger.error(f"file load error: {infile}")
        raise(e)

def load_infiles(infiles, columns=None, multiproc=False):
    if isstring(infiles):
        infiles = [infiles]

    logger.debug("Loading %s files..."%len(infiles))

    args = zip(infiles,len(infiles)*[columns])

    if multiproc:
        from multiprocessing import Pool
        processes = multiproc if multiproc > 0 else None
        p = Pool(processes,maxtasksperchild=1)
        out = p.map(load,args)
    else:
        out = [load(arg) for arg in args]

    dtype = out[0].dtype
    for i,d in enumerate(out):
        if d.dtype != dtype: 
            # ADW: Not really safe...
            logger.warn("Casting input data to same type.")
            out[i] = d.astype(dtype)

    logger.debug('Concatenating arrays...')
    return np.concatenate(out)

def get_pixels(dirname,filename=None):
    """ Get array of exising pixel/filenames in a directory

    Parameters
    ----------
    dirname  : directory
    filename : filename base

    Returns
    -------
    array : healpix pixels and filenames
    """
    filenames = None

    if filename:
        filenames = glob.glob(os.path.join(dirname,filename))
        if not filenames: raise Exception("No files found.")

    if not filenames:
        filenames = glob.glob(os.path.join(dirname,'*.fits'))
    if not len(filenames):
        filenames = glob.glob(os.path.join(dirname,'*.fits.fz'))
    if not len(filenames):
        filenames = glob.glob(os.path.join(dirname,'*.csv'))

    filenames = sorted(filenames)
    basename = np.char.partition(filenames,'_')[:,0]
    pixels = np.char.partition(basename,'.')[:,0].astype(int)
    array = np.rec.fromarrays([pixels,filenames],names=['pixel','filename'])
    return array

def uid(expnum,ccdnum):
    """ Create unique float from EXPNUM, CCDNUM 
    
    Parameters
    ----------
    expnum : integer expnum 
    ccdnum : integer ccdnum (1-62)
    
    Returns
    -------
    uid   : float constructed from expnum + ccdnum/100.
    """
    return expnum + ccdnum/100.

def ruid(uid):
    """Extract EXPNUM, CCDNUM from unique float
    
    Parameters
    ----------
    uid   : float constructed from expnum + ccdnum/100.
    
    Returns
    -------
    expnum : integer expnum 
    ccdnum : integer ccdnum
    """
    uid = np.asarray(uid)
    expnum = np.floor(uid).astype(int)
    ccdnum = np.round(100 * (uid%1)).astype(int)
    return expnum,ccdnum

def file2pix(filenames):
    filenames = np.atleast_1d(filenames).astype(str)
    basenames = np.char.rpartition(filenames,'/')[:,-1]
    pixels = np.char.rpartition(np.char.partition(basenames,'.')[:,0],'_')[:,-1]
    return pixels.astype(int)

def rename_column(data, old, new):
    """
    Rename a column from old to new.
    """
    names = data.dtype.names

def check_formula(formula):
    """ Check that a formula is valid. """
    if not (('data[' in formula) and (']' in formula)):
        msg = 'Invalid formula:\n %s'%formula
        raise ValueError(msg)

def parse_formula(formula):
    """ Return the columns used in a formula. """
    check_formula(formula)

    columns = []
    for x in formula.split('data[')[1:]:
        col = x.split(']')[0].replace('"','').replace("'",'')
        columns += [col]

    return columns

def skim_data(infile,outfile,columns,select=None,force=False):
    """ Skim data from a FITS file. 

    ADW: Could this be replaced by a ftool?
    """
    logger.info("Running %s..."%infile)
    data,header=fitsio.read(infile,header=True,columns=columns)

    if select:
        check_formula(select)
        logger.debug("  Applying selection: %s"%select)
        data = data[eval(select)]

    if len(data) == 0:
        logger.debug("  No objects pass selection.")
    else:
        logger.debug("  Writing %s..."%outfile)
        write_fits(outfile,data,header=header,force=force)

def add_column(filename,column,formula,force=False):
    """ Add a column to a FITS file.

    ADW: Could this be replaced by a ftool?
    """
    columns = parse_formula(formula)
    logger.info("Adding column: %s"%filename)
    logger.debug("  Reading columns: %s"%columns)
    data = fitsio.read(filename,columns=columns)

    logger.debug('  Evaluating formula: %s'%formula)
    col = eval(formula)

    col = np.asarray(col,dtype=[(column,col.dtype)])
    insert_columns(filename,col,force=force)
    return True

def merge_columns(filename, df, columns, on='EXPNUM', force=False):
    """ Merge and add a column to a FITS file.

    Parameters
    ----------
    filename : input filename
    df : the DataFrame to merge with
    columns : columns to add
    on : column to merge on
    force : overwrite columns if they already exist
    
    Returns
    -------
    True
    """
    import pandas as pd
    logger.info("Merging columns: %s"%filename)
    data = native_byteorder(fitsio.read(filename,columns=[on]))

    merged = pd.DataFrame(data).merge(df,left_on=on,right_on=on)
    assert (merged[on] == data[on]).all()

    out = merged[columns].to_records(index=False)
    insert_columns(filename, out, force=force)
    return True


def get_vizier_catalog(ra,dec,radius=None,**kwargs):
    import warnings
    from astroquery.vizier import Vizier
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    kwargs.setdefault('row_limit',-1)
    coord = SkyCoord(ra*u.deg,dec*u.deg)
    radius = u.Quantity(radius,u.deg)
    vizier = Vizier(**kwargs)
    warnings.filterwarnings("ignore")
    tab = vizier.query_region(coord,radius)
    warnings.resetwarnings()
    return tab[0]

def get_local_catalog(ra,dec,radius,catalog,**kwargs):
    """ Get local catalog from disk 

    Parameters
    ----------
    ra : right ascension of catalog pixel (deg)
    dec: declination of catalog pixel (deg)
    catalog : catalog name
    
    Returns
    -------
    cat : object catalog
    """
    name = catalog.lower()
    mapping = {}
    
    if name in ('gaia_dr1'):
        nside=32
        #dirname = '/data/des40.b/data/gaia/dr1/healpix'
        dirname = '/data/delve01.b/data/gaia/dr1/healpix'
        basename = 'GaiaSource_%05d.fits'
        columns = ['SOURCE_ID','RA','DEC']
        #mapping.update({'RA':'_RAJ2000', 'DEC':'_DEJ2000'})
    elif name in ('gaia','gaia_dr2'): # Default...
        nside=32
        #dirname = '/data/des40.b/data/gaia/dr2/healpix'
        dirname = '/data/delve01.b/data/gaia/dr2/healpix'
        basename = 'GaiaSource_%05d.fits'
        columns = ['SOURCE_ID','RA','DEC']
        #mapping.update({'RA':'_RAJ2000', 'DEC':'_DEJ2000'})
    elif name in ('gaia_edr3'):
        nside=32
        #dirname = '/data/des40.b/data/gaia/edr3/healpix'
        dirname = '/data/delve01.b/data/gaia/edr3/healpix'
        basename = 'GaiaSource_%05d.fits'
        columns = ['SOURCE_ID','RA','DEC']
        #mapping.update({'RA':'_RAJ2000', 'DEC':'_DEJ2000'})
    elif name in ('gaia_dr3'):
        nside=32
        dirname = '/data/delve01.b/data/gaia/dr3/healpix'
        basename = 'GaiaSource_%05d.fits'
        columns = ['SOURCE_ID','RA','DEC']
        #mapping.update({'RA':'_RAJ2000', 'DEC':'_DEJ2000'})
    elif name in ('gaia_dr4'):
        nside=32
        dirname = '/data/delve01.b/data/gaia/dr4/healpix'
        basename = 'GaiaSource_%05d.fits'
        columns = ['SOURCE_ID','RA','DEC']
        #mapping.update({'RA':'_RAJ2000', 'DEC':'_DEJ2000'})
    elif 'atlas' in name:
        nside = 32
        #dirname = '/data/des40.b/data/atlas-refcat2/healpix'
        dirname = '/data/delve01.b/data/atlas-refcat2/healpix'
        basename = 'atlas-refcat2_%05d.fits'
        columns = ['OBJID','RA','DEC','G']
        mapping.update({})
    elif 'ps1' in name:
        nside = 32
        dirname = '/data/des40.b/data/ps1/dr1/healpix'
        basename = 'ps1_dr1_%05d.fits'
        columns = ['RA','DEC']
    elif 'decals' in name:
        nside = 32
        dirname = '/data/des40.b/data/decals/dr8/south_healpix'
        basename = 'decals-dr8-sweep_%05d.fits'
        columns = ['OBJID','RA','DEC']
    else:
        raise Exception('Unrecognized catalog: %s'%catalog)

    pixels = ang2disc(nside, ra, dec, radius, inclusive=True)
    filenames = [os.path.join(dirname,basename%p) for p in pixels]
    filenames = [f for f in filenames if os.path.exists(f)]
    cat = load_infiles(filenames,columns=columns)

    names = [mapping.get(n,n) for n in cat.dtype.names]
    cat.dtype.names = names
    return cat
        
def print_problem(msg):
    import termcolor as color
    print(color(msg,'red'))

def masked_array(array, badvals=hp.UNSEEN):
    if isinstance(array,np.ma.MaskedArray):
        return array
    mask = ~np.isfinite(array) | np.in1d(array, badvals)
    return np.ma.MaskedArray(array, mask=mask, fill_value=np.nan)

def nmad(x):
    """ Function for calcuating and applying NMAD. """
    return median_abs_deviation(x, scale='normal', nan_policy='omit')

def calc_peak(hpxmap, bins=100):
    """ Simple peak from histogram. """
    data = masked_array(hpxmap)
    num, bins = np.histogram(data.compressed(), bins=bins)
    peak = ((bins[1:]+bins[:-1])/2.)[np.argmax(num)]
    return peak

def calc_statistics(hpxmap, q=[5, 16, 50, 84, 95], bins=100):
    """Calculate summary statistics of the map."""
    data = masked_array(hpxmap).filled()

    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        mean = np.nanmean(data)
        median = np.nanmedian(data)
        std = np.nanstd(data)
        p = np.nanpercentile(data, q)
        s68 = np.ptp(np.nanpercentile(data, [16, 84]))
        peak = calc_peak(hpxmap, bins)
        
    if np.isnan(data).all():
        warnings.warn("Statistics calculated on all-NaN array", RuntimeWarning)

    stats = dict(mean=mean, median=median, peak=peak,
                 std=std, q=q, p=p, s68=s68)
    return stats

def print_statistics(hpxmap, q=[5, 16, 50, 84, 95], bins=100, unit=''):
    """Print summary statistics of the map."""
    stats = calc_statistics(hpxmap, q=q, bins=bins)
    pct_str = ', '.join(f'{q_:.0f}' for q_ in stats['q'])
    val_str = ', '.join(f'{p_:.1f}' for p_ in stats['p'])
    print(f"  MEAN: {stats['mean']:.1f} {unit}")
    print(f"  MEDIAN: {stats['median']:.1f} {unit}")
    print(f"  PEAK: {stats['peak']:.1f} {unit}")
    print(f"  STDDEV: {stats['std']:.1f} {unit}")
    print(f"  68% Interval: {stats['s68']:.1f} {unit}")
    print(f"  [{pct_str}]%: {val_str} {unit}")
    return stats
    
def set_memory_limit(mlimit):
    """Set the (soft) memory limit for setrlimit.

    Parameters:
    -----------
    mlimit : soft memory limit (bytes)
                                                                                 
    Returns:
    --------
    soft, hard : memory limits (bytes)
    """
    import resource
    rsrc = resource.RLIMIT_AS
    resource.setrlimit(rsrc, (int(mlimit), int(mlimit)))
    return resource.getrlimit(rsrc)

def native_byteorder(arr):
    """Return arr in native byte order (no-op if already native)."""
    return arr.astype(arr.dtype.newbyteorder("="), copy=False)
        
def verbose(func):
    """
    Decorator for timing functions

    Parameter
    ---------
    func : function to wrap
    
    Returns
    -------
    wrapper : wrapped function
    """
    @wraps(func)
    def wrapper(*args, **kwargs):
        logger.debug("Running %r..."%(func.__name__))
        t0=time.time()
        ret = func(*args,**kwargs)
        logger.debug('%4.2fs'%(time.time()-t0))
        return ret

    return wrapper

def ignore_warning(warning=None):
    """
    Decorator to ignore a given warning occurring during method execution.
    https://stackoverflow.com/a/70292317

    Parameters
    ----------
    warning : Warning type or None
    
    Returns
    -------
    inner : wrapped function
    """

    def inner(func):
        @wraps(func)
        def wrapper(*args, **kwargs):
            with warnings.catch_warnings():
                if warning: warnings.filterwarnings("ignore", category=warning)
                else: warnings.filterwarnings("ignore")
                return func(*args, **kwargs)

        return wrapper

    return inner

# Some default healpix maps
def empty(nside,dtype=int): 
    return np.zeros(hp.nside2npix(nside),dtype=dtype)

def blank(nside,dtype=float): 
    return np.nan*np.ones(hp.nside2npix(nside),dtype=dtype)

def unseen(nside,dtype=float): 
    return hp.UNSEEN*np.ones(hp.nside2npix(nside),dtype=dtype)

def unstructure(arr):
    """Convert structured array to unstructured array.

    Poor stop-gap for recfunctions.structured_to_unstructured 
    in numpy >= 1.16.0

    Parameters
    ----------
    arr : Structured array to convert

    Returns
    -------
    unstructured : Unstructured array
    """
    if NumpyVersion(np.__version__) >= '1.16.0':
        return rfn.structured_to_unstructured(arr)
    else:
        out = rfn.repack_fields(arr.copy())
        dtype = out.dtype[0].str
        return out.view(dtype).reshape(len(out),-1)

def rec_append_fields(rec, names, arrs, dtypes=None):
    """
    Re-implement mlab.rec_append_fields for speed.

    Return a new record array with field names populated with data
    from arrays in *arrs*.  If appending a single field, then *names*,
    *arrs* and *dtypes* do not have to be lists. They can just be the
    values themselves.

    Parameters
    ----------
    rec    : recarray
    names  : names of new fields
    arrs   : values of new fields
    dtypes : dtypes of new fields

    Returns
    -------
    rec : recarray with fields appended
    """
    if (not isstring(names) and iterable(names) and len(names) and isstring(names[0])):
        if len(names) != len(arrs):
            raise ValueError("number of arrays do not match number of names")
    else:  # we have only 1 name and 1 array
        names = [names]
        arrs = [arrs]
    arrs = list(map(np.asarray, arrs))
    if dtypes is None:
        dtypes = [a.dtype for a in arrs]
    elif not iterable(dtypes):
        dtypes = [dtypes]
    if len(arrs) != len(dtypes):
        if len(dtypes) == 1:
            dtypes = dtypes * len(arrs)
        else:
            raise ValueError("dtypes must be None, a single dtype or a list")
    old_dtypes = rec.dtype.descr
    if six.PY2:
        old_dtypes = [(name.encode('utf-8'), dt) for name, dt in old_dtypes]
    newdtype = np.dtype(old_dtypes + list(zip(names, dtypes)))
    newrec = np.recarray(rec.shape, dtype=newdtype)
    for field in rec.dtype.fields:
        newrec[field] = rec[field]
    for name, arr in zip(names, arrs):
        newrec[name] = arr
    return newrec

def tilename2radec(tilename):
    """ Convert tilename string (i.e., DESXXXX+YYYY) to RA, Dec.

    Parameters
    ----------
    tilename : pandas.Series with string
    
    Returns
    -------
    ra,dec : RA, Dec in decimal degrees
    """
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    hms = tilename.str[3:5]+':'+tilename.str[5:7]+':00'
    dms = tilename.str[7:10]+':'+tilename.str[10:12]+':00'
    coord = SkyCoord(hms,dms,unit=(u.hourangle,u.degree))
    return coord.ra.deg, coord.dec.deg

tile2cel = tilename2radec
tile2radec = tilename2radec

def filename2tilename(filenames):
    """ 
    Strip tilename from filename. Assumes filename is structured as:
        */*_TILENAME.*
    """

    filenames = np.array(filenames)
    suffix = np.char.rpartition(filenames,'_')[:,-1]
    tilename = np.char.partition(suffix, '.')[:,0]
    return tilename

def filename2healpix(filenames):
    """ 
    Strip healpix pixel from filename. Assumes filename is structured as:
        */*_HEALPIX.*
    """
    filenames = np.array(filenames)
    suffix = np.char.rpartition(filenames,'_')[:,-1]
    healpix = np.char.partition(suffix, '.')[:,0].astype(int)
    return healpix

def ang2vec(lon, lat):
    """Convert longitude and latitude into array of unit vectors.

    Parameters
    ----------
    lon : longitude (deg)
    lat : latitude (deg)

    Returns
    -------
    vec : 2D array of vectors
    """
    lonr = np.deg2rad(lon)
    latr = np.deg2rad(lat)
    coslat = np.cos(latr)
    return np.stack([
        np.atleast_1d(np.cos(lonr) * coslat),
        np.atleast_1d(np.sin(lonr) * coslat),
        np.atleast_1d(np.sin(latr)),
    ], axis=-1)

def query_disc(nside, vec, radius, inclusive=False, fact=4, nest=False):
    """
    Wrapper around healpy.query_disc to deal with old healpy implementation.

    nside : int
      The nside of the Healpix map.
    vec : float, sequence of 3 elements
      The coordinates of unit vector defining the disk center.
    radius : float
      The radius (in degrees) of the disc
    inclusive : bool, optional
      If False, return the exact set of pixels whose pixel centers lie 
      within the disk; if True, return all pixels that overlap with the disk,
      and maybe a few more. Default: False
    fact : int, optional
      Only used when inclusive=True. The overlapping test will be done at
      the resolution fact*nside. For NESTED ordering, fact must be a power of 2,
      else it can be any positive integer. Default: 4.
    nest: bool, optional
      if True, assume NESTED pixel ordering, otherwise, RING pixel ordering

    """
    try: 
        # New-style call (healpy 1.6.3)
        return hp.query_disc(nside, vec, np.radians(radius), inclusive, fact, nest)
    except Exception as e: 
        print(e)
        # Old-style call (healpy 0.10.2)
        return hp.query_disc(nside, vec, np.radians(radius), nest, deg=False)

def ang2disc(nside, lon, lat, radius, inclusive=False, fact=4, nest=False):
    """
    Wrap `healpy.query_disc` to use lon, lat, and radius in degrees.
    """
    vec = hp.ang2vec(lon, lat, lonlat=True)
    return query_disc(nside, vec, radius, inclusive, fact, nest)

def angsep(lon1, lat1, lon2, lat2):
    """
    Fast angular separation (deg) between two sky coordinates.
    Borrowed from astropy (www.astropy.org)

    Parameters
    ----------
    lon1, lat1 : first set of coordinates (deg)
    lon2, lat2 : second set of coordinates (deg)

    Returns
    -------
    sep : spherical angular separation (deg)

    Notes
    -----
    The angular separation is calculated using the Vincenty formula [1],
    which is slighly more complex and computationally expensive than
    some alternatives, but is stable at at all distances, including the
    poles and antipodes.

    [1] http://en.wikipedia.org/wiki/Great-circle_distance
    """
    lon1,lat1 = np.radians([lon1,lat1])
    lon2,lat2 = np.radians([lon2,lat2])
    
    sdlon = np.sin(lon2 - lon1)
    cdlon = np.cos(lon2 - lon1)
    slat1 = np.sin(lat1)
    slat2 = np.sin(lat2)
    clat1 = np.cos(lat1)
    clat2 = np.cos(lat2)

    num1 = clat2 * sdlon
    num2 = clat1 * slat2 - slat1 * clat2 * cdlon
    denominator = slat1 * slat2 + clat1 * clat2 * cdlon

    return np.degrees(np.arctan2(np.hypot(num1,num2), denominator))

def sphere_centroid(lon, lat, stat='median', labels=None, index=None):
    """Compute the centroid(s) of points on the sphere.

    Coordinates are converted to unit vectors, reduced component-wise
    with the requested statistic, and the resultant vector is converted
    back to angular coordinates. For ``stat='mean'`` this is the
    standard spherical (vector) mean. For ``stat='median'`` the
    component-wise median is used, which is not rotation-invariant and
    is only well-behaved for compact clusters.

    Parameters
    ----------
    lon : array_like
        Longitudes in degrees.
    lat : array_like
        Latitudes in degrees, in [-90, 90].
    stat : {'median', 'mean', 'std'}, optional
        Reduction statistic applied to each Cartesian component.
    labels : array_like of int, optional
        Group label for each point, same length as `lon`. If None
        (default), all points are treated as a single group via a
        faster unlabeled code path.
    index : array_like of int, optional
        Label values for which to compute centroids. Ignored if
        `labels` is None; defaults to ``np.unique(labels)``.

    Returns
    -------
    lon_out : float or ndarray
        Centroid longitude(s) in degrees, in [0, 360). Scalar if
        `labels` is None, otherwise one entry per label in `index`.
    lat_out : float or ndarray
        Centroid latitude(s) in degrees, in [-90, 90]. Same shape
        convention as `lon_out`.
    """
    x, y, z = hp.rotator.dir2vec(lon, lat, lonlat=True)

    if stat == 'mean':
        func, nd_func = np.mean, nd.mean
    elif stat == 'median':
        func, nd_func = np.median, nd.median
    elif stat == 'std':
        func, nd_func = np.std, nd.standard_deviation
    else:
        raise ValueError(f"Unrecognized stat: {stat!r}")
    
    if labels is None:
        # Fast path: single group, no label machinery
        x_out, y_out, z_out = func(x), func(y), func(z)
    else:
        if index is None:
            index = np.unique(labels)
        x_out = nd_func(x, labels=labels, index=index)
        y_out = nd_func(y, labels=labels, index=index)
        z_out = nd_func(z, labels=labels, index=index)

    norm = np.sqrt(x_out**2 + y_out**2 + z_out**2)
    if np.any(norm < 1e-8):
        msg = "Near-degenerate centroid; result unreliable."
        warnings.warn(msg)
        
    lon_out, lat_out = hp.rotator.vec2dir(x_out, y_out, z_out, lonlat=True)
    return lon_out % 360., lat_out
