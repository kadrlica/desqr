#!/usr/bin/env python
"""Shard input catalog files into healpix files."""
import os,shutil
import glob

import numpy as np
import numpy.lib.recfunctions as recfuncs
import pandas as pd
import fitsio
import healpy as hp

from astropy.table import QTable
from desqr.logger import logger
from desqr.utils import mkdir

HPXBASE = 'hpx_%05d.fits'

# Alternative RA,DEC names
ALT_RADEC_COLUMNS = [
    ['RA','DEC'],
    ['RA','Dec'],
    ['ALPHAWIN_J2000','DELTAWIN_J2000'],
    ]

# Object to string conversion
OBJ = '|O'
STR = '|S30'

def read_fits(filename):
    """ Read a FITS file and access data """
    f = fitsio.FITS(filename,'r',upper=True)
    idx = 'LDAC_OBJECTS' if 'LDAC_OBJECTS' in f else 1
    nrows = f[idx].get_nrows()
    logger.info("%i objects found"%nrows)
    if not nrows: 
        f.close()
        return
     
    data = f[idx].read()
    f.close()
    return data
    
def read_csv_float32(filename):
    """
    Read a csv file at 32bit precision (excluding ra/dec columns

    Adapted from: https://stackoverflow.com/a/30495210/4075339
    """
    # Sample 100 rows of data to determine dtypes.
    df_test = pd.read_csv(filename, nrows=100, encoding='ascii')
     
    float_cols = np.array([c for c in df_test if df_test[c].dtype == "float64"])
    exclude = [name for pair in ALT_RADEC_COLUMNS for name in pair]
    float_cols = float_cols[~np.in1d(float_cols,exclude)]
    float32_cols = dict([(c, np.float32) for c in float_cols])

    return pd.read_csv(filename,encoding='ascii',engine='c',dtype=float32_cols).to_records(index=False)

def read_csv(filename, float32=False):
    if float32:
        data = read_csv_float32(filename)
    else:
        data = pd.read_csv(filename,encoding='ascii').to_records(index=False)
    dtype = [(str(n).upper(),d if d!=OBJ else STR) for n,d in data.dtype.descr]
    data = data.astype(dtype) # not efficient...see float32 idea above
    return data

def read_ecsv(filename):
    """ Read an ecsv file using astropy. Convert to a numpy.recarry for consistency. 
    https://docs.astropy.org/en/latest/io/ascii/read.html#reading-gaia-data-tables
    """
    # Read the ecsv file
    tab = QTable.read(filename, format='ascii.ecsv', fill_values=("null", "0"))
    # upper case columns
    names = tab.colnames
    tab.rename_columns(names, list(map(str.upper, names)))
    # Return just the data of the masked array
    data = tab.as_array().data
    # Convert the DESIGNATION string
    dtype = [(str(n).upper(), d if n != 'DESIGNATION' else '|S30') for n,d in data.dtype.descr]
    return data.astype(dtype)

def _to_numpy(col):
    """ Convert a pyarrow ChunkedArray to numpy, preserving dtype.
    Goes through pandas because ChunkedArray.to_numpy() takes no
    arguments in older pyarrow versions. Call only on columns
    without nulls, or on float columns (nulls -> NaN).
    """
    return np.asarray(col.to_pandas())

def read_parquet(filename, columns=None, strlen=30):
    """ Read a parquet file (e.g., Gaia DR4 GaiaSource) into a numpy.recarray.

    Null handling:
      - float columns: null -> NaN
      - integer columns: null -> -1 (counts, codes and *_invalid_reason;
        for Gaia DR4 null integers mark sources not processed, e.g. by RVS)
      - boolean columns: null -> False
      - string columns: null -> b'' (fixed width '|S{strlen}')
    String columns are given a fixed width so that rows from different
    input files can be appended to the same output FITS file.

    Parameters
    ----------
    filename : input parquet file
    columns  : list of columns to read (case insensitive; default all)
    strlen   : fixed width for string columns

    Returns
    -------
    data : numpy.recarray with upper-case column names
    """
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    # Use ParquetFile (not pq.read_table) so that hive-style directory
    # names (e.g., 'region=000') are not added as a partition column.
    pf = pq.ParquetFile(filename)
    if columns is not None:
        lookup = {n.lower(): n for n in pf.schema_arrow.names}
        missing = [c for c in columns if c.lower() not in lookup]
        if missing:
            raise ValueError(f"Columns not found in {filename}: {missing}")
        columns = [lookup[c.lower()] for c in columns]
    table = pf.read(columns=columns)

    arrays, dtype = [], []
    for name, col in zip(table.column_names, table.columns):
        typ = col.type
        if pa.types.is_dictionary(typ):
            col = col.cast(typ.value_type)
            typ = col.type

        if pa.types.is_floating(typ):
            arr = _to_numpy(col)  # nulls -> NaN
            dt = arr.dtype
        elif pa.types.is_integer(typ):
            # -1 for signed ints; max value for unsigned (none in DR4 GaiaSource)
            fill = -1 if pa.types.is_signed_integer(typ) \
                else np.iinfo(typ.to_pandas_dtype()).max
            arr = _to_numpy(pc.fill_null(col, fill))
            dt = arr.dtype
        elif pa.types.is_boolean(typ):
            arr = _to_numpy(pc.fill_null(col, False))
            dt = np.dtype(bool)
        elif pa.types.is_string(typ) or pa.types.is_large_string(typ):
            col = pc.fill_null(col, '')
            nmax = pc.max(pc.binary_length(col.cast(pa.binary()))).as_py() or 0
            if nmax > strlen:
                logger.warning(f"Truncating {name} to {strlen} characters "
                               f"(longest value: {nmax})")
            dt = np.dtype(f'S{strlen}')
            arr = np.array(col.to_pylist(), dtype=dt)
        else:
            msg = f"Unsupported parquet type for column {name}: {typ}"
            raise TypeError(msg)

        arrays.append(arr)
        dtype.append((name.upper(), dt))

    data = np.empty(table.num_rows, dtype=dtype)
    for (name, _), arr in zip(dtype, arrays):
        data[name] = arr
    return data.view(np.recarray)

def read_file(filename, filetype=None,  float32=False, columns=None):
    """
    Abstract file reading to deal with raw catalog files.

    Parameters
    ----------
    filename : input file name.
    filetype : input file type (guess if None)
    float32  : read csv file into float32
    columns  : columns to read (parquet only; default all)

    Returns
    -------
    data : numpy.recarray of the data
    """
    
    if filename.endswith(('.fits','.fits.gz','.fz')) or (filetype == 'fits'):
        data = read_fits(filename)
    elif filename.endswith(('.ecsv','.ecsv.gz')) or (filetype == 'ecsv'):
        data = read_ecsv(filename)
    elif filename.endswith(('.csv','.csv.gz')) or (filetype == 'csv'):
        data = read_csv(filename, float32)
    elif filename.endswith('.parquet') or (filetype == 'parquet'):
        data = read_parquet(filename, columns=columns)
    else:
        msg = f"Unrecognized file format: {filename}"
        raise Exception(msg)

    nrows = len(data)
    logger.info("%i objects found"%nrows)
    if not nrows: 
        return

    names = list(data.dtype.names)
    if ('RA' not in names) and ('DEC' not in names):
        for ra,dec in np.char.upper(ALT_RADEC_COLUMNS):
            if (ra in names) and (dec in names):
                names[names.index(ra)] = 'RA'
                names[names.index(dec)] = 'DEC'
                data.dtype.names = names
                break
        else:
            msg = "No RA,DEC columns found."
            raise ValueError(msg)

    return data

def snr_select(data, snr=20):
    print("WARNING: Horrible SNR Hack!!!")
    olderr = np.seterr(invalid='ignore',divide='ignore')
    sel = (data['FLUX_PSF']/data['FLUXERR_PSF']) >= snr
    np.seterr(**olderr)
    return sel

def pixelize(infiles, outdir='hpx', outbase=HPXBASE, nside=16, force=False,
             filetype=None, float32=False, nest=False, columns=None):
    """
    Break catalog up into a set of healpix files.

    Parameters
    ----------
    infiles : list of input files
    outdir  : output directory
    outbase : output file basename
    nside   : output file nside
    force   : force overwrite
    filetype: input file type
    float32 : cast csv input to float32
    nest    : output file nest scheme
    columns : columns to read (parquet only; default all)

    Returns
    -------
    None
    """

    mkdir(outdir)
    outfiles = sorted(glob.glob(outdir+'/*.fits'))
    if len(outfiles):
        if not force:
            msg = "Found files: %s"%outfiles
            raise Exception(msg)
        else:
            msg  = "Appending to files: %s"%outfiles
            print(msg)

    #if len(outfiles): 
    #    print("Removing existing files...")
    #    map(os.remove,outfiles)

    for i,infile in enumerate(infiles):
        logger.info('(%i/%i) %s'%(i+1, len(infiles), infile))
        data = read_file(infile, filetype, float32, columns)
        if data is None: continue
        #### ADW: Horrible hack for SNR cut!!! Pixelize should not alter table contents
        #logger.warn("HORRIBLE SNR HACK!!!")
        #data = data[snr_select(data, snr=100)]
        #if not len(data): continue
        
        catalog_pix = hp.ang2pix(nside,data['RA'],data['DEC'],nest=nest,lonlat=True)
        #### Add object pixel (hack to get correct byte order)
        #object_pix = ang2pix(NSIDE_OBJ,data['RA'],data['DEC'],nest=True)
        #name = 'HPX%i'%NSIDE_OBJ; dtype = '>i4'
        #data = recfuncs.rec_append_fields(data,name,object_pix,dtype)

        for pix in np.unique(catalog_pix):
            logger.debug("Processing pixel: %s"%pix)

            force_band = True
            if ('BAND' in data.dtype.names) and (not force_band):
                band = np.unique(data['BAND'])
                if len(band) != 1 and not force:
                    msg = "Found bands: %s"%band
                    raise Exception(msg)
                band = ','.join([b.strip() for b in band])
            else:
                band = 'None'

            outfile = os.path.join(outdir,outbase%pix)
            arr = data[catalog_pix == pix]

            header = [
                {'name':'COORDSYS', 'value':'CEL', 'comment':'Coordinate system'},
                {'name':'ORDERING', 'value':'RING', 'comment':'HEALPix ordering scheme'},
                {'name':'NSIDE', 'value':nside, 'comment':'HEALPix nside'},
                {'name':'HPX', 'value':pix, 'comment':'HEALPix pixel (RING)'},
                {'name':'BAND', 'value':band, 'comment':'Photometric band'},
            ]

            with fitsio.FITS(outfile, 'rw') as out:
                # Newer fitsio (e.g., 1.4.2) creates an empty primary HDU on open, so a new
                # file has len(out)==1; only append if the table HDU exists.
                if len(out) > 1:
                    logger.debug(f"Appending to {outfile}")
                    out[1].append(arr)
                else:
                    logger.debug(f"Creating {outfile}")
                    out.write(arr, header=header)
            logger.info(f"Wrote {outfile}.")
            
            #if not os.path.exists(outfile):
            #    logger.debug("Creating %s"%outfile)
            #    out=fitsio.FITS(outfile,mode='rw')
            #    out.write(arr, header=hdr)
            #    out[1].write_key('COORDSYS','CEL',comment='Coordinate system')
            #    out[1].write_key('ORDERING','RING',comment='HEALPix ordering scheme')
            #    out[1].write_key('NSIDE',nside,comment='HEALPix nside')
            #    out[1].write_key('HPX',pix,comment='HEALPix pixel (RING)')
            #    out[1].write_key('BAND',band,comment='Photometric band')
            #else:
            #    logger.debug("Appending to %s"%outfile)
            #    out=fitsio.FITS(outfile,mode='rw')
            #    out[1].append(arr)
            # 
            #logger.debug("Writing %s"%outfile)
            #out.close()

if __name__ == "__main__":
    import argparse
    description = __doc__
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('input',help='input directory or file list')
    parser.add_argument('outdir',help='output directory')
    parser.add_argument('--ra-dec',nargs=2,
                        help='names of input RA,DEC columns (case insensitive)')
    parser.add_argument('-o','--outbase',default=HPXBASE,
                        help='output file basename')
    parser.add_argument('-n','--nside',default=16,type=int,
                        help='output nside')
    parser.add_argument('--nest',action='store_true',
                        help='nested ordering')
    parser.add_argument('-t','--filetype',default=None,
                        choices=['fits','csv','ecsv','parquet'],
                        help='specify input filetype')
    parser.add_argument('-c','--columns',nargs='+',default=None,
                        help='columns to read (parquet only; default all)')
    parser.add_argument('--float32',action='store_true',
                        help='convert columns to float32 (excludes RA,DEC)')
    parser.add_argument('-f','--force',action='store_true',
                        help='append to existing files')
    parser.add_argument('-r','--reverse',action='store_true',
                        help='reverse input order')
    parser.add_argument('-v','--verbose',action='store_true',
                        help='output verbosity')
    args = parser.parse_args()

    if args.verbose: logger.setLevel(logger.DEBUG)
    if args.ra_dec:
        ALT_RADEC_COLUMNS = [args.ra_dec] + ALT_RADEC_COLUMNS

    if os.path.isfile(args.input):
        if args.input.endswith(('.txt','.dat')):
            infiles = np.atleast_1d(np.loadtxt(args.input,dtype=str))
        else: 
            msg = "Unrecognized input: %s"%args.input
            raise IOError(msg)
    elif os.path.isdir(args.input):
        # Grab fits or csv files
        for ext in ['.fits','.fits.gz','.csv','.csv.gz','.ecsv','.ecsv.gz']:
            infiles = sorted(glob.glob(args.input+'/*'+ext))
            if args.reverse: infiles = infiles[::-1]
            if infiles: break
        else:
            # Parquet files may be nested (e.g., data/region=*/sector_*/)
            infiles = sorted(glob.glob(args.input+'/**/*.parquet', recursive=True))
            if args.reverse: infiles = infiles[::-1]
    else:
        msg = "Unrecognized input: %s"%args.input
        raise IOError(msg)

    pixelize(infiles, args.outdir, args.outbase, nside=args.nside,
             force=args.force, filetype=args.filetype,
             float32=args.float32, nest=args.nest, columns=args.columns)
