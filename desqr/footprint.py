#!/usr/bin/env python
"""
Count number of objects passing selections over the footprint.
"""
import os
from os.path import join
import glob
from collections import OrderedDict as odict
from multiprocessing import Pool
import functools

import matplotlib
if os.getenv('TERM').startswith('screen') or not os.getenv('DISPLAY'):
    matplotlib.use('Agg')
from matplotlib.colors import LogNorm
import pylab as plt
import numpy as np
import scipy.ndimage as nd

import yaml
import healpy as hp
import fitsio

from desqr import utils
from desqr import plotting
from desqr.const import OBJECT_ID, UNIQUE_ID, BANDS, BADMAG, NSIDES
from desqr.utils import bfield, bfields, load_infiles, mkdir
from desqr.utils import empty, blank, unseen

#MAGVAR = 'WAVG_MAG_PSF'
MAGVAR = 'MAG_AUTO'
EXTVAR = 'EXTENDED_CLASS'
REDVAR = 'EXTINCTION'

# band-dependent magnitude limit
MAGLIM = odict([
    ['g',23.5],
    ['r',23.3],
    ['i',22.5], # was 22.0
    ['z',22.0],
    ['Y',21.0],
])

## SNR > 100 maglim
#MAGLIM = odict([
#    ['g',20.0],
#    ['r',19.5],
#    ['i',18.5], 
#    ['z',18.5],
#    ['Y',17.0],
#])

## any viable magnitude (i.e., detection)
#MAGLIM = odict([
#    ['g', [10, 30] ],
#    ['r', [10, 30] ],
#    ['i', [10, 30] ], 
#    ['z', [10, 30] ],
#    ['Y', [10, 30] ],
#])

# star-galaxy classification
EXTCLASS = odict([
    ['star', [0,1]],
    ['gal' , [2,3]],
    [True  , range(4)],
    [None  , None],
])

# color cuts (if color not in this list, selects all)
COLOR = odict([
    # [color, [ [cmin, cmax], [mmin, mmax]] ]
    ['gr', [ [0.1,0.3], [17,20]] ],
    ['gi', [ [0.2,0.4], [17,20]] ],
])

# Coverage Footprint
def create_columns(bands=BANDS,extclass=False,deredden=False):
    """ Create the list of column names to load. """
    COLUMNS  = ['RA','DEC']
    COLUMNS += bfields(MAGVAR,bands)
    if extclass: 
        COLUMNS += bfields(EXTVAR,bands)
    if deredden:
        COLUMNS += bfields(REDVAR,bands)
    return COLUMNS
    
def select_mag(data, var, mag_range=None):
    """ Select objects based on maglim cut.

    Parameters
    ----------
    data      : input catalog
    var       : magnitude  variable name
    mag_range : allowed magnitude range [min, max]

    Returns
    -------
    selection
    """
    if mag_range is None:
        # NOOP; select everything
        return np.ones(len(data), dtype=bool)
    elif np.isscalar(mag_range):
        return data[var] < mag_range
    elif len(mag_range) == 2:
        return (data[var] > mag_range[0]) & (data[var] < mag_range[1])
    else:
        raise Exception()

def select_color(data, var1, var2, color_range=None):
    """ Select objects based on a color cut. 

    color = data[var1] - data[var2]

    Parameters
    ----------
    data  : input catalog
    var1  : first magnitude variable name
    var2  : second magnitude variable name
    color_range : color range [min, max]

    Returns
    -------
    selection
    """
    # NOOP; select everything
    if color_range is None:
        return np.ones(len(data),dtype=bool)
    
    color = data[var1] - data[var2]
    return (color > color_range[0]) & (color < color_range[1])

def select_class(data, var, values):
    """ Select objects based on discrete classes (star/galaxy).

    Parameters
    ----------
    data   : input catalog
    var    : classification variable
    values : list of allowed values

    Returns
    -------
    selection
    """
    if values is None:
        return np.ones(len(data), dtype=bool)
    else:
        return np.in1d(data[var], values)

def selection_function(data, bands, mag=True, color=False, extclass=None):
    """ Build a function to do a specific selection on mag and class.

    Parameters
    ----------
    bands       : bands to analyze
    mag         : perform magnitude selection
    color       : perform color selection
    extclass    : extended class cut ['star','gal']
    
    
    Returns
    -------
    func : selection function
    """
    sel = np.ones(len(data),dtype=bool)

    # NOOP; select everything
    if (bands == 'any') or (bands is None): 
        return sel

    # Perform magnitude selection
    if mag:
        for b in bands:
            mag_range = MAGLIM[b]
            sel &= select_mag(data, bfield(MAGVAR,b), mag_range)

    # Perform color selection
    if color:
        color_range, mag_range = COLOR[bands]

        if color_range is not None:
            magvar1 = bfield(MAGVAR,bands[0])
            magvar2 = bfield(MAGVAR,bands[1])
            sel &= select_color(data, magvar1, magvar2, color_range)

        if mag_range is not None:
            sel &= select_mag(data, magvar1, mag_range)

    # Perform extended class selection
    if extclass:
        for b in bands:
            extvalues = EXTCLASS[extclass]
            sel &= select_class(data, bfield(EXTVAR,b), extvalues)
            
    return sel

def count(filename, deredden=False):
    """Count the number of objects passing a selection.

    Parameters
    ----------
    filename : file containing the data
    deredden : flag to deredden magnitudes

    Returns
    -------
    ret : dict with [pix,cts] for each selection
    """
    print(filename)

    # Empty return array
    ret = {k: [np.array([],dtype=int),np.array([])] for k in skymaps.keys()}
    
    try:
        data = fitsio.read(filename,columns=COLUMNS)
    except OSError as e:
        nrows = fitsio.FITS(filename)[1].get_nrows()
        if nrows == 0: return ret
        else: raise(e)

    # Deredden the magnitudes
    if deredden:
        for c in COLUMNS:
            if not c.startswith(MAGVAR): continue
            data[c] = data[c] - data[bfield(EXTVAR,c[-1])]

    pixels = hp.ang2pix(nside,data['RA'],data['DEC'],lonlat=True)
    for name,(selfn,counts) in skymaps.items():
        pix,cts = np.unique(pixels[selfn(data)],return_counts=True)
        ret[name] = [pix,cts]
    return ret

def plot_footprint(filename,outfile=None,survey='delve',log=False):
    """ Plot the object density over the footprint """
    print("Reading %s..."%filename)

    counts = hp.read_map(filename)
    nside = hp.get_nside(counts)
    pixarea = hp.nside2pixarea(nside,degrees=True)*3600 #arcmin2
    hpxmap = counts/pixarea
    hpxmap[counts <= 0] = np.nan

    label = r'Object Density (arcmin$^{-2}$)'
    cbar_kwargs = dict(label=label)
    hpxmap_kwargs = dict(xsize=1000)
    if log: hpxmap_kwargs.update(norm=LogNorm())
    hist_kwargs = dict(bins=np.linspace(1/pixarea,100/pixarea,51))
    fig,axes,smap = plotting.plot_hpxmap_hist(hpxmap,survey,cbar_kwargs,hpxmap_kwargs,hist_kwargs)
    axes[1].set_xlabel(label)

    if outfile is None: 
        outfile=os.path.basename(filename).split('.')[0]+'.png'
    print("Writing %s..."%outfile)
    plt.savefig(outfile)
    return fig,axes,smap

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('configfile',help='config file')
    parser.add_argument('-b','--bands',action='append',default=None)
    parser.add_argument('-c','--color',action='store_true')
    parser.add_argument('-d','--deredden',action='store_true')
    parser.add_argument('-e','--extclass',default=None,choices=['star','gal'])
    parser.add_argument('-m','--mag',action='store_true')
    parser.add_argument('-n','--nside',default=1024,type=int)
    parser.add_argument('-p','--pix',default=None,type=int,action='append')
    parser.add_argument('-v','--verbose',action='store_true')
    parser.add_argument('--nproc',default=4,type=int)

    args = parser.parse_args()

    config = yaml.safe_load(open(args.configfile))
    NSIDE = config['nside']
    survey = config['survey']
    catdir = config['catdir']
    catbase = config['catbase']

    # Output nside
    nside = args.nside
    pixarea = hp.nside2pixarea(nside,degrees=True)
    if not args.extclass:
        outdir = mkdir('release/footprint')
        outbase = 'footprint_%s_n%i.fits.gz'
    else:
        outdir = mkdir('release/stargal')
        outbase = 'footprint_{}_%s_n%i.fits.gz'.format(args.extclass)

    bands = config['bands']
    if not args.bands: 
        args.bands = bands + [''.join(bands)] + ['any']

    print("Preparing to count objects...")
    print("  bands: %s"%args.bands)
    print("  maglim: %s"%args.mag)
    print("  color: %s"%args.color)
    print("  extclass: %s"%args.extclass)
    print("  deredden: %s"%args.deredden)

    COLUMNS = create_columns(bands,extclass=args.extclass,deredden=args.deredden)
    print("  columns: %s"%COLUMNS)

    skymaps = odict()
    for i, b in enumerate(args.bands):
        print("Adding %s-band selection..."%b)
        #skymaps[b] = [SELECT[b], empty(nside)]
        #fn = selection_function(b, extclass=EXTCLASS[args.extclass])
        kwargs = dict(bands=b, mag=args.mag, color=args.color, extclass=args.extclass)
        func = functools.partial(selection_function, **kwargs)
        skymaps[b] = [func, empty(nside)]

    # Find healpix pixels
    if args.pix is not None:
        pixels = args.pix
    else:
        pixels = np.arange(hp.nside2npix(config['nside']))

    if len(pixels) == 0:
        msg = "Invalid pixel: %s"%args.pix
        raise Exception(msg)

    filenames = [f"{catdir}/{catbase%p}" for p in pixels]
    filenames = [f for f in filenames if os.path.exists(f)]
    #filenames = filenames[:100]

    print("Processing %i files..."%len(filenames))

    # Launch the jobs
    func    = count
    arglist = list(zip(filenames))
    kwargs  = dict(deredden=args.deredden)
    results = utils.multiproc(func,arglist,kwargs,processes=args.nproc)

    if None in results:
        print("WARNING: %i processes failed..."%results.count(None))

    print("Filling counts...")
    for name, (selfn,counts) in skymaps.items():
        for res in results: 
            if res is None: continue
            pix,cts = res[name]
            counts[pix] = cts

    print("Writing maps...")
    filenames = []
    for name,(selfn,counts) in skymaps.items():
        outfile = join(outdir,outbase%(name,nside))

        print("Writing %s..."%outfile)
        if os.path.exists(outfile): os.remove(outfile)
        hp.write_map(outfile,counts,dtype=int)
        filenames.append(outfile)

    print("Plotting maps...")
    for name in skymaps.keys():
        outfile = join(outdir,outbase%(name,nside))
        pngfile = outfile.replace('.fits.gz','.png')
        plot_footprint(outfile,pngfile,survey=survey)
        
