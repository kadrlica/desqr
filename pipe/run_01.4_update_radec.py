#!/usr/bin/env python
"""
Update RA, DEC from updated WCS. 

Runs over all file in directory: {dirname}/{band}/D*.fits
"""
__author__ = "Alex Drlica-Wagner"
import os
import time
import subprocess
import yaml

from desqr.utils import mkdir

if __name__ == "__main__":
    from desqr.parser import Parser
    parser = Parser(description=__doc__)
    args = parser.parse_args()

    config = args.config
    dirname = config['rawdir']
    #dirname = 'test' #'tmp'

    for band in config['bands']:
        if args.bands and (band not in args.bands): continue
        print("Running %s-band..."%band)
        
        logdir = mkdir(os.path.join(dirname, 'log'))
        logfile = os.path.join(logdir,'update_radec_%s.log'%band)

        # Argument list too long so use xargs...
        cmd  = f'ls {dirname}/{band}/D*.fits | xargs -n 1000 update_radec.py -f'
        cmd += ' -v' if args.verbose else ''
        cmd += f' 2>&1 | tee {logfile}'
        
        #submit = 'csub -q %s -o %s %s'%(args.queue,logfile,cmd)
        submit = cmd
        print(submit)
        if not args.dryrun: subprocess.call(submit, shell=True)
        time.sleep(args.sleep)
    print(f"Wrote log to: {logfile}")
    print("Done.")
