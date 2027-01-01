from __future__ import print_function
from __future__ import absolute_import
from __future__ import division
from builtins import zip
import numpy as np
from pipeline import *
from pyrap.tables import table
from auxcodes import getpos,MSList
from astropy import units as u
from astropy.coordinates import Angle
import os

# Utility functions for making the cube

def get_freqs_hdus(filenames):
    hdus=[]
    freqs=[]
    g=glob.glob(filenames)
    for f in g:
        hdus.append(fits.open(f))
        header=hdus[-1][0].header
        freqs.append(header['CRVAL4'])

    freqs,hdus = (list(x) for x in zip(*sorted(zip(freqs, hdus), key=lambda pair: pair[0])))
    return freqs,hdus
    
def make_cube(freqs,hdus,outfile):

    chans=[]
    for h in hdus:
        ch,stokes,y,x=h[0].data.shape
        chans.append(ch)
        
    newdata=np.zeros((np.sum(chans),stokes-1,y,x),dtype=np.float32) # -1 on Stokes to remove I
    print('Output file shape is', newdata.shape)
    print('Input file shape (IQU) is', h[0].data.shape)
    for i,h in enumerate(hdus):
        if i==0:
            chb=0
        else:
            chb=sum(chans[:i])
        newdata[chb:chb+chans[i],:,:,:]=h[0].data[:,1:,:,:] # 1: for Stokes to remove I

    ohdu=hdus[0]
    ohdu[0].data=newdata
    ohdu[0].header['NAXIS4']=np.sum(chans)
    hdus[0].writeto(outfile,overwrite=True)

def make_cube_stokes(freqs,hdus,outfile,stokesparam):

    chans=[]
    for h in hdus:
        ch,stokes,y,x=h[0].data.shape
        chans.append(ch)

    report('Original shape %s %s %s %s'%(np.sum(chans),stokes,y,x))
    newdata=np.zeros((np.sum(chans),y,x),dtype=np.float32)
    print('Output file shape is', newdata.shape)
    for i,h in enumerate(hdus):
        report('Doing planes from small cube %s for stokes %s'%(i,stokesparam))
        if i==0:
            chb=0
        else:
            chb=sum(chans[:i])
        newdata[chb:chb+chans[i],:,:]=h[0].data[:,stokesparam,:,:]

    ohdu=hdus[0]
    ohdu[0].data=newdata
    ohdu[0].header['NAXIS3']=np.sum(chans)
    hdus[0].writeto(outfile,overwrite=True)


def do_polcubes(colname,
                CurrentDDkMSSolName,
		uvrange,imageoutname,mslistname,
		ddf_kw,
                beamsize,imsize,cellsize,robust,
                options,catcher,beamsize_minor=None,beamsize_pa=None):

    o=options
    if beamsize_minor is not None and beamsize_pa is None:
        die('If cube minor axis is supplied, position angle must be supplied too')
    mslists=[]
    m=MSList(mslistname)
    ufreqs=sorted(set(m.freqs))

    # do a first pass to try to separate out non-matching frequencies

    maxc=0
    if len(ufreqs)>25:
        print('There are more than 25 frequencies, filtering')
        d={}
        for freq in ufreqs:
            fmslist=[]
            for ms,f in zip(m.mss,m.freqs):
                if f==freq:
                    fmslist.append(ms)
            d[freq]=len(fmslist)
            if len(fmslist)>maxc:
                maxc=len(fmslist)
        ufreqs=[k for k in d if d[k]==maxc]
        print('Now there are %i frequencies' % len(ufreqs))
        if len(ufreqs)>25:
            die('Too many frequencies for Stokes cube')
                
    for i,freq in enumerate(ufreqs):
        print('Image %i: channel map for frequency %.3f MHz' % (i,freq/1e6))
        # iterate over frequencies, finding all MS with the same values
        fmslist=[]
        for ms,f,chan in zip(m.mss,m.freqs,m.channels):
            if f==freq:
                fmslist.append(ms)
                n_chan=len(chan)
        mslistname='stokes-mslist-%i.txt' % i
        mslists.append(mslistname)
        with open(mslistname,'w') as file:
            for ms in fmslist:
                file.write(ms+'\n')

                
        ThisImageName = '%s_IQU_Cube%s'%(imageoutname,i)

        ddf_image(ThisImageName,mslistname,
                  cleanmode=o['cleanmode'],ddsols=CurrentDDkMSSolName,
                  applysols=o['apply_sols'][6],
                  polcubemode=True,
                  AllowNegativeInitHMP=True,
                  majorcycles=0,robust=robust,
                  colname=colname,use_dicomodel=False,
                  uvrange=uvrange,beamsize=beamsize,
                  beamsize_minor=beamsize_minor,beamsize_pa=beamsize_pa,
                  imsize=imsize,cellsize=cellsize,phasecenter=o['phasecenter'],peakfactor=0.001,
                  smooth=True,automask=True,automask_threshold=5,normalization=o['normalize'][2],
                  startchan=0,endchan=n_chan,options=o,
                  catcher=catcher,
                  STEP=1)

    if o['split_polcubes']:

        outfile='%s_StokesQ.cube.dirty.fits'%imageoutname
        if os.path.isfile(outfile) or os.path.isfile(outfile+'.fz'):
            warn('Uncorrected cube file already exists, not making it')
        else:
            report('Making uncorrected cube')
            freqs,hdus=get_freqs_hdus('%s_IQU_Cube*.cube.dirty.fits'%imageoutname)
            outfile = '%s_StokesQ.cube.dirty.fits'%imageoutname
            make_cube_stokes(freqs,hdus,outfile,1)
            
        outfile='%s_StokesU.cube.dirty.fits'%imageoutname
        if os.path.isfile(outfile) or os.path.isfile(outfile+'.fz'):
            warn('Uncorrected cube file already exists, not making it')
        else:
            report('Making uncorrected cube')
            freqs,hdus=get_freqs_hdus('%s_IQU_Cube*.cube.dirty.fits'%imageoutname) 
            outfile = '%s_StokesU.cube.dirty.fits'%imageoutname
            make_cube_stokes(freqs,hdus,outfile,2)

        outfile='%s_StokesQ.cube.dirty.corr.fits'%imageoutname
        if os.path.isfile(outfile) or os.path.isfile(outfile+'.fz'):
            warn('Uncorrected cube file already exists, not making it')
        else:
            report('Making uncorrected cube')
            freqs,hdus=get_freqs_hdus('%s_IQU_Cube*.cube.dirty.corr.fits'%imageoutname)
            outfile = '%s_StokesQ.cube.dirty.corr.fits'%imageoutname
            make_cube_stokes(freqs,hdus,outfile,1)

        outfile='%s_StokesU.cube.dirty.corr.fits'%imageoutname
        if os.path.isfile(outfile) or os.path.isfile(outfile+'.fz'):
            warn('Uncorrected cube file already exists, not making it')
        else:
            report('Making uncorrected cube')
            freqs,hdus=get_freqs_hdus('%s_IQU_Cube*.cube.dirty.corr.fits'%imageoutname)
            outfile = '%s_StokesU.cube.dirty.corr.fits'%imageoutname
            make_cube_stokes(freqs,hdus,outfile,2)
    else:

        outfile='%s_QU.cube.dirty.fits'%imageoutname
        if os.path.isfile(outfile) or os.path.isfile(outfile+'.fz'):
            warn('Uncorrected cube file already exists, not making it')
        else:
            report('Making uncorrected cube')
            freqs,hdus=get_freqs_hdus('%s_IQU_Cube*.cube.dirty.fits'%imageoutname)
            make_cube(freqs,hdus,outfile)

        outfile='%s_QU.cube.dirty.corr.fits'%imageoutname
        if os.path.isfile(outfile) or os.path.isfile(outfile+'.fz'):
            warn('Corrected cube file already exists, not making it')
        else:
            freqs,hdus=get_freqs_hdus('%s_IQU_Cube*.cube.dirty.corr.fits'%imageoutname)
            report('Making corrected cube')
            make_cube(freqs,hdus,outfile)
            
    return mslists
