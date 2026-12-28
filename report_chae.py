"""Publish Chae gains and identical-support validation against a unity flat."""
import csv
import cv2 as cv
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from prepare_chae import IDS, CACHE, OUT, planes
from register_chae import HELD

LABELS = [p for p,sl in planes()]


def read(label, plane):
    with np.load(CACHE/f'{label}_{plane}.npz') as data:
        return dict(data)


def geomean_norm(a):
    return a/np.exp(np.nanmean(np.log(a),axis=(-2,-1),keepdims=True))


def write_csv(name, fields, rows):
    with (OUT/name).open('w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(fields)
        writer.writerows(rows)


def header():
    h=fits.Header()
    h['INSTRUME']='Canon EOS 450D'
    h['ISOSPEED']=1600
    h['EXPTIME']=.008
    h['FNUMBER']=5.6
    h['FOCALLEN']=55
    h['CFAORDER']='R,G1,G2,B'
    h['BAYERPAT']='RGGB'
    h['XBINNING']=12
    h['YBINNING']=12
    h['CTYPE1']='LINEAR'
    h['CTYPE2']='LINEAR'
    h['CRPIX1']=1.
    h['CRPIX2']=1.
    h['CRVAL1']=7.5
    h['CRVAL2']=5.5
    h['CDELT1']=12.
    h['CDELT2']=12.
    h['COMMENT']='Cell centres in zero-based dcraw -D -4 -t 0 sensor pixels.'
    h['COMMENT']='6x6 samples per Bayer phase. 2 columns cropped left, 4 right.'
    h['COMMENT']='Provisional. No detector interpolation over missing cells.'
    return h


def products():
    runs={label:[read(label,n) for n in LABELS] for label in ('train','all','odd','even')}
    def cube(label,key):
        return np.stack([d[key] for d in runs[label]])
    scores=[]
    traces=[]
    steps=set()
    for label,items in runs.items():
        for name,d in zip(LABELS,items):
            for mode in (('unity','fixed','chae') if label=='train' else ('chae',)):
                steps.add(d[mode+'_history'][-1,0])
                for step,rms,change in d[mode+'_history']:
                    traces.append([label,name,mode,int(step),rms,change])
                if label=='train':
                    for frame,n,scale,raw,scaled,centre,edge in d[mode+'_scores']:
                        scores.append([int(frame),name,mode,int(n),scale,raw,scaled,centre,edge])
    assert len(steps)==1
    # The control and scoring regions must match the original six-frame test.
    with (OUT/'original_validation.csv').open() as f:
        baseline = {(int(row['frame']),row['plane'],row['model']):row
                    for row in csv.DictReader(f)}
    assert len(scores) == len(baseline) == 72
    for frame,plane,model,count,*_ in scores:
        assert count == int(baseline[frame,plane,model]['test_cells'])
    expanded = []
    for name,d in zip(LABELS,runs['train']):
        for model in ('unity','fixed','chae'):
            for j,(frame,count,rms,median) in enumerate(d[model+'_expanded']):
                region = ('all','added','centre18')[j%3]
                expanded.append([int(frame),name,model,region,int(count),rms,median])
    write_csv('extended_validation.csv',['frame','plane','model','region','test_cells',
              'rms_pct','median_absolute_error_pct'],expanded)
    write_csv('validation.csv', ['frame','plane','model','test_cells','control_factor',
              'rms_before_scale_pct','rms_pct','central_rms_pct','outer_rms_pct'], scores)
    write_csv('convergence.csv',['set','plane','model','iteration','log_residual_rms',
              'log_gain_update_rms'],traces)
    write_csv('illumination.csv',['frame','withheld_for_test',*LABELS],
              [[i,int(i in HELD),*level] for i,level in zip(IDS,cube('all','chae_level').T)])
    full=geomean_norm(cube('all','chae'))
    counts=cube('all','coverage')
    training=geomean_norm(cube('train','chae'))
    fixed=geomean_norm(cube('train','fixed'))
    diff=100*np.log(cube('odd','chae')/cube('even','chae'))
    diff-=np.nanmean(diff,axis=(-2,-1),keepdims=True)
    information = cube('all','information')
    previous = cube('all','previous')
    _,labels = cv.connectedComponents(np.uint8(previous[1]<4))
    centre = labels[119,178]
    assert centre != 0
    hole = labels==centre
    central = []
    for i,name in enumerate(LABELS):
        mask = full[i][hole]
        central.append([name,hole.sum(),np.isfinite(mask).sum(),counts[i][hole].min(),
                        np.median(information[i][hole]),np.nanmedian(mask),
                        np.isfinite(diff[i][hole]).sum(),np.sqrt(np.nanmean(diff[i][hole]**2))])
    write_csv('centre.csv',['plane','original_gap_cells','recovered','min_frames',
              'median_sum_weight','median_gain','split_cells','split_log_rms_pct'],central)
    h=header()
    h['BUNIT']='relative'
    h['NCOMBINE']=len(IDS)
    h['NITER']=int(steps.pop())
    h['METHOD']='Chae 2004a with similarity transforms'
    h['MINOBS']=4
    h['REGPEN']=2.
    h['REGSIG']=1.25
    h['HISTORY']='Soft contrast and signal weights. Cauchy residual reweighting.'
    h['HISTORY']='Local Gaussian regularisation on log gain. SUMW excludes prior.'
    h['HISTORY']='OLDCOUNT gives original accepted counts before revised reduction.'
    h['HISTORY']='Geometric mean one on supported cells separately for each plane.'
    h['HISTORY']='Divide dark-subtracted block means by the gain.'
    h['HISTORY']='Primary uses all frames. TRAIN24 excludes six validation frames.'
    hdus=[fits.PrimaryHDU(full,h)]
    for key,arr,unit in [('NFRAMES',counts,'count'),('TRAIN24',training,'relative'),
                         ('FIXED24',fixed,'relative'),('SPLITLOG',diff,'percent'),
                         ('SUMW',information,'weight'),('OLDCOUNT',previous,'count')]:
        hdus.append(fits.ImageHDU(arr,header(),name=key))
        hdus[-1].header['BUNIT']=unit
    fits.HDUList(hdus).writeto(OUT/'chae_flat.fits',checksum=True,overwrite=True)

    # Deliver a block-domain application of the all-frame flat. Retain the
    # fitted-region mask separately from the detector support criterion.
    cells=np.load(CACHE/'cells.npz')
    header2=header()
    header2['BUNIT']='ADU'
    header2['DARKSUB']=True
    header2['FLATCOR']=True
    header2['HISTORY']='Signal / Chae gain. Fitted illumination scales not removed.'
    header2['HISTORY']='NaN if too few samples, nonpositive signal or missing gain.'
    header2['HISTORY']='FITS axes: block x, block y, CFA plane, exposure sequence.'
    for j,i in enumerate(IDS):
        header2[f'FRAME{j+1:02d}']=f'IMG_{i}.CR2'
    corrected=np.where(cells['valid'][:,None],cells['signal']/full,np.nan)
    fits.PrimaryHDU(corrected,header2).writeto(OUT/'wall_corrected.fits',checksum=True,overwrite=True)
    print("G1 synthetic log RMS percent",runs['all'][1]['injection_pct'])
    rows=[]
    for i,name in enumerate(LABELS):
        a,b,c=(runs['train'][i][k+'_scores'] for k in ('unity','fixed','chae'))
        assert np.array_equal(a[:,:2],c[:,:2]) and np.array_equal(a[:,:2],b[:,:2])
        r=[name,*[np.median(t[:,4]) for t in (a,b,c)],np.sum(c[:,4]<a[:,4]),
           np.isfinite(full[i]).mean()*100,np.nanstd(diff[i]),
           *np.nanpercentile(full[i],[5,50,95]),np.nanstd(100*np.log(training[i]/fixed[i]))]
        print(r)
        rows.append(r)
    write_csv('summary.csv',['plane','unity_pct','fixed_pct','chae_pct','improved_of_6',
              'supported_pct','split_log_rms_pct','gain_p05','gain_p50','gain_p95',
              'free_fixed_log_std_pct'],rows)
    return full,runs,counts


def diagnostics(gains,runs,counts):
    ink='#173247'
    plt.rcParams.update({'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#98a6af',
                         'xtick.color':ink,'ytick.color':ink,'axes.titleweight':'bold',
                         'axes.titlelocation':'left','font.size':10})
    fig=plt.figure(figsize=(14,9.5),facecolor='white')
    fig.text(.055,.949,'Canon EOS 450D   /   Weighted Chae flat-field estimate',fontsize=20,weight='bold')
    fig.text(.055,.913,'28 December 2026     •     55 mm     •     f/5.6     •     ISO 1600     •     1/125 s     •     30 dark-subtracted RAW frames',fontsize=11)
    grid=fig.add_gridspec(2,3,left=.055,right=.968,top=.846,bottom=.194,hspace=.34,wspace=.19)
    for i,channel in enumerate(('Red','Green 1','Green 2','Blue')):
        ax=fig.add_subplot(grid[i//2,i%2])
        cmap=plt.get_cmap('viridis').copy()
        cmap.set_bad('#e4e6eb')
        im=ax.imshow(gains[i],cmap=cmap,interpolation='nearest',vmin=.78,vmax=1.22)
        ax.set_title(channel+'    /    %.1f%% coverage'%(100*np.isfinite(gains[i]).mean()),fontsize=11)
        ax.set_xticks([]);ax.set_yticks([])
    cax=fig.add_axes([.055,.128,.588,.019])
    cb=fig.colorbar(im,cax=cax,orientation='horizontal',extend='both',
                    ticks=[.8,.9,1,1.1,1.2])
    cb.set_label('Relative response, geometric mean = 1   •   12 × 12 sensor positions per cell')
    ax=fig.add_subplot(grid[0,2])
    ys,xs=np.indices(gains.shape[1:])
    rad=np.hypot((ys-118.5)/357,(xs-178)/357)
    bins=np.arange(0,.621,.02)
    palette=['#b94642','#047664','#6ba849','#195ca2']
    for i,plane in enumerate(LABELS):
        vals=[np.nanmedian(gains[i][(rad>=l)&(rad<h)]) if np.isfinite(gains[i][(rad>=l)&(rad<h)]).any() else np.nan for l,h in zip(bins,bins[1:])]
        ax.plot(100*(bins[:-1]+.01),vals,label=plane,c=palette[i],lw=1.7)
    ax.legend(ncol=2,frameon=False,fontsize=9)
    ax.set_xlabel('Radius (% of frame width)')
    ax.set_ylabel('Median response')
    ax.set_title('Radial profile',fontsize=12)
    ax.grid(axis='y',alpha=.25)
    ax=fig.add_subplot(grid[1,2])
    y=np.arange(6)
    for mode,c,label,m in [('unity','#a1532b','Unity flat','o'),('chae','#006860','Chae','s')]:
        scores=runs['train'][1][mode+'_scores']
        if mode=='unity':
            baseline=scores[:,4]
        else:
            ax.hlines(y,baseline,scores[:,4],color='#c4cbd0',lw=2)
        ax.scatter(scores[:,4],y,color=c,s=38,label=label,marker=m,zorder=3)
    ax.set_yticks(y,[str(int(x)) for x in scores[:,0]])
    ax.invert_yaxis()
    ax.set_xlabel('Fractional RMS (%)')
    ax.set_title('Green 1   /   six withheld frames',fontsize=12)
    ax.grid(axis='x',alpha=.25)
    ax.legend(ncol=2,frameon=False,loc='upper center',bbox_to_anchor=(.5,-.21))
    fig.text(.055,.035,'The maps use all 30 frames. The six-frame comparison uses the original wall regions and an independent 24-frame fit.',fontsize=10)
    fig.savefig(OUT/'chae_diagnostics.png',dpi=150)
    plt.close(fig)


def centre_diagnostics():
    with fits.open(OUT/'chae_flat.fits') as f:
        gain, weights, split, previous = [f[i].data[1,89:149,148:208]
                                          for i in (0,'SUMW','SPLITLOG','OLDCOUNT')]
    fig,axes = plt.subplots(1,3,figsize=(12,5.1))
    fig.subplots_adjust(left=.04,right=.96,bottom=.18,top=.81,wspace=.16)
    fig.text(.04,.91,'Green 1   /   Central 60 × 60 cells',fontsize=18,weight='bold')
    panels = [(gain,'Relative gain','viridis',1.14,1.22),
              (weights,'Sum of data weights','cividis',0,30),
              (split,'Odd/even log difference (%)','RdBu_r',-6,6)]
    for ax,(data,title,cmap,lo,hi) in zip(axes,panels):
        im = ax.imshow(data,cmap=cmap,vmin=lo,vmax=hi,interpolation='nearest')
        ax.contour(previous<4,levels=[.5],colors='black',linewidths=1.6)
        ax.contour(previous<4,levels=[.5],colors='white',linewidths=.8)
        ax.set_title(title,fontsize=11)
        ax.set_xticks([])
        ax.set_yticks([])
        fig.colorbar(im,ax=ax,orientation='horizontal',pad=.045,aspect=28,extend='both')
    fig.text(.04,.062,'The outline marks the original 752-cell gap. All 30 frames contribute inside it. Lower weights give neighbouring gains more influence.',fontsize=10)
    fig.savefig(OUT/'centre_diagnostics.png',dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    diagnostics(*products())
    centre_diagnostics()
