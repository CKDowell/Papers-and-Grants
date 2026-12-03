# -*- coding: utf-8 -*-
"""
Created on Sat Sep 19 11:10:12 2026

@author: dowel
"""

import numpy as np
import pandas as pd
import src.utilities.funcs as fc
from analysis_funs.optogenetics import opto 
from analysis_funs.regression import fci_regmodel
import os
import matplotlib.pyplot as plt 
from analysis_funs.utilities import imaging as im
from skimage import io, data, registration, filters, measure
from scipy import signal as sg
from analysis_funs.CX_imaging import CX
from analysis_funs.CX_analysis_col import CX_a
from src.utilities import funcs as fn
from scipy import stats
from Utilities.utils_general import utils_general as ug
from Utilities.utils_plotting import uplt
plt.rcParams['font.sans-serif'] = 'Arial'
from EdgeTrackingOriginal.ETpap_plots.ET_paper import ET_paper

groups = {
    "FC2": ["Y:\Data\FCI\Hedwig\FC2_maimon2\\240418\\f1\\Trial3",
    "Y:\Data\FCI\Hedwig\FC2_maimon2\\240418\\f2\\Trial3",
    "Y:\Data\FCI\Hedwig\FC2_maimon2\\240502\\f1\\Trial2",
    "Y:\Data\FCI\Hedwig\FC2_maimon2\\240514\\f1\\Trial2",
    "Y:\Data\FCI\Hedwig\FC2_maimon2\\241104\\f1\\Trial5",
    "Y:\Data\FCI\Hedwig\FC2_maimon2\\241106\\f1\\Trial2",
    r"Y:\Data\FCI\Hedwig\FC2_maimon2\250128\f1\Trial4"
    ],
    "hDeltaC": [r"Y:\Data\FCI\Hedwig\hDeltaC_SS02863\250411\f1\Trial1",# Phase recording is not the best - strong pointer
    #r"Y:\Data\FCI\Hedwig\hDeltaC_SS02863\250605\f1\Trial3",# Not many jumps, weak pointer
    r"Y:\Data\FCI\Hedwig\hDeltaC_SS02863\250605\f2\Trial2", # Strong pointer
    r"Y:\Data\FCI\Hedwig\hDeltaC_SS02863\250714\f1\Trial2",# Strong pointer, just like FC2
    r"Y:\Data\FCI\Hedwig\hDeltaC_SS02863\250718\f1\Trial1", # Points away ******
    r"Y:\Data\FCI\Hedwig\hDeltaC_SS02863\250718\f2\Trial3", # Strong pointer
    r"Y:\Data\FCI\Hedwig\hDeltaC_SS02863\250721\f1\Trial2",# Strong pointer
    r"Y:\Data\FCI\Hedwig\hDeltaC_SS02863\250907\f1\Trial2",# Good pointer
       
    ],
    "hDeltaJ": [r"Y:\Data\FCI\Hedwig\hDeltaJ\240529\f1\Trial3",#Good pointer
    r"Y:\Data\FCI\Hedwig\hDeltaJ\251011\f1\Trial1",
    r"Y:\Data\FCI\Hedwig\hDeltaJ\251022\f1\Trial2",
    r'Y:\Data\FCI\Hedwig\hDeltaJ\251121\f2\Trial1',
    r'Y:\Data\FCI\Hedwig\hDeltaJ\260115\f1\Trial2',    
    r'Y:\Data\FCI\Hedwig\hDeltaJ\260127\f1\Trial1',
    r'Y:\Data\FCI\Hedwig\hDeltaJ\260203\f1\Trial2'
    ],
    
    "hDeltaH":[ 
        r"Y:\Data\FCI\Hedwig\hDeltaH_SS92512\251204\f1\Trial2", # Good signal and tracking but not good jump data
        r"Y:\Data\FCI\Hedwig\hDeltaH_SS92512\251204\f2\Trial3", # Only 10 entries. Fly stopping in plume which could be good to test motor correlation
              r'Y:\Data\FCI\Hedwig\hDeltaH_SS92512\251209\f1\Trial3', # 30 entries, bump sharpenning in plume. Variation in motor correlation
              r"Y:\Data\FCI\Hedwig\hDeltaH_SS92512\260109\f1\Trial2",# 28 entries
        r"Y:\Data\FCI\Hedwig\hDeltaH_SS92512\260109\f2\Trial1"], #Nice dataset. Some ET bouts followed by plume traversal]
    
    
    # "hDeltaC_FC2": [r'Y:\Data\FCI\Hedwig\hDeltaC_68A10_FC2_GCaMP_RCaMP\260131\f1\Trial2',
    #     r'Y:\Data\FCI\Hedwig\hDeltaC_68A10_FC2_GCaMP_RCaMP\260201\f1\Trial3',
    #     r'Y:\Data\FCI\Hedwig\hDeltaC_68A10_FC2_GCaMP_RCaMP\260211\f1\Trial2'],
    
    "hDeltaC_FC2_EPG": [
        r'Y:\Data\FCI\Hedwig\68A10_60D05_FC2_GC8s_RC3\260331\f1\Trial3', # 6 jumps
        r'Y:\Data\FCI\Hedwig\68A10_60D05_FC2_GC8s_RC3\260426\f1\Trial1', # 8 jumps
        #r'Y:\Data\FCI\Hedwig\68A10_60D05_FC2_GC8s_RC3\260425\f2\Trial3', # 3 jumps
        #r'Y:\Data\FCI\Hedwig\68A10_60D05_FC2_GC8s_RC3\260401\f1\Trial2', # Some nice tracking 3 jumps
        r'Y:\Data\FCI\Hedwig\68A10_60D05_FC2_GC8s_RC3\260429\f2\Trial1',# 17 jumps
        r'Y:\Data\FCI\Hedwig\68A10_60D05_FC2_GC8s_RC3\260616\f1\Trial2', # 6 jumps
        r'Y:\Data\FCI\Hedwig\68A10_60D05_FC2_GC8s_RC3\260623\f1\Trial2', # 6 jumps
        r'Y:\Data\FCI\Hedwig\68A10_60D05_FC2_GC8s_RC3\260707\f1\Trial3' # 7 jumps
        ],
    
    "hDeltaJ_FC2": [r'Y:\Data\FCI\Hedwig\FC2_GCaMP8s_hDeltaJ_RCaMP3\260922\f1\Trial2', # 12 jumps
                    r'Y:\Data\FCI\Hedwig\FC2_GCaMP8s_hDeltaJ_RCaMP3\260923\f1\Trial2', # 7 jumps, FC2 and hDeltaJ highly correlated
                    ],
    
    
    
    "hDeltaM":[r"Y:\Data\FCI\Hedwig\hDeltaM_SS59766\250829\f1\Trial2" ],
    
    "hDeltaK": [r"Y:\Data\FCI\Hedwig\hDeltaK_SS63089\250807\f2\Trial4"],
    
    "PFN_pm": [r"Y:\Data\FCI\Hedwig\PFNpm_SS00191\260826\f1\Trial3",
        r"Y:\Data\FCI\Hedwig\PFNpm_SS00191\261013\f1\Trial3"]
    
    
}
all_flies = {}

for group_name, datadirs in groups.items():
    all_flies[group_name] = {}
    
    for i, datadir in enumerate(datadirs):
        print(f"[{group_name}] {datadir}")
        if group_name=='hDeltaC_FC2':
            etp = ET_paper(datadir,regions=['fsb1_ch1','fsb2_ch2'])
        elif group_name=='hDeltaC_FC2_EPG':
            etp = ET_paper(datadir,regions=['eb_ch1','fsb1_ch1','fsb2_ch2'])
        elif group_name=='PFN_pm':
            etp = ET_paper(datadir,regions= ['pfn_l_16','pfn_r_16','pfn_l','pfn_r'] )
        elif group_name=='hDeltaJ_FC2':
            etp = ET_paper(datadir,regions = ['fsb1_lower_ch1','fsb2_ch2'])
        else:
            etp = ET_paper(datadir)
        all_flies[group_name][i] = etp
#%% Average return duration
plt.close('all')
dchoices = ['hDeltaJ','hDeltaC','FC2',"hDeltaC_FC2_EPG"]
all_jumps = np.array([])
n = 0
for d in dchoices:
    data = all_flies[d]
    for f in data:
        cxa = data[f].cxa
        jumps = cxa.get_jumps()
        jlen = (jumps[:,2]-jumps[:,1])/10
        all_jumps = np.append(all_jumps,jlen)
        n+=1
        
plt.hist(all_jumps,np.arange(0,60,1),color='k',density=True)
medjump = np.median(all_jumps)
iqr = [np.percentile(all_jumps,75),np.percentile(all_jumps,25)]
modjump = stats.mode(np.round(all_jumps))[0]
meanjump = np.mean(all_jumps)

plt.plot([medjump,medjump],[0,.1],color='r')
plt.plot([modjump,modjump],[0,.1],color='b')
plt.plot([meanjump,meanjump],[0,.1],color='g')
plt.text(40,.1,'Median: '+str(np.round(medjump,decimals=1))+ ' s',color='r',fontsize=15)
plt.text(40,.09,'Mode: '+str(np.round(modjump,decimals=1))+' s',color='b',fontsize=15)
plt.text(40,.08,'Mean: '+str(np.round(meanjump,decimals=1))+ ' s',color='g',fontsize=15)

plt.xlabel('Jump return time (s)',fontsize=15)
plt.ylabel('Probability',fontsize=15)
plt.xticks(fontsize=15)
plt.yticks(fontsize=15)
plt.xlim([0.1,60])
savedir = 'Y:\Data\FCI\FCI_summaries\hDelta_FC2_Comparison'
plt.savefig(os.path.join(savedir,'jump_return_time.png'))
#%% Bump regression average fluorescence and PVA
# PFN is special because of bridge
regchoice = ['odour onset', 'odour offset', 'in odour', 
                                'cos heading pos','cos heading neg', 'sin heading pos', 'sin heading neg',
                                'angular velocity pos',
                                #'translational vel dirs',
                                'translational vel','stationary',
                                'ramp down since exit','ramp to entry']
dchoice = 'hDeltaJ'
data = all_flies[dchoice]

plt.close('all')
for f in data:
    cxa = data[f].cxa
    if dchoice =='PFN_pm':
        
        w = np.append(cxa.pdat['wedges_pfn_r_16'][:,:,np.newaxis],cxa.pdat['wedges_pfn_l_16'][:,:,np.newaxis],axis=2)
        ca = np.mean(w,axis=2)
        pvar = ug.get_pvas(w[:,:,0]);pval = ug.get_pvas(w[:,:,1])
        pva = np.append(pvar[:,np.newaxis],pval[:,np.newaxis],axis=1)
        run_colours = ['r','b']
    else:
        w = cxa.pdat['wedges_fsb_upper']
        ca = np.mean(w,axis=1)[:,np.newaxis]
        pva = ug.get_pvas(w)[:,np.newaxis]
        run_colours = ['k']
        
    if f==0:
        output_data = np.zeros((len(regchoice),pva.shape[1],2,len(data)))
        output_data_pva = np.zeros((len(regchoice),pva.shape[1],2,len(data)))
        
    for i in range(np.shape(pva)[1]):
        fc = fci_regmodel(ca[:,i],cxa.ft2,cxa.pv2)
        fc.run(regchoice)
        fc.run_dR2(10,fc.xft)
        plt.figure(101)
        plt.subplot(1,2,1)
        plt.plot([0,len(regchoice)],[0, 0],color='k',linestyle='--') 
        plt.plot(-fc.dR2_mean*np.sign(fc.coeff_cv[:-1]),color=run_colours[i],alpha=.5)
        
        output_data[:,i,0,f] = -fc.dR2_mean*np.sign(fc.coeff_cv[:-1])
        plt.xticks(np.arange(0,len(regchoice)),labels=regchoice,rotation=90)
        plt.subplots_adjust(bottom=0.4)
        plt.ylabel('delta R2 * sign(coeffs)')
        fc.plot_example_flur()
        plt.xlabel('Regressor name')
        plt.show()
        plt.figure(101)
        plt.subplot(1,2,2)
        plt.plot([0,len(regchoice)],[0, 0],color='k',linestyle='--') 
        plt.plot(-fc.dR2_mean*np.sign(fc.coeff_cv[:-1])/fc.cvR2,color=run_colours[i],alpha=.5)
        
        output_data[:,i,1,f] = -fc.dR2_mean*np.sign(fc.coeff_cv[:-1])/fc.cvR2
        plt.xticks(np.arange(0,len(regchoice)),labels=regchoice,rotation=90)
        plt.subplots_adjust(bottom=0.4)
        plt.ylabel('delta R2 * sign(coeffs)')
        plt.show()

        fc = fci_regmodel(pva[:,i],cxa.ft2,cxa.pv2)
        fc.run(regchoice)
        fc.run_dR2(10,fc.xft)
        plt.figure(99)
        plt.subplot(1,2,1)
        plt.plot([0,len(regchoice)],[0, 0],color='k',linestyle='--') 
        plt.plot(-fc.dR2_mean*np.sign(fc.coeff_cv[:-1]),color=run_colours[i],alpha=.5)
        output_data_pva[:,i,0,f] = -fc.dR2_mean*np.sign(fc.coeff_cv[:-1])
        plt.xticks(np.arange(0,len(regchoice)),labels=regchoice,rotation=90)
        plt.subplots_adjust(bottom=0.4)
        plt.ylabel('delta R2 * sign(coeffs)')
        plt.show()
        plt.figure(99)
        plt.subplot(1,2,2)
        plt.plot([0,len(regchoice)],[0, 0],color='k',linestyle='--') 
        plt.plot(-fc.dR2_mean*np.sign(fc.coeff_cv[:-1])/fc.cvR2,color=run_colours[i],alpha=.5)
        output_data_pva[:,i,1,f] = -fc.dR2_mean*np.sign(fc.coeff_cv[:-1])/fc.cvR2
        plt.xticks(np.arange(0,len(regchoice)),labels=regchoice,rotation=90)
        plt.subplots_adjust(bottom=0.4)
        plt.ylabel('delta R2 * sign(coeffs)')
        fc.plot_example_flur()
        plt.xlabel('Regressor name')
        plt.show()

outmean = np.mean(output_data,axis=3)
outmean_pva = np.mean(output_data_pva,axis=3)
for i in range(2):
    plt.figure(101)
    plt.subplot(1,2,i+1)
    for p in range(pva.shape[1]):
        plt.plot(outmean[:,p,i],color=run_colours[p],linewidth=2)
        
    plt.figure(99)
    plt.subplot(1,2,i+1)
    for p in range(pva.shape[1]):
        plt.plot(outmean_pva[:,p,i],color=run_colours[p],linewidth=2)
    
#%% 
f = 4
dchoice = 'hDeltaH'
cxa = all_flies[dchoice][f].cxa
ca = np.mean(cxa.pdat['wedges_fsb_upper'],axis=1)
fc = fci_regmodel(ca,cxa.ft2,cxa.pv2)
#cxa.plot_traj_arrow_heat(['fsb_upper'],ca,a_sep=20,traindat=False,fulldat=True,colormap='magma',cmin=-0,cmax=.75,scaler=50)
tt = cxa.pv2['relative_time'].to_numpy()
ins = cxa.ft2['instrip'].to_numpy()
pstart = np.where(ins>0)[0][0]

fc.example_trajectory_jump(ca,cxa.ft,cmap='magma',cmin=0,cmax=.75,selection=[tt[pstart],tt[-1]])

#%% J epg ofset over time
d = 'hDeltaJ'
data = all_flies[d]
colours = uplt.columnar_colours()
plt.close('all')
for f in data:
    cxa = data[f].cxa
    hdb = cxa.pdat['phase_eb']
    hdj = cxa.pdat['phase_fsb_upper']
    ins = cxa.ft2['instrip'].to_numpy()
    t = np.arange(0,len(ins))/10
    # plt.plot(t,ins,color='r')
    # plt.scatter(t,hdb,color='k',s=3)
    # plt.scatter(t,hdj,color=colours[0,:],s=3)
    u =  ug()
    dx,dy,dd = u.get_velocity(cxa.ft2['ft_posx'].to_numpy(),cxa.ft2['ft_posy'].to_numpy(),t)
    plt.figure()
    da = 1+ug.circ_subtract(hdj,hdb)/np.pi
    #plt.plot(t,da,color='k')
    plt.scatter(t,da,color='k',s=5)
    plt.plot(t,ins*2,color='r')
    plt.plot(t[1:],-2+dd/10,color=[.5,.5,.5])
    jumps = cxa.get_entries_exits_like_jumps()
    amp = np.mean(cxa.pdat['wedges_fsb_upper'],axis=1)
    pva = ug.get_pvas(cxa.pdat['wedges_fsb_upper'])
    plt.plot(t,amp*2-1,color=colours[0,:])
    for ij,j in enumerate(jumps):
        plt.text(t[j[0]],np.pi+.3,ij)
    
    plt.plot([0,t[-1]],[1,1],color='g')
    cxa.get_jumps()
    plt.title(cxa.side)
    plt.plot([0,t[-1]],[1+cxa.side/2,1+cxa.side/2],color='g',linestyle='--')
    plt.plot(t,2*pva+2.1,color = colours[0,:])
    
    cxa.plot_traj_arrow_new(regions=['eb','fsb_upper'],a_sep=5)
    
#%% Amplitude histograms over time
savedir = r'Y:\Data\FCI\FCI_summaries\hDelta_FC2_Comparison\signal_amplitudes'

plt.close('all')

pbins = [0,4,8,16,32,60]
pbinsx = [2,6,12,24,46,60]
dchoices = ['hDeltaH','hDeltaJ','hDeltaC','FC2']

plotx = np.append(np.array([-10,-5]),pbinsx)
colours = uplt.hDelta_colours()
jitter = np.linspace(-.75,.75,len(dchoices))*0
xoffset = 0
all_xticks = np.array([])
plt.figure(figsize=(15,6))
ticklabels = np.array(['pre',
                       'in odour',
                       '0-4 s',
                       '4-8 s',
                       '8-16 s',
                       '16-32 s',
                       '32-60 s',
                       '60 < s'
    ])
all_labels = np.array([])
allampmean = np.zeros((len(pbins)+2,len(dchoices)))
for i,d in enumerate(dchoices):
    #plt.figure()
    plotx = plotx
    data = all_flies[d]
    tc = colours[d]
    ampdata = np.zeros((len(pbins)+2,len(data)))
    for f in data:
        cxa = data[f].cxa
        amp = np.mean(cxa.pdat['wedges_fsb_upper'],axis=1)
        jumps = cxa.get_entries_exits_like_jumps()
        dx = np.arange(jumps[0,0]-60,jumps[0,0])
        ampdata[0,f] = np.mean(amp[dx])
        dx = cxa.ft2['instrip'].to_numpy()>0 
        ampdata[1,f] = np.mean(amp[dx])
        
        for ip,p in enumerate(pbins):
            epgall = np.array([])
            hdcall = np.array([])
            if ip<len(pbins)-1:
                b1 = pbins[ip]*10
                b2 = pbins[ip+1]*10
            else:
                b1 = pbins[ip]*10
                b2 = np.inf
        
            dx = np.array([],dtype='int')
            
            for ij,j in enumerate(jumps):
                d1 = min(j[1]+b1,j[2])
                d2 = min(j[1]+b2,j[2])
                if d1==d2:
                    continue
                dx = np.append(dx,np.arange(d1,d2))
                
            ampdata[ip+2,f] = np.mean(amp[dx])
            
    pmean = np.nanmean(ampdata,axis=1)
    allampmean[:,i] = pmean
    xs = np.tile(plotx,(len(data),1)).T
    amprange = np.append(np.nanmax(ampdata,axis=1,)[:,np.newaxis],np.nanmin(ampdata,axis=1)[:,np.newaxis],axis=1)
    #plt.scatter(xs[:]+jitter[i],ampdata[:],color=tc,s=50,alpha=.5,zorder=-1,linewidth=0)
    plt.plot(xs[:,:2].T+jitter[i]+xoffset,amprange.T,color=tc,linewidth=2)
    plt.plot(plotx+jitter[i]+xoffset,pmean,color=tc,linewidth=2)
    plt.scatter(plotx+jitter[i]+xoffset,pmean,color=tc,linewidth=0)
    plt.fill(np.array([-7,-3,-3,-7])+xoffset,np.array([.2,.2,.6,.6]),color=[.8,.8,.8],linewidth=0,zorder=-2)
    #plt.ylim([0.1,.6])
    all_xticks = np.append(all_xticks,plotx+xoffset)
    all_labels = np.append(all_labels,ticklabels)
    xoffset +=75
plt.xticks(all_xticks,labels= all_labels,rotation=45);
plt.ylabel('mean dF/F0')
plt.savefig(os.path.join(savedir,'hDeltaMeanFluorOverTime.pdf'))
#%%
plt.figure()
ax = plt.gca()
im = ax.imshow(allampmean.T,vmin=0.2,vmax=.6,cmap='cividis')
ax.set_xticks(np.arange(0,len(ticklabels)),ticklabels)
ax.set_yticks(np.arange(0,len(dchoices)),dchoices)
uplt.colorbar_matched(im,label='dF/F0',ticks=[.2,.6])
plt.pause(.1)
plt.show()
plt.savefig(os.path.join(savedir,'hDeltaMeanFluorOverTime_heat.pdf'))
#%% Bump coherence over heading and different bins
# 2D histograms of EPG phase vs PVA (bump coherence), split by odour epoch
pbins = [0,4,8,16,32,60]
savedir = r'Y:\Data\FCI\FCI_summaries\hDelta_FC2_Comparison\signal_amplitudes'
plt.close('all')
dchoice = 'FC2'
data = all_flies[dchoice]
tc = uplt.hDelta_colours()[dchoice]
wedge_key = 'wedges_fsb_upper'
epg_key = 'offset_eb_phase'
fsb_key = 'offset_fsb_upper_phase'
ampchoice = 'pva'
movement_gate = 'all'  # 'all', 'moving' or 'still'
still_thresh = .5       # speed threshold passed to ug.get_still
gate_tag = '' if movement_gate=='all' else '_'+movement_gate
conds ={'Pre odour':[[],[]],'In odour':[[],[]]}
for ip in range(len(pbins)):
    b1 = pbins[ip]*10
    b2 = pbins[ip+1]*10 if ip<len(pbins)-1 else np.inf
    conds['Post odour '+str(b1/10)+' - '+str(b2/10)] = [[],[],b1,b2]
fsb_by_cond = {}

for f in data:
    cxa = data[f].cxa
    try:
        cxa.get_jumps()
    except:
        print('did not make jumps')
        cxa.side=-1
    jumps = cxa.get_entries_exits_like_jumps()
    epg = 180*cxa.pdat[epg_key].to_numpy()*cxa.side*-1/np.pi
    fsb = 180*cxa.pdat[fsb_key].to_numpy()*cxa.side*-1/np.pi
    if ampchoice=='pva':  
        pva = ug.get_pvas(cxa.pdat[wedge_key])
    elif ampchoice=='amp':
        pva = np.mean(cxa.pdat[wedge_key],axis=1)
    pva = (pva-np.mean(pva))/np.std(pva)
    t = np.arange(0,len(pva))/10
    _,_,speed = ug().get_velocity(cxa.ft2['ft_posx'].to_numpy(),cxa.ft2['ft_posy'].to_numpy(),t)
    still = np.append(0,ug.get_still(still_thresh,np.abs(speed)))

    for name,c in conds.items():
        if name=='Pre odour':
            dx = np.arange(0,jumps[0,0])
        elif name=='In odour':
            dx = np.concatenate([np.arange(j[0],j[1]) for j in jumps])
        else:
            dx = np.array([],dtype='int')
            for j in jumps:
                d1 = int(min(j[1]+c[2],j[2]))
                d2 = int(min(j[1]+c[3],j[2]))
                if d1==d2:
                    continue
                dx = np.append(dx,np.arange(d1,d2))
        if movement_gate=='moving':
            dx = dx[still[dx]==0]
        elif movement_gate=='still':
            dx = dx[still[dx]==1]
        c[0].append(epg[dx])
        c[1].append(pva[dx])
        fsb_by_cond.setdefault(name,[]).append(fsb[dx])

allpva = np.concatenate([np.concatenate(c[1]) for c in conds.values()])
pva_bins = np.linspace(np.nanpercentile(allpva,0.5),np.nanpercentile(allpva,99.5),11)
phase_bins = np.linspace(-180,180,21)
pedge = phase_bins[1:]-np.mean(np.diff(phase_bins))/2

def plot_pva_hist(phase_all,pva_all,name,phase_label,tag):
    ok = ~np.isnan(phase_all) & ~np.isnan(pva_all)
    phase_all = phase_all[ok]; pva_all = pva_all[ok]

    h,xb,yb = np.histogram2d(phase_all,pva_all,[phase_bins,pva_bins])
    hs = np.sum(h,axis=1)[:,np.newaxis]
    hnorm = np.divide(h,hs,out=np.zeros_like(h),where=hs>0)
    mean_pva,_,_ = stats.binned_statistic(phase_all,pva_all,statistic='mean',bins=phase_bins)

    plt.figure()
    ax = plt.gca()
    im = ax.imshow(hnorm.T,interpolation='none',origin='lower',aspect='auto',
                   extent=[xb[0],xb[-1],yb[0],yb[-1]],cmap='grey_r',vmin=0,vmax=.2)
    uplt.colorbar_matched(im,label='Proportion')
    plt.scatter(pedge,mean_pva,s=40,color=tc)
    plt.plot([0,0],[yb[0],yb[-1]],color=[.2,.2,1],linestyle='--')
    plt.xticks([-180,-90,0,90,180])
    plt.xlabel(phase_label)
    plt.ylabel(dchoice+' PVA (z score)')
    plt.title(name)
    fname = dchoice+'_'+tag+name.replace(' ','')+gate_tag
    plt.savefig(os.path.join(savedir,fname+'.png'))
    plt.savefig(os.path.join(savedir,fname+'.pdf'))

pva_stat = 'median'  # 'mean' or 'median'
min_count = 5      # cells with fewer samples are left blank
def plot_phase_phase_pva(epg_all,fsb_all,pva_all,name):
    ok = ~np.isnan(epg_all) & ~np.isnan(fsb_all) & ~np.isnan(pva_all)
    epg_all = epg_all[ok]; fsb_all = fsb_all[ok]; pva_all = pva_all[ok]

    stat,xb,yb,_ = stats.binned_statistic_2d(epg_all,fsb_all,pva_all,statistic=pva_stat,
                                             bins=[phase_bins,phase_bins])
    count,_,_,_ = stats.binned_statistic_2d(epg_all,fsb_all,pva_all,statistic='count',
                                            bins=[phase_bins,phase_bins])
    stat[count<min_count] = np.nan

    plt.figure()
    ax = plt.gca()
    im = ax.imshow(stat.T,interpolation='none',origin='lower',aspect='auto',
                   extent=[xb[0],xb[-1],yb[0],yb[-1]],cmap='cividis',vmin =-1,vmax=1)
    uplt.colorbar_matched(im,label=pva_stat+' PVA (z)')
    plt.plot([-180,180],[-180,180],color='k',linestyle='--')
    plt.plot([-0,0],[-180,180],color='k',linestyle='-')
    plt.plot([-180,180],[-0,0],color='k',linestyle='-')
    plt.plot([-90,-90],[-180,180],color='r',linestyle='--')
    plt.plot([-180,180],[-90,-90],color='r',linestyle='--')
    plt.xticks([-180,-90,0,90,180])
    plt.yticks([-180,-90,0,90,180])
    plt.xlabel('EPG phase (deg)')
    plt.ylabel(dchoice+' phase (deg)')
    plt.title(name)
    fname = dchoice+'_PVA_'+pva_stat+'_EPGvsFSBphase_'+name.replace(' ','')+gate_tag
    plt.savefig(os.path.join(savedir,fname+'.png'))
    plt.savefig(os.path.join(savedir,fname+'.pdf'))

for name,c in conds.items():
    print(len(c[0]))
    plot_phase_phase_pva(np.concatenate(c[0]),np.concatenate(fsb_by_cond[name]),
                         np.concatenate(c[1]),name)
    plot_pva_hist(np.concatenate(c[0]),np.concatenate(c[1]),name,'EPG phase (deg)','PVA_')
    plot_pva_hist(np.concatenate(fsb_by_cond[name]),np.concatenate(c[1]),name,
                  dchoice+' phase (deg)','PVA_byFSBphase_')

#%% post odoour histogram
pbins = [0,4,8,16,32,60]

savedir = r'Y:\Data\FCI\FCI_summaries\hDelta_FC2_Comparison\histograms2D'
plt.close('all')
dchoice = 'hDeltaJ'
dsecond = ''
data = all_flies[dchoice]

# Pre odour
epgall = np.array([])
hdcall = np.array([])
colours = uplt.hDelta_colours()

for f in data:
    cxa = data[f].cxa
    try:
        cxa.get_jumps()
    except:
        print('did not make jumps')
        cxa.side=-1
    j = cxa.get_entries_exits_like_jumps()
    if dchoice =='hDeltaC' or dchoice=='hDeltaJ' or dchoice=='FC2' or dchoice=='hDeltaH':
        thdc = cxa.pdat['offset_fsb_upper_phase'].to_numpy()[:j[0,0]]*cxa.side*-1
        epg = cxa.pdat['offset_eb_phase'].to_numpy()[:j[0,0]]*cxa.side*-1
        dsecond = ''
        tc = colours[dchoice]
    elif dchoice =='hDeltaC_FC2_EPG':
        if dsecond=='FC2':
            thdc = cxa.pdat['offset_fsb1_ch1_phase'].to_numpy()[:j[0,0]]*cxa.side*-1
        elif dsecond == 'hDeltaC':
            thdc = cxa.pdat['offset_fsb2_ch2_phase'].to_numpy()[:j[0,0]]*cxa.side*-1
        epg = cxa.pdat['offset_eb_ch1_phase'].to_numpy()[:j[0,0]]*cxa.side*-1
        tc = colours[dsecond]
    hdcall = np.append(hdcall,thdc)
    
    epgall = np.append(epgall,epg)
    
epgall = 180*epgall/np.pi
hdcall = 180*hdcall/np.pi
plotbins = np.linspace(-180,180,17)
h,xb,yb = np.histogram2d(epgall,hdcall,plotbins)
medians, edges, bin_numbers = stats.binned_statistic(
     epgall,hdcall, statistic=lambda a: stats.circmean(a,high=180,low=-180), bins=plotbins
)

pedge = plotbins[1:]-np.mean(np.diff(plotbins))/2
hs = np.sum(h,axis=1)[:,np.newaxis]
hsT = np.tile(hs,(1,len(hs)))
hnorm = h/hsT
extent = [xb[0], xb[-1], yb[0], yb[-1]]
plt.imshow(hnorm.T, interpolation='none',origin='lower',extent=extent,cmap='grey_r',vmin=0,vmax=.2)
plt.scatter(pedge,medians,s=40,color=tc)
plt.plot([0,0],[-180,180],color=[.2,.2,1],linestyle='--')
plt.plot([-180,180],[0,0],color=[.2,.2,1],linestyle='--')
plt.yticks([-180,-90,0,90,180])
plt.xticks([-180,-90,0,90,180])
plt.xlabel('EPG phase (deg)')
plt.ylabel(dchoice+ ' phase (deg)')
#plt.colorbar()
plt.title('Pre odour')
plt.savefig(os.path.join(savedir,dchoice+dsecond+'_PreAirAll_hist_.png'))
plt.savefig(os.path.join(savedir,dchoice+dsecond+'_PreAirAll_hist_.pdf'))

# plot arrows
harrows = [-123.75,-56.25,56.25,123.75]
harrows = pedge[::2]
offsetx = 0
plt.figure(101)
for i,h in enumerate(harrows):
   hdx = pedge==h
   an = np.pi*h/180
   tan = np.pi*medians[hdx]/180
   xepg = np.array([0,np.sin(an)])
   yepg = np.array([0,np.cos(an)])
   offset = i*np.sqrt(2)*2
   plt.plot(xepg+offsetx,yepg+offset,color='k')
   
   
   xfsb = np.array([0,np.sin(tan[0])])
   yfsb = np.array([0,np.cos(tan[0])])
   
   plt.plot(xfsb+offsetx,yfsb+offset,color=tc)
offsetx+=np.sqrt(2)*2
plt.gca().set_aspect('equal')
#

# Inside odour
epgall = np.array([])
hdcall = np.array([])


for f in data:
    cxa = data[f].cxa
    try:
        cxa.get_jumps()
    except:
        print('did not make jumps')
        cxa.side=-1
    jumps = cxa.get_entries_exits_like_jumps()
    if  dchoice =='hDeltaC' or dchoice=='hDeltaJ' or dchoice=='FC2' or dchoice=='hDeltaH':
        thdc = cxa.pdat['offset_fsb_upper_phase'].to_numpy()*cxa.side*-1
        epg = cxa.pdat['offset_eb_phase'].to_numpy()*cxa.side*-1
    elif dchoice =='hDeltaC_FC2_EPG':
        if dsecond=='FC2':
            thdc = cxa.pdat['offset_fsb1_ch1_phase'].to_numpy()*cxa.side*-1
        elif dsecond == 'hDeltaC':
            thdc = cxa.pdat['offset_fsb2_ch2_phase'].to_numpy()*cxa.side*-1
        epg = cxa.pdat['offset_eb_ch1_phase'].to_numpy()*cxa.side*-1
        
        
        
    dx = np.array([],dtype='int')
    
    for ij,j in enumerate(jumps):
        d1 = j[0];d2 = j[1]
        if d1==d2:
            continue
        dx = np.append(dx,np.arange(d1,d2))
        
    
    
    hdcall = np.append(hdcall,thdc[dx])
    epgall = np.append(epgall,epg[dx])

epgall = 180*epgall/np.pi
hdcall = 180*hdcall/np.pi
#plotbins = np.linspace(-180,180,20)
plt.figure()
h,xb,yb = np.histogram2d(epgall,hdcall,plotbins)
hs = np.sum(h,axis=1)[:,np.newaxis]
hsT = np.tile(hs,(1,len(hs)))
hnorm = h/hsT
extent = [xb[0], xb[-1], yb[0], yb[-1]]
plt.imshow(hnorm.T, interpolation='none',origin='lower',extent=extent,cmap='grey_r',vmin=0,vmax=.2)

h,xb,yb = np.histogram2d(epgall,hdcall,plotbins)
medians, edges, bin_numbers = stats.binned_statistic(
     epgall,hdcall, statistic=lambda a: stats.circmean(a,high=180,low=-180), bins=plotbins
)

pedge = plotbins[1:]-np.mean(np.diff(plotbins))/2
plt.scatter(pedge,medians,s=40,color=tc)

plt.yticks([-180,-90,0,90,180])
plt.xticks([-180,-90,0,90,180])
plt.xlabel('EPG phase (deg)')
plt.ylabel(dchoice+ ' phase (deg)')
plt.plot([-180,180],[-90,-90],color='r',linestyle='--')
plt.plot([0,0],[-180,180],color=[.2,.2,1],linestyle='-')
plt.plot([-180,180],[0,0],color=[.2,.2,1],linestyle='-')
plt.plot([-180,180],[-180,180],color=[.2,.2,1],linestyle='--')
plt.title('In odour')
plt.savefig(os.path.join(savedir,dchoice+dsecond+'_InOdour_hist_.png'))
plt.savefig(os.path.join(savedir,dchoice+dsecond+'_InOdour_hist_.pdf'))


plt.figure(101)
for i,h in enumerate(harrows):
   hdx = pedge==h
   an = np.pi*h/180
   tan = np.pi*medians[hdx]/180
   xepg = np.array([0,np.sin(an)])
   yepg = np.array([0,np.cos(an)])
   offset = i*np.sqrt(2)*2
   plt.plot(xepg+offsetx,yepg+offset,color='k')
   
   
   xfsb = np.array([0,np.sin(tan[0])])
   yfsb = np.array([0,np.cos(tan[0])])
   
   plt.plot(xfsb+offsetx,yfsb+offset,color=tc)
offsetx+=np.sqrt(2)*2
#

# post odour 
for ip,p in enumerate(pbins):
    epgall = np.array([])
    hdcall = np.array([])
    if ip<len(pbins)-1:
        b1 = pbins[ip]*10
        b2 = pbins[ip+1]*10
    else:
        b1 = pbins[ip]*10
        b2 = np.inf
    
    for f in data:
        cxa = data[f].cxa
        try:
            cxa.get_jumps()
        except:
            print('did not make jumps')
            cxa.side=-1
        jumps = cxa.get_entries_exits_like_jumps()
        if  dchoice =='hDeltaC' or dchoice=='hDeltaJ' or dchoice=='FC2' or dchoice=='hDeltaH':
            thdc = cxa.pdat['offset_fsb_upper_phase'].to_numpy()*cxa.side*-1
            epg = cxa.pdat['offset_eb_phase'].to_numpy()*cxa.side*-1
        elif dchoice =='hDeltaC_FC2_EPG':
            if dsecond=='FC2':
                thdc = cxa.pdat['offset_fsb1_ch1_phase'].to_numpy()*cxa.side*-1
            elif dsecond == 'hDeltaC':
                thdc = cxa.pdat['offset_fsb2_ch2_phase'].to_numpy()*cxa.side*-1
            epg = cxa.pdat['offset_eb_ch1_phase'].to_numpy()*cxa.side*-1
            
            
            
        dx = np.array([],dtype='int')
        
        for ij,j in enumerate(jumps):
            d1 = min(j[1]+b1,j[2])
            d2 = min(j[1]+b2,j[2])
            if d1==d2:
                continue
            dx = np.append(dx,np.arange(d1,d2))
            
        
        
        hdcall = np.append(hdcall,thdc[dx])
        epgall = np.append(epgall,epg[dx])

    epgall = 180*epgall/np.pi
    hdcall = 180*hdcall/np.pi
    #plotbins = np.linspace(-180,180,20)
    plt.figure()
    h,xb,yb = np.histogram2d(epgall,hdcall,plotbins)
    hs = np.sum(h,axis=1)[:,np.newaxis]
    hsT = np.tile(hs,(1,len(hs)))
    hnorm = h/hsT
    extent = [xb[0], xb[-1], yb[0], yb[-1]]
    plt.imshow(hnorm.T, interpolation='none',origin='lower',extent=extent,cmap='grey_r',vmin=0,vmax=.2)
    
    h,xb,yb = np.histogram2d(epgall,hdcall,plotbins)
    medians, edges, bin_numbers = stats.binned_statistic(
         epgall,hdcall, statistic=lambda a: stats.circmean(a,high=180,low=-180), bins=plotbins
    )

    pedge = plotbins[1:]-np.mean(np.diff(plotbins))/2
    plt.scatter(pedge,medians,s=40,color=tc)


    
    hs = np.sum(h,axis=1)[:,np.newaxis]
    
    plt.yticks([-180,-90,0,90,180])
    plt.xticks([-180,-90,0,90,180])
    plt.xlabel('EPG phase (deg)')
    plt.ylabel(dchoice+ ' phase (deg)')
    plt.plot([-180,180],[-90,-90],color='r',linestyle='--')
    plt.plot([0,0],[-180,180],color=[.2,.2,1],linestyle='-')
    plt.plot([-180,180],[0,0],color=[.2,.2,1],linestyle='-')
    plt.plot([-180,180],[-180,180],color=[.2,.2,1],linestyle='--')
    #plt.colorbar()
    plt.title(dchoice+' Post odour '+str(b1/10) +' - '+str(b2/10))
    # post bins
    plt.savefig(os.path.join(savedir,dchoice+dsecond+'_PostAirAll_hist_'+ str(b1/10) +' - '+str(b2/10) + '.png'))
    plt.savefig(os.path.join(savedir,dchoice+dsecond+'_PostAirAll_hist_'+ str(b1/10) +' - '+str(b2/10)   + '.pdf'))


    plt.figure(101)
    for i,h in enumerate(harrows):
       hdx = pedge==h
       an = np.pi*h/180
       tan = np.pi*medians[hdx]/180
       xepg = np.array([0,np.sin(an)])
       yepg = np.array([0,np.cos(an)])
       offset = i*np.sqrt(2)*2
       plt.plot(xepg+offsetx,yepg+offset,color='k')
       
       
       xfsb = np.array([0,np.sin(tan[0])])
       yfsb = np.array([0,np.cos(tan[0])])
       
       plt.plot(xfsb+offsetx,yfsb+offset,color=tc)
    offsetx+=np.sqrt(2)*2
# for just jump returns
plt.figure(101)
plt.xlim([-5,25])
plt.ylim([-5,25])
plt.savefig(os.path.join(savedir,dchoice+dsecond+'_arrows.png'))
plt.savefig(os.path.join(savedir,dchoice+dsecond+'_arrows.pdf'))

for ip,p in enumerate(pbins):
    epgall = np.array([])
    hdcall = np.array([])
    if ip<len(pbins)-1:
        b1 = pbins[ip]*10
        b2 = pbins[ip+1]*10
    else:
        b1 = pbins[ip]*10
        b2 = np.inf
    
    for f in data:
        cxa = data[f].cxa
        cxa.get_jumps()
        jumps = cxa.get_jumps()
        if  dchoice =='hDeltaC' or dchoice=='hDeltaJ' or dchoice== 'FC2':
            thdc = cxa.pdat['offset_fsb_upper_phase'].to_numpy()*cxa.side*-1
            epg = cxa.pdat['offset_eb_phase'].to_numpy()*cxa.side*-1
        elif dchoice =='hDeltaC_FC2_EPG':
            if dsecond=='FC2':
                thdc = cxa.pdat['offset_fsb1_ch1_phase'].to_numpy()*cxa.side*-1
            elif dsecond == 'hDeltaC':
                thdc = cxa.pdat['offset_fsb2_ch2_phase'].to_numpy()*cxa.side*-1
            epg = cxa.pdat['offset_eb_ch1_phase'].to_numpy()*cxa.side*-1
        dx = np.array([],dtype='int')
        
        for ij,j in enumerate(jumps):
            d1 = min(j[1]+b1,j[2])
            d2 = min(j[1]+b2,j[2])
            if d1==d2:
                continue
            dx = np.append(dx,np.arange(d1,d2))
            
        
        
        hdcall = np.append(hdcall,thdc[dx])
        epgall = np.append(epgall,epg[dx])

    epgall = 180*epgall/np.pi
    hdcall = 180*hdcall/np.pi
   # plotbins = np.linspace(-180,180,20)
    plt.figure()
    
    h,xb,yb = np.histogram2d(epgall,hdcall,plotbins)
    hs = np.sum(h,axis=1)[:,np.newaxis]
    hsT = np.tile(hs,(1,len(hs)))
    hnorm = h/hsT
    extent = [xb[0], xb[-1], yb[0], yb[-1]]
    plt.imshow(hnorm.T, interpolation='none',origin='lower',extent=extent,cmap='grey_r',vmin=0,vmax=.2)
    medians, edges, bin_numbers = stats.binned_statistic(
         epgall,hdcall, statistic=lambda a: stats.circmean(a,high=180,low=-180), bins=plotbins
    )

    pedge = plotbins[1:]-np.mean(np.diff(plotbins))/2
    plt.scatter(pedge,medians,s=40,color=tc)

    
    plt.yticks([-180,-90,0,90,180])
    plt.xticks([-180,-90,0,90,180])
    plt.xlabel('EPG phase (deg)')
    plt.ylabel(dchoice+ ' phase (deg)')
    plt.plot([-180,180],[-90,-90],color='r',linestyle='--')
    plt.plot([0,0],[-180,180],color=[.2,.2,1],linestyle='-')
    plt.plot([-180,180],[0,0],color=[.2,.2,1],linestyle='-')
    plt.plot([-180,180],[-180,180],color=[.2,.2,1],linestyle='--')
   # plt.colorbar()
    plt.title(dchoice+' Post odour '+str(b1/10) +' - '+str(b2/10))
    # post bins
    plt.savefig(os.path.join(savedir,dchoice+dsecond+'_PostAirJump_hist_'+ str(b1/10) +' - '+str(b2/10) + '.png'))
    plt.savefig(os.path.join(savedir,dchoice+dsecond+'_PostAirJump_hist_'+ str(b1/10) +' - '+str(b2/10)   + '.pdf'))

#%% Vector sum fits on binned data
from analysis_funs.vector_sum_fit import VectorSumFit as VS

vs = VS(likelihood='angle')

dchoices = ['FC2','hDeltaC','hDeltaJ']
colours = uplt.hDelta_colours_query(dchoices)
pseudotime = True
angbins = np.linspace(-np.pi,np.pi,17)
plotangbins = angbins[1:]-np.mean(np.diff(angbins))/2
anglen = len(angbins)-1


if pseudotime:
    tbins = np.linspace(0,1,11)
    datamatrix,angdistr,traj = vs.make_datamatrix(all_flies,dchoices,pseudotime =True,angbins=angbins,
                                    tbins =tbins ,timeres=100,min_retlen=3,use_jumps=False,max_retlen=30)
    datamatrix_cascade,angdistr_cascade =vs.make_cascading_datamatrix(all_flies,dchoices,pseudotime =True,angbins=angbins,
                                    tbins =tbins ,timeres=100)
    
else:
    tbins = np.array([0,4,8,16,32,60])
    datamatrix,angdistr = vs.make_datamatrix(all_flies,dchoices,angbins=angbins,tbins=tbins)
    
    datamatrix_cascade,angdistr_cascade =vs.make_cascading_datamatrix(all_flies,dchoices,pseudotime =False,angbins=angbins,
                                    tbins =tbins ,timeres=100)
    
gbins = tbins[1:]   
#%%
plt.close('all')
# Plot data from each input to check
for di,d in enumerate(dchoices):
    plt.figure(figsize=(14,8))
    
    for c in range(datamatrix_cascade.shape[2]):
        for s in range(datamatrix.shape[1]):
        
        
            
            
            extent = [-np.pi, np.pi, -np.pi, np.pi]
            yI = angdistr_cascade[s*anglen:(s+1)*anglen,:,c,di]
            
            y = datamatrix_cascade[:,c,s,di]
            
            if np.isnan(y[1]):
                continue
            plt.subplot(datamatrix.shape[1],datamatrix.shape[1],c*datamatrix.shape[1]+s+1)
            plt.title(d+' '+ str(tbins[s]) +'-'+str(tbins[s+1]))
            plt.imshow(yI.T,extent=extent,origin='lower',vmin=0,vmax=.2,cmap='Greys')
            plt.scatter(plotangbins,y,color=colours[di,:],s=50)
            
            
            plt.xlim([-np.pi,np.pi])
            plt.ylim([-np.pi,np.pi])
            plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
            plt.plot([-np.pi,np.pi],[-np.pi/2,-np.pi/2],color='r',linestyle='--')
            plt.plot([0,0],[-np.pi,np.pi],color='k')
            plt.plot([-np.pi,np.pi],[0,0],color='k')
            plt.xticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
            plt.yticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])       
#%% Do vector sum fits and plot onto FC2 data
weightmatrix = np.zeros((3,datamatrix.shape[1]))
pointscalar = 100
plt.close('all')
angdx =np.abs(plotangbins)<2*np.pi/4
for i in range(datamatrix.shape[1]):
    y = datamatrix[:,i,0]
    x = np.column_stack([ plotangbins,datamatrix[:, i, 1:]])
    yf = y[angdx]
    xf = x[angdx,:]
    assert y.ndim == 1 and x.ndim == 2 and len(y) == len(x)
    
    wh,kh,n11 = vs.fit(yf,xf,n_starts=20,weightmin=0)
    
    weightmatrix[:,i] =wh
    # plt.figure(1)
    
    # plt.plot(wh)
    # plt.plot(amps[i,1:])
    # plt.ylim([0,1])
    
    plt.figure(2)
    plt.subplot(1,len(gbins),i+1)
    y2d = angdistr[i*16:(i+1)*16,:,0]
    
    plt.ylim([0,1])
    plt.figure(2)
    plt.subplot(1,len(gbins),i+1)
    extent = [-np.pi, np.pi, -np.pi, np.pi]
    plt.imshow(y2d.T,extent=extent,origin='lower',vmin=0,vmax=.2,cmap='Greys')
    
    
    plt.scatter(plotangbins,y,color=colours[0,:],s=50)
    plt.scatter(plotangbins,datamatrix[:,i,2],color=colours[2,:],s=50)
    plt.title(gbins[i])
    yp,tamp = vs.predict_amp(x,wh)
    plt.scatter(plotangbins,yp,color='r',s=tamp*pointscalar)
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    plt.plot([0,0],[-np.pi,np.pi],color='k')
    plt.plot([-np.pi,np.pi],[0,0],color='k')
    plt.xticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.yticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.gca().set_aspect('equal')
    

plt.figure()
for i in range(weightmatrix.shape[0]):
    if i==0:
        c = 'k'
    else:
        c = colours[i,:]
    plt.plot(weightmatrix[i,:],color=c)
#%% plot onto trajectory - works for pseudotime only
# 3 plots - FC2 and fits, predicted amplitude, actual amplitude
trajs,phases,amps,amps_SEM = vs.get_all_jump_traj_phase(all_flies,dchoices)
trajmean = np.mean(trajs,axis=2)
dx = np.arange(0,1,.01)
plt.close('all')
savedir = r'Y:\Data\FCI\FCI_summaries\hDelta_FC2_Comparison\vector_sums'
plt.figure()
for i in range(3):
    plt.subplot(1,3,i+1)

    plt.plot(trajmean[:,0],trajmean[:,1],color='k')
    plt.fill([-10,0,0,-10],[0,0,-30,-30],color=[.8,.8,.8],linewidth=0)
    plt.fill([-13,-3,-3,-13],[0,0,40,40],color=[.8,.8,.8],linewidth=0)
    plt.gca().set_aspect('equal')

gdx = [ug.find_nearest(g,dx)+100 for g in gbins]
scalar = 8
pregdx =np.array(gdx)-100
gdxall = np.append(pregdx,gdx)
for g in pregdx:
    plt.subplot(1,3,1)
    fc2 = phases[g,1,0]
    tx = np.array([trajmean[g,0],trajmean[g,0]+np.sin(fc2)*scalar])
    ty = np.array([trajmean[g,1],trajmean[g,1]+np.cos(fc2)*scalar])
    plt.plot(tx,ty,color=colours[0,:])
    
    plt.subplot(1,3,2)
    for i in range(2):
        
        fc2 = phases[g,1,i+1]
        ta = amps[g,1,i+1] - np.min(amps[:,1,i+1])
        tx = np.array([trajmean[g,0],trajmean[g,0]+np.sin(fc2)*ta*scalar*3])
        ty = np.array([trajmean[g,1],trajmean[g,1]+np.cos(fc2)*ta*scalar*3])
        plt.plot(tx,ty,color=colours[i+1,:])
        
x = np.column_stack((phases[gdx,0,0], phases[gdx,1,1:]))

allyp = np.zeros(len(gdx))
for ig,g in enumerate(gdx):
    yp,tamp = vs.predict_amp(x,weightmatrix[:,ig])
    allyp[ig] = yp[ig]
    typ = yp[ig]
    fc2 = phases[g,1,0]
    
    plt.subplot(1,3,1)
    tx = np.array([trajmean[g,0],trajmean[g,0]+np.sin(fc2)*scalar])
    ty = np.array([trajmean[g,1],trajmean[g,1]+np.cos(fc2)*scalar])
    plt.plot(tx,ty,color=colours[0,:])
         
    tx = np.array([trajmean[g,0],trajmean[g,0]+np.sin(typ)*scalar])
    ty = np.array([trajmean[g,1],trajmean[g,1]+np.cos(typ)*scalar])
    plt.plot(tx,ty,color='r',linestyle='--')     

    plt.subplot(1,3,2)
    for i in range(2):
        fc2 = phases[g,1,i+1]
        ta = amps[g,1,i+1]- np.min(amps[:,1,i+1])
        tx = np.array([trajmean[g,0],trajmean[g,0]+np.sin(fc2)*scalar*ta*3])
        ty = np.array([trajmean[g,1],trajmean[g,1]+np.cos(fc2)*scalar*ta*3])
        plt.plot(tx,ty,color=colours[i+1,:])
        
    plt.subplot(1,3,3)
    for i in range(3):
        if i==0:
            fc2 = phases[g,0,i]
        else:
            fc2 = phases[g,1,i]
        ta = weightmatrix[i,ig]
        tx = np.array([trajmean[g,0],trajmean[g,0]+np.sin(fc2)*scalar*ta*3])
        ty = np.array([trajmean[g,1],trajmean[g,1]+np.cos(fc2)*scalar*ta*3])
        print(fc2)
        if i==0:
            plt.plot(tx,ty,color='k')
        else:
            plt.plot(tx,ty,color=colours[i,:])



plt.savefig(os.path.join(savedir,'vector_sum_trajectory.pdf'))


plt.figure()
for i in range(weightmatrix.shape[0]-1):
    tw =weightmatrix[i+1,:]
    tamp = amps[gdx,1,i+1]
    
    plt.scatter(tamp,tw,color=colours[i+1,:])
    
    
fig,ax1 = plt.subplots()
ax2 = ax1.twinx()
gdxplot = gdxall.copy()
gdxplot[gdxplot<100] =80+gdxplot[gdxplot<100]/5 
for i in range(weightmatrix.shape[0]-1):
    ax1.plot((np.array(gdx)-100)/100,weightmatrix[i+1,:],color=colours[i+1,:],linestyle='--',linewidth=2)
    #ax2.plot((gdxplot-100)/100,amps[gdxall,1,i+1],color=colours[i+1,],linewidth=2)
    tsem = amps_SEM[gdxall,1,i+1]
    xplt = np.column_stack(((gdxplot-100)/100,(gdxplot-100)/100))
    semplt = np.column_stack((amps[gdxall,1,i+1]+tsem,amps[gdxall,1,i+1]-tsem))
    ax2.fill_between(xplt[:,0],semplt[:,0],semplt[:,1],color=colours[i+1,:],alpha=.5,zorder=-1,linewidth=0)
    
    
    
ax1.fill([-.2,0,0,-.2],[0,0,.6,.6],color=[.8,.8,.8],linewidth=0,zorder=-5)
ax1.set_ylabel('model weights')
ax2.set_ylabel('dF/F0')
ax1.set_xlabel('return length (pseudotime)')
ax1.set_xlim([-.2,1])
ax2.set_ylim([.15,.6])
ax2.set_yticks([.2,.4,.6])
ax1.set_yticks([0,.2,.4,.6])
plt.savefig(os.path.join(savedir,'vector_sum_weights.pdf'))


plt.show()
plt.figure()
plt.plot(gdx,yp,color='r')
plt.plot(gdx,phases[gdx,0,0],color='k')
for i in range(weightmatrix.shape[0]):
    plt.plot(gdx,phases[gdx,1,i],color=colours[i,:])
plt.ylim([-np.pi,np.pi])
#%% Do comparison of binned means with vector sums, fit weights
plotbins = np.linspace(-np.pi,np.pi,17)
plt.close('all')
pbins = [0,4,8,16,32,60]
dchoices = ['FC2','hDeltaC','hDeltaJ']
datamatrix = np.zeros((len(plotbins)-1,len(pbins),len(dchoices)))
amps = np.zeros((len(pbins)+1,len(dchoices)))
# Collect phase histograms
angdistr = np.zeros((16*len(pbins),16,len(dchoices)))
for ip,p in enumerate(pbins):
    for di,d in enumerate(dchoices):
        data = all_flies[d]
        epgall = np.array([])
        hdcall = np.array([])
        Aall = np.array([])
        if ip<len(pbins)-1:
            b1 = pbins[ip]*10
            b2 = pbins[ip+1]*10
        else:
            b1 = pbins[ip]*10
            b2 = np.inf
        
        for f in data:
            cxa = data[f].cxa
            try:
                cxa.get_jumps()
            except:
                cxa.side = -1
            jumps = cxa.get_entries_exits_like_jumps()
            if  d =='hDeltaC' or d=='hDeltaJ' or d=='FC2' or d=='hDeltaH':
                thdc = cxa.pdat['offset_fsb_upper_phase'].to_numpy()*cxa.side*-1
                epg = cxa.pdat['offset_eb_phase'].to_numpy()*cxa.side*-1
            elif d =='hDeltaC_FC2_EPG':
                thdc = cxa.pdat['offset_fsb2_ch2_phase'].to_numpy()*cxa.side*-1
                epg = cxa.pdat['offset_eb_ch1_phase'].to_numpy()*cxa.side*-1
            dx = np.array([],dtype='int')
            
            for ij,j in enumerate(jumps):
                d1 = min(j[1]+b1,j[2])
                d2 = min(j[1]+b2,j[2])
                if d1==d2:
                    continue
                dx = np.append(dx,np.arange(d1,d2))
                
            
            
            hdcall = np.append(hdcall,thdc[dx])
            epgall = np.append(epgall,epg[dx])
        #epgall = 180*epgall/np.pi
       # hdcall = 180*hdcall/np.pi
       
        medians, edges, bin_numbers = stats.binned_statistic(
             epgall,hdcall, statistic=lambda a: stats.circmean(a,high=np.pi,low=-np.pi), bins=plotbins
        )
        
        datamatrix[:,ip,di] = medians
        
        h,xb,yb = np.histogram2d(epgall,hdcall,plotbins)
        hs = np.sum(h,axis=1)[:,np.newaxis]
        hsT = np.tile(hs,(1,len(hs)))
        hnorm = h/hsT
        angdistr[ip*16:(ip+1)*16,:,di] = hnorm
        
pedge = plotbins[1:]-np.mean(np.diff(plotbins))/2
px = np.sin(pedge);py=np.cos(pedge)
colours = uplt.columnar_colours()
#%%
datamatrix = vs.make_datamatrix(all_flies,dchoices)
# collect amplitudes
amps = np.zeros((len(pbins)+1,len(dchoices)))

for di,d in enumerate(dchoices):
    data = all_flies[d]
    tamp = np.zeros((len(pbins)+1,len(data)))
    for f in data:
        cxa = data[f].cxa
        amp = cxa.pdat['wedges_fsb_upper']
        dx = cxa.ft2['instrip'].to_numpy()>0
        tamp[0,f] = np.mean(amp[dx])
        jumps = cxa.get_entries_exits_like_jumps()
        for ip,p in enumerate(pbins):
            if ip<len(pbins)-1:
                b1 = pbins[ip]*10
                b2 = pbins[ip+1]*10
            else:
                b1 = pbins[ip]*10
                b2 = np.inf
            dx = np.array([],dtype='int')
            
            for ij,j in enumerate(jumps):
                d1 = min(j[1]+b1,j[2])
                d2 = min(j[1]+b2,j[2])
                if d1==d2:
                    continue
                dx = np.append(dx,np.arange(d1,d2))
            tamp[ip+1,f] = np.mean(amp[dx])
            
    amps[:,di] = np.nanmean(tamp,axis=1)




for ip,p in enumerate(pbins):
    plt.figure()
    tdata = datamatrix[:,ip,:].squeeze()
    
    #hDeltaJ vector sum
    
    tx = np.sin(tdata[:,2]);ty = np.cos(tdata[:,2])
    hsum = np.arctan2(tx+px,ty+py)
    
    
    plt.subplot(2,2,1)
    plt.scatter(pedge,tdata[:,0],color=colours[2,:])
    plt.scatter(pedge,tdata[:,2],color=colours[0,:])
    plt.scatter(pedge,hsum,color='k')
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    #hDeltaC vector sum
    tx = np.sin(tdata[:,1]);ty = np.cos(tdata[:,1])
    hsum = np.arctan2(tx+px,ty+py)
    plt.subplot(2,2,2)
    plt.scatter(pedge,tdata[:,0],color=colours[2,:])
    plt.scatter(pedge,tdata[:,1],color=colours[1,:])
    plt.scatter(pedge,hsum,color='k')
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    #hDeltaC and hDeltaJ vector sum
    tx = np.sin(tdata[:,1])+np.sin(tdata[:,2]);ty = np.cos(tdata[:,1])+np.cos(tdata[:,2])
    hsum = np.arctan2(tx+px,ty+py)
    plt.subplot(2,2,3)
    plt.scatter(pedge,tdata[:,0],color=colours[2,:])
    plt.scatter(pedge,tdata[:,1],color=colours[1,:])
    plt.scatter(pedge,tdata[:,3],color=colours[0,:])
    plt.scatter(pedge,hsum,color='k')
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')

#%% Fit vector sum - unconstrained weights angle
ampnorm = amps-amps[0,:]
ampnorm[ampnorm<0] = 0.0
colours = uplt.columnar_colours()
from analysis_funs.vector_sum_fit import VectorSumFit as VS

vs = VS(likelihood='angle')

datamatrix = vs.make_datamatrix(all_flies,dchoices)




plotbins = np.linspace(-np.pi,np.pi,17)
pbx = plotbins[1:]-np.mean(np.diff(plotbins))/2
#plt.close('all')
aic_values = np.zeros((datamatrix.shape[1],4))
all_w = np.zeros((datamatrix.shape[1],datamatrix.shape[2]))
pdex = np.logical_and(np.abs(pbx)<2*np.pi,np.abs(pbx)>-1)
groups = ["0-4","4-8","8-16","16-32","32-60"]
plt.figure(2,figsize=(15,15))
pointscalar=100

#wmins = np.zeros((datamatrix.shape[1],3));
#wmins[:,:2] = ampnorm[1:,1:]

for i in range(datamatrix.shape[1]):
    y = datamatrix[:,i,0]
    x = np.column_stack([datamatrix[:, i, 1:], pbx])
    assert y.ndim == 1 and x.ndim == 2 and len(y) == len(x)
    
    wh,kh,n11 = vs.fit(y[pdex],x[pdex,:])
    all_w[i,:] =wh
    # plt.figure(1)
    
    # plt.plot(wh)
    # plt.plot(amps[i,1:])
    # plt.ylim([0,1])
    
    plt.figure(2)
    plt.subplot(1,len(groups),i+1)
    y2d = angdistr[i*16:(i+1)*16,:,0]
    
    plt.ylim([0,1])
    plt.figure(2)
    plt.subplot(1,len(groups),i+1)
    extent = [-np.pi, np.pi, -np.pi, np.pi]
    plt.imshow(y2d.T,extent=extent,origin='lower',vmin=0,vmax=.2,cmap='Greys')
    
    
    plt.scatter(pbx,y,color=colours[2,:],s=50)
    plt.title(groups[i])
    yp,tamp = vs.predict_amp(x,wh)
    plt.scatter(pbx,yp,color='r',s=tamp*pointscalar)
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    plt.plot([0,0],[-np.pi,np.pi],color='k')
    plt.plot([-np.pi,np.pi],[0,0],color='k')
    plt.xticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.yticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.gca().set_aspect('equal')
    
    aic_values[i,0] = vs.aic(n11,3)
    
    for j in range(3):
        keep = [i for i in range(3) if i != j]
        xp = x[:,keep]
        _, _, nll_red = vs.fit(y[pdex], xp[pdex, :],20)
        aic_values[i,j+1] = vs.aic(nll_red, 2)
#%%
plt.figure(2)
plt.gca().set_aspect('equal')
plt.savefig(os.path.join(savedir,'VectorSumExamples.pdf'))
plt.savefig(os.path.join(savedir,'VectorSumExamples.png'))

best_mods = np.argmin(aic_values,axis=1)
plt.figure(figsize=(10,5))
plt.plot(pbins,best_mods,color='k')
plt.scatter(pbins,best_mods,color='r',zorder=5)
plt.yticks(np.arange(0,4),labels=['hdJ hdC heading','hdJ heading','hdC heading','hdC hDj'])
plt.subplots_adjust(left=.3)
plt.ylabel('AIC best model')
plt.xticks(pbins,labels=groups,rotation=45)
plt.savefig(os.path.join(savedir,'AIC_best_model.png'))
plt.savefig(os.path.join(savedir,'AIC_best_model.pdf'))
colours = np.zeros((len(dchoices),3))
plt.figure()
pbinsx = [2,6,12,24,46,60]
#all_w = all_w/all_w[:,-1][:,np.newaxis]
for di,d in enumerate(dchoices[1:]):
    colours[di,:] = uplt.hDelta_colours_query(d)
    plt.plot(pbinsx,all_w[:,di],label=d,color=colours[di,:],linewidth=2)
    plt.plot(pbinsx,wmins[:,di],color=colours[di,:],linestyle='--')
    
plt.plot(pbinsx,all_w[:,-1],label='heading',color='k',linewidth=2)
plt.xticks(pbinsx,labels =groups )
plt.legend()
plt.ylabel('relative amplitude')
plt.xlabel('time from odour offset (s)')
plt.savefig(os.path.join(savedir,'VectorSumInferredAmplitudes.pdf'))
plt.savefig(os.path.join(savedir,'VectorSumInferredAmplitudes.png'))

plt.figure()
plt.imshow(all_w.T,vmin=0,vmax=1,cmap='cividis')
plt.xticks(np.arange(0,len(pbinsx)),labels=groups)
plt.yticks(np.arange(0,3),labels=['hDeltaC','hDeltaJ','heading'])


#%% Ablations
colours = uplt.columnar_colours()
fc2col = colours[2,:].copy()
colours[2,:] = 0
colours[:2,:] = colours[[1,0],:]
plt.close('all')
abdx = np.arange(0,3)
dnames = dchoices[1:] +['heading']
linecol = np.array([255,162,0])/255
for a in abdx:
    plt.figure(figsize=(10,5))
    for i in range(datamatrix.shape[1]):
        y = datamatrix[:,i,0]
        x = np.column_stack([datamatrix[:, i, 1:], pbx])
        xnew = np.delete(x,a,axis=1)
        w = all_w[i,:]
        wnew = np.delete(w,a)
        yp = vs.predict(xnew,wnew)
        plt.subplot(1,len(groups),i+1)
        
        y2d = angdistr[i*16:(i+1)*16,:,0]
        
        plt.ylim([0,1])
        plt.subplot(1,len(groups),i+1)
        extent = [-np.pi, np.pi, -np.pi, np.pi]
        plt.imshow(y2d.T,extent=extent,origin='lower',vmin=0,vmax=.2,cmap='Greys')
        
        
        
        plt.scatter(pbx,y,color=fc2col)
        plt.title(groups[i])
        plt.scatter(pbx,yp,color=colours[a,:])
        plt.xlim([-np.pi,np.pi])
        plt.ylim([-np.pi,np.pi])
        plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color=linecol,linestyle='--')
        plt.plot([0,0],[-np.pi,np.pi],color=linecol)
        plt.plot([-np.pi,np.pi],[0,0],color=linecol)
        #plt.xticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
        #plt.yticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
        plt.xticks([])
        plt.yticks([])
        plt.gca().set_aspect('equal')
    plt.savefig(os.path.join(savedir,'Model_Vector_Sum_ablations'+dnames[a] + '.pdf'))
#%% Activations - double
colours = uplt.columnar_colours()
plt.close('all')
abdx = np.arange(0,3)
for a in abdx:
    plt.figure(a)
    for i in range(datamatrix.shape[1]):
        y = datamatrix[:,i,0]
        x = np.column_stack([datamatrix[:, i, 1:], pbx])
        xnew = x.copy()
        w = all_w[i,:].copy()
        wnew = all_w[i,:].copy();wnew[a] = wnew[a]*2
        yo = vs.predict(x,w)
        yp = vs.predict(xnew,wnew)
        plt.subplot(1,len(groups),i+1)
        
        y2d = angdistr[i*16:(i+1)*16,:,0]
        
        plt.ylim([0,1])
        plt.subplot(1,len(groups),i+1)
        extent = [-np.pi, np.pi, -np.pi, np.pi]
        plt.imshow(y2d.T,extent=extent,origin='lower',vmin=0,vmax=.2,cmap='Greys')
        
        
        
        
        
        plt.scatter(pbx,y,color=colours[2,:])
        plt.title(groups[i])
        plt.scatter(pbx,yo,color='m')
        plt.scatter(pbx,yp,color='r')
        plt.xlim([-np.pi,np.pi])
        plt.ylim([-np.pi,np.pi])
        plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
        plt.plot([0,0],[-np.pi,np.pi],color='k')
        plt.plot([-np.pi,np.pi],[0,0],color='k')
        plt.xticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
        plt.yticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
        plt.gca().set_aspect('equal')

#%% Fit vector sum - unconstrained weights angle to distribution
vs = VS(likelihood='distribution')
pdex = np.abs(pbx)<2*np.pi
pointscalar=100
for i in range(datamatrix.shape[1]):
    #y = datamatrix[:,i,0]
    y = angdistr[i*16:(i+1)*16,:,0]
    x = np.column_stack([datamatrix[:, i, 1:], pbx])
    #assert y.ndim == 1 and x.ndim == 2 and len(y) == len(x)
    
    wh,kh,n11 = vs.fit(y[pdex],x[pdex,:],weightmin=[ampnorm[i+1,1],ampnorm[i+1,2],0])

    all_w[i,:] =wh
    plt.figure(1)
    
    plt.plot(wh)
    plt.plot(amps[i,1:])
    plt.ylim([0,1])
    plt.figure(2)
    plt.subplot(1,len(groups),i+1)
    extent = [-np.pi, np.pi, -np.pi, np.pi]
    plt.imshow(y.T,extent=extent,origin='lower',vmin=0,vmax=.2,cmap='Greys')
    
    #plt.scatter(pbx,y,color=colours[2,:])
    plt.title(groups[i])
    yp,tamp = vs.predict_amp(x,wh)
    plt.scatter(pbx,yp,color='r',s=tamp*pointscalar)
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    plt.plot([0,0],[-np.pi,np.pi],color='k')
    plt.plot([-np.pi,np.pi],[0,0],color='k')
    plt.xticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.yticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.gca().set_aspect('equal')
    
    

plt.figure(2)
plt.gca().set_aspect('equal')
#plt.savefig(os.path.join(savedir,'VectorSumExamples.pdf'))
#plt.savefig(os.path.join(savedir,'VectorSumExamples.png'))


colours = np.zeros((len(dchoices),3))
plt.figure()
for di,d in enumerate(dchoices[1:]):
    colours[di,:] = uplt.hDelta_colours_query(d)
    plt.plot(pbinsx,all_w[:,di],label=d,color=colours[di,:])
plt.plot(pbinsx,all_w[:,-1],label='heading',color='k')
plt.legend()
#%% Fit constrained by activity
vs = VS(likelihood='angle',weights='amplitude')
ampnorm = amps-amps[0,:]
ampnorm[ampnorm<0] = 0.0
for i in range(datamatrix.shape[1]):
    weights = np.ones((datamatrix.shape[0],datamatrix.shape[2]))
    weights[:,:-1] = ampnorm[i+1,1:]
    
    if i==0:
        phis=np.column_stack([datamatrix[:, i, 1:], pbx])
        allweights = weights
        thetas = datamatrix[:,i,0]
        xplot = pbx
    else:
        phis = np.append(phis,np.column_stack([datamatrix[:, i, 1:], pbx]),axis=0)
        allweights = np.append(allweights,weights,axis=0)
        thetas = np.append(thetas,datamatrix[:,i,0])
        xplot=np.append(xplot,pbx+np.pi*2.5*i)



bin_ids = np.repeat(np.arange(datamatrix.shape[1]), datamatrix.shape[0])


fitdx = np.logical_and(np.abs(phis[:,-1])<3*np.pi/4,np.abs(phis[:,-1])>1*np.pi/4) 
k, kappa, nll = vs.fit(thetas[fitdx], phis[fitdx,:], allweights[fitdx], kidx=None,n_kappa=4, ref_idx=-1, n_starts=20)

pred = vs.predict(phis,allweights,k)

plt.figure()
plt.scatter(xplot,thetas)
plt.scatter(xplot,pred)
plt.gca().set_aspect('equal')


plt.figure()
plt.plot(allweights*k)

#%% Fit to distribution
vs = VS(likelihood='distribution',weights='amplitude')

# dist: (N_rows, 16), the distribution for each row, stacked in the same order as phis
k, kappa, nll = vs.fit(angdistr[:,:,0], phis, allweights,n_kappa=3, kidx=None, ref_idx=-1, n_starts=20)


pred = vs.predict(phis,allweights,k)

plt.figure()
plt.scatter(xplot,thetas)
plt.scatter(xplot,pred)
plt.gca().set_aspect('equal')


plt.figure()
plt.plot(allweights*k)


#%% Old code
#%% Fit vector sum - angle
colours = uplt.columnar_colours()
savedir = r'Y:\Data\FCI\FCI_summaries\hDelta_FC2_Comparison'
from scipy.optimize import minimize 
from scipy.special import i0e, softmax


def wrap(a):
    return (a+np.pi)% (2 *np.pi)-np.pi

def predicted_direction(phi,w):
    mx = np.cos(phi)@ w
    my = np.sin(phi)@ w
    
    return np.arctan2(my,mx)

def vm_logpdf(theta,mu,kappa):
    return kappa* (np.cos(theta-mu)-1.0) - np.log(2*np.pi*i0e(kappa))

def neg_log_lik(params,theta,phi):
    p = phi.shape[1]
    w = softmax(np.append(params[: p-1],0.0))
    kappa = np.exp(params[-1])
    mu = predicted_direction(phi,w)
    return -np.sum(vm_logpdf(theta,mu,kappa))


rng = np.random.default_rng(42)
def fit(theta,phi,n_starts=10):
    p = phi.shape[1]
    best = None
    for _ in range(n_starts):
        x0 = np.append(rng.normal(0,1,p-1),np.log(2.0))
        res = minimize(neg_log_lik,x0,args = (theta,phi),method="BFGS")
        if best is None or res.fun<best.fun:
            best = res
        
    w = softmax(np.append(best.x[: p-1],0.0))
    return w,np.exp(best.x[-1]),best.fun

def aic(nll_val, k_params):
    return 2 * k_params + 2 * nll_val

def bootstrap_ci(theta,phi,n_boot=300,alpha=0.05):
    n = len(theta)
    ws, ks = [],[]
    for _ in range(n_boot):
        idx = rng.integers(0,n,n)
        w, k, _ = fit(theta[idx],phi[idx],n_starts=3)
        ws.append(w)
        ks.append(k)
        
    ws, ks = np.array(ws),np.array(ks)
    q = [100 * alpha /2 , 100*(1-alpha/2)]
    return np.percentile(ws,q,axis=0),np.percentile(ks,q)



plotbins = np.linspace(-np.pi,np.pi,17)
pbx = plotbins[1:]-np.mean(np.diff(plotbins))/2
plt.close('all')
aic_values = np.zeros((datamatrix.shape[1],4))
all_w = np.zeros((datamatrix.shape[1],datamatrix.shape[2]))
pdex = np.abs(pbx)<2*np.pi
groups = ["0-4","4-8","8-16","16-32","32-60","60 <"]
plt.figure(2,figsize=(15,15))
for i in range(datamatrix.shape[1]):
    y = datamatrix[:,i,0]
    x = np.column_stack([datamatrix[:, i, 1:], pbx])
    assert y.ndim == 1 and x.ndim == 2 and len(y) == len(x)
    
    wh,kh,n11 = fit(y[pdex],x[pdex,:],20)
    all_w[i,:] =wh
    plt.figure(1)
    
    plt.plot(wh)
    plt.plot(amps[i,1:])
    plt.ylim([0,1])
    plt.figure(2)
    plt.subplot(1,len(groups),i+1)
    plt.scatter(pbx,y,color=colours[2,:])
    plt.title(groups[i])
    yp = predicted_direction(x,wh)
    plt.scatter(pbx,yp,color='r')
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    plt.plot([0,0],[-np.pi,np.pi],color='k')
    plt.plot([-np.pi,np.pi],[0,0],color='k')
    plt.xticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.yticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.gca().set_aspect('equal')
    #(w_lo, w_hi), (k_lo, k_hi) = bootstrap_ci(y,x)
    
    
    # plt.figure()
    # plt.subplot(1,2,1)
    # plt.plot(w_lo)
    # plt.plot(w_hi)
    # plt.subplot(1,2,2)
    # plt.scatter(pbx,y,color='b')
    # yp = predicted_direction(x,w_hi)
    # plt.scatter(pbx,yp,color='r')
    # plt.scatter(pbx,yp,color='r')
    # plt.xlim([-np.pi,np.pi])
    # plt.ylim([-np.pi,np.pi])
    # plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    
    aic_values[i,0] = aic(n11,3)
    
    for j in range(3):
        keep = [i for i in range(3) if i != j]
        xp = x[:,keep]
        _, _, nll_red = fit(y[pdex], xp[pdex, :],20)
        aic_values[i,j+1] = aic(nll_red, 2)

plt.figure(2)
plt.gca().set_aspect('equal')
plt.savefig(os.path.join(savedir,'VectorSumExamples.pdf'))
plt.savefig(os.path.join(savedir,'VectorSumExamples.png'))

best_mods = np.argmin(aic_values,axis=1)
plt.figure(figsize=(10,5))
plt.plot(pbins,best_mods,color='k')
plt.scatter(pbins,best_mods,color='r',zorder=5)
plt.yticks(np.arange(0,4),labels=['hdJ hdC heading','hdJ heading','hdC heading','hdC hDj'])
plt.subplots_adjust(left=.3)
plt.ylabel('AIC best model')
plt.xticks(pbins,labels=groups,rotation=45)
plt.savefig(os.path.join(savedir,'AIC_best_model.png'))
plt.savefig(os.path.join(savedir,'AIC_best_model.pdf'))
colours = np.zeros((len(dchoices),3))
plt.figure()
for di,d in enumerate(dchoices[1:]):
    colours[di,:] = uplt.hDelta_colours_query(d)
    plt.plot(all_w[:,di],label=d,color=colours[di,:])
plt.plot(all_w[:,-1],label='heading',color='k')
plt.legend()
#%%        
fig,ax = plt.subplots(layout="constrained")
width =.8
offset = 0
xbar = np.arange(3)
colours = uplt.columnar_colours()
colours[2,:] = 0.0
colours[[0,1],:] = colours[[1,0],:]
pbins = [0,4,8,12,16,32,60]
groups = ["0-4","4-8","8-12","12-16","16-32","32-60","60 <"]
for i in range(all_w.shape[0]):
    offset =width*i*5 
    rects = ax.bar(xbar+offset,all_w[i,:],width,color=colours,edgecolor=None)
    
    #ax.bar_label(rects, padding=2)
xtick = np.arange(1,29,4)
ax.set_xticks(xtick, groups)
plt.xlabel('timebins (s)')
plt.ylabel('weights')
plt.savefig(os.path.join(savedir,'VectorSumWeights.pdf'))
plt.savefig(os.path.join(savedir,'VectorSumWeights.png'))
#%%  Fit vector sum to distribution
colours = uplt.columnar_colours()
savedir = r'Y:\Data\FCI\FCI_summaries\hDelta_FC2_Comparison'
from scipy.optimize import minimize 
from scipy.special import i0e, softmax


def wrap(a):
    return (a+np.pi)% (2 *np.pi)-np.pi

def predicted_direction(phi,w):
    mx = np.cos(phi)@ w
    my = np.sin(phi)@ w
    
    return np.arctan2(my,mx)

def vm_logpdf(theta,mu,kappa):
    return kappa* (np.cos(theta-mu)-1.0) - np.log(2*np.pi*i0e(kappa))

def make_grid(n_bins=16, m=8):
    edges = np.linspace(-np.pi, np.pi, n_bins+1)
    w = np.diff(edges)
    sub = (np.arange(m) + 0.5) / m
    return edges[:-1, None] + w[:, None] * sub[None, :]   # (n_bins, m)

def bin_probs(mu, kappa, grid):
    d = grid[None] - mu[:, None, None]                    # (n, n_bins, m)
    kap = kappa[:, None, None]
    dens = np.exp(kap * (np.cos(d) - 1.0)) / (2*np.pi*i0e(kap))
    P = dens.mean(axis=2)                                 # integrate within each bin
    return P / P.sum(axis=1, keepdims=True)               # rows sum to 1


def neg_log_lik(params, dist, phi, kappa, grid):
    mu = predicted_direction(phi, k)
    P = bin_probs(mu, kappa, grid)
    return -np.sum(dist * np.log(P + 1e-12))


rng = np.random.default_rng(42)
def fit(dist,phi,grid,n_starts=10):
    p = phi.shape[1]
    best = None
    for _ in range(n_starts):
        x0 = np.append(rng.normal(0,1,p-1),np.log(2.0))
        res = minimize(neg_log_lik, x0,
                   args=(dist, phi, grid),
                   method="BFGS")
        if best is None or res.fun<best.fun:
            best = res
        
    w = softmax(np.append(best.x[: p-1],0.0))
    return w,np.exp(best.x[-1]),best.fun

def aic(nll_val, k_params):
    return 2 * k_params + 2 * nll_val

def bootstrap_ci(theta,phi,n_boot=300,alpha=0.05):
    n = len(theta)
    ws, ks = [],[]
    for _ in range(n_boot):
        idx = rng.integers(0,n,n)
        w, k, _ = fit(theta[idx],phi[idx],n_starts=3)
        ws.append(w)
        ks.append(k)
        
    ws, ks = np.array(ws),np.array(ks)
    q = [100 * alpha /2 , 100*(1-alpha/2)]
    return np.percentile(ws,q,axis=0),np.percentile(ks,q)


grid = make_grid(16, 8)
plotbins = np.linspace(-np.pi,np.pi,17)
pbx = plotbins[1:]-np.mean(np.diff(plotbins))/2
plt.close('all')
aic_values = np.zeros((datamatrix.shape[1],4))
all_w = np.zeros((datamatrix.shape[1],datamatrix.shape[2]))
pdex = np.abs(pbx)<2*np.pi
groups = ["0-4","4-8","8-16","16-32","32-60","60 <"]
plt.figure(2,figsize=(15,15))
for i in range(datamatrix.shape[1]):
    #y = datamatrix[:,i,0]
    y = angdistr[i*16:(i+1)*16,:]
    x = np.column_stack([datamatrix[:, i, 1:], pbx])
    #assert y.ndim == 1 and x.ndim == 2 and len(y) == len(x)
    
    wh,kh,n11 = fit(y[pdex],x[pdex,:],grid,20)
    all_w[i,:] =wh
    plt.figure(1)
    
    plt.plot(wh)
    plt.plot(amps[i,1:])
    plt.ylim([0,1])
    plt.figure(2)
    plt.subplot(1,len(groups),i+1)
    plt.scatter(pbx,y,color=colours[2,:])
    plt.title(groups[i])
    yp = predicted_direction(x,wh)
    plt.scatter(pbx,yp,color='r')
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    plt.plot([0,0],[-np.pi,np.pi],color='k')
    plt.plot([-np.pi,np.pi],[0,0],color='k')
    plt.xticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.yticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.gca().set_aspect('equal')
    #(w_lo, w_hi), (k_lo, k_hi) = bootstrap_ci(y,x)
    
    
    # plt.figure()
    # plt.subplot(1,2,1)
    # plt.plot(w_lo)
    # plt.plot(w_hi)
    # plt.subplot(1,2,2)
    # plt.scatter(pbx,y,color='b')
    # yp = predicted_direction(x,w_hi)
    # plt.scatter(pbx,yp,color='r')
    # plt.scatter(pbx,yp,color='r')
    # plt.xlim([-np.pi,np.pi])
    # plt.ylim([-np.pi,np.pi])
    # plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    
    aic_values[i,0] = aic(n11,3)
    
    for j in range(3):
        keep = [i for i in range(3) if i != j]
        xp = x[:,keep]
        _, _, nll_red = fit(y[pdex], xp[pdex, :],20)
        aic_values[i,j+1] = aic(nll_red, 2)

 
#%% Fit amplitude constrained vector sum
colours = uplt.columnar_colours()
savedir = r'Y:\Data\FCI\FCI_summaries\hDelta_FC2_Comparison'
from scipy.optimize import minimize 
from scipy.special import i0e, softmax


def wrap(a):
    return (a+np.pi)% (2 *np.pi)-np.pi

def predicted_direction(phi,winit,k):
    
    w = winit* k
    mx = np.sum(w * np.cos(phi), axis=1)
    my = np.sum(w * np.sin(phi), axis=1)
    
    return np.arctan2(my,mx)

def vm_logpdf(theta,mu,kappa):
    return kappa* (np.cos(theta-mu)-1.0) - np.log(2*np.pi*i0e(kappa))

def unpack(params, p, ref_idx, n_kappa):
    k = np.exp(np.insert(params[:p-1],ref_idx,0.0))
    kappa = np.exp(params[p-1:p-1+n_kappa])
    return k, kappa

def neg_log_lik(params,theta,phi,winit,kidx,ref_idx,n_kappa):
    p = phi.shape[1]
    #w = softmax(np.append(params[: p-1],0.0))
    k,kappa = unpack(params,p,ref_idx,n_kappa)
    #kappa = np.exp(params[-1])
    mu = predicted_direction(phi,winit,k)
    return -np.sum(vm_logpdf(theta,mu,kappa[kidx]))


rng = np.random.default_rng(42)
def fit(theta,phi,winit,kidx=None,ref_idx=-1,n_starts=10,n_kappa=None):
    n,p = phi.shape
    ref_idx = ref_idx % p
    if kidx is None:
        kidx = np.zeros(n,dtype=int)# one shared kappa
    if n_kappa is None:
        n_kappa = kidx.max()+1
    
    best = None
    for _ in range(n_starts):
        x0 = np.concatenate([rng.normal(0,0.5,p-1),
                             np.full(n_kappa,np.log(2.0))])
        
        res = minimize(neg_log_lik,x0,
                       args=(theta,phi,winit,kidx,ref_idx,n_kappa),
                       method="BFGS")
        
        if best is None or res.fun<best.fun:
            best = res
            
        k, kappa = unpack(best.x,p,ref_idx,n_kappa)
        
    return k,kappa,best.fun
           


def aic(nll_val, k_params):
    return 2 * k_params + 2 * nll_val

def bootstrap_ci(theta, phi, winit, kidx=None, ref_idx=-1, n_boot=300,
                 alpha=0.05, strata=None):
    n = len(theta)
    if kidx is None:
        kidx = np.zeros(n, dtype=int)
    if strata is None:
        strata = kidx
    n_kappa = kidx.max() + 1
    groups = [np.where(strata == s)[0] for s in np.unique(strata)]

    ks, kaps = [], []
    for _ in range(n_boot):
        idx = np.concatenate([rng.choice(g, len(g)) for g in groups])
        k, kap, _ = fit(theta[idx], phi[idx], winit[idx], kidx[idx],
                        ref_idx, n_starts=3, n_kappa=n_kappa)
        ks.append(k)
        kaps.append(kap)
    q = [100 * alpha / 2, 100 * (1 - alpha / 2)]
    return np.percentile(ks, q, axis=0), np.percentile(kaps, q, axis=0)



ampnorm = amps-amps[0,:]
ampnorm[ampnorm<0] = 0.0
plotbins = np.linspace(-np.pi,np.pi,17)
pbx = plotbins[1:]-np.mean(np.diff(plotbins))/2
plt.close('all')
aic_values = np.zeros((datamatrix.shape[1],4))
all_w = np.zeros((datamatrix.shape[1],3))
pdex = np.abs(pbx)<3*np.pi/4
groups = ["0-4","4-8","8-12","12-16","16-32","32-60","60 <"]


for i in range(datamatrix.shape[1]):
    weights = np.ones((datamatrix.shape[0],datamatrix.shape[2]))
    weights[:,:-1] = ampnorm[i+1,1:]
    
    if i==0:
        phis=np.column_stack([datamatrix[:, i, 1:], pbx])
        allweights = weights
        thetas = datamatrix[:,i,0]
        xplot = pbx
    else:
        phis = np.append(phis,np.column_stack([datamatrix[:, i, 1:], pbx]),axis=0)
        allweights = np.append(allweights,weights,axis=0)
        thetas = np.append(thetas,datamatrix[:,i,0])
        xplot=np.append(xplot,pbx+np.pi*2.5*i)



bin_ids = np.repeat(np.arange(datamatrix.shape[1]), datamatrix.shape[0])


fitdx = np.abs(phis[:,-1])<2*np.pi/3
k, kappa, nll = fit(thetas[fitdx], phis[fitdx,:], allweights[fitdx,:], kidx=bin_ids[fitdx], ref_idx=-1, n_starts=20)

pred = predicted_direction(phis,allweights,k)


plt.scatter(xplot,thetas)
plt.scatter(xplot,pred)
plt.gca().set_aspect('equal')


plt.figure()
plt.plot(allweights*k)

#%% Fit with distribution of angles
colours = uplt.columnar_colours()
savedir = r'Y:\Data\FCI\FCI_summaries\hDelta_FC2_Comparison'
from scipy.optimize import minimize 
from scipy.special import i0e, softmax


def wrap(a):
    return (a+np.pi)% (2 *np.pi)-np.pi

def predicted_direction(phi,winit,k):
    
    w = winit* k
    mx = np.sum(w * np.cos(phi), axis=1)
    my = np.sum(w * np.sin(phi), axis=1)
    
    return np.arctan2(my,mx)


def make_grid(n_bins=16, m=8):
    edges = np.linspace(-np.pi, np.pi, n_bins+1)
    w = np.diff(edges)
    sub = (np.arange(m) + 0.5) / m
    return edges[:-1, None] + w[:, None] * sub[None, :]   # (n_bins, m)

def bin_probs(mu, kappa, grid):
    d = grid[None] - mu[:, None, None]                    # (n, n_bins, m)
    kap = kappa[:, None, None]
    dens = np.exp(kap * (np.cos(d) - 1.0)) / (2*np.pi*i0e(kap))
    P = dens.mean(axis=2)                                 # integrate within each bin
    return P / P.sum(axis=1, keepdims=True)               # rows sum to 1


def neg_log_lik(params, dist, phi, winit, kidx, ref_idx, n_kappa, grid):
    k, kappa = unpack(params, phi.shape[1], ref_idx, n_kappa)
    mu = predicted_direction(phi, winit, k)
    P = bin_probs(mu, kappa[kidx], grid)
    return -np.sum(dist * np.log(P + 1e-12))


def fit(dist,phi,winit,grid,kidx=None,ref_idx=-1,n_starts=10,n_kappa=None):
    n,p = phi.shape
    ref_idx = ref_idx % p
    if kidx is None:
        kidx = np.zeros(n,dtype=int)# one shared kappa
    if n_kappa is None:
        n_kappa = kidx.max()+1
    
    best = None
    for _ in range(n_starts):
        x0 = np.concatenate([rng.normal(0,0.5,p-1),
                             np.full(n_kappa,np.log(2.0))])
        
        res = minimize(neg_log_lik, x0,
                   args=(dist, phi, winit, kidx, ref_idx, n_kappa, grid),
                   method="BFGS")
        
        if best is None or res.fun<best.fun:
            best = res
            
        k, kappa = unpack(best.x,p,ref_idx,n_kappa)
        
    return k,kappa,best.fun
    

grid = make_grid(16, 8)
# dist: (N_rows, 16), the distribution for each row, stacked in the same order as phis
k, kappa, nll = fit(angdistr[:,:,0], phis, allweights, grid, kidx=bin_ids, ref_idx=-1, n_starts=20)


pred = predicted_direction(phis,allweights,k)

plt.figure()
plt.scatter(xplot,thetas)
plt.scatter(xplot,pred)
plt.gca().set_aspect('equal')


plt.figure()
plt.plot(allweights*k)



























#%% Similar histogram phase analysis but for dual colour imaging

plotbins = np.linspace(-np.pi,np.pi,17)
plt.close('all')
pbins = [0,4,8,12,16,32,60]
dchoices = ['hDeltaC_FC2_EPG','hDeltaC_FC2_EPG','hDeltaJ']
datamatrix = np.zeros((len(plotbins)-1,len(pbins),len(dchoices)))
amps = np.zeros((len(pbins),len(dchoices)))
for ip,p in enumerate(pbins):
    for di,d in enumerate(dchoices):
        data = all_flies[d]
        epgall = np.array([])
        hdcall = np.array([])
        Aall = np.array([])
        if ip<len(pbins)-1:
            b1 = pbins[ip]*10
            b2 = pbins[ip+1]*10
        else:
            b1 = pbins[ip]*10
            b2 = np.inf
        
        for f in data:
            cxa = data[f].cxa
            cxa.get_jumps()
            jumps = cxa.get_entries_exits_like_jumps()
            
            if d =='hDeltaC_FC2_EPG':
                if di==0:
                    thdc = cxa.pdat['offset_fsb1_ch1_phase'].to_numpy().squeeze()*cxa.side*-1
                    A = np.mean(cxa.pdat['wedges_fsb2_ch2'],axis=1)
                else:
                    thdc = cxa.pdat['offset_fsb2_ch2_phase'].to_numpy().squeeze()*cxa.side*-1
                    A = np.mean(cxa.pdat['wedges_fsb1_ch1'],axis=1)
                epg = cxa.pdat['offset_eb_ch1_phase'].to_numpy()*cxa.side*-1
                
                
            else: 
                thdc = cxa.pdat['offset_fsb_upper_phase'].to_numpy()*cxa.side*-1
                epg = cxa.pdat['offset_eb_phase'].to_numpy()*cxa.side*-1
                A = np.mean(cxa.pdat['wedges_fsb_upper'],axis=1)
            dx = np.array([],dtype='int')
            
            for ij,j in enumerate(jumps):
                d1 = min(j[1]+b1,j[2])
                d2 = min(j[1]+b2,j[2])
                if d1==d2:
                    continue
                dx = np.append(dx,np.arange(d1,d2))
                
            
            
            hdcall = np.append(hdcall,thdc[dx])
            epgall = np.append(epgall,epg[dx])
            Aall  = np.append(Aall,A[dx])
        #epgall = 180*epgall/np.pi
       # hdcall = 180*hdcall/np.pi
       
        medians, edges, bin_numbers = stats.binned_statistic(
             epgall,hdcall, statistic=lambda a: stats.circmean(a,high=np.pi,low=-np.pi), bins=plotbins
        )
        
        datamatrix[:,ip,di] = medians
        amps[ip,di] = np.mean(Aall)

pedge = plotbins[1:]-np.mean(np.diff(plotbins))/2
px = np.sin(pedge);py=np.cos(pedge)
colours = uplt.columnar_colours()
for ip,p in enumerate(pbins):
    plt.figure()
    tdata = datamatrix[:,ip,:].squeeze()
    
    #hDeltaJ vector sum
    
    tx = np.sin(tdata[:,2]);ty = np.cos(tdata[:,2])
    hsum = np.arctan2(tx+px,ty+py)
    
    
    plt.subplot(2,2,1)
    plt.scatter(pedge,tdata[:,0],color=colours[2,:])
    plt.scatter(pedge,tdata[:,2],color=colours[0,:])
    plt.scatter(pedge,hsum,color='k')
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    #hDeltaC vector sum
    tx = np.sin(tdata[:,1]);ty = np.cos(tdata[:,1])
    hsum = np.arctan2(tx+px,ty+py)
    plt.subplot(2,2,2)
    plt.scatter(pedge,tdata[:,0],color=colours[2,:])
    plt.scatter(pedge,tdata[:,1],color=colours[1,:])
    plt.scatter(pedge,hsum,color='k')
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    #hDeltaC and hDeltaJ vector sum
    tx = np.sin(tdata[:,1])+np.sin(tdata[:,2]);ty = np.cos(tdata[:,1])+np.cos(tdata[:,2])
    hsum = np.arctan2(tx+px,ty+py)
    plt.subplot(2,2,3)
    plt.scatter(pedge,tdata[:,0],color=colours[2,:])
    plt.scatter(pedge,tdata[:,1],color=colours[1,:])
    plt.scatter(pedge,tdata[:,2],color=colours[0,:])
    plt.scatter(pedge,hsum,color='k')
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    


#%%
plotbins = np.linspace(-np.pi,np.pi,17)
pbx = plotbins[1:]-np.mean(np.diff(plotbins))/2
plt.close('all')
aic_values = np.zeros((datamatrix.shape[1],4))
all_w = np.zeros((datamatrix.shape[1],3))
pdex = np.abs(pbx)<3*np.pi/4
groups = ["0-4","4-8","8-12","12-16","16-32","32-60","60 <"]
plt.figure(2,figsize=(15,15))
colours = uplt.columnar_colours()
for i in range(datamatrix.shape[1]):
    y = datamatrix[:,i,0]
    x = np.column_stack([datamatrix[:, i, 1:], pbx])
    assert y.ndim == 1 and x.ndim == 2 and len(y) == len(x)
    
    wh,kh,n11 = fit(y[pdex],x[pdex,:],20)
    all_w[i,:] =wh
    plt.figure(1)
    
    plt.plot(wh)
    plt.plot(amps[i,1:])
    plt.ylim([0,1])
    plt.figure(2)
    plt.subplot(1,len(groups),i+1)
    plt.scatter(pbx,y,color=colours[2,:])
    plt.title(groups[i])
    yp = predicted_direction(x,wh)
    plt.scatter(pbx,yp,color='r')
    plt.xlim([-np.pi,np.pi])
    plt.ylim([-np.pi,np.pi])
    plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    plt.plot([0,0],[-np.pi,np.pi],color='k')
    plt.plot([-np.pi,np.pi],[0,0],color='k')
    plt.xticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.yticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],labels=[-180,-90,0,90,180])
    plt.gca().set_aspect('equal')
    #(w_lo, w_hi), (k_lo, k_hi) = bootstrap_ci(y,x)
    
    
    # plt.figure()
    # plt.subplot(1,2,1)
    # plt.plot(w_lo)
    # plt.plot(w_hi)
    # plt.subplot(1,2,2)
    # plt.scatter(pbx,y,color='b')
    # yp = predicted_direction(x,w_hi)
    # plt.scatter(pbx,yp,color='r')
    # plt.scatter(pbx,yp,color='r')
    # plt.xlim([-np.pi,np.pi])
    # plt.ylim([-np.pi,np.pi])
    # plt.plot([-np.pi,np.pi],[-np.pi,np.pi],color='k',linestyle='--')
    
    aic_values[i,0] = aic(n11,3)
    
    for j in range(3):
        keep = [i for i in range(3) if i != j]
        xp = x[:,keep]
        _, _, nll_red = fit(y[pdex], xp[pdex, :],20)
        aic_values[i,j+1] = aic(nll_red, 2)

plt.figure(2)
plt.gca().set_aspect('equal')
plt.savefig(os.path.join(savedir,'VectorSumExamples_hDC_dual_colour.pdf'))
plt.savefig(os.path.join(savedir,'VectorSumExamples_hDC_dual_colour.png'))

best_mods = np.argmin(aic_values,axis=1)
plt.figure(figsize=(10,5))
plt.plot(pbins,best_mods,color='k')
plt.scatter(pbins,best_mods,color='r',zorder=5)
plt.yticks(np.arange(0,4),labels=['hdJ hdC heading','hdJ heading','hdC heading','hdC hDj'])
plt.subplots_adjust(left=.3)
plt.ylabel('AIC best model')
plt.xticks(pbins,labels=groups,rotation=45)
plt.savefig(os.path.join(savedir,'AIC_best_model_hDC_dual_colour.png'))
plt.savefig(os.path.join(savedir,'AIC_best_model_hDC_dual_colour.pdf'))

fig,ax = plt.subplots(layout="constrained")
width =.8
offset = 0
xbar = np.arange(3)
colours = uplt.columnar_colours()
colours[2,:] = 0.0
colours[[0,1],:] = colours[[1,0],:]
pbins = [0,4,8,12,16,32,60]
groups = ["0-4","4-8","8-12","12-16","16-32","32-60","60 <"]
for i in range(all_w.shape[0]):
    offset =width*i*5 
    rects = ax.bar(xbar+offset,all_w[i,:],width,color=colours,edgecolor=None)
    
    #ax.bar_label(rects, padding=2)
xtick = np.arange(1,29,4)
ax.set_xticks(xtick, groups)
plt.xlabel('timebins (s)')
plt.ylabel('weights')
plt.savefig(os.path.join(savedir,'VectorSumWeights_hDC_dual_colour.pdf'))
plt.savefig(os.path.join(savedir,'VectorSumWeights_hDC_dual_colour.png'))


#%% Compare trajectories of single colour and dual colour data for hDeltaC
plt.close('all')
dchoices = ['hDeltaC','hDeltaC_FC2_EPG']
all_colours = uplt.hDelta_colours()
for di,d in enumerate(dchoices):
    data  = all_flies[d]
    for f in data:
        etp = data[f]
        cxa = etp.cxa
        if d =='hDeltaC':
            regions = ['eb','fsb_upper']
            colours = np.zeros((2,3))
            colours[1,:] = all_colours['hDeltaC']
            cxa.plot_traj_arrow_new(regions,a_sep=100,colours=colours)
            plt.title('hDeltaC Single colour ' + str(f))
        elif d =='hDeltaC_FC2_EPG':
            regions = ['eb_ch1','fsb2_ch2','fsb1_ch1']
            colours = np.zeros((3,3))
            colours[1,:] = all_colours['hDeltaC']
            colours[2,:] = all_colours['FC2']
            cxa.plot_traj_arrow_new(regions,a_sep=100,colours=colours)
            plt.title('hDeltaC Dual colour' + str(f))

#%% Compare trajectories of single and dual colour for hDeltaJ
plt.close('all')
dchoices = ['hDeltaJ','hDeltaJ_FC2']
all_colours = uplt.hDelta_colours()
for di,d in enumerate(dchoices):
    data  = all_flies[d]
    for f in data:
        etp = data[f]
        cxa = etp.cxa
        if d =='hDeltaJ':
            regions = ['eb','fsb_upper']
            colours = np.zeros((2,3))
            colours[1,:] = all_colours['hDeltaJ']
            cxa.plot_traj_arrow_new(regions,a_sep=10,colours=colours)
            plt.title('hDeltaC Single colour ' + str(f))
        elif d =='hDeltaJ_FC2':
            regions = ['fsb1_lower_ch1','fsb2_ch2']
            
            # get offset phases using FC2 in the plume
            
            all_jumps = cxa.get_entries_exits_like_jumps(ent_duration=1)
            fc2 = cxa.pdat['phase_fsb2_ch2'].squeeze()

            hdj = cxa.pdat['phase_fsb1_lower_ch1']
            heading = cxa.ft2['ft_heading'].to_numpy()
            aphase = np.zeros((len(all_jumps),3))
            duration = 5
            running_offset = np.zeros_like(heading)
            last = 0
            for ij,j in enumerate(all_jumps):
                dx = np.arange(j[0],j[1])
                p = stats.circmean(fc2[dx[-duration:]],high=np.pi,low=-np.pi)
                h = stats.circmean(heading[dx[-duration:]],high=np.pi,low=-np.pi)
                off = ug.circ_subtract(p,h)
                running_offset[last:j[2]] = off
                aphase[ij,:]= np.array([off,p,h])
                last = j[2]
            running_offset[last:] = off
            t = np.arange(0,len(aphase))
            plt.scatter(aphase[:,1],aphase[:,2],s=10,c=t,cmap='coolwarm')
            plt.plot([-np.pi,np.pi],[-np.pi,np.pi])
            omean =stats.circmean(off,high=np.pi,low=-np.pi)
            cxa.pdat['offset_fsb1_lower_ch1_phase'] = pd.Series( ug.circ_subtract(hdj,omean))
            cxa.pdat['offset_fsb2_ch2_phase'] = pd.Series( ug.circ_subtract(fc2,omean))
            
            
            
            colours = np.zeros((2,3))
            colours[0,:] = all_colours['hDeltaJ']
            colours[1,:] = all_colours['FC2']
            cxa.plot_traj_arrow_new(regions,a_sep=10,colours=colours)
            plt.title('hDeltaC Dual colour' + str(f))


#%% hDeltaC entry angle comparison
plt.close('all')
allheads = np.empty((1,3))
dchoices = ['hDeltaC','hDeltaC_FC2_EPG']
allheadmean = np.empty((1,3))
allphase = np.empty((1,3))
regions = ['fsb_upper','fsb2_ch2']
all_correlation = np.array([])
all_fc2  = np.array([])
for di,d in enumerate(dchoices):
    data  = all_flies[d]
    for f in data:
        etp = data[f]
        cxa = etp.cxa
        jumps = cxa.get_jumps()
       # jumps = cxa.get_entries_exits_like_jumps()
        heading = cxa.ft2['ft_heading'].to_numpy()
        theads = np.zeros((len(jumps),3))
        theads[:,1] = f;theads[:,2] =di
        tphase = np.zeros_like(theads)
        tphase[:,1] = f;tphase[:,2] =di
        phase = cxa.pdat['offset_'+regions[di]+'_phase'].to_numpy()
        if di==1:
            r = ug.rowwise_pearson(cxa.pdat['wedges_fsb1_ch1'],cxa.pdat['wedges_fsb2_ch2'])
            fc2 = cxa.pdat['offset_fsb1_ch1_phase'].to_numpy()
            t_r = np.zeros(len(jumps))
            tfc2 = np.zeros(len(jumps))
        
        for ji,j in enumerate(jumps):
            dx = np.arange(j[2]-5,j[2])
            theads[ji,0] = stats.circmean(heading[dx],high=np.pi,low=-np.pi)
            tphase[ji,0] = stats.circmean(phase[dx],high=np.pi,low=-np.pi)
            if di==1:
                t_r[ji] = np.mean(r[dx])
                tfc2[ji] = stats.circmean(fc2[dx],high=np.pi,low=-np.pi)
            
        if di==1:
            all_correlation = np.append(all_correlation,t_r)
            all_fc2 = np.append(all_fc2,tfc2)
            
        allheads = np.append(allheads,theads,axis=0)
        theadmean = np.array([stats.circmean(theads,high=np.pi,low=-np.pi),f,di])
        allphase = np.append(allphase,tphase,axis=0)
        allheadmean = np.append(allheadmean,theadmean[np.newaxis,:],axis=0)
allheads = allheads[1:,:]
allheadmean = allheadmean[1:,:]
allphase = allphase[1:,:]

plt.scatter(all_fc2,allheads[allheads[:,2]==1,0],color='r')
x = np.append(all_fc2[:,np.newaxis],allphase[allphase[:,2]==1,0][:,np.newaxis],axis=1)
y = np.append(allheads[allheads[:,2]==1,0][:,np.newaxis],allheads[allheads[:,2]==1,0][:,np.newaxis],axis=1)
plt.plot(x.T,y.T,color='k')
plt.scatter(allphase[allphase[:,2]==1,0],allheads[allheads[:,2]==1,0],color=['b'])
plt.xlabel('FC2 phase');plt.ylabel('pre odour heading')

plt.ylim(-np.pi,np.pi);plt.xlim([-np.pi,np.pi])
plt.figure()
plt.scatter(all_correlation,np.abs(allheads[allheads[:,2]==1,0]),s=15)
plt.xlabel('hDeltaC FC2 correlation');plt.ylabel('pre_entry_heading')

plt.figure()
plt.scatter(np.abs(allheads[:,0]),np.abs(allphase[:,0]),c= allphase[:,2],s=5)
plt.colorbar()
plt.xlabel('pre entry heading');plt.ylabel('hDeltaC phase')

plt.figure()

plt.hist(np.abs(allheads[allheads[:,2]==0,0]),np.linspace(0,np.pi,21))
plt.hist(np.abs(allheads[allheads[:,2]==1,0]),np.linspace(0,np.pi,21))
plt.title('heading')

plt.figure()

plt.hist(np.abs(allphase[allphase[:,2]==0,0]),np.linspace(0,np.pi,21))
plt.hist(np.abs(allphase[allphase[:,2]==1,0]),np.linspace(0,np.pi,21))
plt.title('hDeltaC phases')

plt.figure()
offset = 0
for i in range(2):
    tdata = np.abs(allheadmean[allheadmean[:,2]==i,0])
    x = np.random.randn(len(tdata))/8
    plt.scatter(x+offset,tdata)
    offset+=1

plt.ylim([0,np.pi])
plt.plot([-.2,1.2],[np.pi/2,np.pi/2],color='k')











