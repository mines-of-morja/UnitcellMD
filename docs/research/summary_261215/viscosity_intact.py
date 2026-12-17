"""Viscosity of M1 (Gruber electrolyte, 25 C) from the intact parts of the Green-Kubo runs of 2026-12-08.

Each thermo.tsv has an unreadable range (file-system read errors). This script reads around it, read-only, keeps
only the 300 ps segments planned in the study that are complete, and runs the study's own analysis on them.
Writes data/viscosity_intact.json: all intact segments, and without run s2, which fails the temperature check.

Run from anywhere: ucmd-analysis/.venv/bin/python docs/research/summary_261215/viscosity_intact.py
"""
import os, io, sys, json, importlib.util, numpy as np, math
from pathlib import Path
HERE=Path(__file__).resolve().parent; S=HERE.parents[2]/'studies'
sys.dont_write_bytecode=True
sp=importlib.util.spec_from_file_location('g',S/'2026-12-08_gruber-vc-viscosity-gk/analyze.py'); g=importlib.util.module_from_spec(sp); sp.loader.exec_module(g); v1=g.v1
cfg=v1.SYSTEMS['gruber']; skip,seg=cfg['skip_ps'],cfg['segment_ps']
curves=[];used=[];vols=[];tc=[]; allsh={}
for run in cfg['runs']:
    p=S/'2026-12-08_gruber-vc-viscosity-gk/runs'/run/'out/thermo.tsv'
    fd=os.open(p,os.O_RDONLY); n=os.fstat(fd).st_size; B=4096; parts=[[]]; bad=0
    off=0
    while off<n:
        big=1<<20 if off%(1<<20)==0 else B
        try: b=os.pread(fd,min(big,n-off),off); parts[-1].append(b); off+=len(b)
        except OSError:
            if big>B:
                for o in range(off,min(off+big,n),B):
                    try: parts[-1].append(os.pread(fd,min(B,n-o),o))
                    except OSError:
                        bad+=1
                        if parts[-1]: parts.append([])
                off=min(off+big,n)
            else: bad+=1; off+=B
    chunks=[b''.join(x) for x in parts if x]
    names=chunks[0].split(b'\n',1)[0].decode().lstrip('# ').strip().split('\t')
    cols=[names.index(k) for k in ['time_ps','volume_nm3']+[f'pressure_{k}_bar' for k in ('xx','yy','zz','xy','xz','yz')]]
    rows=[]
    for i,cb in enumerate(chunks):
        a=0 if i==0 else cb.index(b'\n')+1
        e=cb.rindex(b'\n')+1
        rows.append(np.loadtxt(io.BytesIO(cb[a:e]),usecols=cols,ndmin=2))
    d=np.vstack(rows); t=d[:,0]; dt=float(np.median(np.diff(t)))
    gaps=[(round(t[i],1),round(t[i+1],1)) for i in np.where(np.diff(t)>1.5*dt)[0]]
    print(run,'bad 4k blocks',bad,'rows',len(d),'t',t[0],t[-1],'dt',dt,'gaps',gaps,'nonmonotone',int((np.diff(t)<=0).sum()))
    xx,yy,zz,xy,xz,yz=d[:,2:].T; sh=np.stack([xy,xz,yz,.5*(xx-yy),.5*(yy-zz)]); vol=float(d[:,1].mean())
    per=round(seg/dt); nl=int(v1.T_MAX_FRACTION*seg/dt)+1; lags=np.arange(nl)*dt
    k=0
    while True:
        a0=t[0]+skip+k*seg
        if a0+seg>t[-1]+2*dt: break
        i=int(np.searchsorted(t,a0-dt/4)); j=i+per
        ok=j<=len(t) and np.diff(t[i:j]).max()<1.5*dt and abs(t[i]-a0)<2*dt
        print('  segment',k,round(a0),'-',round(a0+seg),'intact' if ok else 'DAMAGED')
        if ok: curves.append(v1.running_eta(sh[:,i:j],dt,vol,cfg['T_K'],nl)); used.append([run,k])
        k+=1
    vols.append(vol)
    try:
        x=v1.com_temperature(p.parent/'trajectory.h5',skip); tc.append([run,x]); print('  T_com',x)
    except Exception as ex: print('  T_com failed',repr(ex)[:150]); tc.append([run,None])
C=np.array(curves); o=v1.tdm(C,lags); L=np.mean(vols)**(1/3)
o.update(T_K=cfg['T_K'],L_nm=L,segments_used=used,T_com=tc,eta_ref=cfg['eta_ref_mPa_s'],ratio=o['eta_mPa_s']/cfg['eta_ref_mPa_s'],dD=v1.yeh_hummer_dd(o['eta_mPa_s'],L,cfg['T_K']),lower_bound=o['fit']['tau2_ps']>=0.999*o['t_cut_ps'])
for q in (5,10,20,30,40,60,80,100,119): 
    i=int(np.searchsorted(lags,q)); print('lag',q,'eta per seg',np.round(C[:,i],2),'mean',round(C[:,i].mean(),2),'sem',round(C[:,i].std(ddof=1)/len(C)**.5,2))
keep=[n for n,(r,_) in enumerate(used) if r!='s2']
w=v1.tdm(C[keep],lags); w['ratio']=w['eta_mPa_s']/cfg['eta_ref_mPa_s']; w['segments_used']=[used[n] for n in keep]
o['without_s2']=w
json.dump(o,open(HERE/'data/viscosity_intact.json','w'),indent=1); print(json.dumps(o,indent=1))
