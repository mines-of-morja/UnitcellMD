"""Li+ and PF6-(P) MSD against lag: is the fit window diffusive? Positions minus the drift of the system COM (per frame)."""
import h5py, numpy as np, sys, json, os
R=os.environ.get('UCMD_RUNS',os.path.expanduser('~/ucmd-runs'))+'/'; H=os.path.dirname(os.path.abspath(__file__)); U=os.path.join(H,'../../../studies/')
runs={
 'NVT20 -20':R+'2026-12-13_gruber-vc-nvt-Tscan-M1/runs/gruber_vc_Tm20/T-23.0163C',
 'NVT20 0':R+'2026-12-13_gruber-vc-nvt-Tscan-M1/runs/gruber_vc_T0/T-3.25608C',
 'NVT20 45':R+'2026-12-13_gruber-vc-nvt-Tscan-M1/runs/gruber_vc_T45/T41.2427C',
 'NVT20 25 s1':U+'2026-12-03_gruber-vc-nvt-25C/runs/gruber_vc_s1/T21.4832C',
 'NPT2 -20':R+'2026-12-12_gruber-vc-Tscan-M1/runs/gruber_vc_s1/T-20C',
 'NPT2 0':R+'2026-12-12_gruber-vc-Tscan-M1/runs/gruber_vc_s1/T0C',
 'NPT2 45':R+'2026-12-12_gruber-vc-Tscan-M1/runs/gruber_vc_s1/T45C'}
out={}
for name,p in runs.items():
    f=h5py.File(p+'/out/trajectory.h5','r'); g=f['particles/all']
    m=g['mass'][:]; t=g['position/time'][:]; X=g['position/value']; E=g['box/edges/value']
    li=np.where(abs(m-6.94)<.1)[0]; P=np.where(abs(m-30.97)<.1)[0]
    dt=t[1]-t[0]; st=max(1,int(round(10/dt))) if 'NVT' in name else 1
    idx=np.arange(0,len(t),st); idx=idx[t[idx]>=500]
    sel=np.r_[li,P]; pos=np.empty((len(idx),len(sel),3)); com=np.empty((len(idx),3))
    for k,i in enumerate(idx):
        x=X[i].astype(float); pos[k]=x[sel]; com[k]=(m[:,None]*x).sum(0)/m.sum()
    L=np.array([np.diag(E[i]) for i in idx[:: max(1,len(idx)//50)]]).mean()
    step=np.abs(np.diff(pos,axis=0)).max()
    raw=pos.copy()
    fr=[]
    for k in range(0,len(idx),max(1,int(round(10/(t[idx[1]]-t[idx[0]]))))):
        d=raw[k,:len(li),None]-raw[k,None,len(li):]; Lb=np.diag(E[idx[k]]).astype(float); d-=Lb*np.round(d/Lb)
        fr.append(float((np.sqrt((d**2).sum(-1)).min(1)>0.4675).mean()))
    fr=np.array(fr); B=[float(b.mean()) for b in np.array_split(fr,10)]
    pos-=com[:,None]
    ddt=t[idx[1]]-t[idx[0]]; n=len(idx)
    lags=np.unique(np.round(np.geomspace(1,n//2,28)).astype(int))
    r={'n_li':len(li),'n_P':len(P),'L_nm':float(L),'max_step_nm':float(step),'lag_ps':[float(q) for q in lags*ddt],'free_blocks':B,'free_mean':float(fr.mean())}
    for s,a in (('Li',slice(0,len(li))),('P',slice(len(li),None))):
        r[s]=[float(((pos[q:,a]-pos[:-q,a])**2).sum(-1).mean()) for q in lags]
    out[name]=r; print(name,'done',len(li),len(P),round(L,3),'maxstep',round(step,2),flush=True)
json.dump(out,open(os.path.join(H,'data/msd.json'),'w'))
