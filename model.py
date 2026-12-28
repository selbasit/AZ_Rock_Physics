"""Azraq K rock physics screening engine. All depths are MD mKB.
No fitted fluid classifier; measured elastic data and direct evidence remain separate.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import json, argparse
ROOT=Path(__file__).resolve().parent
WELLS=['Azraq K-1','Azraq K-2','Azraq K-3','Azraq K-5']
ALIASES={'MD':['DEPTH','DEPT','MD'],'GR':['GR','HCGR','HSGR','SGR','CGR'],'RT':['RT','RD','RT_HRLT','RLA5'],'RHOB':['RHOZ','ZDEN'],'NPHI':['NPHI','CNC'],'DTP':['DTCO','DT','DTCO3'],'DTS':['DTSM'],'CALI':['CALI','CAL','HCAL'],'BIT':['BS','BIT'],'DRHO':['HDRA','ZCOR'],'PEF':['PEFZ','PE']}
def las_read(path):
    curves=[]; rows=[]; sec=''
    for line in Path(path).read_text(encoding='latin1').splitlines():
        line=line.strip()
        if not line or line.startswith('#'): continue
        if line.startswith('~'): sec=line.upper(); continue
        if sec.startswith('~C'): curves.append(line.split('.')[0].strip().split()[0])
        elif sec.startswith('~A'):
            a=line.split()
            if len(a)!=len(curves): raise ValueError('Unsupported wrapped or malformed LAS')
            rows.append(a)
    return pd.DataFrame(rows,columns=curves)
def canonical(path):
    p=Path(path)
    r=las_read(p) if p.suffix.lower()=='.las' else pd.read_csv(p,low_memory=False)
    r.columns=r.columns.str.strip().str.upper()
    r=r.apply(pd.to_numeric,errors='coerce').replace([-999.25,-999.0,-9999,-99999],np.nan)
    o=pd.DataFrame(index=r.index)
    for k, aliases in ALIASES.items():
        found=next((a for a in aliases if a in r and r[a].notna().any()),None)
        o[k]=r[found] if found else np.nan
        if k=='NPHI' and found=='CNC': o[k]/=100
        o[k+'_SOURCE']=found or 'missing'
    o['RUN']=p.name
    o=o.dropna(subset=['MD']).sort_values('MD').drop_duplicates('MD')
    return o
def load_well(data,well):
    paths=sorted([p for p in Path(data).glob(well+'*') if p.suffix.lower()=='.las' or (p.suffix.lower()=='.csv' and any(s in p.name for s in ['SLAM','PEX']))])
    if not paths: raise FileNotFoundError(well)
    frames=[canonical(p) for p in paths]
    # K-1: prefer main SLAM3 in its valid full-curve depth extent; avoid double sampling.
    if len(frames)>1:
        main=frames[-1]; good=main[['GR','RHOB','DTP']].notna().all(axis=1)
        lo,hi=main.loc[good,'MD'].agg(['min','max'])
        frames=[f.loc[~f.MD.between(lo,hi)] for f in frames[:-1]]+[main.loc[main.MD.between(lo,hi)]]
    return pd.concat(frames).sort_values('MD').drop_duplicates('MD').reset_index(drop=True)
def gas_class(w,b,c):
    if not np.isfinite(w): return 'Indeterminate'
    if w<.5: return 'Gas'
    if w<17.5:
        return 'Condensate / light-oil' if np.isfinite(b) and b<w and (not np.isfinite(c) or c>=.5) else 'Gas'
    if w<=40: return 'Oil-prone' if np.isfinite(b) and b<w else ('Condensate / light-oil' if np.isfinite(b) else 'Indeterminate')
    return 'Heavier-oil tendency'
def shows(data,well,tg_floor):
    p=Path(data)/f'{well}_Shows Summary.csv'
    raw=pd.read_csv(p,header=None)
    d=pd.DataFrame({'SHOW_NO':pd.to_numeric(raw[0],errors='coerce'),'FROM_M':pd.to_numeric(raw[1],errors='coerce'),'TO_M':pd.to_numeric(raw[2],errors='coerce'),'DIRECT_FLUOR':raw[4],'DISTRIBUTION':raw[5],'CUT_FLUOR':raw[6]})
    for k,i in zip(['TG','C1','C2','C3','IC4','NC4','IC5','NC5'],range(7,15)):
        d[k]=pd.to_numeric(raw[i],errors='coerce').where(lambda x:x>=0)
    d=d.dropna(subset=['SHOW_NO','FROM_M','TO_M']); d=d[d.TO_M>d.FROM_M].copy()
    d['WELL']=well; d['C4']=d.IC4+d.NC4; d['C5']=d.IC5+d.NC5
    tot=d[['C1','C2','C3','C4','C5']].sum(axis=1,min_count=5); h=d.C3+d.C4+d.C5
    d['WETNESS']=100*(tot-d.C1)/tot.where(tot>0); d['BALANCE']=(d.C1+d.C2)/h.where(h>0); d['CHARACTER']=(d.C4+d.C5)/d.C3.where(d.C3>0); d['C1_C2']=d.C1/d.C2.where(d.C2>0)
    d['SIGNIFICANT']=d.TG.ge(tg_floor); d['COMPOSITION_COMPLETE']=d[['C1','C2','C3','C4','C5']].notna().all(axis=1)
    d['GAS_SCREEN']=[gas_class(w,b,c) if s and complete else 'Low signal / incomplete' for w,b,c,s,complete in zip(d.WETNESS,d.BALANCE,d.CHARACTER,d.SIGNIFICANT,d.COMPOSITION_COMPLETE)]
    return d.reset_index(drop=True)
def assign_tops(d,tops,well):
    d['FORMATION']='Unassigned'; d['TOP_M']=np.nan; d['BASE_M']=np.nan
    for t in tops.loc[tops.WELL.eq(well)].itertuples():
        mask=d.MD.ge(t.TOP_M)&d.MD.lt(t.BASE_M)
        d.loc[mask,['FORMATION','TOP_M','BASE_M']]=[t.FORMATION,t.TOP_M,t.BASE_M]
    return d
def calculate(d,tops,well,rw=.08,vsh_max=.4,phi_min=.08,sw_max=.6,rt_min=10,a=1,m=2,n=2,gr_low=None,gr_high=None):
    d=assign_tops(d.copy(),tops,well); d['WELL']=well
    for k,lim in {'GR':(0,350),'RHOB':(1.5,3.1),'NPHI':(-.15,.8),'DTP':(40,220),'DTS':(65,450),'RT':(.001,1e6),'CALI':(3,25),'BIT':(3,25)}.items(): d[k]=d[k].where(d[k].between(*lim))
    d['WASHOUT']=d.CALI.notna()&d.BIT.notna()&(d.CALI-d.BIT>1)
    d['DENSITY_CORR_FLAG']=d.DRHO.abs()>.20
    d['BOREHOLE_QC']=np.select([d.WASHOUT|d.DENSITY_CORR_FLAG,d.BIT.isna()|d.CALI.isna()|d.DRHO.isna()],['Flagged','Incomplete'],'Pass')
    clean=~(d.WASHOUT|d.DENSITY_CORR_FLAG)
    deep=d.FORMATION.str.startswith('Abu Gabra')
    q=d.loc[deep&clean,'GR'].quantile([.1,.9])
    lo=float(q.iloc[0]) if gr_low is None else gr_low; hi=float(q.iloc[1]) if gr_high is None else gr_high
    if not np.isfinite(lo+hi) or hi<=lo: raise ValueError(f'Invalid GR endpoints for {well}')
    d['GR_LOW']=lo; d['GR_HIGH']=hi; d['VSH']=((d.GR-lo)/(hi-lo)).clip(0,1)
    d['PHID']=((2.65-d.RHOB)/(2.65-1.05)).clip(-.15,.65)
    d['PHIT']=((d.PHID+d.NPHI)/2).clip(0,.65)
    d['PHIE']=(d.PHIT*(1-d.VSH)).where(clean)
    d['DN_CROSSOVER']=d.PHID-d.NPHI
    d['VP_KMS']=.3048*1000/d.DTP
    d['VS_KMS']=.3048*1000/d.DTS
    d['VP_KMS']=d.VP_KMS.where(clean)
    d['VPVS']=d.VP_KMS/d.VS_KMS
    valid=d.VPVS.between(1.18,3.5)&clean
    d['VS_KMS']=d.VS_KMS.where(valid); d['VPVS']=d.VPVS.where(valid)
    d['VS_STATUS']=np.where(d.VS_KMS.notna(),'Measured DTSM, QC-screened','Unavailable / rejected')
    rho=d.RHOB.where(clean)
    d['AI_MRAYL']=rho*d.VP_KMS; d['SI_MRAYL']=rho*d.VS_KMS
    d['MU_GPA']=rho*d.VS_KMS**2; d['K_GPA']=rho*(d.VP_KMS**2-4/3*d.VS_KMS**2)
    d['LAMBDA_RHO']=rho**2*(d.VP_KMS**2-2*d.VS_KMS**2); d['MU_RHO']=d.SI_MRAYL**2
    d['POISSON']=(d.VPVS**2-2)/(2*(d.VPVS**2-1))
    def sat(R): return ((a*R/(d.RT*d.PHIE.where(d.PHIE>0)**m))**(1/n)).clip(0,1)
    d['SW_ARCHIE']=sat(rw); d['SW_RW005']=sat(.05); d['SW_RW015']=sat(.15)
    d['SW_VALID']=d.SW_ARCHIE.notna()&d.VSH.notna()
    d['RESERVOIR_SCREEN']=clean&d.VSH.le(vsh_max)&d.PHIE.ge(phi_min)
    def screen(sw): return d.RESERVOIR_SCREEN&sw.le(sw_max)&d.RT.ge(rt_min)
    d['HC_SCREEN']=screen(d.SW_ARCHIE); d['HC_RW005']=screen(d.SW_RW005); d['HC_RW015']=screen(d.SW_RW015)
    # Cell widths from midpoint boundaries; don't count large gaps, clip at formation boundaries.
    z=d.MD; step=z.diff().median()
    left=z-z.diff().where(z.diff().between(0,2.5*step),0)/2
    right=z+(-z.diff(-1)).where((-z.diff(-1)).between(0,2.5*step),0)/2
    d['CELL_LEFT_M']=left.clip(lower=d.TOP_M); d['CELL_RIGHT_M']=right.clip(upper=d.BASE_M)
    d['MD_THICK_M']=(d.CELL_RIGHT_M-d.CELL_LEFT_M).clip(lower=0).where(d.TOP_M.notna(),0)
    return d
def integrate(d,g):
    # All interval intersections; if overlapping show intervals, select strongest TG and flag overlaps.
    d=d.copy(); d['GAS_SCREEN']='No matched show'; d['TG']=np.nan; d['WETNESS']=np.nan; d['SHOW_MATCH_COUNT']=0
    for s in g.sort_values('TG',na_position='first').itertuples():
        mask=d.MD.ge(s.FROM_M)&d.MD.lt(s.TO_M)
        d.loc[mask,['GAS_SCREEN','TG','WETNESS']]=[s.GAS_SCREEN,s.TG,s.WETNESS]
        d.loc[mask,'SHOW_MATCH_COUNT']+=1
    return d
def summarize(d):
    result=[]
    for (w,f),x in d.groupby(['WELL','FORMATION'],sort=False):
        if f=='Unassigned': continue
        t=x.MD_THICK_M
        row={'WELL':w,'FORMATION':f,'TOP_M':x.TOP_M.iloc[0],'BASE_M':x.BASE_M.iloc[0],'GROSS_FORMATION_MD_M':x.BASE_M.iloc[0]-x.TOP_M.iloc[0],
             'LOGGED_MD_M':t.sum(),'QC_VALID_PETRO_MD_M':t[x.SW_VALID].sum(),'RES_SCREEN_MD_M':t[x.RESERVOIR_SCREEN].sum(),'HC_SCREEN_MD_M':t[x.HC_SCREEN].sum(),
             'HC_RW005_MD_M':t[x.HC_RW005].sum(),'HC_RW015_MD_M':t[x.HC_RW015].sum(),
             'VP_VALID_PCT_MD':100*t[x.VP_KMS.notna()].sum()/max(t.sum(),1e-9),'VS_VALID_PCT_MD':100*t[x.VS_KMS.notna()].sum()/max(t.sum(),1e-9)}
        for k in ['VP_KMS','VS_KMS','AI_MRAYL','VPVS','K_GPA','MU_GPA','PHIE','VSH','SW_ARCHIE']:
            row['MEDIAN_'+k]=x[k].median() if x[k].notna().any() else np.nan
        row['HC_SCREEN_OVER_LOGGED_PCT']=100*row['HC_SCREEN_MD_M']/max(row['LOGGED_MD_M'],1e-9)
        result.append(row)
    return pd.DataFrame(result)
def validate(data,models):
    dst=pd.read_csv(Path(data)/'Azraq_K-1_historical_DST_calibration.csv')
    mdt=pd.read_csv(Path(data)/'Azraq_K-5_MDT_fluid_calibration.csv')
    anchors=[]
    for r in dst.itertuples():
        obs='Indeterminate' if 'No influx' in str(r.RATE) else r.BROAD_OBSERVED
        anchors.append((r.WELL,r.TEST,r.TOP_M,r.BASE_M,obs,r.OBSERVED_FLUID,r.API,'Historical DST; previously used in integrated model'))
    for r in mdt.itertuples(): anchors.append((r.WELL,r.TEST,r.DEPTH_M,r.DEPTH_M,'Water-dominant',r.OBSERVED_FLUID,r.API,'Historical MDT sample; point-scale'))
    rows=[]
    for w,test,top,base,obs,detail,api,note in anchors:
        d=models[w]
        if top==base: x=d.loc[(d.MD-top).abs()<=.30].sort_values('MD'); x=x.loc[[(x.MD-top).abs().idxmin()]] if len(x) else x
        else: x=d.loc[d.MD.ge(top)&d.MD.lt(base)]
        ok=x[x.SW_VALID]; p=ok.HC_SCREEN.mean() if len(ok) else np.nan
        g=x.loc[~x.GAS_SCREEN.isin(['No matched show','Low signal / incomplete','Indeterminate']),'GAS_SCREEN']
        pred=g.mode().iloc[0] if len(g) and len(g.mode())==1 else 'Indeterminate'
        # Mud gas cannot predict water. Log-screen conflict is explicit; no-influx never a negative fluid label.
        if obs=='Indeterminate' or not np.isfinite(p): assessment='Not assessable'
        elif obs=='Water-dominant': assessment='Log-screen conflict' if p>0 else 'No HC screen at sample'
        else: assessment='Log HC screen present' if p>0 else 'No HC screen in tested logged interval'
        rows.append(dict(WELL=w,TEST=test,TOP_M=top,BASE_M=base,OBSERVED=obs,OBSERVED_DETAIL=detail,API=api,PROVENANCE=note,LOG_SAMPLES=len(x),VALID_PETRO_SAMPLES=len(ok),HC_SCREEN_FRACTION_VALID=p,MUD_GAS_SCREEN=pred,SCREEN_ASSESSMENT=assessment,MEDIAN_VP_KMS=x.VP_KMS.median() if x.VP_KMS.notna().any() else np.nan,MEDIAN_VS_KMS=x.VS_KMS.median() if x.VS_KMS.notna().any() else np.nan))
    return pd.DataFrame(rows)
def gassmann(phi,kdry,mu,kmin,rhomin,sh,kh,rhoh,kbr=2.5,rhobr=1.05):
    if not (0<phi<1 and 0<kdry<kmin and mu>0 and 0<=sh<=1 and min(kh,kbr,rhoh,rhobr,rhomin)>0): raise ValueError('Invalid scenario parameters')
    kf=1/((1-sh)/kbr+sh/kh)
    ksat=kdry+(1-kdry/kmin)**2/(phi/kf+(1-phi)/kmin-kdry/kmin**2)
    rho=(1-phi)*rhomin+phi*((1-sh)*rhobr+sh*rhoh)
    vp=np.sqrt((ksat+4*mu/3)/rho); vs=np.sqrt(mu/rho)
    return dict(Ksat_GPa=ksat,RHOB_gcc=rho,Vp_kms=vp,Vs_kms=vs,AI_MRayl=rho*vp,VpVs=vp/vs)
def run(data=ROOT/'data',**params):
    tops=pd.read_csv(Path(data)/'Azraq_Final_Formation_Tops.csv')
    models={}; gas={}
    floor=params.pop('tg_floor',1000)
    for w in WELLS:
        gas[w]=shows(data,w,floor)
        models[w]=integrate(calculate(load_well(data,w),tops,w,**params),gas[w])
    all_logs=pd.concat(models.values(),ignore_index=True)
    return models,gas,summarize(all_logs),validate(data,models)
def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--data',type=Path,default=ROOT/'data'); ap.add_argument('--out',type=Path,default=ROOT/'results'); ap.add_argument('--rw',type=float,default=.08); args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True); models,gas,s,v=run(args.data,rw=args.rw)
    s.to_csv(args.out/'formation_summary.csv',index=False); v.to_csv(args.out/'test_reconciliation.csv',index=False)
    pd.concat(gas.values()).to_csv(args.out/'mud_gas_screen.csv',index=False)
    for w,d in models.items(): d.to_csv(args.out/(w.replace(' ','_')+'_interpreted.csv.gz'),index=False,compression='gzip')
    checks=pd.DataFrame([{'WELL':w,'SAMPLES':len(d),'DEEP_SAMPLES':d.FORMATION.str.startswith('Abu Gabra').sum(),'VP_VALID_DEEP':(d.VP_KMS.notna()&d.FORMATION.str.startswith('Abu Gabra')).sum(),'VS_VALID_DEEP':(d.VS_KMS.notna()&d.FORMATION.str.startswith('Abu Gabra')).sum(),'GR_LOW':d.GR_LOW.iloc[0],'GR_HIGH':d.GR_HIGH.iloc[0]} for w,d in models.items()])
    checks.to_csv(args.out/'coverage_qc.csv',index=False)
    assert (s.HC_SCREEN_MD_M<=s.LOGGED_MD_M+1e-6).all()
    assert (s.LOGGED_MD_M<=s.GROSS_FORMATION_MD_M+1e-6).all()
    assert all(not d.MD.duplicated().any() for d in models.values())
    assert all(d.loc[d.VS_KMS.notna(),'K_GPA'].dropna().gt(0).all() for d in models.values())
    print(checks.to_string(index=False)); print(v[['WELL','TEST','OBSERVED','HC_SCREEN_FRACTION_VALID','MUD_GAS_SCREEN','SCREEN_ASSESSMENT']].to_string(index=False))
if __name__=='__main__': main()
