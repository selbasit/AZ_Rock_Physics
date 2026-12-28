from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from model import ROOT,WELLS,gassmann
OUT=ROOT/'results'
s=pd.read_csv(OUT/'formation_summary.csv'); deep=s[s.FORMATION.str.startswith('Abu Gabra')]
colors=['#1b6ca8','#d97706','#288650','#a04080']
fig,axs=plt.subplots(1,2,figsize=(12,5))
deep.groupby('WELL')[['HC_RW005_MD_M','HC_SCREEN_MD_M','HC_RW015_MD_M']].sum().plot.bar(ax=axs[0],color=['#b0cee6','#235b82','#8192a0'])
axs[0].set(title='Deep HC-screen thickness: Rw sensitivity',ylabel='MD candidate thickness (m)',xlabel='');axs[0].legend(['0.05','0.08','0.15 Ω·m'],title='Rw');axs[0].tick_params(axis='x',rotation=0)
for w,c in zip(WELLS,colors):
 x=pd.read_csv(OUT/(w.replace(' ','_')+'_interpreted.csv.gz'),usecols=['FORMATION','AI_MRAYL','VPVS'])
 x=x[x.FORMATION.str.startswith('Abu Gabra')].dropna()
 if len(x): axs[1].scatter(x.AI_MRAYL,x.VPVS,s=3,alpha=.2,label=w,color=c)
axs[1].set(title='Deep measured Vp/Vs versus AI',xlabel='AI (MRayl)',ylabel='Vp/Vs');axs[1].legend()
for ax in axs: ax.grid(alpha=.2)
fig.suptitle('Azraq K | First-pass rock physics screening',fontweight='bold');fig.tight_layout();fig.savefig(OUT/'field_rock_physics.png',dpi=180);plt.close(fig)
v=pd.read_csv(OUT/'test_reconciliation.csv')
v=v[(v.TOP_M>1000)].copy(); v['LABEL']=v.WELL.str.replace('Azraq ','')+' '+v.TEST+' ('+v.TOP_M.astype(str)+' m)'
fig,ax=plt.subplots(figsize=(10,6)); x=v.HC_SCREEN_FRACTION_VALID*100
ax.barh(v.LABEL,x.fillna(0),color=['#ca6d35' if v=='Water-dominant' else '#28628b' if v!='Indeterminate' else '#aaa' for v in v.OBSERVED])
for i,r in enumerate(v.itertuples()):
 ax.text((r.HC_SCREEN_FRACTION_VALID*100 if pd.notna(r.HC_SCREEN_FRACTION_VALID) else 0)+1,i,r.OBSERVED,va='center',fontsize=8)
ax.set(xlim=(0,145),xlabel='HC-screen fraction among valid samples (%)',title='Historical test reconciliation — not independent validation');ax.invert_yaxis();ax.grid(axis='x',alpha=.2);fig.tight_layout();fig.savefig(OUT/'test_reconciliation.png',dpi=180);plt.close(fig)
pd.DataFrame([dict(fluid=f,**gassmann(.2,8,8,37,2.65,s,k,r)) for f,s,k,r in [('brine',0,2.5,1.05),('oil',.8,1,.8),('gas',.8,.08,.2)]]).to_csv(OUT/'illustrative_gassmann.csv',index=False)
