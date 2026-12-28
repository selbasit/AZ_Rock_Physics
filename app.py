"""Interactive Azraq K rock physics dashboard (streamlit run app.py)."""
import streamlit as st
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import io
from model import ROOT, WELLS, run, gassmann
st.set_page_config(page_title='Azraq K | Rock Physics',layout='wide')
st.title('Azraq K | Unified Rock Physics')
st.caption('Measured elastic properties · petrophysical screening · mud-gas integration · historical test reconciliation')
with st.sidebar:
    st.header('Screening controls')
    rw=st.number_input('Rw at formation temperature (Ω·m)',.001,2.,.08,.01,format='%.3f')
    vsh=st.slider('Maximum Vsh',.0,1.,.4,.05)
    phi=st.slider('Minimum effective porosity',.03,.35,.08,.01)
    sw=st.slider('Maximum Archie Sw',.1,1.,.6,.05)
    rt=st.number_input('Minimum Rt (Ω·m)',.01,1000.,10.,1.)
    tg=st.number_input('Minimum total gas (ppm)',0,100000,1000,100)
    a=st.number_input('Archie a',.1,5.,1.,.1); m=st.number_input('Archie m',1.,4.,2.,.1); n=st.number_input('Archie n',1.,4.,2.,.1)
    manual=st.checkbox('Use common manual GR endpoints')
    lo=st.number_input('Clean GR (API)',0.,250.,30.) if manual else None
    hi=st.number_input('Shale GR (API)',1.,350.,140.) if manual else None
    st.caption('Rw and cutoffs are provisional. GR default: deep QC-screened 10th/90th percentiles for each well.')
if manual and lo>=hi: st.error('Shale GR must exceed clean GR.'); st.stop()
@st.cache_data(show_spinner='Calculating four wells...')
def cached(rw,vsh,phi,sw,rt,tg,a,m,n,lo,hi):
    return run(rw=rw,vsh_max=vsh,phi_min=phi,sw_max=sw,rt_min=rt,tg_floor=tg,a=a,m=m,n=n,gr_low=lo,gr_high=hi)
models,gas,summary,validation=cached(rw,vsh,phi,sw,rt,tg,a,m,n,lo,hi)
field,welltab,cross,fluid,tests,scenario=st.tabs(['Field overview','Well logs','Rock physics crossplots','Mud-gas','Test reconciliation','Gassmann scenarios'])
def dl(df,name): st.download_button('Export '+name,df.to_csv(index=False).encode(),name+'.csv','text/csv',key=name)
with field:
    deep=summary[summary.FORMATION.str.startswith('Abu Gabra')]
    st.subheader('Deep reservoir packages')
    st.dataframe(deep.round(3),use_container_width=True,hide_index=True)
    dl(summary,'formation_summary')
    st.caption('MD thickness, not TVT or reserves. HC screen is a candidate only, not proven pay. Fixed sensitivity cases: Rw 0.05 and 0.15 Ω·m.')
    g=deep.groupby('WELL')[['HC_RW005_MD_M','HC_SCREEN_MD_M','HC_RW015_MD_M']].sum()
    st.bar_chart(g)
with welltab:
    w=st.selectbox('Well',WELLS,key='w'); d=models[w]
    forms=['All logged intervals']+d.FORMATION.unique().tolist()
    f=st.selectbox('Formation',forms,key='f')
    x=d if f==forms[0] else d[d.FORMATION.eq(f)]
    if x.empty: st.warning('No samples'); st.stop()
    z0,z1=float(x.MD.min()),float(x.MD.max())
    z=st.slider('MD range (mKB)',z0,z1,(z0,z1),key=f'depth-{w}-{f}') if z1>z0 else (z0,z1)
    x=x[x.MD.between(*z)]
    tracks=[('GR','GR API'),('RT','Rt Ω·m'),('PHIE','Effective porosity'),('SW_ARCHIE','Archie Sw'),('VP_KMS','Vp km/s'),('VS_KMS','Vs km/s'),('AI_MRAYL','AI MRayl'),('TG','TG ppm')]
    fig,axs=plt.subplots(1,len(tracks),figsize=(16,7),sharey=True)
    for ax,(k,title) in zip(axs,tracks):
        ax.plot(x[k],x.MD,lw=.65,color='#154c79'); ax.set_title(title,fontsize=9); ax.grid(alpha=.2)
        if k in ['RT','TG'] and x[k].gt(0).any(): ax.set_xscale('log')
        if x[k].isna().all(): ax.text(.5,.5,'Unavailable',transform=ax.transAxes,ha='center',rotation=90)
        for arow in validation[validation.WELL.eq(w)].itertuples():
            if z0<=arow.TOP_M<=z1: ax.axhline(arow.TOP_M,color='darkorange',lw=.6,alpha=.7)
    axs[0].invert_yaxis(); axs[0].set_ylabel('MD (mKB)'); fig.tight_layout(); st.pyplot(fig); plt.close(fig)
    dl(x,'well_interpreted')
with cross:
    ax1=st.selectbox('Horizontal attribute',['AI_MRAYL','PHIE','VP_KMS','MU_RHO','VSH'])
    ax2=st.selectbox('Vertical attribute',['VPVS','VP_KMS','LAMBDA_RHO','AI_MRAYL','PHIE'])
    use=st.multiselect('Wells',WELLS,default=WELLS)
    fig,ax=plt.subplots(figsize=(9,5))
    colors=dict(zip(WELLS,['#1b6ca8','#d97706','#288650','#a04080']))
    for w in use:
        d=models[w]; x=d.loc[d.FORMATION.str.startswith('Abu Gabra'),[ax1,ax2]].dropna()
        if ax1==ax2: x=d.loc[d.FORMATION.str.startswith('Abu Gabra'),[ax1]].dropna(); ax.scatter(x[ax1],x[ax1],s=4,alpha=.3,label=w,color=colors[w])
        elif len(x): ax.scatter(x[ax1],x[ax2],s=4,alpha=.25,label=w,color=colors[w])
        else: st.info(f'{w}: no valid paired measurements')
    ax.set(xlabel=ax1,ylabel=ax2); ax.grid(alpha=.2)
    if ax.has_data(): ax.legend()
    st.pyplot(fig);plt.close(fig)
    st.caption('Shear-derived attributes use measured DTSM only; missing shear in K-1/K-3 is not synthesized.')
with fluid:
    w=st.selectbox('Well',WELLS,key='gaswell'); g=gas[w]
    st.dataframe(g[['FROM_M','TO_M','TG','WETNESS','BALANCE','CHARACTER','GAS_SCREEN','DIRECT_FLUOR','CUT_FLUOR']],hide_index=True,use_container_width=True)
    st.bar_chart(g[g.SIGNIFICANT].GAS_SCREEN.value_counts())
    dl(g,'mud_gas_'+w.replace(' ','_'))
    st.caption('Haworth-style trends, not fluid identification; TG does not equal chromatographic component sum. Missing components are not zero-filled.')
with tests:
    st.warning('Historical data reconciliation, not blind independent validation. Test evidence was previously available in the integrated study. No-influx remains indeterminate.')
    st.dataframe(validation.round(3),use_container_width=True,hide_index=True)
    dl(validation,'test_reconciliation')
    st.subheader('Core calibration references')
    st.dataframe(pd.read_csv(ROOT/'data'/'Azraq_K-5_core_calibration.csv'),hide_index=True)
with scenario:
    st.subheader('Editable Gassmann fluid-substitution sensitivity')
    st.info('Illustrative quartz-rich fixed dry frame, not a calibrated Azraq prediction. Pressure/temperature dependent fluid properties and frame moduli must be calibrated before seismic use.')
    c=st.columns(3)
    p=c[0].slider('Porosity fraction',.05,.35,.2,.01); sh=c[1].slider('Hydrocarbon saturation',0.,1.,.8,.05)
    kmin=c[2].number_input('Mineral K (GPa)',10.,90.,37.)
    kd=c[0].number_input('Dry bulk K (GPa)',.1,80.,8.); mu=c[1].number_input('Dry shear μ (GPa)',.1,60.,8.)
    rm=c[2].number_input('Mineral density (g/cc)',1.,4.,2.65)
    brk=c[0].number_input('Brine K (GPa)',.1,8.,2.5); brr=c[1].number_input('Brine density (g/cc)',.5,2.,1.05)
    ok=c[0].number_input('Oil K (GPa)',.01,8.,1.); orho=c[1].number_input('Oil density (g/cc)',.1,2.,.8)
    gk=c[0].number_input('Gas K (GPa)',.001,5.,.08,format='%.3f'); grho=c[1].number_input('Gas density (g/cc)',.01,1.5,.2)
    try:
        scen=pd.DataFrame([dict(Fluid=f,**gassmann(p,kd,mu,kmin,rm,s,k,r,brk,brr)) for f,s,k,r in [('Brine',0,brk,brr),('Oil',sh,ok,orho),('Gas',sh,gk,grho)]])
        st.dataframe(scen.round(3),hide_index=True); st.bar_chart(scen.set_index('Fluid')[['Vp_kms','Vs_kms']]); dl(scen,'gassmann_scenarios')
    except ValueError as e: st.error(str(e))
