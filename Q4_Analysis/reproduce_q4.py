import sys, json
from pathlib import Path
import numpy as np
import pandas as pd
import scipy, scipy.stats as st
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import variance_inflation_factor
from statsmodels.nonparametric.smoothers_lowess import lowess
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8')
base = Path(__file__).resolve().parent
out=Path(sys.argv[2]) if len(sys.argv)>2 else base;out.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(sys.argv[1] if len(sys.argv)>1 else base.parent/'02_data'/'ncbirths.csv'); cc=d.dropna(subset=['weight','mature','habit','weeks']).copy()
assert ((d.mage>=35)==(d.mature=='mature mom')).all()
cc['A']=(cc.mage>=35).astype(int);cc['S']=(cc.habit=='smoker').astype(int);cc['x']=cc.weeks-39;cc['x2']=cc.x**2
models=[sm.OLS(cc.weight,sm.add_constant(cc[['A','S','x']])).fit(),sm.OLS(cc.weight,sm.add_constant(cc[['A','S','x','x2']])).fit()]
def welch(frame):
    a=frame.loc[frame.mage>=35,'weight'];b=frame.loc[frame.mage<35,'weight'];t=st.ttest_ind(a,b,equal_var=False)
    ci=t.confidence_interval();return {'n':len(frame),'difference':a.mean()-b.mean(),'ci':[ci.low,ci.high],'p':t.pvalue}
results={'welch_all':welch(d),'welch_complete':welch(cc),'models':[]}
for label,m in zip(['M_L','M_Q'],models):
    infl=m.get_influence(); cooks=infl.cooks_distance[0];k=int(cooks.argmax());rob=m.get_robustcov_results(cov_type='HC3',use_t=True)
    result={'model':label,'n':int(m.nobs),'df':int(m.df_resid),'rss':m.ssr,'r2':m.rsquared,'adj_r2':m.rsquared_adj,'rse':np.sqrt(m.mse_resid),'max_cook':cooks[k],'max_cook_row':int(cc.index[k])+1,'max_leverage':max(infl.hat_matrix_diag),'hc3_age_ci':rob.conf_int()[1].tolist(),'vif':[variance_inflation_factor(m.model.exog,j) for j in range(1,m.model.exog.shape[1])],'coefficients':{name:{'estimate':m.params[name],'ci':m.conf_int().loc[name].tolist(),'p':m.pvalues[name]} for name in m.params.index}}
    results['models'].append(result)
    pd.DataFrame({'row':cc.index+1,'fitted':m.fittedvalues,'residual':m.resid,'standardized_residual':infl.resid_studentized_internal,'leverage':infl.hat_matrix_diag,'cooks_distance':cooks}).to_csv(out/f'{label}_diagnostics.csv',index=False)
f,p,df=models[1].compare_f_test(models[0]);results['comparison']={'F':f,'p':p,'df_num':int(df),'df_den':int(models[1].df_resid)}
row=results['models'][1]['max_cook_row']; sub=cc.loc[cc.index!=row-1]; deletion=sm.OLS(sub.weight,sm.add_constant(sub[['A','S','x','x2']])).fit()
results['case_deletion']={'row':row,'n':len(sub),'age_estimate':deletion.params.A,'ci':deletion.conf_int().loc['A'].tolist(),'p':deletion.pvalues.A}
results['versions']={'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'statsmodels':sm.__version__,'matplotlib':matplotlib.__version__}
(out/'Q4_results.json').write_text(json.dumps(results,indent=2),encoding='utf-8')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#243746','text.color':'#243746','axes.titlesize':11,'figure.facecolor':'white'})
color='#147d92'; orange='#b54c35'
fig,ax=plt.subplots(figsize=(8.4,3.5),layout='constrained')
rows=[results['welch_all'],results['welch_complete']]+[{'difference':z['coefficients']['A']['estimate'],'ci':z['coefficients']['A']['ci']} for z in results['models']]
labels=['Unadjusted, all births (n = 1,000)','Unadjusted, same sample (n = 998)','Adjusted, linear weeks (n = 998)','Adjusted, quadratic weeks (n = 998)']
for j,r in enumerate(rows):
    y=3-j;lo,hi=r['ci'];v=r['difference'];ax.errorbar(v,y,xerr=[[v-lo],[hi-v]],fmt='o',color=color,capsize=4,linewidth=1.6);ax.text(.43,y,f'{v:+.3f}',va='center')
ax.set_yticks(range(4),labels[::-1]);ax.axvline(0,color='#87959d',linewidth=1);ax.set_xlim(-.34,.53);ax.set_ylim(-.55,3.55);ax.set_xlabel('Mean birth-weight difference (lb), with 95% confidence interval');ax.set_title('Mothers aged 35 or older compared with mothers under 35',loc='left',pad=14);ax.grid(axis='x',alpha=.16)
fig.savefig(out/'Q4_age_differences.png',dpi=220);plt.close(fig)
for kind in ['shape','variance_influence']:
    fig,axes=plt.subplots(2,2,figsize=(8.4,6.0),layout='constrained')
    for col,(label,m) in enumerate(zip(['Linear weeks model','Quadratic weeks model'],models)):
        inf=m.get_influence();sr=inf.resid_studentized_internal;fitted=np.asarray(m.fittedvalues)
        if kind=='shape':
            ax=axes[0,col];ax.scatter(fitted,m.resid,s=9,alpha=.22,color=color);smooth=lowess(m.resid,fitted,frac=.6);ax.plot(smooth[:,0],smooth[:,1],color=orange,lw=1.7);ax.axhline(0,color='gray',lw=.7,ls='--');ax.set(xlabel='Fitted birth weight (lb)',ylabel='Residual (lb)',title=label+'\nResiduals versus fitted')
            ax=axes[1,col];q=st.norm.ppf((np.arange(len(sr))+.5)/len(sr));ordered=np.sort(sr);ax.scatter(q,ordered,s=10,alpha=.35,color=color);quart=np.quantile(ordered,[.25,.75]);nq=st.norm.ppf([.25,.75]);slope=(quart[1]-quart[0])/(nq[1]-nq[0]);inter=quart[0]-slope*nq[0];ax.plot(q,inter+slope*q,color=orange,lw=1.2);ax.set(xlabel='Theoretical normal quantile',ylabel='Standardized residual',title='Normal Q–Q plot')
        else:
            ax=axes[0,col];scale=np.sqrt(np.abs(sr));ax.scatter(fitted,scale,s=9,alpha=.22,color=color);smooth=lowess(scale,fitted,frac=.6);ax.plot(smooth[:,0],smooth[:,1],color=orange,lw=1.7);ax.set(xlabel='Fitted birth weight (lb)',ylabel='√|standardized residual|',title=label+'\nScale–location')
            ax=axes[1,col];c=inf.cooks_distance[0];k=int(np.argmax(c));ax.vlines(cc.index+1,0,c,color=color,lw=.7);ax.annotate(f'Row {cc.index[k]+1}\nD = {c[k]:.3f}',xy=(cc.index[k]+1,c[k]),xytext=(.59,.85),textcoords='axes fraction',arrowprops={'arrowstyle':'->','color':orange},color=orange);ax.set(xlabel='Original data row',ylabel="Cook’s distance",title='Influence (scales differ by model)');ax.set_ylim(0,max(c)*1.32)
    fig.savefig(out/f'Q4_{kind}.png',dpi=220);plt.close(fig)
assert abs(results['models'][0]['coefficients']['A']['estimate']-.1618454375309)<1e-10
assert abs(results['comparison']['F']-49.7824578476)<1e-8
print(json.dumps(results,indent=2))
