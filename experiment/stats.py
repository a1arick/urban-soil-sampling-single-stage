import pandas as pd,numpy as np,glob,json
from scipy.stats import wilcoxon
df=pd.concat([pd.read_csv(f) for f in glob.glob('res/*_0.csv')])
NAMES={'ours_lam0.5':'Наш метод (λ=0,5)','ours_lam0.0':'Наш, λ=0 (только карта)','ours_lam0.25':'Наш, λ=0,25','ours_lam0.75':'Наш, λ=0,75','ours_lam1.0':'Наш, λ=1 (только поиск)',
 'categorical':'Категориальный бейзлайн','kv':'Жадный по дисперсии кригинга','mi':'Взаимная информация (Krause)','kmeans':'Пространственное покрытие (k-means)','clhs':'cLHS','random':'Случайный',
 'ours_unw':'Наш без весов порога','ours_nowind':'Без ветра','ours_nosrc':'Без источников OSM','ours_nobg':'Без фона (застройка, центр, рельеф)','ours_plain':'Без всех ковариат'}
def agg(est):
    d=df[df.est==est]
    g=d.groupby(['city','budget','method','rep']).agg(rmse=('rmse','mean'),auc=('auc','mean'),tp=('tp','sum'),fp=('fp','sum'),fn=('fn','sum'),cap=('cap','mean')).reset_index()
    g['f1']=2*g.tp/(2*g.tp+g.fp+g.fn).clip(lower=1); return g
g=agg('plain'); gf=agg('full')
ref='ours_lam0.5'; rows=[]
for (c,b),G in g.groupby(['city','budget']):
    R=G[G.method==ref].set_index('rep')
    for m in G.method.unique():
        if m==ref: continue
        O=G[G.method==m].set_index('rep').loc[R.index]
        r=dict(city=c,budget=b,method=m,n=len(R))
        for k in ['cap','rmse','auc']:
            dlt=(R[k]-O[k]).values; r[k+'_ours']=R[k].mean(); r[k+'_other']=O[k].mean(); r[k+'_diff']=dlt.mean()
            r[k+'_p']=wilcoxon(dlt).pvalue if np.any(dlt!=0) else 1.0
            r[k+'_win']=np.mean(dlt>0) if k!='rmse' else np.mean(dlt<0)
        rows.append(r)
T=pd.DataFrame(rows); T.to_csv('stats_paired.csv',index=False)
g.to_csv('agg_plain.csv',index=False); gf.to_csv('agg_full.csv',index=False)
# summary table: mean over reps per city×budget×method
S=g.groupby(['city','budget','method'])[['cap','rmse','auc','f1']].mean().reset_index(); S.to_csv('summary_plain.csv',index=False)
print(g.groupby('city').rep.nunique())
for b in [25,50,100]:
    print('\n### budget',b)
    t=S[S.budget==b].pivot(index='method',columns='city',values='cap'); t['mean']=t.mean(1); print('capture'); print(t.sort_values('mean',ascending=False).round(3).to_string())
    t=S[S.budget==b].pivot(index='method',columns='city',values='rmse'); t['mean']=t.mean(1); print('rmse'); print(t.sort_values('mean').round(3).to_string())
