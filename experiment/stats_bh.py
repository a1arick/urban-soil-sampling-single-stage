"""Поправка Benjamini–Hochberg (FDR = 0,05) к 60 парным сравнениям на каждый базовый метод
и медианы парных различий доли выявления при N = 50 с 95%-ными бутстреп-интервалами
(2000 повторов, ресэмплинг разбиений внутри каждого города). Вход: eco_raw.csv."""
import pandas as pd, numpy as np
from scipy.stats import wilcoxon, false_discovery_control as fdc
d = pd.read_csv('eco_raw.csv'); ref = 'ours_lam0.5'; rng = np.random.default_rng(0); out = []; med = []
for m in [x for x in d.method.unique() if not x.startswith('ours')]:
    rows = []
    for (k, b, c), G in d.groupby(['ind', 'budget', 'city']):
        A = G[G.method == ref].set_index('rep').cap; B = G[G.method == m].set_index('rep').cap; i = A.index.intersection(B.index)
        dd = (A[i] - B[i]).values; p = wilcoxon(dd).pvalue if np.any(dd != 0) else 1.0
        rows.append(dict(other=m, ind=k, budget=b, city=c, n_rep=len(i), diff_mean=dd.mean(), diff_median=np.median(dd), p=p, dd=dd))
    P = pd.DataFrame(rows); P['q_bh'] = fdc(P.p.values, method='bh'); out.append(P.drop(columns='dd'))
    for k in P.ind.unique():
        Q = P[(P.budget == 50) & (P.ind == k)]; a = np.concatenate(Q.dd.values)
        bs = [np.median(np.concatenate([rng.choice(x, len(x)) for x in Q.dd.values])) for _ in range(2000)]
        med.append(dict(other=m, ind=k, median=np.median(a), lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5)))
    f = lambda col: f"{((P[col]<.05)&(P.diff_mean>0)).sum()}/{(P[col]>=.05).sum()}/{((P[col]<.05)&(P.diff_mean<0)).sum()}"
    print(f"{m:12s} без поправки {f('p')}  BH {f('q_bh')}  (лучше/н.з./хуже из {len(P)})")
pd.concat(out).to_csv('stats_bh_paired.csv', index=False)
M = pd.DataFrame(med).round(3); M.to_csv('stats_bh_median50.csv', index=False); print(M.to_string(index=False))

# Поправка BH для серий «устойчивость к порогу» (28 сравнений при N = 50) и «n0 = 0» (20 сравнений при N = 50)
def cnt(P, col): return f"{((P[col]<.05)&(P['diff']>0)).sum()}/{(P[col]>=.05).sum()}/{((P[col]<.05)&(P['diff']<0)).sum()} из {len(P)}"
T = pd.read_csv('thr_robust_paired.csv'); T = T[(T.other == 'categorical') & (T.budget == 50)].copy(); T['q_bh'] = fdc(T.p.values, method='bh')
N0 = pd.read_csv('eco_n0_paired.csv'); N0 = N0[(N0.n0 == 0) & (N0.other == 'categorical') & (N0.budget == 50)].copy(); N0['q_bh'] = fdc(N0.p.values, method='bh')
print('Пороги, N=50:', cnt(T, 'p'), '-> BH', cnt(T, 'q_bh')); print('n0=0, N=50:', cnt(N0, 'p'), '-> BH', cnt(N0, 'q_bh'))
