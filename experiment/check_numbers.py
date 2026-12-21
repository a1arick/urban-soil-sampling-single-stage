"""Выводит все числа статьи из сохранённых результатов (без пересчёта).
Prints every number reported in the article from the committed result files (no recomputation).
Запуск / run:  cd experiment && python3 check_numbers.py"""
import pandas as pd, numpy as np
R = ''
E = pd.read_csv(R + 'eco_summary.csv'); E50 = E[(E.n0 == 6) & (E.budget == 50)]
N0 = pd.read_csv(R + 'eco_n0_summary.csv'); S = pd.read_csv(R + 'summary_plain.csv')
REF = 'ours_lam0.5'; ORDER = [REF, 'categorical', 'kmeans', 'clhs', 'kv', 'mi', 'random']
pct = lambda v: f'{100 * v:.0f}%'

from eco_eval import indices
smp = pd.read_csv(R + 'samples.csv'); rows = []
for c in ['dublin', 'cork', 'limerick', 'galway', 'waterford']:
    I = indices(smp[smp.city == c].reset_index(drop=True))
    rows.append(dict(city=c, n=len(I['Zc']), Zc16=int((I['Zc'] >= 16).sum()), RI300=int((I['RI'] >= 300).sum()), ODK=int(I['any_odk'].sum())))
T1 = pd.DataFrame(rows).set_index('city'); T1.loc['total'] = T1.sum()
print('== Объекты и методы / Materials and methods: число проб и проб, соответствующих критериям'); print(T1.to_string(), '\n')

print('== Таблица / Table: доля выявленных проб при N = 50, n0 = 6; RMSE log-концентраций')
t = E50.pivot_table(index='method', columns='ind', values='cap')[['Zc16', 'RI300', 'RI150', 'anyODK']]
t['RMSE'] = S[S.budget == 50].groupby('method').rmse.mean()
print(t.loc[ORDER].round(3).to_string())

print('\n== Прирост по городам относительно категориальной схемы, четыре критерия, N = 50 (п.п.)')
raw = pd.read_csv(R + 'eco_raw.csv'); raw = raw[(raw.n0 == 6) & (raw.budget == 50)]
g = raw.groupby(['city', 'ind', 'method']).cap.mean().unstack()
d = (100 * (g[REF] - g['categorical'])).groupby('city').agg(['min', 'max']).round(0)
print(d.to_string())

print('\n== BH (FDR 0,05), 60 сравнений на каждый базовый метод: лучше / н.з. / хуже')
P = pd.read_csv(R + 'stats_bh_paired.csv')
for m, Q in P.groupby('other'):
    w = ((Q.q_bh < .05) & (Q.diff_mean > 0)).sum(); l = ((Q.q_bh < .05) & (Q.diff_mean < 0)).sum()
    print(f'  {m:12s} {w} / {len(Q) - w - l} / {l} из {len(Q)}')
print('Медианы парных разностей при N = 50, 95% бутстреп-ДИ (2000 повторов)')
M = pd.read_csv(R + 'stats_bh_median50.csv')
print(M[M.other.isin(['categorical', 'random']) & M.ind.isin(['Zc16', 'anyODK'])].to_string(index=False))

print('\n== Параметр λ, Zc>=16 при N = 50 (доля) и RMSE')
L = pd.DataFrame({'Zc16': E50[E50.ind == 'Zc16'].set_index('method').cap,
                  'RMSE': S[S.budget == 50].groupby('method').rmse.mean()})
print(L.loc[[f'ours_lam{x}' for x in ['0.0', '0.25', '0.5', '0.75', '1.0']]].round(3).to_string())

z = E50[E50.ind == 'Zc16'].set_index('method').found_new
print('\n== Новых проб с Zc>=16 при N = 50 и наблюдений на одну такую пробу')
for m in [REF, 'categorical', 'random']: print(f'  {m:12s} {z[m]:.1f} -> {50 / z[m]:.0f}')

print('\n== Абляция признаков, доля выявленных проб выше 95-го процентиля, N = 50')
A = S[S.budget == 50].groupby('method').cap.mean()
print(A.loc[[REF, 'ours_plain', 'ours_nosrc', 'ours_nowind']].round(2).to_string())

print('\n== Устойчивость к порогу (28 сравнений, N = 50) и n0 = 0 (20 сравнений), с поправкой BH')
from scipy.stats import false_discovery_control as fdc
def cnt(D):
    D = D.copy(); D['q'] = fdc(D.p.values, method='bh')
    w = ((D.q < .05) & (D['diff'] > 0)).sum(); l = ((D.q < .05) & (D['diff'] < 0)).sum()
    return f'лучше {w} / н.з. {len(D) - w - l} / хуже {l} из {len(D)}'
T = pd.read_csv(R + 'thr_robust_paired.csv'); print('  пороги:', cnt(T[(T.other == 'categorical') & (T.budget == 50)]))
NP = pd.read_csv(R + 'eco_n0_paired.csv')
print('  n0 = 0:', cnt(NP[(NP.n0 == 0) & (NP.other == 'categorical') & (NP.budget == 50)]))

print('\n== Без предварительных измерений: доля n0 = 0 от n0 = 6, метод, N = 50')
n = N0[(N0.budget == 50) & (N0.method == REF)].pivot_table(index='n0', columns='ind', values='cap')
for k in ['Zc16', 'RI300']: print(f'  {k}: {pct(n.loc[0, k] / n.loc[6, k])}')
f = N0[(N0.budget == 50) & (N0.method == REF) & (N0.ind == 'Zc16')].set_index('n0').found_new
print('  новых проб Zc>=16 при n0 = 0, 6, 20:', ', '.join(f'{f[k]:.1f}' for k in [0, 6, 20]))

print('\n== Прогноз числа превышений (рис. 2): отношение факт / прогноз')
B = pd.read_csv(R + 'budget_calib.csv')
g = B.groupby(['city', 'rep', 'method', 'N'])[['expected', 'actual']].sum().reset_index()
t = g.groupby(['method', 'N'])[['expected', 'actual']].mean(); t['ratio'] = t.actual / t.expected
print(t.ratio.unstack().round(2).to_string())
c = g.groupby(['city', 'method'])[['expected', 'actual']].sum(); c = c.actual / c.expected
print(f'  по городам (все схемы и объёмы): {c.min():.2f}-{c.max():.2f}')
a = g.groupby(['method', 'N']).actual.mean().unstack()
print('  метод / случайный отбор при N = 10, 50, 100:', ', '.join(f'{a.loc[REF, k] / a.loc["random", k]:.1f}' for k in [10, 50, 100]))
