"""Экологические показатели для сохранённых планов отбора.

Для каждой пробы города считаются два интегральных показателя загрязнения:

1. Суммарный показатель загрязнения Саета:
       Kc_i = C_i / C_фон,i ,   Zc = sum_{i: Kc_i >= 1} Kc_i - (m - 1),
   где m — число элементов с Kc >= 1. Фон — медиана элемента по городу (региональный
   фон для ирландских городов в работе не использовался). Опасная точка: Zc >= 16
   (граница категории «умеренно опасная» по шкале Саета).

2. Индекс потенциального экологического риска Хакансона:
       E_i = T_i * C_i / C_фон,i ,   RI = sum_i E_i ,
   T = Hg 40, Cd 30, As 10, Pb 5, Cu 5, Ni 5, Zn 1. Опасная точка: RI >= 300
   («значительный риск»), дополнительно RI >= 150 («умеренный риск»).

Кроме того, превышение ОДК хотя бы по одному элементу без As (см. ниже) — «any_odk».
Для Hg ОДК не установлена, используется ПДК 2,1 мг/кг (СанПиН 1.2.3685-21).
As исключён: ОДК 10 мг/кг ниже фона ирландских почв, и с ним загрязнёнными
оказываются почти все пробы Дублина.

Метрика для плана: доля опасных точек пула (старт + кандидаты), попавших в
стартовые пробы и выбранные точки:  cap = |опасные ∩ (старт ∪ A)| / |опасные ∩ пул|.
Пары «город × показатель» с менее чем 3 опасными точками в пуле исключаются.

Запуск: python3 eco_eval.py            -> eco_raw.csv, eco_summary.csv, eco_paired.csv
        python3 eco_eval.py n0         -> то же для res/n0/*.pkl (eco_n0_*.csv)
"""
import sys, glob, pickle, re
import numpy as np, pandas as pd
from scipy.stats import wilcoxon

EL = ['Pb', 'Zn', 'Cu', 'Hg', 'As', 'Cd', 'Ni']
CITIES = ['dublin', 'cork', 'galway', 'limerick', 'waterford']
TR = {'Hg': 40, 'Cd': 30, 'As': 10, 'Pb': 5, 'Cu': 5, 'Ni': 5, 'Zn': 1}
ODK = {'Pb': 130, 'Zn': 220, 'Cu': 132, 'Ni': 80, 'Cd': 2, 'Hg': 2.1}


def indices(D):
    Kc = np.array([D[e].values / np.median(D[e].values) for e in EL])
    m = (Kc >= 1).sum(0)
    Zc = np.where(Kc >= 1, Kc, 0).sum(0) - (np.maximum(m, 1) - 1)
    RI = np.array([TR[e] * D[e].values / np.median(D[e].values) for e in EL]).sum(0)
    any_odk = np.any([D[e].values > ODK[e] for e in ODK], 0)
    return dict(Zc=Zc, RI=RI, any_odk=any_odk)


HOT = {'Zc16': lambda I: I['Zc'] >= 16, 'RI300': lambda I: I['RI'] >= 300,
       'RI150': lambda I: I['RI'] >= 150, 'anyODK': lambda I: I['any_odk']}


def score(files):
    S = pd.read_csv('samples.csv'); rows = []
    for f in files:
        city = [c for c in CITIES if f'sel_{c}' in f][0]
        mm = re.search(r'_n(\d+)\.pkl', f); n0 = int(mm.group(1)) if mm else 6
        D = S[S.city == city].reset_index(drop=True); I = indices(D)
        R = pickle.load(open(f, 'rb'))
        for (r, b), sels in R['SEL'].items():
            test_i, start, cand = R['SPLIT'][r]; pool = np.r_[start, cand].astype(int)
            for k, fn in HOT.items():
                hot = fn(I); nh = hot[pool].sum()
                if nh < 3: continue
                for m, s in sels.items():
                    obs = np.r_[start, s].astype(int)
                    found_new = hot[np.asarray(s, int)].sum()
                    rows.append(dict(city=city, n0=n0, rep=r, budget=b, ind=k, method=m,
                                     cap=hot[obs].sum() / nh, found_new=found_new, nh=nh))
    return pd.DataFrame(rows)


def paired(d, ref='ours_lam0.5', others=('categorical', 'kv', 'random', 'kmeans')):
    out = []
    for (n0, k, b, c), G in d.groupby(['n0', 'ind', 'budget', 'city']):
        A = G[G.method == ref].set_index('rep').cap
        for m in others:
            B = G[G.method == m].set_index('rep').cap
            i = A.index.intersection(B.index)
            if len(i) == 0: continue
            dd = (A[i] - B[i]).values
            p = wilcoxon(dd).pvalue if np.any(dd != 0) else 1.0
            out.append(dict(n0=n0, ind=k, budget=b, city=c, other=m, ours=A[i].mean(), oth=B[i].mean(), diff=dd.mean(), p=p))
    return pd.DataFrame(out)


if __name__ == '__main__':
    tag = sys.argv[1] if len(sys.argv) > 1 else ''
    files = sorted(glob.glob('res/n0/sel_*_n*.pkl')) if tag == 'n0' else sorted(glob.glob('res/sel_*.pkl'))
    pre = 'eco_n0_' if tag == 'n0' else 'eco_'
    d = score(files); d.to_csv(pre + 'raw.csv', index=False)
    summ = (d.groupby(['n0', 'ind', 'budget', 'method', 'city']).agg(cap=('cap', 'mean'), found_new=('found_new', 'mean'))
              .groupby(['n0', 'ind', 'budget', 'method']).mean().reset_index())
    summ.to_csv(pre + 'summary.csv', index=False)
    P = paired(d); P.to_csv(pre + 'paired.csv', index=False)
    # число опасных точек в пуле по городам
    nh = d[(d.method == 'random') & (d.rep == 0) & (d.budget == 50) & (d.n0 == d.n0.min())].pivot_table(index='ind', columns='city', values='nh')
    print('Опасных точек в пуле:\n', nh.to_string())
    piv = summ[summ.budget == 50].pivot_table(index=['n0', 'ind'], columns='method', values='cap')
    print(piv.round(3).to_string())
    w = P[P.budget == 50].assign(sig=lambda x: np.where(x.p < 0.05, np.sign(x['diff']), 0))
    print(w.groupby(['n0', 'ind', 'other']).sig.agg(lambda s: f"{(s>0).sum()}/{(s==0).sum()}/{(s<0).sum()}").unstack().to_string())
