"""Чёрно-белые рисунки для «Теоретической и прикладной экологии».

Требования журнала: оттенки серого, ≥300 dpi, подписи на русском и английском.
Запуск из experiment: python3 figs_tpe.py -> ../figures/fig1.png, fig2.png (рис. 1 и 2 статьи)
и ../figures/supplementary/figS1.png, figS2.png (дополнительные рисунки, в статью не вошли).
"""
import os, pickle
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from eco_eval import indices

plt.rcParams.update({'font.family': ['Times New Roman', 'Liberation Serif', 'DejaVu Serif'], 'font.size': 9,
                     'axes.titlesize': 9, 'axes.labelsize': 9, 'legend.fontsize': 8,
                     'xtick.labelsize': 8, 'ytick.labelsize': 8, 'mathtext.fontset': 'stix'})
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figures')
os.makedirs(os.path.join(OUT, 'supplementary'), exist_ok=True)
DPI = 600; W = 17 / 2.54
# метод: подпись, цвет, линия, маркер, штриховка
M = [('ours_lam0.5', 'Разработанный метод\nDeveloped method', '0.0', '-', 'o', ''),
     ('categorical', 'Категориальная схема\nCategorical scheme', '0.35', '--', 's', '////'),
     ('kmeans', 'Метод k-средних\nk-means method', '0.55', '-.', '^', '...'),
     ('kv', 'Минимизация дисперсии кригинга\nKriging variance minimization', '0.45', ':', 'D', 'xxx'),
     ('random', 'Случайный отбор\nRandom sampling', '0.75', '-', 'v', '')]
IND = [('Zc16', '$Z_c \\geq 16$'), ('RI300', '$RI \\geq 300$'), ('RI150', '$RI \\geq 150$'), ('anyODK', '> ОДК\n> IPC')]
fmt = lambda v: f'{v:.2f}'.replace('.', ',')
comma = matplotlib.ticker.FuncFormatter(lambda v, p: f'{v:g}'.replace('.', ','))


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=DPI, bbox_inches='tight'); plt.close(fig); print('saved', name)


def fig1(city='cork', rep=0, b=50):
    S = pd.read_csv('samples.csv'); D = S[S.city == city].reset_index(drop=True)
    hot = indices(D)['Zc'] >= 16
    R = pickle.load(open(f'res/sel_{city}.pkl', 'rb'))
    test, start, cand = R['SPLIT'][rep]; sels = R['SEL'][(rep, b)]
    x, y = D.x.values / 1000, D.y.values / 1000; pool = np.r_[start, cand].astype(int)
    fig, ax = plt.subplots(1, 3, figsize=(W, 2.3), sharex=True, sharey=True)
    for a, (m, lab) in zip(ax, [('ours_lam0.5', 'а) Разработанный метод\nDeveloped method'),
                                 ('categorical', 'б) Категориальная схема\nCategorical scheme'),
                                 ('random', 'в) Случайный отбор\nRandom sampling')]):
        s = np.asarray(sels[m], int)
        a.scatter(x[pool], y[pool], s=3, c='0.75', lw=0, label='Допустимые кандидаты\nAdmissible candidates')
        a.scatter(x[pool][hot[pool]], y[pool][hot[pool]], s=34, facecolors='none', edgecolors='k', lw=0.8, label='$Z_c \\geq 16$')
        a.scatter(x[s], y[s], s=6, c='k', lw=0, label='Отобранные точки\nSelected points')
        a.scatter(x[start], y[start], s=26, c='w', edgecolors='k', marker='^', lw=0.8, label='Предварительные пробы\nPreliminary measurements')
        a.set_title(lab); a.set_aspect('equal'); a.set_xlabel('Восточная координата, км\nEasting, km')
        a.xaxis.set_major_formatter(comma); a.yaxis.set_major_formatter(comma)
    ax[0].set_ylabel('Северная координата, км\nNorthing, km')
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.08))
    fig.tight_layout(rect=(0, 0.1, 1, 1)); save(fig, 'fig1.png')


def fig2():
    """Только зависимость от объёма: значения при 50 пробах по всем критериям приведены в табл. 2."""
    s = pd.read_csv('eco_summary.csv')
    z = s[s.ind == 'Zc16'].pivot_table(index='budget', columns='method', values='cap')
    fig, ax = plt.subplots(figsize=(W * 0.8, 2.6))
    for m, lab, col, ls, mk, ht in M:
        ax.plot(z.index, z[m], ls=ls, marker=mk, color=col if m != 'random' else '0.6', ms=4,
                lw=1.6 if m == 'ours_lam0.5' else 1, label=lab)
    ax.set_xticks([25, 50, 100]); ax.set_ylim(0, 0.85); ax.yaxis.set_major_formatter(comma)
    ax.set_xlabel('Объём пробоотбора, число проб\nSampling size, number of samples')
    ax.set_ylabel('Доля выявленных проб\nShare of detected samples')
    ax.legend(loc='center left', bbox_to_anchor=(1.02, 0.5), frameon=False)
    fig.tight_layout(); save(fig, 'supplementary/figS1.png')


def fig3():
    s = pd.read_csv('eco_n0_summary.csv'); s = s[s.budget == 50]
    fig, ax = plt.subplots(1, 2, figsize=(W, 2.8), sharey=True)
    for a, (k, lab, let) in zip(ax, [('Zc16', '$Z_c \\geq 16$', 'а'), ('RI300', '$RI \\geq 300$', 'б')]):
        t = s[s.ind == k].pivot_table(index='n0', columns='method', values='cap')
        for m, l, col, ls, mk, ht in M:
            if m in t: a.plot(t.index, t[m], ls=ls, marker=mk, color=col if m != 'random' else '0.6', ms=4,
                              lw=1.6 if m == 'ours_lam0.5' else 1, label=l)
        a.set_xticks(t.index); a.yaxis.set_major_formatter(comma)
        a.set_xlabel('Число предварительных проб $n_0$\nNumber of preliminary measurements $n_0$')
        a.set_title(f'{let}) {lab}, 50 проб / 50 samples')
    ax[0].set_ylabel('Доля выявленных проб\nShare of detected samples')
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.04))
    fig.tight_layout(rect=(0, 0.13, 1, 1)); save(fig, 'supplementary/figS2.png')


def fig4():
    d = pd.read_csv('budget_calib.csv')
    g = d.groupby(['city', 'rep', 'method', 'N'])[['expected', 'actual']].sum().reset_index()
    g[['expected', 'actual']] /= 7
    fig, ax = plt.subplots(1, 2, figsize=(W, 3.0))
    cn = [('dublin', 'Дублин / Dublin', 'o', '0.0'), ('cork', 'Корк / Cork', 's', '0.3'), ('galway', 'Голуэй / Galway', '^', '0.5'),
          ('limerick', 'Лимерик / Limerick', 'D', '0.2'), ('waterford', 'Уотерфорд / Waterford', 'v', '0.6')]
    o = g[(g.method == 'ours_lam0.5') & (g.N.isin([30, 50, 100]))]
    for c, lab, mk, col in cn:
        t = o[o.city == c].groupby('N')[['expected', 'actual']].mean()
        ax[0].plot(t.expected, t.actual, marker=mk, color=col, ms=4, lw=1, mfc='w', label=lab)
    m = 36
    ax[0].plot([0, m], [0, m], 'k--', lw=0.8, label='Линия равенства / Line of equality')
    ax[0].plot([0, m], [0, .7 * m], 'k:', lw=0.8, label='Коэффициент 0,7 / Factor 0.7')
    ax[0].set_xlabel('Прогнозируемое число превышений на элемент\nPredicted exceedances per element')
    ax[0].set_ylabel('Фактическое число превышений на элемент\nObserved exceedances per element')
    ax[0].set_title('а) Прогноз и факт / Predicted vs. observed'); ax[0].legend(fontsize=7, frameon=False)
    s2 = g[g.N % 10 == 0].groupby(['method', 'N']).actual.mean().unstack(0)
    for c, lab, col, ls, mk in [('ours_lam0.5', 'Разработанный метод / Developed method', '0.0', '-', 'o'),
                                ('kv', 'Минимизация дисперсии кригинга /\nKriging variance minimization', '0.45', ':', 'D'),
                                ('random', 'Случайный отбор / Random sampling', '0.6', '-', 'v')]:
        ax[1].plot(s2.index, s2[c], ls=ls, marker=mk, color=col, ms=3.5, lw=1.4 if c == 'ours_lam0.5' else 1, label=lab)
    cc = g[g.method == 'categorical'].groupby('N').actual.mean()
    ax[1].plot(cc.index, cc.values, 's', color='0.35', ms=5, label='Категориальная схема / Categorical scheme')
    ax[1].set_xlabel('Объём пробоотбора, число проб\nSampling size, number of samples')
    ax[1].set_ylabel('Среднее число выявленных превышений на элемент\nMean detected exceedances per element')
    ax[1].set_title('б) Результативность / Sampling effectiveness'); ax[1].set_ylim(0, 11.5); ax[1].legend(fontsize=6.5, frameon=False, loc='upper left')
    for a in ax: a.xaxis.set_major_formatter(comma); a.yaxis.set_major_formatter(comma)
    fig.tight_layout(); save(fig, 'fig2.png')


if __name__ == '__main__':
    import sys
    for k in (sys.argv[1:] or ['1', '2', '3', '4']): globals()['fig' + k]()
