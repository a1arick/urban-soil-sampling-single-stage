"""Новый эксперимент для статьи «Юг России»: сколько стартовых проб нужно до выезда.

Повторяет протокол evalsel.py (город вне обучения, те же разбиения и затравки), но число
стартовых проб n0 задаётся параметром, включая n0 = 0 (план только по открытым данным и
априорным распределениям, перенесённым с других городов).

Разбиение: perm -> 40 % контроль, остальное — пул. Старт = pool[:n0], кандидаты = pool[n0:].
При n0 = 6 разбиение совпадает с evalsel.py.

Методы: random, kv (минимум дисперсии), ours_lam0.5, kmeans, categorical.
Категориальная схема при n0 = 0: трансекты «объект -> ближайшая проба» строить не к чему,
их квота переходит в фоновые точки (farthest-point).

Запуск: python3 evalsel_n0.py <город> <повторов> <n0>  -> res/n0/sel_<город>_n<n0>.pkl
"""
import json, sys, os, pickle, time
import numpy as np, pandas as pd
from scipy.spatial.distance import cdist
from features import City, grid as mkgrid
from sel import CityModel, greedy_var, kmeans_cov

EL = ['Pb', 'Zn', 'Cu', 'Hg', 'As', 'Cd', 'Ni']
CITIES = ['dublin', 'cork', 'galway', 'limerick', 'waterford']
BUD = [25, 50, 100]


def categorical_n0(xy_all, cand, start, n, src_xy, src_heavy, kv, prior_mean, kern):
    """Та же категориальная схема, что sel.categorical, но допускает пустой старт."""
    q = np.floor(np.array([36, 30, 12, 10, 8, 4]) * n / 100).astype(int); q[0] += n - q.sum()
    C = xy_all[cand]; avail = np.ones(len(cand), bool); chosen = []

    def take(j):
        avail[j] = False; chosen.append(cand[j])
    dsrc = cdist(C, src_xy) if len(src_xy) else np.full((len(C), 1), 1e9)
    ring = (dsrc >= 180) & (dsrc <= 550); covered = np.zeros(dsrc.shape[1], bool); wsrc = np.where(src_heavy, 2., 1.)
    for _ in range(q[0]):
        g = (ring[:, ~covered] * wsrc[~covered]).sum(1) if (~covered).any() else ring.sum(1) * 0
        g = g.astype(float); g[~avail] = -1
        if g.max() <= 0: break
        j = int(np.argmax(g)); covered |= ring[j]; take(j)
    if len(start):
        S = xy_all[start]; ideal = []
        for si in range(len(src_xy)):
            s = src_xy[si]; t = S[np.argmin(np.hypot(*(S - s).T))]
            for f in (1 / 3, 2 / 3): ideal.append(s + f * (t - s))
        ok = 0
        for p in ideal:
            if ok >= q[1]: break
            d = np.hypot(*(C - p).T); d[~avail] = np.inf; j = int(np.argmin(d))
            if d[j] < 400: take(j); ok += 1

    def farthest(mask, k):
        for _ in range(k):
            okk = np.where(avail & mask)[0]
            if not len(okk): return
            ridx = np.r_[start, chosen].astype(int)
            if len(ridx) == 0:
                take(okk[0]); continue
            d = cdist(C[okk], xy_all[ridx]).min(1); take(okk[int(np.argmax(d))])
    farthest(dsrc.min(1) > 550, q[2])
    far_from_data = (cdist(C, xy_all[start]).min(1) > 1000) if len(start) else np.ones(len(C), bool)
    for score, k in ((kv, q[3]), (kern * far_from_data, q[4]), (prior_mean, q[5])):
        s = score.astype(float).copy()
        for _ in range(k):
            s[~avail] = -np.inf; j = int(np.argmax(s)); take(j)
    farthest(np.ones(len(C), bool), n - len(chosen))
    return chosen


def run(test, R, n0, out):
    osm = json.load(open('osm_ie.json')); S = pd.read_csv('samples.csv')
    T = {e: np.quantile(np.log(S[e]), 0.9) for e in EL}
    C = City(test, osm); D = S[S.city == test].reset_index(drop=True); xy = D[['x', 'y']].values; n = len(xy)
    step = 400.
    while True:
        G = mkgrid(C, xy, step)
        if len(G) <= 600: break
        step *= 1.15
    V = np.r_[xy, G]; gi = np.arange(n, len(V)); er = np.nanmedian(C.elev(xy))
    Y = {e: np.log(D[e].values) for e in EL}
    models = {}
    for v, (ub, us) in {'full': (1, 1), 'plain': (0, 0)}.items():
        P = pickle.load(open(f'eb/{v}_{test}.pkl', 'rb')); cache = {}
        models[v] = {e: CityModel(C, V, P[e], er, bool(ub), bool(us), cache) for e in EL}
    Kavg = np.mean([models['plain'][e].K / np.mean(np.diag(models['plain'][e].K)) for e in EL], 0)
    t2avg = np.mean([models['plain'][e].tau2 / np.mean(np.diag(models['plain'][e].K)) for e in EL])
    K250 = C.kernels(xy, 250, 0)
    heavy = sum(K250[t].sum(1) for t in ['industrial', 'works', 'power', 'quarry', 'landfill'])
    srcs = [(t, p) for t in C.src for p in C.src[t]]
    src_xy = np.array([p for t, p in srcs]); src_h = np.array([t in ('industrial', 'works', 'power', 'quarry', 'landfill') for t, p in srcs])
    SEL = {}; SPLIT = {}
    for r in range(R):
        rng = np.random.default_rng(1000 * CITIES.index(test) + r); t0 = time.time()
        perm = rng.permutation(n); ntest = int(0.4 * n); test_i = np.sort(perm[:ntest]); pool = perm[ntest:]
        start = np.sort(pool[:n0]).astype(int); cand = np.sort(pool[n0:])
        nmax = min(100, len(cand)); buds = [b for b in BUD if b <= nmax]
        ys = {e: Y[e][start] for e in EL}
        sels = {}
        sels['random'] = list(rng.permutation(cand)[:nmax])
        sels['kv'] = greedy_var(models['plain'], start, ys, cand, gi, nmax, None)
        sels['ours_lam0.5'] = greedy_var(models['full'], start, ys, cand, gi, nmax, T, lam=0.5)
        if n0 > 0:
            Kcs = Kavg[np.ix_(cand, start)]
            kvc = np.diag(Kavg)[cand] - np.einsum('ij,ij->i', Kcs @ np.linalg.inv(Kavg[np.ix_(start, start)] + t2avg * np.eye(n0)), Kcs)
            pm = np.mean([models['full'][e].condition(start, ys[e], cand)[0] - T[e] for e in EL], 0)
        else:
            kvc = np.diag(Kavg)[cand].copy()
            pm = np.mean([models['full'][e].mu[cand] - T[e] for e in EL], 0)
        for b in buds:
            per = {m: s[:b] for m, s in sels.items()}
            per['kmeans'] = kmeans_cov(V, cand, G, b, start, r)
            per['categorical'] = categorical_n0(xy, cand, start, b, src_xy, src_h, kvc, pm, heavy[cand])
            SEL[(r, b)] = {m: np.array(v, int) for m, v in per.items()}
        SPLIT[r] = (test_i, start, cand)
        print(test, n0, r, round(time.time() - t0, 1), flush=True)
        pickle.dump(dict(SEL=SEL, SPLIT=SPLIT, n0=n0), open(out, 'wb'))


if __name__ == '__main__':
    test = sys.argv[1]; R = int(sys.argv[2]); n0 = int(sys.argv[3])
    os.makedirs('res/n0', exist_ok=True)
    run(test, R, n0, f'res/n0/sel_{test}_n{n0}.pkl')
