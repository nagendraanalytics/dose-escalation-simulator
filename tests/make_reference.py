"""Independent reference numbers, written without looking at src/core.js's code paths. Needs numpy and scipy."""
import json, math, numpy as np
from functools import lru_cache
from pathlib import Path
from scipy import stats as S, integrate, optimize
out = {}
def exact33(p):
    """3+3 selection chances and mean people per dose by following every branch."""
    K = len(p); pick = np.zeros(K + 1); n = np.zeros(K); b = lambda k, q: S.binom.pmf(k, 3, q)
    def go(d, state, falling, w):
        if w < 1e-15: return
        n[d] += 3 * w; had = state[d]
        for c in range(4):
            q = w * b(c, p[d]); st = list(state); m = (0 if had is None else 3) + 3; y = (had or 0) + c; st[d] = y
            if y >= 2:
                if d == 0: pick[K] += q
                elif cnt(st, d - 1, visited6 | ({d} if m == 6 else set())) : pick[d - 1] += q
                else: go(d - 1, st, True, q)
            elif m == 3 and (y == 1 or falling or d == K - 1): go(d, st, falling, q)
            elif falling or d == K - 1: pick[d] += q
            else:
                if m == 6: visited6.add(d)
                go(d + 1, st, False, q)
                visited6.discard(d)
    visited6 = set(); cnt = lambda st, d, v: d in v
    go(0, [None] * K, False, 1.0); return pick.tolist(), n.tolist()
T = [[.05, .12, .25, .40, .55], [.25, .35, .45, .60, .70], [.02, .05, .10, .15, .25], [.5, .6, .7, .8, .9]]
out["three"] = [[p, *exact33(p)] for p in T]
def crm(sk, y, n, phi):
    f = lambda a: np.exp(-a * a / 2.68) * np.prod([(s ** np.exp(a)) ** v * (1 - s ** np.exp(a)) ** (m - v) for s, v, m in zip(sk, y, n)])
    q = lambda g: integrate.quad(g, -7, 7, limit=400, epsabs=0, epsrel=1e-10)[0]; z = q(f); a = q(lambda x: x * f(x)) / z
    edge = math.log(math.log(phi) / math.log(sk[0])); return [s ** math.exp(a) for s in sk], integrate.quad(f, -7, edge, limit=400, epsabs=0, epsrel=1e-10)[0] / z
sk6 = [.05, .10, .20, .35, .50, .70]
out["crm"] = [[sk6, y, n, phi, *crm(sk6, y, n, phi)] for y, n, phi in [([0, 0, 2, 1, 0, 0], [0, 3, 4, 3, 0, 0], .2), ([2, 0, 0, 0, 0, 0], [3, 0, 0, 0, 0, 0], .25), ([0, 1, 4, 0, 0, 0], [3, 6, 9, 0, 0, 0], .3), ([3, 0, 0, 0, 0, 0], [3, 0, 0, 0, 0, 0], .2)]]
# BOIN, simulated separately
def boin(p, phi, mx, size, stop, sims, rg):
    l1, l2 = .6 * phi, 1.4 * phi; le = math.log((1 - l1) / (1 - phi)) / math.log(phi * (1 - l1) / (l1 * (1 - phi))); ld = math.log((1 - phi) / (1 - l2)) / math.log(l2 * (1 - phi) / (phi * (1 - l2)))
    K = len(p); pick = np.zeros(K + 1); N = np.zeros(K); tox = lru_cache(None)(lambda y, n: S.beta.sf(phi, 1 + y, 1 + n - y))
    for _ in range(sims):
        n = np.zeros(K, int); y = np.zeros(K, int); d = 0; elim = np.zeros(K, bool); none = False
        while n.sum() < mx:
            y[d] += rg.binomial(size, p[d]); n[d] += size; r = y[d] / n[d]; here = d
            if n[d] >= 3 and tox(int(y[d]), int(n[d])) > .95:
                elim[d:] = True
                if d == 0: none = True; break
                d -= 1; continue
            if r <= le and d < K - 1 and not elim[d + 1]: d += 1
            elif r >= ld and d > 0: d -= 1
            if d == here and n[here] >= stop: break
        N += n
        if none: pick[K] += 1; continue
        i = [k for k in range(K) if n[k] and not elim[k]]; ph = (y[i] + .05) / (n[i] + .1); w = 1 / ((y[i] + .05) * (n[i] - y[i] + .05) / ((n[i] + .1) ** 2 * (n[i] + 1.1)))
        fit = optimize.isotonic_regression(ph, weights=w).x + np.arange(1, len(i) + 1) * 1e-10; pick[i[int(np.argmin(np.abs(fit - phi)))]] += 1
    return (pick / sims).tolist(), (N / sims).tolist()
rg = np.random.default_rng(7); out["boin"] = [[p, .25, 30, 3, st, *boin(p, .25, 30, 3, st, 20000, rg)] for p in T[:3] for st in (12, 99)]
# two looks: exact rejection chance for O'Brien-Fleming and Pocock, and an exact Beta comparison
mv = lambda a, b, t: 1 - S.multivariate_normal([0, 0], [[1, math.sqrt(t)], [math.sqrt(t), 1]]).cdf([a, b])
out["looks"] = [[k, t, optimize.brentq(lambda c: mv(c / math.sqrt(t) if k == "obf" else c, c, t) - .025, 1.9, 2.6)] for k in ("obf", "pocock") for t in (.3, .5, .7)]
out["beta"] = [[xt, xc, n, integrate.quad(lambda g: S.beta.pdf(g, 1 + xt, 1 + n - xt) * S.beta.cdf(g, 1 + xc, 1 + n - xc), 0, 1, limit=300)[0]] for xt, xc, n in [(20, 12, 40), (55, 60, 100), (180, 150, 300)]]
Path(__file__).with_name("reference.json").write_text(json.dumps(out)); print(out["three"][0], out["looks"])
