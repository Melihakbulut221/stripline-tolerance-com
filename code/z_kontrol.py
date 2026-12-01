"""Sanity check of the input ranges: impedance spread over the LHS design (cross-section only)."""
import json, numpy as np, com_is as C, yigin_nu as YN, fext_metrik as MT, uq
from concurrent.futures import ProcessPoolExecutor


def z(j):
    st = C.make_stack(j['stack']); tab = YN.tables(st, ref=C.make_stack(j['ref']), cache=False)
    return MT.zdiff(tab), MT.fext_delta(tab)[0]


if __name__ == '__main__':
    js = [j for j in json.load(open('../sonuclar/isler/ana.json')) if j['key'].startswith('B4_') and j['key'][3].isdigit()]
    with ProcessPoolExecutor(8) as ex:
        r = np.array(list(ex.map(z, js)))
    X = np.array([j['x'] for j in js])
    print("uniform LHS: Z mean %.2f sd %.2f (%.1f%%) min %.1f max %.1f" % (r[:, 0].mean(), r[:, 0].std(), 100 * r[:, 0].std() / r[:, 0].mean(), r[:, 0].min(), r[:, 0].max()))
    m = uq.PCE(10, 2).fit(X, r[:, 0]); print("PCE Z q2", round(m.q2, 5))
    S1, ST, V, mu, sd = uq.sobol_indices(m, 10, 'normal3', n=2 ** 15)
    print("normal3 Z mean %.2f sd %.2f (%.1f%%)" % (mu, sd, 100 * sd / mu)); print("S1", S1.round(3))
    np.save('../sonuclar/z_lhs.npy', r)
