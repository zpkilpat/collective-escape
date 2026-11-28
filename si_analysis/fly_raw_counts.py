"""Per-group freezing exit/entry counts by number of other flies freezing, from the raw Ferreira and Moita 2020 motion CSVs (groups of 5).
Freezing at frame t: rolling median (30 frames = 500 ms at 60 Hz, trailing) of pixel change ('Abs motion') < 30, as in their Methods.
Exit at t: frozen at t-1 and not at t; entry at t: not frozen at t-1 and frozen at t; k = other flies frozen at t-1.
Shuffled control: virtual groups of five flies drawn from five different real groups (position-matched in time), 20 draws.
Writes data_new/flies/raw_counts_real.csv and raw_counts_shuf.csv (group, k, n_freeze, exits, n_free, entries)."""
import glob, re, sys, numpy as np, pandas as pd
root = sys.argv[1]; out = sys.argv[2]
rng = np.random.default_rng(1)
G = {}
for f in sorted(glob.glob(root + '/*.csv')):
    m = re.search(r'_cond(\d+)_fly0?(\d+)_group(\d+)_motion', f); key = (m.group(1), int(m.group(3)))
    d = pd.read_csv(f, sep=';', skiprows=1, usecols=['Abs motion'])
    a = d['Abs motion'].values.astype(float)
    fr = (pd.Series(a).rolling(30).median().values < 30)
    fr[:29] = False
    # remove state runs shorter than 30 frames (500 ms) so that threshold flicker is not counted as exits and entries
    x = fr.astype(int); idx = np.flatnonzero(np.diff(x)) + 1; segs = np.split(np.arange(len(x)), idx)
    for sgm in segs:
        if len(sgm) < 30 and sgm[0] > 0 and sgm[-1] < len(x) - 1: x[sgm] = x[sgm[0] - 1]
    fr = x.astype(bool)
    G.setdefault(key, []).append(fr)
keys = [k for k in G if len(G[k]) == 5]; print(len(G), 'groups,', len(keys), 'complete')
L = min(len(x) for k in keys for x in G[k])
F = {k: np.array([x[:L] for x in G[k]]) for k in keys}
def counts(M):
    prev = M[:, :-1].astype(int); cur = M[:, 1:].astype(int)
    k = prev.sum(0, keepdims=True) - prev
    res = np.zeros((5, 4))
    for kk in range(5):
        fz = (prev == 1) & (k == kk); nf = (prev == 0) & (k == kk)
        res[kk] = [fz.sum(), (fz & (cur == 0)).sum(), nf.sum(), (nf & (cur == 1)).sum()]
    return res
rows = []
for gi, k in enumerate(keys):
    c = counts(F[k])
    for kk in range(5): rows.append([gi, kk, *c[kk]])
pd.DataFrame(rows, columns=['group', 'k', 'n_freeze', 'exits', 'n_free', 'entries']).to_csv(out + '/raw_counts_real.csv', index=False)
tot = np.array(rows).reshape(len(keys), 5, 6).sum(0); print('real totals by k (freeze frames, exits, free frames, entries):'); print(tot[:, 2:])
rows = []
for d_ in range(20):
    for gi in range(len(keys)):
        pick = rng.choice(len(keys), 5, replace=False)
        M = np.array([F[keys[pick[i]]][i] for i in range(5)])
        c = counts(M)
        for kk in range(5): rows.append([gi + 100 * d_, kk, *c[kk]])
pd.DataFrame(rows, columns=['group', 'k', 'n_freeze', 'exits', 'n_free', 'entries']).to_csv(out + '/raw_counts_shuf.csv', index=False)
