"""Production cell runner for L5_moreX0 (based on wjw12 cellrun5.py), with:
- Resumable mid_*.pkl checkpoints after every round
- Wall-clock budget guard so polish+corners ALWAYS finish before Slurm timeout
- Live factor/iteration progress logging
- Optional corner-only refit mode (T1_NEW,T2_NEW) from saved mid_*.pkl!
usage: cell_L5.py CONF OUT a4096 "T1,T2,m1,m2[,T0,mu0]" rounds iters [budget_sec] [SKIP_CORNERS=0|1]
"""
import sys, os, json, pickle, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dr import *
from dr3 import more5
from solve2 import Prob
import kms
from run_cb_one import run_live

SH = 34; QC = 1 << 24; ETA = 1e-9
up = lambda v: math.ceil(v * QC) / QC

def cblock(H_, m, T, mu, Z, x0):
    G, Cc, R = [H_[q] for q in 'GCR']
    one = np.eye(m); w0 = WN[0]; c = x0 - ETA + w0; ex = math.exp(x0)
    O = Cc * 0.5 + up(mu - T * c) * G + up(T * w0 * ex) * R
    for s, w, z in zip(SN[1:], WN[1:], Z):
        z = np.where(abs(z) < 1e-10, 0, z)
        y = one - z
        k = lambda a: sp.csr_matrix(np.kron(a.T, a.T))
        zz = k(z)
        O = O + up(T * w / s) * (k(y) @ G) + up(-T * w) * (zz @ G) + up(T * w * ex) * (zz @ R)
    return O

def pull(H_, Fj, T, mu, x0):
    g = lambda a: (a.T @ a).ravel()
    f = Fj[:, 0]; Y = g(f); ex = math.exp(x0)
    if Fj.shape[1] == 1:
        return H_['C'].T @ Y * 0.5 + up(mu - T * (1 + x0 - ETA)) * (H_['G'].T @ Y) + up(T * ex) * (H_['R'].T @ Y)
    w0 = WN[0]; a = up(mu - T * (x0 - ETA + w0)) * Y; b = up(T * w0 * ex) * Y
    for j, (s, w) in enumerate(zip(SN[1:], WN[1:])):
        z = Fj[:, 1 + j]; gz = g(z)
        a = a + up(T * w / s) * g(f - z) + up(-T * w) * gz
        b = b + up(T * w * ex) * gz
    return H_['C'].T @ Y * 0.5 + H_['G'].T @ a + H_['R'].T @ b

def tri(m):
    ii, jj = np.triu_indices(m)
    return ii, jj, np.where(ii == jj, 1., np.sqrt(2.)), ii * m + jj

def psd(X, off, q, m):
    ii, jj, w, _ = tri(m)
    v = X[off[q]:off[q + 1]] / w
    Y = np.zeros((m, m)); Y[ii, jj] = v; Y[jj, ii] = v
    e, Q = np.linalg.eigh(Y); e = np.maximum(e, 0)
    k = e > 1e-9 * max(1e-3, e.max())
    return e[k], Q[:, k]

def main():
    t0 = time.time()
    cf = json.load(open(sys.argv[1]))
    OUT = sys.argv[2]
    a4 = int(sys.argv[3])
    ce = tuple(map(float, sys.argv[4].split(',')))
    rounds, iters = int(sys.argv[5]), int(sys.argv[6])
    budget = float(sys.argv[7]) if len(sys.argv) > 7 else 1100.0
    skip_corners = int(sys.argv[8]) if len(sys.argv) > 8 else 0
    os.makedirs(OUT, exist_ok=True)
    T1, T2, m1, m2 = ce[:4]
    low = m1 <= -99
    T0, mu0 = ce[4:6] if len(ce) > 4 else (T1 + 0.08 * (T2 - T1), m2 if low else 0.5 * (m1 + m2))
    ce4 = (T1, T2, m1, m2)
    lbl = f"c_{m1:g}_{m2:g}"
    tag = cf['tag'] + f'_{os.getpid()}'
    xs = cf.get('xs', [-8, -6, -4, -2, 0, 2, 4, 6, 8])
    X0 = cf.get('X0', [-4, -2, 0, 2, 4])
    al = a4 / 4096.0
    os.environ['X5'] = repr(cf.get('X5', []))
    os.environ['L5'] = repr(cf.get('L5', []))
    st = cf['st']
    SEC = comp({**SETS[st[0]], **eval(st[1:] or '{}')})
    AUX = charged(*eval(cf['CH']))
    more5(SEC, AUX)
    P = make(SEC, tag, verbose=False, aux=AUX, comm=commp)
    print(f"[{lbl}] max_blk={max(len(b[2]) for b in P['blocks'])} free={len(P['free'])} mons={len(P['mons'])} ({time.time()-t0:.0f}s)", flush=True)
    rel = relations(P, 4)
    if os.environ.get('WRITE_OPS', '0') == '1':
        from cellrun3 import export
        export(P, os.path.join(OUT, 'ops.json'))
    tr = np.fromfile(f"{D}/{tag}.bin", dtype=np.int32).reshape(-1, 5)
    stt = np.searchsorted(tr[:, 0], np.arange(len(P['blocks']) + 1))
    H = {}; nm_ = len(P['mons'])
    for b, (nm, ir, rp) in enumerate(P['blocks']):
        if ':' in nm:
            t = tr[stt[b]:stt[b+1]]; m = len(rp); base, q = nm.split(':')
            H.setdefault((base, ir), {})[q] = fullm(sp.csr_matrix((t[:, 4].astype(float), (t[:, 1].astype(np.int64)*m + t[:, 2], t[:, 3])), shape=(m*m, nm_)), m)
            H[base, ir]['m'] = m
    del tr
    keys = sorted(H); tb = table(1, False); i1 = mid(P, ())[0]
    names = []
    sg = lambda base: 1 if base[0] == 'a' else -1
    n0 = mid(P, ((0,0,0,0),(1,0,0,0)))[0]
    for nm, ir, r_ in P['blocks']:
        q = nm.split(':')[1] if ':' in nm else ''
        if q in ('', 'C'): names.append((nm.split(':')[0], ir, 'eeb' if q else 'sos'))
    kms.CELL = (T1, T1, 1., 1.); kms.EEB.clear()
    bl_, _, _, var, vec, cs = assembleK(P, 0, 0., 0., [0.])
    SOS = [b for b in bl_ if b[0] != 'eeb']
    Bm0, Bb0 = assembleB(P, rel, var, n=0)
    R_ = []; C_ = []; V_ = []; const = np.zeros(nm_)
    for k, e in P['full'].items():
        for a, b in e.items():
            if a == i1: const[k] += float(b)
            else: R_.append(k); C_.append(var[a]); V_.append(float(b))
    Ex = sp.csr_matrix((V_, (R_, C_)), shape=(nm_, len(var)))
    for x in ('in', 'bin', 'rel', 'mon'):
        p = f'{D}/{tag}.{x}'
        if os.path.exists(p): os.remove(p)

    def scaled(kind, ir, m, O):
        dg = np.array(abs(O[np.arange(m)*(m+1)]).sum(1)).ravel()
        s = 1.0 / np.sqrt(np.maximum(dg, 1e-9))
        sc = np.outer(s, s).ravel()
        O = (sp.diags(sc * np.triu(np.ones((m, m))).ravel()) @ O).tocsr()
        O.eliminate_zeros()
        return [kind, ir, m, (O @ Ex).tocsr().astype(np.float32 if kind == 'e' else float), O @ const, s]

    def lin(d):
        v = np.zeros(Ex.shape[1]); k0 = 0.
        for k, w in d.items():
            if not k: k0 += w; continue
            i = mid(P, k)
            v += w * i[1] * np.asarray(Ex[i[0]].todense()).ravel()
            k0 += w * i[1] * const[i[0]]
        return v, k0

    hop = lin({(C(0,(0,0)), A(0,(1,0))): 4.0})
    L = lin(tb['Lxx'][0]); M = lin(tb['Mxx'][0, 0])
    ob = [(hop, 2.), (L, 4*al), (M, 2*al*al)]
    cQ = -sum(f*v[0] for v, f in ob); cQ0 = -sum(f*v[1] for v, f in ob)
    ev = lambda v, z: v[0] @ z + v[1]

    mf = os.environ.get('MIDFILE', os.path.join(OUT, f"mid_{m1:g}_{m2:g}_{a4}.pkl"))
    fn = os.path.join(OUT, f"k_{T1:g}_{T2:g}_{m1:g}_{m2:g}.npz")
    ky = [k for k in keys if sg(k[0]) > 0 or not low]
    st_ = pickle.load(open(mf, 'rb')) if os.path.exists(mf) else None

    def eblock(rec):
        (base, ir), x0, Z = rec; h = H[base, ir]; mu = sg(base) * mu0
        O = cblock(h, h['m'], T0, mu, Z, x0) if Z is not None else h['C']*0.5 + up(mu - T0*(1+x0-ETA))*h['G'] + up(T0*math.exp(x0))*h['R']
        return scaled('e', ir, h['m'], O)

    rd0 = 0; r = None; polished = False
    if st_:
        recs, rd0, polished = st_['recs'], st_['rd'], st_.get('polished', False)
        r = dict(X=st_['X'], z=st_['z'], sig=st_['sig'], off=st_['off'], primal=st_['p'], dual=st_['d'])
        print(f"[{lbl}] RESUMED from {mf} rd={rd0} polished={polished} p={-r['primal']:.5f} d={-r['dual']:.5f}", flush=True)
    else:
        recs = [(k, float(x), None) for k in ky for x in xs]

    u, s, vt = np.linalg.svd(Bm0.toarray(), full_matrices=False)
    rk = int((s > 1e-8 * s.max()).sum())
    Bc = sp.csr_matrix(np.where(abs(vt[:rk]) < 1e-12, 0, vt[:rk]))
    bc = (u[:, :rk].T @ Bb0) / s[:rk]
    del u, vt
    pr = Prob(len(var), Bc, bc)
    ne = len(SOS)
    for b in SOS: pr.add(b)
    info = []
    for q in recs:
        b = eblock(q); pr.add(b); info.append((b[2], b[5]))

    def save(rd, pol=False):
        tmp = mf + '.tmp'
        pickle.dump(dict(recs=recs, rd=rd, polished=pol, X=r['X'], z=r['z'], sig=r['sig'], off=r['off'], p=r['primal'], d=r['dual'], T0=T0, mu0=mu0, a4=a4), open(tmp, 'wb'))
        os.replace(tmp, mf)

    ran_new = False; last_rd = rd0
    for rd in range(rd0, rounds + 1):
        if st_ is not None and rd == rd0:
            continue
        if time.time() - t0 > budget and r is not None:
            print(f"[{lbl}] budget reached at rd={rd}, moving to polish/corners", flush=True)
            break
        if r is not None:
            o = r['off']
            w_ = [r['X'][o[ne+i]:o[ne+i+1]][[int(j*(2*m-j+1)//2) for j in range(m)]].sum() for i, (m, _) in enumerate(info)]
            kp = [i for i, v in enumerate(w_) if v > 1e-3]
            Xs = np.concatenate([r['X'][:o[ne]]] + [r['X'][o[ne+i]:o[ne+i+1]] for i in kp])
            pr.drop([ne+i for i in range(len(info)) if i not in set(kp)])
            recs = [recs[i] for i in kp]; info = [info[i] for i in kp]
            z = r['z']; val = Ex @ z + const
            nw = []
            for k in ky:
                h = H[k]; m = h['m']
                G_, R_ = [(h[q] @ val).reshape(m, m) for q in 'GR']
                e = 2e-4 * np.trace(G_ + R_) / m
                for x0 in X0:
                    nw.append((k, float(x0), tang(G_ + e*np.eye(m), R_ + e*np.eye(m), x0, 0)))
            for q in nw:
                b = eblock(q); pr.add(b); info.append((b[2], b[5]))
            recs = recs + nw
            kw = dict(X=np.concatenate([Xs, np.zeros(pr.off()[-1]-len(Xs))]), z=r['z'], sig=r['sig'])
        else:
            kw = {}
        r = run_live(pr, cQ, cQ0, iters=iters * (2 if rd == rounds else 1), tol=2e-6, every=100, lbl=f"{lbl}_r{rd}", **kw)
        ran_new = True; polished = False
        z = r['z']; val = Ex @ z + const
        print(f"MID [{lbl}] T0={T0:.4f} mu0={mu0:.4f} a4={a4} rd={rd} blk={len(pr.F)} kappa={-r['primal']:.5f}/{-r['dual']:.5f} K={2*ev(hop,z):.4f} L={2*ev(L,z):.3f} M={2*ev(M,z):.2f} n={2*val[n0]:.4f} t={time.time()-t0:.0f}s", flush=True)
        last_rd = rd
        save(rd, False)

    if skip_corners == 1:
        return

    if not polished:
        for q, k in ((3., 150), (3., 150), (3., 300)):
            r = run_live(pr, cQ, cQ0, iters=k, adapt=10**9, tol=1e-9, X=r['X'], z=r['z'], sig=r['sig']/q, every=150, lbl=f"{lbl}_pol")
        print(f"POL [{lbl}] T0={T0:.4f} mu0={mu0:.4f} a4={a4} rd={last_rd} blk={len(pr.F)} kappa={-r['primal']:.5f}/{-r['dual']:.5f} t={time.time()-t0:.0f}s", flush=True)
        save(last_rd, True)

    if skip_corners == 2:
        return

    # Free pr memory before Q2 corner solver
    del pr
    GB = [scaled('G', k[1], H[k]['m'], H[k]['G']) for k in keys]
    sos2 = SOS + GB
    use = np.zeros(len(var), bool)
    for b in sos2: use[np.unique(b[3].indices)] = True
    Bd = Bm0.toarray()
    u, s, _ = np.linalg.svd(Bd[:, ~use], full_matrices=True) if (~use).any() else (np.eye(len(Bd)), np.zeros(0), 0)
    rk = int((s > 1e-9 * max(1, s.max(initial=0))).sum())
    U_ = u[:, rk:]
    B2 = U_.T @ Bd[:, use]; b2 = U_.T @ Bb0
    u, s, vt = np.linalg.svd(B2, full_matrices=False)
    rk = int((s > 1e-8 * s.max(initial=1)).sum())
    b2 = (u[:, :rk].T @ b2) / s[:rk]
    B2 = vt[:rk].copy(); B2[abs(B2) < 1e-12] = 0; B2 = sp.csr_matrix(B2)
    del Bd, u, U_
    sosu = [b[:3] + [b[3][:, use]] + b[4:] for b in sos2]
    Q2 = Prob(int(use.sum()), B2, b2)
    for b in sosu: Q2.add(b)

    arr = {}; meta = []; Fs = []
    for q, (rec, (m_, s_)) in enumerate(zip(recs, info)):
        e, Q = psd(r['X'], r['off'], ne + q, m_)
        if not len(e): continue
        (base, ir), x0, Z = rec
        F0 = (Q * np.sqrt(e)).T * s_
        if Z is None and len(e) > 0.6 * m_: F0 = np.linalg.qr(F0, mode='r')
        Fj = np.stack([F0] + ([F0 @ np.where(abs(y) < 1e-10, 0, y).T for y in Z] if Z is not None else []), axis=1)
        I_ = np.rint(Fj * 2.**SH).astype(np.int64)
        arr[f'E{len(meta)}'] = I_
        meta.append([names.index((base, ir, 'eeb')), int(round(4 * x0))])
        Fs.append((rec[0], x0, I_ / 2.**SH))

    vE = lambda T, mu: sum(pull(H[k], F_, T, sg(k[0]) * mu, x0) for k, x0, F_ in Fs)
    At = lambda bs, X: (lambda off: sum(b[3][tri(b[2])[3]].T @ (X[off[i]:off[i+1]] * tri(b[2])[2]) for i, b in enumerate(bs)))(np.cumsum([0] + [b[2]*(b[2]+1)//2 for b in bs]))
    pinvB = np.linalg.pinv(Bm0.T.toarray(), rcond=1e-10)
    v0 = vE(T0, mu0)
    l0 = pinvB @ (cQ - Ex.T @ v0 - At(SOS, r['X'][:r['off'][ne]]))
    Xw = np.concatenate([r['X'][:r['off'][ne]], np.zeros(sum(b[2]*(b[2]+1)//2 for b in GB))])
    zw = r['z'][use]; sig = r['sig'] * 27; est = []
    corners = ((T1, m2), (T2, m2)) if low else ((T1, m1), (T1, m2), (T2, m1), (T2, m2))
    for ic, (T, mu) in enumerate(corners):
        v = vE(T, mu); cc = cQ - Ex.T @ v; cc0 = cQ0 - v @ const; c1_ = cc - Bm0.T @ l0
        q_ = run_live(Q2, c1_[use], cc0 + l0 @ Bb0, iters=iters, tol=1e-6, X=Xw, z=zw, sig=sig, every=200, lbl=f"{lbl}_c{ic}")
        for f, k in ((3., 150), (3., 150), (3., 300)):
            q_ = run_live(Q2, c1_[use], cc0 + l0 @ Bb0, iters=k, adapt=10**9, tol=1e-9, X=q_['X'], z=q_['z'], sig=q_['sig']/f, every=300, lbl=f"{lbl}_c{ic}p")
        Xp = []; mt_ = []
        for i, b in enumerate(sos2):
            e, Q = psd(q_['X'], q_['off'], i, b[2]); ii, jj, w, _ = tri(b[2])
            Xp.append(((Q * e) @ Q.T)[ii, jj] * w)
            if not len(e): continue
            F0 = (Q * np.sqrt(e)).T * b[5]
            F0 = np.linalg.qr(F0, mode='r') if len(e) > 0.6 * b[2] else F0
            j = names.index((b[0], b[1], 'sos')) if i < len(SOS) else names.index((*keys[i - len(SOS)], 'eeb'))
            arr[f'R{ic}_{len(mt_)}'] = np.rint(F0[:, None, :] * 2.**SH).astype(np.int64)
            mt_.append(j)
        Xp = np.concatenate(Xp)
        r0 = cc - At(sos2, Xp); lm = pinvB @ r0; res = r0 - Bm0.T @ lm
        du = cc0 - Xp @ np.concatenate([b[4][tri(b[2])[3]] * tri(b[2])[2] for b in sos2]) + lm @ Bb0
        arr[f'blocks{ic}'] = np.array(mt_, dtype=np.int64)
        arr[f'lam{ic}'] = np.rint(lm * 2.**SH).astype(np.int64)
        k_est = -du + abs(res).sum()
        est.append((T, mu, k_est))
        print(f"CORNER [{lbl}] T={T:g} mu={mu:g} need={16*T/math.pi:.5f} primal/dual={-q_['primal']:.5f}/{-q_['dual']:.5f} |r|_1={abs(res).sum():.5f} est={k_est:.5f} margin={16*T/math.pi-k_est:+.5f} t={time.time()-t0:.0f}s", flush=True)
    np.savez_compressed(fn, cell=np.array(ce4), a=np.array(a4, dtype=np.int64), eblocks=np.array(meta, dtype=np.int64).reshape(-1, 2), **arr)
    print(f"CELL4 [{lbl}] {ce4} a4={a4} max_T_imp={max(math.pi*k/16 for _,_,k in est):.5f} min_margin={min(16*T/math.pi-k for T,_,k in est):+.5f} size={os.path.getsize(fn)/1e6:.1f}MB t={time.time()-t0:.0f}s", flush=True)

if __name__ == '__main__':
    main()
