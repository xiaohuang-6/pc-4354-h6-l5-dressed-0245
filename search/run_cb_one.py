"""Single-point conf_B SDP probe with live logging and optional SEED from wjw12 cert/a.
usage: python3 -u run_cb_one.py LABEL T MU A4096 ROUNDS ITERS [USE_WJW_SEED] [EXTRA]
EXTRA: none | L5 | ch0 | diag
"""
import os, sys, math, time, pickle
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sl
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kms
from kms import *
from mt import SN, WN, full as fullm, mblock, tang
from dr3 import OPS, Bop, sw, J, nrm, table, more5
from solve2 import Prob

def run_live(pr, c, c0, iters, sig=1., tol=1e-7, X=None, z=None, relax=1.7, adapt=60, every=50, lbl=""):
    t0 = time.time()
    print(f"  [{lbl}] factoring nz={pr.nz} blocks={len(pr.F)} nnz={sum(F.nnz for F in pr.F)/1e6:.2f}M ...", flush=True)
    pr.factor()
    t1 = time.time() - t0
    print(f"  [{lbl}] factor done in {t1:.1f}s, L.nnz={pr.lu.L.nnz/1e6:.2f}M", flush=True)
    off = pr.off(); b0 = np.concatenate(pr.f0); eps = 1e-6; nb0 = np.linalg.norm(b0); nc = np.linalg.norm(c)
    def mA(v): return np.concatenate([F @ v for F in pr.F])
    def mAt(x):
        o = np.zeros(pr.nz)
        for i, F in enumerate(pr.F): o += F.T @ x[off[i]:off[i+1]]
        return o
    def solveN(r):
        y = pr.lu.solve(r); return y - pr.NB @ (pr.K @ (pr.B @ y - pr.Bb))
    def split(V):
        P = np.empty_like(V)
        for a, (m, ii, jj, w, q, qt) in enumerate(pr.W):
            v = V[off[a]:off[a+1]] / w
            M = np.empty(m*m); M[q] = v; M[qt] = v; M = M.reshape(m, m)
            e, Q = np.linalg.eigh(M); k = int((e > 0).sum())
            R = (Q[:, m-k:] * e[m-k:]) @ Q[:, m-k:].T if 2*k < m else M - (Q[:, :m-k] * e[:m-k]) @ Q[:, :m-k].T
            P[off[a]:off[a+1]] = R.ravel()[q] * w
        return P
    if z is None: X = np.zeros(len(b0)); z = np.zeros(pr.nz); S = np.zeros(len(b0))
    else: X = X.copy(); S = b0 + mA(z)
    for it in range(1, iters + 1):
        z = solveN(mAt(S - b0 + X/sig) - c/sig + eps*z)
        Y = b0 + mA(z)
        Yr = relax*Y + (1-relax)*S if it > 1 else Y
        V = Yr - X/sig; S = split(V); X = sig*(S - V)
        if it % every == 0 or it == iters:
            pr_r = np.linalg.norm(Y - S)/(1 + nb0)
            r = c - mAt(X)
            lam = np.linalg.lstsq(pr.BBt, pr.B @ r, rcond=1e-12)[0]
            r = r - pr.B.T @ lam
            dr = np.linalg.norm(r)/(1 + nc)
            po = c @ z + c0; du = c0 - X @ b0 + lam @ pr.Bb
            print(f"    [{lbl}] it={it:3d} p={-po:.5f} d={-du:.5f} pr={pr_r:.1e} dr={dr:.1e} sig={sig:.2g} t={time.time()-t0:.0f}s", flush=True)
            if pr_r < tol and dr < tol: break
            if it % adapt == 0: sig *= 1.5 if pr_r > 4*dr else 1/1.5 if dr > 4*pr_r else 1.
    return dict(primal=po, dual=du, X=X, z=z, off=off, sig=sig, it=it, t=time.time()-t0)

def main():
    lbl, T, mu, a4, rounds, iters = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    extra = sys.argv[7] if len(sys.argv) > 7 else "none"
    al = a4 / 4096.0
    t0 = time.time()
    tag = f"one_{lbl}_{os.getpid()}"
    x5 = [[[[0,0],[1,0]], 2, "pe"]]
    l5 = []
    if extra == "diag":
        x5.append([[[0,0],[1,1]], 2, "pe"])
    elif extra == "L5":
        l5 = [[[[0,0],[1,0]], 2]]
    os.environ['X5'] = repr(x5)
    os.environ['L5'] = repr(l5)
    stB = {**SETS['L'], 'ED0': [(1,1)], 'ED1': [(1,1)]}
    AUX = charged(3, [(0,3),(1,2)])
    if extra == "ch0":
        B0_p = [(v, list(k)) for v, k in nrm(Bop(0))]
        J1_p = [(v, list(k)) for v, k in nrm(J)]
        AUX['n0e'] = [E1(*t) for t in shifted(2, 1, 1)] + [B0_p, J1_p]
    elif extra == "L5big":
        # extra X5 2-site diagonal + L5 on bond
        x5.append([[[0,0],[1,1]], 2, "pe"])
        os.environ['X5'] = repr(x5)
        os.environ['L5'] = repr([[[[0,0],[1,0]], 2]])
    SEC = comp(stB)
    more5(SEC, AUX)
    P = make(SEC, tag, verbose=False, aux=AUX, comm=commp)
    print(f"[{lbl}] built max_blk={max(len(b[2]) for b in P['blocks'])} free={len(P['free'])} mons={len(P['mons'])} ({time.time()-t0:.0f}s)", flush=True)
    rel = relations(P, 4)
    tr = np.fromfile(f"{D}/{tag}.bin", dtype=np.int32).reshape(-1, 5)
    stt = np.searchsorted(tr[:, 0], np.arange(len(P['blocks']) + 1))
    nm_ = len(P['mons'])
    i1 = mid(P, ())[0]
    var = {k: i for i, k in enumerate([k for k in P['free'] if k != i1])}
    nz = len(var)
    R_ = []; C_ = []; V_ = []; const = np.zeros(nm_)
    for k, e in P['full'].items():
        for a, b in e.items():
            if a == i1: const[k] += float(b)
            else: R_.append(k); C_.append(var[a]); V_.append(float(b))
    Ex = sp.csr_matrix((V_, (R_, C_)), shape=(nm_, nz))
    def scaled(kind, ir, m, O):
        dg = np.array(abs(O[np.arange(m)*(m+1)]).sum(1)).ravel()
        s = 1.0 / np.sqrt(np.maximum(dg, 1e-9))
        sc = np.outer(s, s).ravel()
        O = (sp.diags(sc) @ O).tocsr(); O.eliminate_zeros()
        return [kind, ir, m, (O @ Ex).tocsr().astype(np.float32 if kind=='e' else float), O @ const, s]
    SOS = []; H = {}
    for b, (nm, ir, rp) in enumerate(P['blocks']):
        t = tr[stt[b]:stt[b+1]]; m = len(rp)
        Mm = sp.csr_matrix((t[:, 4].astype(float), (t[:, 1].astype(np.int64)*m + t[:, 2], t[:, 3])), shape=(m*m, nm_))
        if ':' in nm:
            base, q = nm.split(':')
            H.setdefault((base, ir), {})[q] = fullm(Mm, m); H[base, ir]['m'] = m
        else:
            SOS.append(scaled(nm, ir, m, fullm(Mm, m)))
    del tr
    for x in ('in', 'bin', 'rel', 'mon'):
        p = f'{D}/{tag}.{x}'
        if os.path.exists(p): os.remove(p)
    Bm, Bb = assembleB(P, rel, var, n=0)
    Bmd = Bm.toarray()
    u, s, vt = np.linalg.svd(Bmd, full_matrices=False)
    r = int((s > 1e-8 * s.max(initial=1)).sum())
    Bc = sp.csr_matrix(np.where(abs(vt[:r]) < 1e-12, 0, vt[:r]))
    bc = (u[:, :r].T @ Bb) / s[:r]
    del u, vt, Bmd
    def lin(d):
        v = np.zeros(nz); k0 = 0.0
        for k, w in d.items():
            if not k: k0 += w; continue
            i = mid(P, k)
            v += w * i[1] * np.asarray(Ex[i[0]].todense()).ravel()
            k0 += w * i[1] * const[i[0]]
        return v, k0
    tb = table(1, False)
    hop = lin({(C(0,(0,0)), A(0,(1,0))): 4.0})
    L = lin(tb['Lxx'][0]); M = lin(tb['Mxx'][0, 0])
    ob = [(hop, 2.0), (L, 4*al), (M, 2*al*al)]
    c = -sum(f*v[0] for v, f in ob); c0 = -sum(f*v[1] for v, f in ob)
    ev = lambda v, z: v[0] @ z + v[1]
    n0 = mid(P, ((0,0,0,0),(1,0,0,0)))[0]
    keys = sorted(H)
    def get_ch(base): return 1 if base.startswith('a') else -1 if base.startswith('c') else 0
    pr = Prob(nz, Bc, bc)
    for b in SOS: pr.add(b)
    for k in keys:
        h = H[k]; m = h['m']; ch = get_ch(k[0])
        for x0 in (-6, -4, -2, 0, 2, 4, 6):
            O = h['C']*0.5 + (ch*mu - T*(1 + x0 - 1e-9))*h['G'] + T*math.exp(x0)*h['R']
            fac = 1.0 / (1.0 + math.exp(x0) + abs(x0)) / T
            pr.add(scaled('e', k[1], m, O*fac))
    res = None
    for rd in range(rounds + 1):
        kw = {} if res is None else dict(X=np.concatenate([res['X'], np.zeros(pr.off()[-1]-len(res['X']))]), z=res['z'], sig=res['sig'])
        res = run_live(pr, c, c0, iters=iters, tol=3e-6, every=100, lbl=f"{lbl}_r{rd}", **kw)
        z = res['z']; val = Ex @ z + const
        Kv = 2*ev(hop, z); Lv = 2*ev(L, z); Mv = 2*ev(M, z); need = 16*T/math.pi
        print(f"RESULT [{lbl}] extra={extra} T={T} mu={mu} a4={a4} rd={rd}: kappa={-res['primal']:.5f}/{-res['dual']:.5f} (need<{need:.5f}, diff={-res['primal']-need:+.5f}) K={Kv:.4f} L={Lv:.3f} M={Mv:.2f} a*={-Lv/Mv:.4f} Q*={Kv-Lv*Lv/Mv:.4f} n={2*val[n0]:.4f} t={time.time()-t0:.0f}s", flush=True)
        if rd == rounds: break
        for k in keys:
            h = H[k]; m = h['m']; ch = get_ch(k[0])
            G_ = (h['G'] @ val).reshape(m, m); R_ = (h['R'] @ val).reshape(m, m)
            e = 2e-4 * np.trace(G_ + R_) / m
            for x0 in (-2., 0., 2.):
                Z = tang(G_ + e*np.eye(m), R_ + e*np.eye(m), x0, 0)
                O = mblock(h['G'], h['C'], h['R'], m, T, mu, ch, Z, x0)
                pr.add(scaled('mt', k[1], m, O))

if __name__ == "__main__":
    main()
