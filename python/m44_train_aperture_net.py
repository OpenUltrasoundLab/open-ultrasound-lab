#!/usr/bin/env python3
# Open Ultrasound Lab -- https://openultrasoundlab.org
# Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
# If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
"""m44_train_aperture_net.py -- Module 44 (Open Ultrasound Lab): train the learned aperture-domain weight in PyTorch.

The same data model, data, network, initial weights, batches, optimizers and metrics as Part 1 of the Octave/MATLAB lab
matlab/m44_aperture_domain_mlp.m, so the two can be compared number by number:
  * data: broadband pulse-echo aperture data of a 32-element linear array (pitch lambda/2 at 5 MHz), plane-wave transmit
    at 0 degrees, Gaussian two-way pulse (5 MHz, 60 % -6 dB bandwidth), kerfless element directivity, 2D receive
    spreading, complex baseband channel data at 25 MHz, receive delay-and-sum by linear interpolation. 112 scenes of
    fully developed speckle (100 scatterers per mm^2) with lesions, bright points, incoherent clutter and noise;
    250 pixels per scene; scenes 1-96 for training (24,000 pixels), 97-112 for validation (4,000 pixels).
  * label t: fraction of a pixel's channel power that comes from scatterers inside the main lobe (|dx| < lambda z / 2D).
  * input: the 32 complex aperture samples with their overall phase and scale removed (64 real numbers).
  * network: 64-16-16-1, tanh hidden units, sigmoid output (1329 weights), cross-entropy loss, so p -> E[t | input].
  * training: Adam (learning rate 3e-3 decaying to 3e-4) and plain gradient descent (step 0.5), 30 epochs, batch 256.
The random numbers come from the Park-Miller generator of the Octave lab, so the data and the initial weights are the
same as in Octave to rounding; training runs in float64.

Usage:  python3 m44_train_aperture_net.py        (CPU, about 30 s; numpy and torch only)
        python3 m44_train_aperture_net.py --quick (8 scenes, to check that it runs)
Tested with Python 3.13, numpy 2.5.3 and torch 2.16.0 (CPU; about 30 s). If m44_weights.json from the Octave lab is in the current
folder, the script also compares its network with the Octave network on the saved check vectors.
"""
import json, math, os, sys, time
import numpy as np
import torch

torch.set_default_dtype(torch.float64)
torch.manual_seed(0)                       # nothing below draws from torch's generator; set for completeness
torch.use_deterministic_algorithms(True)
QUICK = '--quick' in sys.argv
t0 = time.time()

# ---------- 0. Park-Miller generator, block by block (exactly as in the Octave lab) ----------
MLCG, ALCG, BL = 2147483647, 16807, 4096
def first_block(seed):
    st = np.zeros(BL, dtype=np.int64); st[0] = seed
    for j in range(1, BL): st[j] = (ALCG * st[j - 1]) % MLCG
    return st
AB = pow(ALCG, BL, MLCG)
def mulmod(p, q):                          # p*q mod M without overflow (q is a vector)
    return ((p * (q // 65536)) % MLCG * 65536 + p * (q % 65536)) % MLCG
class Stream:
    def __init__(self, seed): self.st = first_block(seed)
    def blocks(self, nb):                  # nb blocks of 4096 uniforms, column by column as in Octave's U(:)
        out = np.empty(nb * BL)
        for b in range(nb): out[b * BL:(b + 1) * BL] = self.st / MLCG; self.st = mulmod(AB, self.st)
        return out
nrm = lambda u1, u2: np.sqrt(-2 * np.log(u1)) * np.cos(2 * np.pi * u2)    # Box-Muller, cos branch

# ---------- 1. geometry, pulse and scene model (mm, us, MHz) ----------
N, f0, c0 = 32, 5.0, 1.540; lam = c0 / f0; pit = lam / 2; D = N * pit
xe = (np.arange(1, N + 1) - (N + 1) / 2) * pit
bw = 0.6; sgT = 1 / (2 * np.pi * bw * f0 / (2 * np.sqrt(2 * np.log(2))))
fs = 25.0; sgs = sgT * fs; Jt = int(math.ceil(3.5 * sgs))
rho, sx0, sx1, sz0, sz1 = 100, -10.0, 10.0, 7.0, 17.0; Ssc = int(round(rho * (sx1 - sx0) * (sz1 - sz0)))
zr, nzDb = 13.0, -40.0
aCell = lambda z: (lam * z / D) * (np.sqrt(np.pi) * sgT * c0 / 2)
def sincf(v):
    small = np.abs(v) < 1e-9
    return small + (~small) * np.sin(np.pi * v) / (np.pi * v + small)
tl = [(z + math.hypot(e - x, z)) / c0 for z in (10, 16) for x in (-5, 5, 0) for e in (xe[0], xe[-1], 0)]
J2 = Jt + 2; tA = math.floor(min(tl) * fs - J2) / fs; Ks = int(math.ceil((max(tl) - tA) * fs)) + J2 + 2
gk = np.exp(-0.5 * (np.arange(-Jt, Jt + 1) / sgs) ** 2)
nPix, nSc, nScT = 250, 112, 96
if QUICK: nSc, nScT = 8, 6
nS = nSc * nPix; nTr = nScT * nPix; nVa = nS - nTr
X = np.zeros((2 * N, nS)); T = np.zeros(nS); CFv = np.zeros(nS); typ = np.zeros(nS, dtype=int)
nU = 64 + 6 * Ssc + 4 * nPix + 8 * N * Ks
rs = Stream(20261218)
for sc in range(nSc):
    Ub = rs.blocks(int(math.ceil(nU / BL)))
    r = np.concatenate(([np.nan], Ub[:64])); q = 64                     # r[1..64], 1-based as in Octave
    xs = sx0 + (sx1 - sx0) * Ub[q:q + Ssc]; zs = sz0 + (sz1 - sz0) * Ub[q + Ssc:q + 2 * Ssc]; q += 2 * Ssc
    a = (nrm(Ub[q:q + Ssc], Ub[q + Ssc:q + 2 * Ssc]) + 1j * nrm(Ub[q + 2 * Ssc:q + 3 * Ssc], Ub[q + 3 * Ssc:q + 4 * Ssc])) / np.sqrt(2); q += 4 * Ssc
    up = Ub[q:q + 4 * nPix].reshape(nPix, 4).T; q += 4 * nPix          # Octave reshape(.., 4, nPix): column ip = 4 consecutive numbers
    pts = []
    if r[1] < 0.75:                                                     # diffuse scene: lesions and sometimes bright points
        for j in range(1, int(math.floor(4 * r[2])) + 1):
            lx, lz, lr, lv = -6 + 12 * r[3 * j], 9 + 8 * r[3 * j + 1], 0.4 + 2.6 * r[3 * j + 2], r[12 + j]
            m = (lv >= 0.6) * 10 ** ((-20 + 26 * (lv - 0.6) / 0.4) / 20)
            a[np.hypot(xs - lx, zs - lz) < lr] *= m
        if r[16] < 0.5:
            for j in range(1, 1 + int(math.floor(3 * r[17])) + 1):
                pts.append([-4.5 + 9 * r[17 + 3 * j - 2], 10.5 + 5 * r[17 + 3 * j - 1], 5 + 25 * r[17 + 3 * j], r[40 + j]])
        fnear, typ0 = 0.2, 1
    else:                                                               # six bright points over weak speckle
        a = a * 10 ** (-(10 + 30 * r[2]) / 20)
        for j in range(1, 7): pts.append([-4.5 + 9 * r[2 + 3 * j - 2], 10.5 + 5 * r[2 + 3 * j - 1], 20, r[40 + j]])
        fnear, typ0 = 0.6, 3
    Lc = -30 + 40 * r[31] * (r[30] < 0.7) - 100 * (r[30] >= 0.7)
    keep = a != 0; xs, zs, a = xs[keep], zs[keep], a[keep]
    pts = np.array(pts).reshape(-1, 4); npt = len(pts)
    xs = np.concatenate([xs, pts[:, 0]]); zs = np.concatenate([zs, pts[:, 1]])
    a = np.concatenate([a, 10 ** (pts[:, 2] / 20) * np.sqrt(rho * aCell(pts[:, 1])) * np.exp(2j * np.pi * pts[:, 3])])
    isP = np.concatenate([np.zeros(len(a) - npt, bool), np.ones(npt, bool)])
    dx = xs[:, None] - xe[None, :]; R = np.sqrt(dx ** 2 + zs[:, None] ** 2); tau = (zs[:, None] + R) / c0
    Ur = (tau - tA) * fs; Cc = a[:, None] * sincf(pit * dx / R / lam) * zs[:, None] / R * np.sqrt(zr / R) * np.exp(-2j * np.pi * f0 * tau)
    KC = np.floor(Ur + 0.5).astype(np.int64)                            # Octave round (half away from zero; u > 0)
    IQ = np.zeros((Ks, N), complex)
    for pss in (0, 1):
        sel = isP == (pss == 1)
        for n in range(N):
            u, cc, kc = Ur[sel, n], Cc[sel, n], KC[sel, n]
            for j in range(-Jt, Jt + 1):
                k = kc + j; ok = (k >= 0) & (k <= Ks - 1); w = cc[ok] * np.exp(-0.5 * ((k[ok] - u[ok]) / sgs) ** 2)
                IQ[:, n] += np.bincount(k[ok], weights=w.real, minlength=Ks) + 1j * np.bincount(k[ok], weights=w.imag, minlength=Ks)
        if pss == 0: P0 = np.mean(np.abs(IQ) ** 2)
    V = Ub[q:q + 8 * N * Ks].reshape(8, N, Ks).transpose(2, 1, 0)         # Octave reshape(.., Ks, N, 8)
    W0 = nrm(V[:, :, 0], V[:, :, 1]) + 1j * nrm(V[:, :, 2], V[:, :, 3])
    cl = np.stack([np.convolve(W0[:, n], gk, mode='same') for n in range(N)], axis=1)
    cl = cl / np.sqrt(np.mean(np.abs(cl) ** 2))
    IQ = IQ + np.sqrt(P0) * (10 ** (Lc / 20) * cl + 10 ** (nzDb / 20) * (nrm(V[:, :, 4], V[:, :, 5]) + 1j * nrm(V[:, :, 6], V[:, :, 7])) / np.sqrt(2))
    IQf = IQ.flatten(order='F')
    for ip in range(nPix):
        s = sc * nPix + ip; u4 = np.concatenate(([np.nan], up[:, ip]))
        if npt > 0 and u4[1] < fnear:
            j = int(math.floor(npt * u4[2])); on = npt * u4[2] - math.floor(npt * u4[2]) < 0.5; zp = pts[j, 1] + 0.3 * (u4[4] - 0.5)
            xp = pts[j, 0] + (2 * u4[3] - 1) * (1.5 * 0.5 * lam * zp / D if on else 4)
            xp = min(5.0, max(-5.0, xp)); typ[s] = 2
        else:
            xp = -5 + 10 * u4[3]; zp = 10 + 6 * u4[4]; typ[s] = typ0
        tp = (zp + np.sqrt((xe - xp) ** 2 + zp ** 2)) / c0; u = (tp - tA) * fs; k = np.floor(u).astype(np.int64); fr = u - k
        ix = k + np.arange(N) * Ks; em = np.exp(2j * np.pi * f0 * tp); y = ((1 - fr) * IQf[ix] + fr * IQf[ix + 1]) * em
        dl = 0.5 * lam * zp / D; on = (np.abs(xs - xp) < dl) & (np.abs(zs - zp) < 0.6)
        uo, kc = Ur[on], KC[on]
        g = (1 - fr) * np.exp(-0.5 * ((k - uo) / sgs) ** 2) * (np.abs(k - kc) <= Jt) + fr * np.exp(-0.5 * ((k + 1 - uo) / sgs) ** 2) * (np.abs(k + 1 - kc) <= Jt)
        yon = (Cc[on] * g).sum(axis=0) * em
        T[s] = min(1.0, np.sum(np.abs(yon) ** 2) / np.sum(np.abs(y) ** 2)); CFv[s] = abs(y.sum()) ** 2 / (N * np.sum(np.abs(y) ** 2))
        yt = y * np.exp(-1j * np.angle(y.sum())) / np.linalg.norm(y); X[:, s] = np.concatenate([yt.real, yt.imag])
print(f'Part 1: {nS} pixels from {nSc} scenes simulated in {time.time() - t0:.1f} s ({Ssc} scatterers per scene, {Ks} samples x {N} elements)')
print(f'  mean target t = {T.mean():.3f} (speckle pixels {T[typ == 1].mean():.3f}, pixels near bright points {T[typ == 2].mean():.3f}, pixels over weak speckle {T[typ == 3].mean():.3f})')
Xtr, Ttr, Xva, Tva, CFva = X[:, :nTr], T[:nTr], X[:, nTr:], T[nTr:], CFv[nTr:]

# ---------- 2. the network, initial weights (Park-Miller, as in Octave), Adam and plain gradient descent ----------
nH = 16; nP = nH * 2 * N + nH + nH * nH + nH + nH + 1
r0 = rs.blocks(int(math.ceil(nP / BL)))[:nP]
th0 = 2 * r0 - 1
i1 = nH * 2 * N; i2 = i1 + nH; i3 = i2 + nH * nH; i4 = i3 + nH; i5 = i4 + nH
th0[:i1] *= math.sqrt(3 / (2 * N)); th0[i2:i3] *= math.sqrt(3 / nH); th0[i1:i2] = 0; th0[i3:i4] = 0; th0[i4:i5] *= math.sqrt(3 / nH); th0[-1] = -2
class Net(torch.nn.Module):
    def __init__(self, th):
        super().__init__()
        self.l1 = torch.nn.Linear(2 * N, nH); self.l2 = torch.nn.Linear(nH, nH); self.l3 = torch.nn.Linear(nH, 1)
        with torch.no_grad():                                           # Octave th = [W1(:); b1; W2(:); b2; w3; b3], column-major
            self.l1.weight.copy_(torch.tensor(th[:i1].reshape(nH, 2 * N, order='F'))); self.l1.bias.copy_(torch.tensor(th[i1:i2]))
            self.l2.weight.copy_(torch.tensor(th[i2:i3].reshape(nH, nH, order='F'))); self.l2.bias.copy_(torch.tensor(th[i3:i4]))
            self.l3.weight.copy_(torch.tensor(th[i4:i5]).reshape(1, nH)); self.l3.bias.copy_(torch.tensor(th[-1:]))
    def logit(self, x): return self.l3(torch.tanh(self.l2(torch.tanh(self.l1(x))))).squeeze(-1)
    def forward(self, x): return torch.sigmoid(self.logit(x))
bce = lambda p, t: float(-np.mean(t * np.log(np.maximum(p, 1e-12)) + (1 - t) * np.log(np.maximum(1 - p, 1e-12))))
xtr = torch.tensor(Xtr.T); ttr = torch.tensor(Ttr); xva = torch.tensor(Xva.T)
nb, nEp = 256, 30; ipe = nTr // nb; nIt = nEp * ipe; perm = (np.arange(nIt * nb, dtype=np.int64) * 7919) % nTr   # deterministic batches
nets, hist = {}, {}
for opt in ('adam', 'gd'):
    net = Net(th0); h = []
    o = torch.optim.Adam(net.parameters(), lr=3e-3, betas=(0.9, 0.999), eps=1e-8) if opt == 'adam' else torch.optim.SGD(net.parameters(), lr=0.5)
    for it in range(1, nIt + 1):
        bi = torch.tensor(perm[(it - 1) * nb:it * nb])
        if opt == 'adam':
            for gp in o.param_groups: gp['lr'] = 3e-3 * 0.1 ** (it / nIt)
        o.zero_grad(); loss = torch.nn.functional.binary_cross_entropy_with_logits(net.logit(xtr[bi]), ttr[bi]); loss.backward(); o.step()
        if it % ipe == 0:
            with torch.no_grad(): h.append(bce(net(xva).numpy(), Tva))
    nets[opt], hist[opt] = net, h
# gradient check: autograd against central differences on 5 coordinates, at the final Adam weights
net = nets['adam']; ps = list(net.parameters()); xb, tb = xtr[:64], ttr[:64]
net.zero_grad(); torch.nn.functional.binary_cross_entropy_with_logits(net.logit(xb), tb).backward()
flat = lambda: torch.cat([p.detach().flatten() for p in [net.l1.weight.T, net.l1.bias, net.l2.weight.T, net.l2.bias, net.l3.weight, net.l3.bias]])
gflat = torch.cat([g.flatten() for g in [net.l1.weight.grad.T, net.l1.bias.grad, net.l2.weight.grad.T, net.l2.bias.grad, net.l3.weight.grad, net.l3.bias.grad]])
def loss_at(th):
    n2 = Net(th.numpy())
    with torch.no_grad(): return float(torch.nn.functional.binary_cross_entropy_with_logits(n2.logit(xb), tb))
th = flat(); gerr = 0.0
for j in [3, 700, 1030, 1290, nP]:                                     # the Octave lab's coordinates (1-based)
    e = torch.zeros(nP); e[j - 1] = 1e-5
    num = (loss_at(th + e) - loss_at(th - e)) / 2e-5; gerr = max(gerr, abs(num - float(gflat[j - 1])) / max(1e-8, abs(float(gflat[j - 1]))))
with torch.no_grad(): pA = nets['adam'](xva).numpy(); pG = nets['gd'](xva).numpy()
rms = lambda a, b: math.sqrt(np.mean((a - b) ** 2))
print(f"Network: {nP} weights. Validation cross-entropy after {nEp} epochs: Adam {hist['adam'][-1]:.4f}, plain gradient descent {hist['gd'][-1]:.4f}")
print(f'  (cross-entropy of the best constant {bce(np.full(nVa, Ttr.mean()), Tva):.4f}; of the target itself {bce(np.clip(Tva, 1e-12, 1 - 1e-12), Tva):.4f})')
print(f'Gradient check (5 coordinates): max relative difference {gerr:.1e}')
print(f'rms error against the target t on {nVa} validation examples: network (Adam) {rms(pA, Tva):.3f}, network (GD) {rms(pG, Tva):.3f}, CF {rms(CFva, Tva):.3f}, constant {Tva.std():.3f}')
tv = typ[nTr:]
print(f'  speckle pixels: network {rms(pA[tv == 1], Tva[tv == 1]):.3f}, CF {rms(CFva[tv == 1], Tva[tv == 1]):.3f};  pixels near bright points: network {rms(pA[tv == 2], Tva[tv == 2]):.3f}, CF {rms(CFva[tv == 2], Tva[tv == 2]):.3f}')
if os.path.exists('m44_weights.json') and not QUICK:
    Wo = {k: np.array(v) for k, v in json.load(open('m44_weights.json'))['d1'].items() if k in ('W1', 'b1', 'W2', 'b2', 'w3', 'b3', 'check_in')}
    oct_net = lambda Xc: 1 / (1 + np.exp(-(Wo['b3'] + Wo['w3'] @ np.tanh(Wo['W2'] @ np.tanh(Wo['W1'] @ Xc + Wo['b1'][:, None]) + Wo['b2'][:, None]))))
    with torch.no_grad(): pc = nets['adam'](torch.tensor(Wo['check_in'])).numpy()
    print(f"Octave network (m44_weights.json) vs this PyTorch network: max |difference| {np.max(np.abs(oct_net(Wo['check_in'].T) - pc)):.1e} on the 5 check vectors, "
          f"{np.max(np.abs(oct_net(Xva) - pA)):.1e} on the {nVa} validation pixels")
W = nets['adam']; to = lambda t: t.detach().numpy().round(9).tolist()
json.dump({'d1': {'W1': to(W.l1.weight), 'b1': to(W.l1.bias), 'W2': to(W.l2.weight), 'b2': to(W.l2.bias), 'w3': to(W.l3.weight[0]), 'b3': float(W.l3.bias.detach()[0])}},
          open('m44_weights_torch.json', 'w'), separators=(',', ':'))
print(f'Saved m44_weights_torch.json. Total time {time.time() - t0:.1f} s (torch {torch.__version__}, numpy {np.__version__})')
