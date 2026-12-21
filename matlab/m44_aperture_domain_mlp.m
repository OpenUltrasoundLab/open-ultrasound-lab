% m44_aperture_domain_mlp.m -- Module 44: a learned aperture-domain weight, and how the loss decides the estimate
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Open Ultrasound Lab. Base MATLAB / GNU Octave, no toolboxes, anonymous functions only.
% Part 1: simulate broadband pulse-echo aperture data of a 32-element linear array (pitch lambda/2 at 5 MHz):
%         plane-wave transmit at 0 degrees, Gaussian two-way pulse (5 MHz, 60 % -6 dB fractional bandwidth),
%         kerfless element directivity, 2D receive spreading, complex baseband channel data at 25 MHz, receive
%         delay-and-sum by linear interpolation. Scenes: fully developed speckle (complex Gaussian scatterers,
%         100 per mm^2, 12 to 20 per resolution cell) with anechoic and hypo/hyperechoic lesions, bright points over
%         speckle or over weak speckle, incoherent reverberation clutter (band-limited like the pulse) and noise.
%         Label each pixel with the fraction of its channel power that comes from scatterers inside the main lobe (t).
%         Train a 64-16-16-1 network that maps the normalized aperture vector to a gain p in [0, 1], with Adam and
%         with plain gradient descent (Module 14, Section 14.3), and compare its error with the coherence factor (CF),
%         a hand-made estimate of the same quantity. Training and validation pixels come from different scenes.
% Part 2: despeckling. Correlated, fully developed speckle (complex Gaussian scatterers on a lambda/4 grid convolved
%         with a Gaussian pulse-echo PSF, -6 dB widths 0.85 mm lateral x 0.23 mm axial) and a two-level prior
%         (background 1, lesion 0.5). Each 15 x 15-pixel patch (1.16 mm square) is summarized by its nine 5 x 5 block
%         means. Train 9-8-1 networks with three losses (MSE, MSE of the logarithm, absolute error), against clean
%         targets and against speckled targets (the pixel in an independent speckle realization, as in Noise2Noise),
%         and compare each with its closed-form estimator, which treats the patch mean as K_eff independent looks.
% The script saves m44_weights.json (weights and check vectors) in the current folder. The networks of
% Demos 44.2, 44.3 and 44.6 are the ones this script produces in GNU Octave 8.4. A PyTorch version of Part 1
% (same data, same network, same metrics) is python/m44_train_aperture_net.py.
clear; clc; tic;
%% 0. Random numbers that are the same in MATLAB and Octave: Park-Miller generator, exact in doubles
Mlcg = 2147483647; Alcg = 16807; Bl = 4096;
mulmod = @(p, q) mod(mod(p*floor(q/65536), Mlcg)*65536 + p*mod(q, 65536), Mlcg);  % p*q mod M without overflow
st = zeros(Bl, 1); st(1) = 20261218; for j = 2:Bl, st(j) = mod(Alcg*st(j-1), Mlcg); end   % B consecutive states
AB = 1; for j = 1:Bl, AB = mod(Alcg*AB, Mlcg); end                                       % multiplier a^B mod M
nrm = @(u1, u2) sqrt(-2*log(u1)).*cos(2*pi*u2);                                          % Box-Muller (cos branch)
%% 1. Geometry, pulse and scene model (lengths in mm, times in us, frequencies in MHz)
N = 32; f0 = 5; c0 = 1.540; lam = c0/f0; pit = lam/2; D = N*pit;   % 32 elements at lambda/2: D = 4.93 mm
xe = ((1:N) - (N + 1)/2)*pit;                                      % element positions (row vector)
bw = 0.6; sgT = 1/(2*pi*bw*f0/(2*sqrt(2*log(2))));                  % Gaussian envelope sigma (us) for 60 % bandwidth
fs = 25; sgs = sgT*fs; Jt = ceil(3.5*sgs);                         % baseband sampling (MHz), envelope sigma and half-length in samples
rho = 100; sx0 = -10; sx1 = 10; sz0 = 7; sz1 = 17; Ssc = round(rho*(sx1 - sx0)*(sz1 - sz0));   % scatterers per mm^2, scene box, count
zr = 13; nzDb = -40;                                               % reference depth of the 2D spreading sqrt(zr/r); noise level
aCell = @(z) (lam*z/D)*(sqrt(pi)*sgT*c0/2);                        % effective area of the intensity PSF (mm^2)
sincf = @(v) (abs(v) < 1e-9) + (abs(v) >= 1e-9).*sin(pi*v)./(pi*v + (abs(v) < 1e-9));
% time window of the pixel region x in [-5, 5], z in [10, 16] (as in the page)
tl = []; for z = [10 16], for x = [-5 5 0], for e = [xe(1) xe(N) 0], tl(end+1) = (z + hypot(e - x, z))/c0; end, end, end
J2 = Jt + 2; tA = floor(min(tl)*fs - J2)/fs; Ks = ceil((max(tl) - tA)*fs) + J2 + 2;
gk = exp(-0.5*((-Jt:Jt)'/sgs).^2);                                 % envelope on the sample grid (clutter filter)
nPix = 250; nSc = 112; nScT = 96;                                  % pixels per scene; scenes (96 for training, 16 for validation)
nS = nSc*nPix; nTr = nScT*nPix; nVa = nS - nTr;
X = zeros(2*N, nS); T = zeros(1, nS); CFv = zeros(1, nS); typ = zeros(1, nS);
nU = 64 + 6*Ssc + 4*nPix + 8*N*Ks;                                 % uniforms per scene
for sc = 1:nSc
  nb = ceil(nU/Bl); Ub = zeros(Bl, nb); for b = 1:nb, Ub(:, b) = st; st = mulmod(AB, st); end; Ub = Ub(:)/Mlcg;
  r = Ub(1:64); q = 64;
  xs = sx0 + (sx1 - sx0)*Ub(q + (1:Ssc)); zs = sz0 + (sz1 - sz0)*Ub(q + Ssc + (1:Ssc)); q = q + 2*Ssc;
  a = (nrm(Ub(q + (1:Ssc)), Ub(q + Ssc + (1:Ssc))) + 1i*nrm(Ub(q + 2*Ssc + (1:Ssc)), Ub(q + 3*Ssc + (1:Ssc))))/sqrt(2); q = q + 4*Ssc;
  up = reshape(Ub(q + (1:4*nPix)), 4, nPix); q = q + 4*nPix;
  pts = zeros(0, 4);                                               % bright points: x, z, power re speckle (dB), phase
  if r(1) < 0.75                                                   % diffuse scene: lesions and sometimes bright points
    for j = 1:floor(4*r(2))
      lx = -6 + 12*r(3*j); lz = 9 + 8*r(3*j + 1); lr = 0.4 + 2.6*r(3*j + 2); lv = r(12 + j);
      m = (lv >= 0.6)*10^((-20 + 26*(lv - 0.6)/0.4)/20);           % 60 % anechoic, else -20 to +6 dB
      in = hypot(xs - lx, zs - lz) < lr; a(in) = a(in)*m;
    end
    if r(16) < 0.5, for j = 1:1 + floor(3*r(17)), pts(j, :) = [-4.5 + 9*r(17 + 3*j - 2), 10.5 + 5*r(17 + 3*j - 1), 5 + 25*r(17 + 3*j), r(40 + j)]; end, end
    fnear = 0.2; typ0 = 1;
  else                                                             % six bright points over weak speckle
    a = a*10^(-(10 + 30*r(2))/20);
    for j = 1:6, pts(j, :) = [-4.5 + 9*r(2 + 3*j - 2), 10.5 + 5*r(2 + 3*j - 1), 20, r(40 + j)]; end
    fnear = 0.6; typ0 = 3;
  end
  Lc = -30 + 40*r(31)*(r(30) < 0.7) - 100*(r(30) >= 0.7);         % clutter level, dB re speckle channel power (off in 30 %)
  keep = a ~= 0; xs = xs(keep); zs = zs(keep); a = a(keep);
  np = size(pts, 1); xs = [xs; pts(:, 1)]; zs = [zs; pts(:, 2)];
  a = [a; 10.^(pts(:, 3)/20).*sqrt(rho*aCell(pts(:, 2))).*exp(2i*pi*pts(:, 4))]; isP = [false(numel(a) - np, 1); true(np, 1)];
  % channel data: baseband IQ(k, n) = sum_s a_s d_sn exp(-2i pi f0 tau_sn) g(t_k - tau_sn), |k - round(u_sn)| <= Jt
  Ur = zeros(numel(a), N); Cc = Ur;                                % sample position u and coefficient of every scatterer and element
  for n = 1:N
    dx = xs - xe(n); R = sqrt(dx.^2 + zs.^2); tau = (zs + R)/c0;
    Ur(:, n) = (tau - tA)*fs; Cc(:, n) = a.*sincf(pit*dx./R/lam).*zs./R.*sqrt(zr./R).*exp(-2i*pi*f0*tau);
  end
  IQ = zeros(Ks, N);
  for pass = 1:2                                                   % speckle first (its power sets the clutter level), then points
    sel = isP == (pass == 2);
    for n = 1:N
      u = Ur(sel, n); cc = Cc(sel, n); kc = round(u);
      for j = -Jt:Jt
        k = kc + j; ok = k >= 0 & k <= Ks - 1; w = cc(ok).*exp(-0.5*((k(ok) - u(ok))/sgs).^2);
        IQ(:, n) = IQ(:, n) + accumarray(k(ok) + 1, real(w), [Ks 1]) + 1i*accumarray(k(ok) + 1, imag(w), [Ks 1]);
      end
    end
    if pass == 1, P0 = mean(abs(IQ(:)).^2); end
  end
  V = reshape(Ub(q + (1:8*N*Ks)), Ks, N, 8);
  cl = conv2(nrm(V(:, :, 1), V(:, :, 2)) + 1i*nrm(V(:, :, 3), V(:, :, 4)), gk, 'same');   % clutter: white, filtered by the pulse envelope
  cl = cl/sqrt(mean(abs(cl(:)).^2));
  IQ = IQ + sqrt(P0)*(10^(Lc/20)*cl + 10^(nzDb/20)*(nrm(V(:, :, 5), V(:, :, 6)) + 1i*nrm(V(:, :, 7), V(:, :, 8)))/sqrt(2));
  % pixels: near a bright point (on or off axis) or anywhere in x [-5, 5], z [10, 16]
  for ip = 1:nPix
    s = (sc - 1)*nPix + ip; u4 = up(:, ip);
    if np > 0 && u4(1) < fnear
      j = 1 + floor(np*u4(2)); on = np*u4(2) - floor(np*u4(2)) < 0.5; zp = pts(j, 2) + 0.3*(u4(4) - 0.5);
      if on, xp = pts(j, 1) + (2*u4(3) - 1)*1.5*0.5*lam*zp/D; else, xp = pts(j, 1) + (2*u4(3) - 1)*4; end
      xp = min(5, max(-5, xp)); typ(s) = 2;
    else
      xp = -5 + 10*u4(3); zp = 10 + 6*u4(4); typ(s) = typ0;
    end
    tau = (zp + sqrt((xe - xp).^2 + zp^2))/c0; u = (tau - tA)*fs; k = floor(u); fr = u - k; ix = k + 1 + (0:N - 1)*Ks;
    em = exp(2i*pi*f0*tau); y = (((1 - fr).*IQ(ix) + fr.*IQ(ix + 1)).*em).';
    del = 0.5*lam*zp/D; on = abs(xs - xp) < del & abs(zs - zp) < 0.6;    % scatterers in the main lobe (window 0.6 mm in depth)
    uo = Ur(on, :); kc = round(uo); kk = repmat(k, nnz(on), 1);
    g = (1 - fr).*exp(-0.5*((kk - uo)/sgs).^2).*(abs(kk - kc) <= Jt) + fr.*exp(-0.5*((kk + 1 - uo)/sgs).^2).*(abs(kk + 1 - kc) <= Jt);
    yon = (sum(Cc(on, :).*g, 1).*em).';
    T(s) = min(1, sum(abs(yon).^2)/sum(abs(y).^2)); CFv(s) = abs(sum(y))^2/(N*sum(abs(y).^2));
    yt = y*exp(-1i*angle(sum(y)))/norm(y); X(:, s) = [real(yt); imag(yt)];
  end
end
fprintf('Part 1: %d pixels from %d scenes simulated in %.1f s (%d scatterers per scene, %d samples x %d elements)\n', nS, nSc, toc, Ssc, Ks, N);
fprintf('  mean target t = %.3f (speckle pixels %.3f, pixels near bright points %.3f, pixels over weak speckle %.3f)\n', mean(T), mean(T(typ == 1)), mean(T(typ == 2)), mean(T(typ == 3)));
Xtr = X(:, 1:nTr); Ttr = T(1:nTr); Xva = X(:, nTr+1:end); Tva = T(nTr+1:end); CFva = CFv(nTr+1:end);
%% 2. The network, its loss and its gradient (backpropagation written out)
sig = @(a) 1./(1 + exp(-a));
nH = 16; nP = nH*2*N + nH + nH*nH + nH + nH + 1;
unpack = @(th) deal(reshape(th(1:nH*2*N), nH, 2*N), th(nH*2*N + (1:nH)), reshape(th(nH*2*N + nH + (1:nH*nH)), nH, nH), ...
  th(nH*2*N + nH + nH*nH + (1:nH)), th(nH*2*N + 2*nH + nH*nH + (1:nH))', th(end));
fwd = @(th, Xb) sig(th(end) + th(nH*2*N + 2*nH + nH*nH + (1:nH))'*tanh(reshape(th(nH*2*N + nH + (1:nH*nH)), nH, nH)* ...
  tanh(reshape(th(1:nH*2*N), nH, 2*N)*Xb + th(nH*2*N + (1:nH))) + th(nH*2*N + nH + nH*nH + (1:nH))));
bce = @(p, t) -mean(t.*log(max(p, 1e-12)) + (1 - t).*log(max(1 - p, 1e-12)));
% initial weights (scaled uniform), the same for both optimizers
r0 = zeros(Bl, ceil(nP/Bl)); for b = 1:size(r0, 2), r0(:, b) = st; st = mulmod(AB, st); end; r0 = r0(:)/Mlcg;
th0 = (2*r0(1:nP) - 1); th0(1:nH*2*N) = th0(1:nH*2*N)*sqrt(3/(2*N)); th0(nH*2*N + nH + (1:nH*nH)) = th0(nH*2*N + nH + (1:nH*nH))*sqrt(3/nH);
th0(nH*2*N + (1:nH)) = 0; th0(nH*2*N + nH + nH*nH + (1:nH)) = 0; th0(nH*2*N + 2*nH + nH*nH + (1:nH)) = th0(nH*2*N + 2*nH + nH*nH + (1:nH))*sqrt(3/nH); th0(end) = -2;
nb = 256; nEp = 30; nIt = nEp*floor(nTr/nb); perm = mod((0:nIt*nb - 1)*7919, nTr) + 1;   % deterministic batches
for opt = 1:2   % 1 = Adam, 2 = plain gradient descent
  th = th0; m1 = 0*th; v1 = 0*th; hist = zeros(1, nEp);
  for it = 1:nIt
    bi = perm((it - 1)*nb + (1:nb)); Xb = Xtr(:, bi); tb = Ttr(bi);
    [W1, b1, W2, b2, w3, b3] = unpack(th);
    h1 = tanh(W1*Xb + b1); h2 = tanh(W2*h1 + b2); p = sig(w3*h2 + b3);
    dz = (p - tb)/nb;                                         % d(loss)/d(output pre-activation), cross-entropy + sigmoid
    gw3 = dz*h2'; gb3 = sum(dz); d2 = (w3'*dz).*(1 - h2.^2);
    gW2 = d2*h1'; gb2 = sum(d2, 2); d1 = (W2'*d2).*(1 - h1.^2);
    gW1 = d1*Xb'; gb1 = sum(d1, 2);
    g = [gW1(:); gb1; gW2(:); gb2; gw3(:); gb3];
    if opt == 1
      lr = 3e-3*(0.1^(it/nIt)); m1 = 0.9*m1 + 0.1*g; v1 = 0.999*v1 + 0.001*g.^2;
      th = th - lr*(m1/(1 - 0.9^it))./(sqrt(v1/(1 - 0.999^it)) + 1e-8);
    else
      th = th - 0.5*g;                                         % plain gradient descent, fixed step 0.5
    end
    if mod(it, floor(nTr/nb)) == 0, hist(it/floor(nTr/nb)) = bce(fwd(th, Xva), Tva); end
  end
  if opt == 1, thA = th; hA = hist; else, thG = th; hG = hist; end
end
% gradient check of the backpropagation at the final Adam weights (central differences, 5 random coordinates)
Xb = Xtr(:, 1:64); tb = Ttr(1:64); [W1, b1, W2, b2, w3, b3] = unpack(thA);
h1 = tanh(W1*Xb + b1); h2 = tanh(W2*h1 + b2); p = sig(w3*h2 + b3); dz = (p - tb)/64; gw3 = dz*h2'; gb3 = sum(dz);
d2 = (w3'*dz).*(1 - h2.^2); gW2 = d2*h1'; gb2 = sum(d2, 2); d1 = (W2'*d2).*(1 - h1.^2); g = [reshape(d1*Xb', [], 1); sum(d1, 2); gW2(:); gb2; gw3(:); gb3];
ci = [3 700 1030 1290 nP]; gerr = 0;
for j = ci, e = zeros(nP, 1); e(j) = 1e-5; gerr = max(gerr, abs((bce(fwd(thA + e, Xb), tb) - bce(fwd(thA - e, Xb), tb))/2e-5 - g(j))/max(1e-8, abs(g(j)))); end
pA = fwd(thA, Xva); pG = fwd(thG, Xva);
fprintf('Network: %d weights. Validation cross-entropy after %d epochs: Adam %.4f, plain gradient descent %.4f\n', nP, nEp, hA(end), hG(end));
fprintf('  (cross-entropy of the best constant %.4f; of the target itself %.4f)\n', bce(mean(Ttr)*ones(1, nVa), Tva), bce(min(max(Tva, 1e-12), 1 - 1e-12), Tva));
fprintf('Gradient check (5 coordinates): max relative difference %.1e\n', gerr);
fprintf('rms error against the target t on %d validation examples: network (Adam) %.3f, network (GD) %.3f, CF %.3f, constant %.3f\n', ...
  nVa, sqrt(mean((pA - Tva).^2)), sqrt(mean((pG - Tva).^2)), sqrt(mean((CFva - Tva).^2)), std(Tva, 1));
tv = typ(nTr+1:end);
fprintf('  speckle pixels: network %.3f, CF %.3f;  pixels near bright points: network %.3f, CF %.3f\n', sqrt(mean((pA(tv == 1) - Tva(tv == 1)).^2)), ...
  sqrt(mean((CFva(tv == 1) - Tva(tv == 1)).^2)), sqrt(mean((pA(tv == 2) - Tva(tv == 2)).^2)), sqrt(mean((CFva(tv == 2) - Tva(tv == 2)).^2)));
figure(1); clf; subplot(1, 2, 1); plot(1:nEp, hA, 'o-', 1:nEp, hG, 's-'); xlabel('epoch'); ylabel('validation cross-entropy'); legend('Adam', 'gradient descent'); grid on;
subplot(1, 2, 2); plot(Tva, pA, '.', Tva, CFva, '.', [0 1], [0 1], 'k--'); xlabel('target t (on-axis power fraction)'); ylabel('estimate'); legend('network', 'CF', 'location', 'northwest'); axis([0 1 0 1]); grid on;
%% 3. Part 2: the loss decides the estimate (despeckling with three losses, clean or speckled targets)
% Correlated, fully developed speckle: complex Gaussian scatterers on a lambda/4 grid (one per pixel, many per
% resolution cell) weighted by the echogenicity x, convolved with a separable Gaussian pulse-echo PSF whose -6 dB
% amplitude widths are 0.85 mm laterally and 0.23 mm axially (the grain of Demo 44.3 at 5 MHz). Intensity |a|^2 has
% mean x. A patch of 15 x 15 pixels (1.16 mm square: about 1.4 grains wide and 5 grains tall) is summarized by its
% nine 5 x 5 block means: those are the network inputs. Each training patch is homogeneous (background 1 or lesion cl2).
K = 9; cl2 = 0.5; pc = 0.3; nD = 30000; nDv = 6000; nA = nD + nDv;
dp = lam/4; bs = 5; npx = 3*bs; psfW = [0.85 0.23];                    % pixel (mm), block side, patch side (pixels), PSF -6 dB widths (mm)
sgx = psfW(1)/(2*sqrt(2*log(2)))/dp; sgz = psfW(2)/(2*sqrt(2*log(2)))/dp;   % Gaussian sigmas of the amplitude PSF (pixels)
Hx = ceil(3*sgx); Hz = ceil(3*sgz); hx = exp(-0.5*((-Hx:Hx)/sgx).^2); hz = exp(-0.5*((-Hz:Hz)'/sgz).^2);
gn = sqrt(sum(hx.^2)*sum(hz.^2));                                     % so that E|a|^2 = x
% effective number of independent looks of the patch mean: K_eff = n^4 / sum_pq rho_I(p - q), rho_I = |amplitude correlation|^2
Rx = conv(hx, hx); Rx = (Rx/max(Rx)).^2; Rz = conv(hz', hz'); Rz = (Rz/max(Rz)).^2; dd = -(npx - 1):(npx - 1);
rhoI = @(R, H) (abs(dd) <= 2*H).*R(min(max(2*H + 1 + dd, 1), 4*H + 1));   % zero beyond the support
Keff = npx^4/(sum((npx - abs(dd)).*rhoI(Rx, Hx))*sum((npx - abs(dd)).*rhoI(Rz, Hz)));
st(1) = 1001458774; for j = 2:Bl, st(j) = mod(Alcg*st(j-1), Mlcg); end   % own seed, independent of Part 1
nb2 = ceil(2*nA/Bl); U = zeros(Bl, nb2); for b = 1:nb2, U(:, b) = st; st = mulmod(AB, st); end; U = U(:)/Mlcg;
xcl = 1 + (cl2 - 1)*(U(1:nA)' < pc);                                 % true echogenicity (1 or 0.5) of each patch
xsp = -log(U(nA + (1:nA)))'.*xcl;                                    % speckled target: the centre pixel in an independent realization (exponential, mean x)
% speckle fields, 1000 patches at a time: a 20 x 50 grid of patches, 5 rows and 15 columns apart (nearly independent)
pr = 20; pq = 50; sr = npx + 5; sq = npx + 15; nCh = nA/(pr*pq); Y = zeros(K, nA); snr1 = 0;
for ch = 1:nCh
  nr = pr*sr + 2*Hz; nq = pq*sq + 2*Hx; nu = 2*nr*nq;
  nb = ceil(nu/Bl); Ub = zeros(Bl, nb); for b = 1:nb, Ub(:, b) = st; st = mulmod(AB, st); end; Ub = Ub(1:nu)/Mlcg;
  F = reshape(sqrt(-log(Ub(1:2:end))).*exp(2i*pi*Ub(2:2:end)), nr, nq);   % complex Gaussian, E|F|^2 = 1 (Box-Muller, both branches)
  I = abs(conv2(hz, hx, F, 'valid')/gn).^2;                                % intensity, pr*sr x pq*sq
  if ch == 1, A = sqrt(I(:)); snr1 = mean(A)/std(A); end
  I4 = reshape(I, sr, pr, sq, pq); I4 = I4(1:npx, :, 1:npx, :);          % rows within patch, patch row, columns within patch, patch column
  Bm = mean(mean(reshape(I4, bs, 3, pr, bs, 3, pq), 1), 4);               % block means: 1 x a x pr x 1 x b x pq
  Bm = permute(reshape(Bm, 3, pr, 3, pq), [3 1 2 4]);                     % b (column block, fastest), a (row block), patch row, patch column
  idx = (ch - 1)*pr*pq + (1:pr*pq); Y(:, idx) = reshape(Bm, K, []).*xcl(idx);
end
Sd = Keff*mean(Y, 1); Pc = 1./(1 + (1 - pc)/pc*cl2^Keff*exp(-Sd*(1 - 1/cl2)));  % (44.13) with K_eff looks: approximate (gamma law with matched moments)
eg = exp(-0.5772156649);                                             % exp(E[log u]) for u ~ Exp(1)
med = zeros(1, nA); for i = 1:nA, lo = 0; hi = 20; for it = 1:60, m = (lo + hi)/2; if Pc(i)*(1 - exp(-m/cl2)) + (1 - Pc(i))*(1 - exp(-m)) < 0.5, lo = m; else, hi = m; end, end, med(i) = m; end
est.clean.mse = 1 + (cl2 - 1)*Pc; est.clean.mae = 1 + (cl2 - 1)*(Pc > 0.5); est.clean.logmse = cl2.^Pc;      % closed-form estimators (44.14)
est.speckled.mse = est.clean.mse; est.speckled.mae = med; est.speckled.logmse = eg*cl2.^Pc;
losses = {'mse', 'logmse', 'mae'}; tgts = {'clean', 'speckled'}; nh2 = 8; np2 = nh2*K + nh2 + nh2 + 1; D2 = struct('clean', struct(), 'speckled', struct());
f2 = @(th, Yb) th(end) + th(nh2*K + nh2 + (1:nh2))'*tanh(reshape(th(1:nh2*K), nh2, K)*Yb + th(nh2*K + (1:nh2)));  % output = log of the estimate
Ytr = Y(:, 1:nD); Yva = Y(:, nD+1:end); xva = xcl(nD+1:end);
fprintf('\nPart 2: %d patches of %d x %d pixels (%.2f mm square, pixel lambda/4 = %.3f mm), nine %d x %d block means each; lesion level %.2f (%.1f dB), prior %.1f\n', nD, npx, npx, npx*dp, dp, bs, bs, cl2, 10*log10(cl2), pc);
fprintf('  PSF -6 dB widths %.2f x %.2f mm (sigma %.2f x %.2f pixels); single-pixel envelope SNR %.3f (Rayleigh 1.913); K_eff of the patch mean %.3f\n', psfW, sgx, sgz, snr1, Keff);
fprintf('  patch-mean intensity on background patches: mean %.4f, variance %.4f (gamma with K_eff: 1, %.4f)\n', mean(mean(Y(:, xcl == 1), 1)), var(mean(Y(:, xcl == 1), 1)), 1/Keff);
fprintf('%-18s %24s %24s %18s %14s %22s\n', 'target, loss', 'mean on background', 'mean on lesion', 'in between', 'rms to formula', 'val. loss net/formula');
lossf = struct('mse', @(f, t) mean((f - t).^2), 'logmse', @(f, t) mean((log(f) - log(t)).^2), 'mae', @(f, t) mean(abs(f - t)));
r0 = zeros(Bl, 1); r0(:) = st; st = mulmod(AB, st); th20 = (2*r0(1:np2)/Mlcg - 1)*0.5; th20(end) = 0;
for T2 = 1:2
  if T2 == 1, xtr = xcl(1:nD); else, xtr = xsp(1:nD); end
  for L = 1:3
    th = th20; m1 = 0*th; v1 = 0*th; nI2 = 4000;
    for it = 1:nI2
      bi = mod((it - 1)*512 + (0:511)*13, nD) + 1; Yb = Ytr(:, bi); xb = xtr(bi);
      A1 = reshape(th(1:nh2*K), nh2, K); h = tanh(A1*Yb + th(nh2*K + (1:nh2))); zo = th(end) + th(nh2*K + nh2 + (1:nh2))'*h; xh = exp(zo);
      switch losses{L}
        case 'mse', dz = 2*(xh - xb).*xh; case 'logmse', dz = 2*(zo - log(xb)); case 'mae', dz = sign(xh - xb).*xh;
      end
      dz = dz/512; dh = (th(nh2*K + nh2 + (1:nh2))*dz).*(1 - h.^2);
      g = [reshape(dh*Yb', [], 1); sum(dh, 2); h*dz'; sum(dz)];
      lr = 1e-2*(0.05^(it/nI2)); m1 = 0.9*m1 + 0.1*g; v1 = 0.999*v1 + 0.001*g.^2; th = th - lr*(m1/(1 - 0.9^it))./(sqrt(v1/(1 - 0.999^it)) + 1e-8);
    end
    D2.(tgts{T2}).(losses{L}) = th; xn = exp(f2(th, Yva)); xf = est.(tgts{T2}).(losses{L})(nD+1:end);
    band = @(v) mean(v > cl2 + 0.25*(1 - cl2) & v < 1 - 0.25*(1 - cl2));
    if T2 == 1, tv2 = xva; else, tv2 = xsp(nD+1:end); end
    fprintf('%-18s %10.3f (formula %.3f) %10.3f (formula %.3f) %7.1f %% (%4.1f %%) %14.3f %11.4f / %.4f\n', [tgts{T2} ', ' losses{L}], mean(xn(xva == 1)), mean(xf(xva == 1)), ...
      mean(xn(xva < 1)), mean(xf(xva < 1)), 100*band(xn), 100*band(xf), sqrt(mean((xn - xf).^2)), lossf.(losses{L})(xn, tv2), lossf.(losses{L})(xf, tv2));
  end
end
fprintf('Speckled targets, background level: log loss -> exp(-0.5772) = %.3f (%.2f dB); absolute loss -> ln 2 = %.3f (%.2f dB)\n', eg, 10*log10(eg), log(2), 10*log10(log(2)));
xg = linspace(0.05, 1.6, 200); Pg = 1./(1 + (1 - pc)/pc*cl2^Keff*exp(-Keff*xg*(1 - 1/cl2)));
figure(2); clf; plot(xg, 1 + (cl2 - 1)*Pg, xg, 1 + (cl2 - 1)*(Pg > 0.5), xg, cl2.^Pg, 'linewidth', 2); hold on;
for L = 1:3, plot(mean(Yva(:, 1:600), 1), exp(f2(D2.clean.(losses{L}), Yva(:, 1:600))), '.'); end
xlabel('patch-mean intensity'); ylabel('estimate of x'); legend('MMSE (MSE loss)', 'median (absolute loss)', 'exp E[log x] (log loss)', 'location', 'southeast'); grid on;
%% 4. Save weights and check vectors (rounded to 9 significant digits; the check outputs use the rounded weights)
rnd = @(v) sscanf(sprintf('%.9g ', v), '%f');
thR = rnd(thA); ck = Xva(:, 1:5); pck = fwd(thR, ck);
[W1, b1, W2, b2, w3, b3] = unpack(thR);
mat = @(A) ['[' strjoin(arrayfun(@(i) ['[' strjoin(arrayfun(@(v) sprintf('%.9g', v), A(i, :), 'UniformOutput', false), ',') ']'], 1:size(A, 1), 'UniformOutput', false), ',') ']'];
vec = @(v) ['[' strjoin(arrayfun(@(x) sprintf('%.9g', x), v(:)', 'UniformOutput', false), ',') ']'];
s = ['{"d1":{"N":32,"f0":5,"c0":1.54,"pitch_lambda":0.5,"bw":0.6,"fs":25,"rho":100,"W1":' mat(W1) ',"b1":' vec(b1) ',"W2":' mat(W2) ',"b2":' vec(b2) ',"w3":' vec(w3) ',"b3":' sprintf('%.9g', b3) ...
     ',"check_in":' mat(ck') ',"check_out":' vec(pck) '},"d2":{"K":9,"Keff":' sprintf('%.9g', Keff) ',"bs":' sprintf('%d', bs) ',"dp":' sprintf('%.9g', dp) ',"psf":' vec(psfW) ',"level":' sprintf('%.9g', cl2) ',"prior":' sprintf('%.9g', pc)];
Yck = Yva(:, 1:5);
for T2 = 1:2
  s = [s ',"' tgts{T2} '":{'];
  for L = 1:3, t2 = rnd(D2.(tgts{T2}).(losses{L})); s = [s '"' losses{L} '":{"A":' mat(reshape(t2(1:nh2*K), nh2, K)) ',"a":' vec(t2(nh2*K + (1:nh2))) ',"v":' vec(t2(nh2*K + nh2 + (1:nh2))) ',"c":' sprintf('%.9g', t2(end)) ',"check_out":' vec(exp(f2(t2, Yck))) '}' repmat(',', 1, L < 3)]; end
  s = [s '}'];
end
s = [s ',"check_in":' mat(Yck') '}}'];
fid = fopen('m44_weights.json', 'w'); fprintf(fid, '%s\n', s); fclose(fid);
fprintf('\nSaved m44_weights.json (%d characters). Total time %.1f s\n', numel(s), toc);
