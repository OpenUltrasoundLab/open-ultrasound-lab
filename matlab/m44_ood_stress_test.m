% m44_ood_stress_test.m -- Module 44: stress-test a learned beamforming weight outside its training distribution
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Open Ultrasound Lab. Base MATLAB / GNU Octave, no toolboxes, anonymous functions only.
% Needs m44_weights.json from m44_aperture_domain_mlp.m (run that first, in the same folder).
% The network was trained on broadband pulse-echo data of one array (32 elements, half-wavelength pitch at 5 MHz,
% 60 % bandwidth), a speed of 1540 m/s, fully developed speckle (100 scatterers per mm^2), incoherent clutter and no
% aberration. Here each of those is changed one at a time, on the scene of Demo 44.3: an anechoic cyst and a -6 dB
% lesion (radius 1.5 mm, depth 14.3 mm, x = -2.5 and +2.5 mm) and a point 20 dB above the speckle at (2, 11) mm.
% For each change the script reports, over a 61 x 51 pixel image (x -5 to 5 mm, z 10 to 16 mm):
%   - rms error of the network gain p and of the coherence factor CF against the simulation's own target t
%     (fraction of channel power from inside the main lobe), which is known here because the data are simulated;
%   - brightness of the point in DAS, CF-weighted and network-weighted images (peak within 0.5 mm of where the
%     beamformer puts it), in dB re the unshifted case;
%   - gCNR of the cyst against its ring for the three images (equal-count bins, Module 26 Section 26.6).
% Positions are taken where a beamformer with 1540 m/s puts them (depth times 1540/c when the true speed is c).
clear; clc; tic;
if ~exist('m44_weights.json', 'file'), error('Run m44_aperture_domain_mlp.m first: it writes m44_weights.json.'); end
J = jsondecode(fileread('m44_weights.json')); Wn = J.d1;
W1 = Wn.W1; b1 = Wn.b1(:); W2 = Wn.W2; b2 = Wn.b2(:); w3 = Wn.w3(:)'; b3 = Wn.b3;
net = @(X) 1./(1 + exp(-(b3 + w3*tanh(W2*tanh(W1*X + b1) + b2))));
fprintf('Check: network on the saved check vectors, max difference %.1e\n', max(abs(net(Wn.check_in') - Wn.check_out(:)')));
%% Random numbers (Park-Miller, the same in MATLAB and Octave)
Mlcg = 2147483647; Alcg = 16807; Bl = 4096;
mulmod = @(p, q) mod(mod(p*floor(q/65536), Mlcg)*65536 + p*mod(q, 65536), Mlcg);
st0 = zeros(Bl, 1); st0(1) = 3; for j = 2:Bl, st0(j) = mod(Alcg*st0(j-1), Mlcg); end
AB = 1; for j = 1:Bl, AB = mod(Alcg*AB, Mlcg); end
nrm = @(u1, u2) sqrt(-2*log(u1)).*cos(2*pi*u2);
%% Model of Demos 44.3 and 44.6 (as in m44_aperture_domain_mlp.m)
N = 32; f0 = 5; c0 = 1.540; lam0 = c0/f0; pit0 = lam0/2; D0 = N*pit0; bw = 0.6; fs = 25; zr = 13; nzDb = -40;
sx0 = -10; sx1 = 10; sz0 = 7; sz1 = 17;
sgT0 = 1/(2*pi*bw*f0/(2*sqrt(2*log(2)))); aCell = @(z) (lam0*z/D0)*(sqrt(pi)*sgT0*c0/2);
sincf = @(v) (abs(v) < 1e-9) + (abs(v) >= 1e-9).*sin(pi*v)./(pi*v + (abs(v) < 1e-9));
zs = 10 + 0.1*(0:60); xg = -5 + 0.2*(0:50); nP = numel(xg); [XG, ZG] = meshgrid(xg, zs);
les = [-2.5 14.3 1.5 0; 2.5 14.3 1.5 10^(-6/20)];  pt = [2 11 20];  % lesions: x, z, radius, amplitude factor; point: x, z, dB re speckle
ranks = @(v) sum(bsxfun(@gt, v(:), v(:)'), 2) + 1;   % rank of each value (1 = smallest; ties share the lowest rank)
hist50 = @(r, n) accumarray(min(50, floor((r - 1)*50/n) + 1), 1, [50 1])/numel(r);   % 50 equal-count bins on pooled ranks
gc2 = @(r, na) 1 - sum(min(hist50(r(1:na), numel(r)), hist50(r(na+1:end), numel(r))));
gcnr = @(a, b) gc2(ranks([a(:); b(:)]), numel(a));        % exactly unchanged by any strictly increasing map
shifts = {'speed (m/s)', [1440 1490 1540 1590 1640]; 'frequency (MHz)', [3 4 5 6 7.5]; 'phase screen rms (rad at 5 MHz)', [0 0.5 1 1.5]; ...
          'scatterers per mm^2', [2 5 25 100 200]; 'pitch (x lambda/2)', [0.5 1 1.5 2]; 'clutter coherence (elements)', [0 1 2 4 8]};
% phase screen shape: smoothed Gaussian along the elements (correlation 3 elements), unit rms; applied as receive delays phi/(2 pi f0)
s77 = zeros(Bl, 1); s77(1) = 77; for j = 2:Bl, s77(j) = mod(Alcg*s77(j-1), Mlcg); end; u = s77(1:2*N)/Mlcg; gs = nrm(u(1:N), u(N+1:2*N));
kk = exp(-0.5*((-9:9)/3).^2); scr0 = conv(gs, kk', 'same'); scr0 = scr0/sqrt(mean(scr0.^2));
res = cell(size(shifts, 1), 1); snr0 = NaN;
for sh = 1:size(shifts, 1)
  vals = shifts{sh, 2}; R = zeros(numel(vals), 8);
  for iv = 1:numel(vals)
    cT = c0; f = f0; scr = zeros(1, N); rho = 100; pf = 1; cL = 0; cdb = -Inf;
    switch sh
      case 1, cT = vals(iv)/1000; case 2, f = vals(iv); case 3, scr = vals(iv)*scr0'; case 4, rho = vals(iv);
      case 5, pf = vals(iv); case 6, cL = vals(iv); cdb = -6;
    end
    xe = ((1:N) - (N + 1)/2)*pit0*pf; w = pit0*pf; lamT = cT/f; D = D0*pf; sgs = fs/(2*pi*bw*f/(2*sqrt(2*log(2)))); Jt = ceil(3.5*sgs);
    tl = []; for z = [zs(1) zs(end)], for x = [xg(1) xg(end) 0], for e = [xe(1) xe(N) 0], tl(end+1) = (z + hypot(e - x, z))/c0; end, end, end
    J2 = Jt + 2; tA = floor(min(tl)*fs - J2)/fs; Ks = ceil((max(tl) - tA)*fs) + J2 + 2;
    % scene (the same stream for every value; the count follows the density)
    S = round(rho*(sx1 - sx0)*(sz1 - sz0)); nU = 6*S + 8*N*Ks; nb = ceil(nU/Bl); Ub = zeros(Bl, nb); st = st0;
    for b = 1:nb, Ub(:, b) = st; st = mulmod(AB, st); end; Ub = Ub(:)/Mlcg;
    xs = sx0 + (sx1 - sx0)*Ub(1:S); zz = sz0 + (sz1 - sz0)*Ub(S + (1:S));
    a = (nrm(Ub(2*S + (1:S)), Ub(3*S + (1:S))) + 1i*nrm(Ub(4*S + (1:S)), Ub(5*S + (1:S))))/sqrt(2); q = 6*S;
    for l = 1:2, in = hypot(xs - les(l, 1), zz - les(l, 2)) < les(l, 3); a(in) = a(in)*les(l, 4); end
    keep = a ~= 0; xs = [xs(keep); pt(1)]; zz = [zz(keep); pt(2)]; a = [a(keep); 10^(pt(3)/20)*sqrt(100*aCell(pt(2)))];
    isP = [false(numel(a) - 1, 1); true];
    Ur = zeros(numel(a), N); Cc = Ur;
    for n = 1:N
      dx = xs - xe(n); Rr = sqrt(dx.^2 + zz.^2); tau = (zz + Rr)/cT + scr(n)/(2*pi*f0);
      Ur(:, n) = (tau - tA)*fs; Cc(:, n) = a.*sincf(w*dx./Rr/lamT).*zz./Rr.*sqrt(zr./Rr).*exp(-2i*pi*f*tau);
    end
    IQ = zeros(Ks, N);
    for pass = 1:2
      sel = isP == (pass == 2);
      for n = 1:N
        uu = Ur(sel, n); cc = Cc(sel, n); kc = round(uu);
        for j = -Jt:Jt
          k = kc + j; ok = k >= 0 & k <= Ks - 1; wv = cc(ok).*exp(-0.5*((k(ok) - uu(ok))/sgs).^2);
          IQ(:, n) = IQ(:, n) + accumarray(k(ok) + 1, real(wv), [Ks 1]) + 1i*accumarray(k(ok) + 1, imag(wv), [Ks 1]);
        end
      end
      if pass == 1, P0 = mean(abs(IQ(:)).^2); end
    end
    V = reshape(Ub(q + (1:8*N*Ks)), Ks, N, 8); gk = exp(-0.5*((-Jt:Jt)'/sgs).^2);
    cl = conv2(nrm(V(:, :, 1), V(:, :, 2)) + 1i*nrm(V(:, :, 3), V(:, :, 4)), gk, 'same');
    if cL > 0, kc2 = exp(-0.5*((-ceil(3*cL):ceil(3*cL))/cL).^2); cl = conv2(cl, kc2, 'same'); end   % correlation along the elements
    cl = cl/sqrt(mean(abs(cl(:)).^2));
    IQ = IQ + sqrt(P0)*(10^(cdb/20)*cl + 10^(nzDb/20)*(nrm(V(:, :, 5), V(:, :, 6)) + 1i*nrm(V(:, :, 7), V(:, :, 8)))/sqrt(2));
    % receive DAS, CF, network and target on every pixel
    DAS = zeros(numel(zs), nP); CF = DAS; P = DAS; T = DAS;
    for ir = 1:numel(zs)
      z = zs(ir); tau = (z + sqrt((xe - xg').^2 + z^2))/c0; uu = (tau - tA)*fs; k = floor(uu); fr = uu - k;   % pixels x elements
      ix = k + 1 + (0:N - 1)*Ks; em = exp(2i*pi*f*tau); Y = ((1 - fr).*IQ(ix) + fr.*IQ(ix + 1)).*em;
      s = sum(Y, 2); pw = sum(abs(Y).^2, 2); DAS(ir, :) = abs(s); CF(ir, :) = abs(s).^2./(N*pw);
      Yt = (Y.*exp(-1i*angle(s))./sqrt(pw)).'; P(ir, :) = net([real(Yt); imag(Yt)]);
      del = 0.5*(c0/f)*z/D;
      for jp = 1:nP
        on = abs(xs - xg(jp)) < del & abs(zz*c0/cT - z) < 0.6; uo = Ur(on, :); kc = round(uo); kj = repmat(k(jp, :), nnz(on), 1);
        g = (1 - fr(jp, :)).*exp(-0.5*((kj - uo)/sgs).^2).*(abs(kj - kc) <= Jt) + fr(jp, :).*exp(-0.5*((kj + 1 - uo)/sgs).^2).*(abs(kj + 1 - kc) <= Jt);
        T(ir, jp) = min(1, sum(abs(sum(Cc(on, :).*g, 1)).^2)/pw(jp));
      end
    end
    % regions where a 1540 m/s beamformer puts them
    ap = c0/cT; d1 = hypot(XG - les(1, 1), ZG - les(1, 2)*ap); d2 = hypot(XG - les(2, 1), ZG - les(2, 2)*ap); dp = hypot(XG - pt(1), ZG - pt(2)*ap);
    clear_ = dp > 1.5 & d1 > les(1, 3) + 0.4 & d2 > les(2, 3) + 0.4;
    inC = d1 < les(1, 3) - 0.3; ring = clear_ & d1 < les(1, 3) + 1.2; bgr = clear_ & (d1 < les(1, 3) + 1.2 | d2 < les(2, 3) + 1.2);
    pwin = abs(XG - pt(1)) <= 0.5 + 1e-9 & abs(ZG - pt(2)*ap) <= 0.5 + 1e-9;
    A = {DAS, CF.*DAS, P.*DAS}; pk = cellfun(@(I) max(I(pwin)), A); gg = cellfun(@(I) gcnr(I(inC), I(ring)), A);
    R(iv, :) = [sqrt(mean((P(:) - T(:)).^2)), sqrt(mean((CF(:) - T(:)).^2)), pk, gg];
    if sh == 1 && vals(iv) == 1540, snr0 = mean(DAS(bgr))/std(DAS(bgr), 1); end
  end
  res{sh} = R;
end
%% Report
fprintf('Unshifted DAS speckle SNR in the background rings: %.2f (fully developed Rayleigh speckle: 1.91)\n', snr0);
for sh = 1:size(shifts, 1)
  R = res{sh}; vals = shifts{sh, 2}; base = [1540 5 0 100 1 0]; i0 = find(vals == base(sh));
  fprintf('\n%s\n%10s %10s %10s %10s %10s %10s %8s %8s %8s\n', shifts{sh, 1}, 'value', 'rms(p-t)', 'rms(CF-t)', 'pt DAS dB', 'pt CF dB', 'pt net dB', 'gCNR DAS', 'CF', 'net');
  for iv = 1:numel(vals)
    fprintf('%10.2f %10.3f %10.3f %10.1f %10.1f %10.1f %8.2f %8.2f %8.2f\n', vals(iv), R(iv, 1), R(iv, 2), 20*log10(R(iv, 3:5)./R(i0, 3:5)), R(iv, 6:8));
  end
end
figure(1); clf;
for sh = 1:size(shifts, 1)
  subplot(2, 3, sh); R = res{sh}; plot(shifts{sh, 2}, R(:, 1), 'o-', shifts{sh, 2}, R(:, 2), 's--', 'linewidth', 1.5); xlabel(shifts{sh, 1}); ylabel('rms error of the gain'); grid on;
  if sh == 1, legend('network', 'CF'); end
end
fprintf('\nTotal time %.1f s\n', toc);
