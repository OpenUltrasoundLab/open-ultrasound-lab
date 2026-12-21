%% m23_3d_unfocused.m  --  3D plane waves and diverging waves from a matrix array
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : (1) the pressure budget of equation (23.29). A uniform square aperture of side D, equal element drive, focal
%               depth z. The Rayleigh integral over the aperture gives the exact on-axis pressure of a focused beam, a plane
%               wave and a diverging wave from a virtual source z_v behind the array; the closed forms are
%               p_foc/p_0 = D^2/(lam z),  p_dw/p_0 = z_v/(z_v + z),  so  p_dw/p_foc = [z_v/(z_v + z)] lam z/D^2.
%           (2) the count and the rate, equations (23.27) and (23.28): N_pw = [D^2/(lam z)]^2, z_v = D/(2 tan(Theta/2)),
%               and the SNR left against one focused line after N_s events, 20 log10(p_dw/p_foc) + 10 log10 N_s.
%           (3) the synthetic transmit PSF of an N x N set of plane waves (angles uniform in sin(theta)) or of diverging
%               waves (virtual sources on a regular grid). The full 2D field is summed directly on a pixel grid, with the
%               exact path from every virtual source, and the lateral cut through the focus gives the -6 dB width, the
%               replica spacing and the level of the first replica after the receive pattern sinc(D x/(lam z)).
%           The printed "validation block" lists the settings that the Demo 23.11 readouts are compared with.
% Change  : the aperture D, the frequency f, the depth z, the grids N and the spans, the opening angle.
% Footprint: a wave reaches the focal point only through the aperture, so the outermost wave must satisfy z tan(angle) <= D/2
%           (the model of (23.27)-(23.29) assumes it); the validation block flags the settings that break it.
% Expect  : 9.6 mm at 5 MHz, z = 50 mm, 90 deg opening (z_v = 4.8 mm): focal gain 15.54 dB, geometric diverging-wave
%           pressure -21.15 dB, deficit against the focused line 36.69 dB per event (Rayleigh integral: 35.5 dB);
%           9/25/49/81 sources leave -27.1/-22.7/-19.8/-17.6 dB; plane waves need 35.8 events to break even.
%           Off the axis the parity set is cut by the footprint: the fraction 1 - |x|/D of the waves per axis reaches x (0.75 at D/4, 0.5 at D/2: -2.5 and -6.0 dB per axis); the outermost wave has z tan(alpha) = 4.82 mm > D/2 = 4.8 mm (4.81 mm at the demo's 5.5 deg).
%           Parity count at z = 30 mm: [D^2/(lam z)]^2 = 99.5, 10 x 10 waves, 257 vol/s at PRF 25.7 kHz.
% Base MATLAB only; runs in MATLAB R2019b+ and GNU Octave 8.
clear; close all;
c = 1540;                                           % m/s
tand_ = @(a) tan(a * pi / 180);
dB = @(x) 20 * log10(x);

%% (1) exact on-axis pressure from the Rayleigh integral
% Element at (x, y) fires at tau (mm of path); the field at (0, 0, z) is (1/lam) sum exp(jk(R + tau)) / R dA.
% Normalization: p_0 = element pressure, so a large unfocused aperture gives an on-axis amplitude of up to 2 p_0.
% rs(tau, R, dA, lam) sums exp(jk(R + tau))/R over the element grid; tau is the firing delay in mm of path
rs = @(tau, R, dA, lam) abs(sum(sum(exp(1i * 2 * pi / lam * (R + tau)) ./ R))) * dA / lam;
fprintf('--- (1) Rayleigh integral against the closed forms of (23.29), uniform square aperture, equal drive ---\n');
fprintf('%-26s %5s | %9s %9s | %12s %12s | %10s\n', 'D, f, z', 'N_F', 'foc gain', 'formula', 'dw/foc exact', 'formula', 'pw/foc ex.');
rc = [9.6 5 50; 9.6 5 30; 9.6 5 20; 19.2 5 50; 19.2 2.5 100];
for k = 1:size(rc, 1)
  D = rc(k, 1); f = rc(k, 2); z = rc(k, 3); lam = c / (f * 1e6) * 1e3; zv = D / 2;     % 90 deg opening
  n = round(D / (lam / 8)) + 1; xe = ((1:n) - 0.5) / n * D - D / 2; [X, Y] = meshgrid(xe, xe); dA = (D / n)^2; R = sqrt(X.^2 + Y.^2 + z^2);
  pf = rs(-(R - z), R, dA, lam); pp = rs(0 * X, R, dA, lam); pd = rs(sqrt(X.^2 + Y.^2 + zv^2) - zv, R, dA, lam);
  G = D^2 / (lam * z);
  fprintf('%5.1f mm, %3.1f MHz, %3.0f mm %5.2f | %9.2f %9.2f | %12.2f %12.2f | %10.2f\n', D, f, z, D^2 / (4 * lam * z), dB(pf), dB(G), dB(pd / pf), dB(zv / (zv + z) / G), dB(pp / pf));
end
fprintf('(the plane wave is the one-wave deficit 20 log10(lam z/D^2) = %.2f dB in the mean; its on-axis value swings\n', dB(1 / (9.6^2 / (1.54 / 5 * 50))));
fprintf(' by a few dB with the near-field zones, so the closed form is a mean, the diverging wave is smoother.)\n');

%% (2) SNR budget, count and rate
D = 9.6; f = 5; z = 50; lam = c / (f * 1e6) * 1e3; G = D^2 / (lam * z);
fprintf('\n--- (2) SNR against one focused line (9.6 mm, 5 MHz, z = 50 mm): focal gain %.2f dB, N_F = %.2f ---\n', dB(G), D^2 / (4 * lam * z));
fprintf('%-18s %7s %9s %9s | %7s %7s %7s %7s | %s\n', 'wave', 'z_v mm', 'geom dB', 'deficit', 'N=9', '25', '49', '81', 'N for 0 dB');
fprintf('%-18s %7s %9.2f %9.2f | %7.1f %7.1f %7.1f %7.1f | %.1f\n', 'plane wave', '-', 0, dB(1 / G), dB(1 / G) + 10 * log10(9), dB(1 / G) + 10 * log10(25), dB(1 / G) + 10 * log10(49), dB(1 / G) + 10 * log10(81), G^2);
for th = [120 90 60 45]
  zv = D / (2 * tan(th * pi / 360)); g = dB(zv / (zv + z)); d = g - dB(G);
  fprintf('diverging %3d deg   %7.3f %9.2f %9.2f | %7.1f %7.1f %7.1f %7.1f | %.0f\n', th, zv, g, d, d + 10 * log10(9), d + 10 * log10(25), d + 10 * log10(49), d + 10 * log10(81), 10^(-d / 10));
end
zv90 = D / 2; zv60 = D / (2 * tan(pi / 6));
fprintf('60 deg against 90 deg opening: %+.2f dB per event\n', dB(zv60 / (zv60 + z)) - dB(zv90 / (zv90 + z)));
fprintf('\nparity count (23.27), PRF = c/(2 z):\n');
for zz = [30 50]
  lam = c / (5e6) * 1e3; n1 = 9.6^2 / (lam * zz); prf = c / (2 * zz / 1000);
  fprintf('  z = %2d mm: D^2/(lam z) = %.3f per axis, %.2f in all, PRF %.1f kHz; %d x %d = %d waves -> %.1f vol/s; 3 x 3 -> %.0f vol/s\n', zz, n1, n1^2, prf / 1e3, ceil(n1), ceil(n1), ceil(n1)^2, prf / ceil(n1)^2, prf / 9);
end
fprintf('  angles of a focused beam: half-angle asin(D/(2z)) = %.2f deg, parity step asin(lam/D) = %.2f deg (z = 50 mm)\n', asin(9.6 / 100) * 180 / pi, asin(0.308 / 9.6) * 180 / pi);

% Off the axis: a wave tilted by alpha lights x from -D/2 + z tan(alpha) to D/2 + z tan(alpha); the parity set spans sin(alpha) = +-D/(2 z)
Dz = 9.6; zz = 50; na = 4001; al = asin(linspace(-1, 1, na) * Dz / (2 * zz)); zt = zz * tan(al);
fprintf('  parity set (sin alpha = D/(2 z)): outermost z tan(alpha) = %.3f mm against D/2 = %.1f mm (edge of the outermost wave passes the focus)\n', zt(end), Dz / 2);
for xo = [0 Dz/4 Dz/2]
  fr = mean(zt - Dz/2 <= xo & xo <= zt + Dz/2); fprintf('  fraction of the waves per axis that reach x = %.2f mm: %.3f (1 - |x|/D = %.3f), %.1f dB per axis\n', xo, fr, 1 - xo/Dz, 20*log10(fr));
end

%% (3) synthetic transmit PSF by a direct 2D sum, and the validation block
sets = {'dw', 3, 9.6, 5, 50, 0, 90, 4.8; 'dw', 9, 9.6, 5, 50, 0, 90, 4.8; 'dw', 5, 9.6, 5, 50, 0, 90, 4.8; ...
        'pw', 3, 9.6, 5, 50, 5, 90, 0; 'pw', 9, 9.6, 5, 50, 5, 90, 0; 'pw', 2, 9.6, 5, 50, 5, 90, 0; 'pw', 1, 9.6, 5, 50, 0, 90, 0; ...
        'dw', 9, 9.6, 5, 50, 0, 60, 4.8; 'dw', 3, 9.6, 5, 30, 0, 90, 4.8; 'pw', 9, 19.2, 2.5, 100, 5, 90, 0; ...
        'dw', 9, 9.6, 5, 50, 0, 90, 9.6; 'pw', 9, 9.6, 5, 50, 6, 90, 0};
fprintf('\n--- (3) validation block: Demo 23.11 readouts (direct 2D sum, lateral cut y = 0) ---\n');
fprintf('%-3s %2s %5s %4s %4s %5s %5s %5s | %8s %8s %9s %9s | %8s %8s %9s | %s\n', 'typ', 'N', 'D', 'f', 'z', 'span', 'Th', 'S', 'wT mm', 'wTR mm', 'replica', 'repl dB', 'deficit', 'after', 'vol/s', 'footprint z tan(a) vs D/2 (mm)');
store = zeros(size(sets, 1), 8);
for k = 1:size(sets, 1)
  typ = sets{k, 1}; N = sets{k, 2}; D = sets{k, 3}; f = sets{k, 4}; z = sets{k, 5}; span = sets{k, 6}; Th = sets{k, 7}; S = sets{k, 8};
  lam = c / (f * 1e6) * 1e3; kk = 2 * pi / lam; zv = D / (2 * tan(Th * pi / 360));
  if N == 1, t = 0; else t = linspace(-1, 1, N); end
  % pixel grid: central row is the cut; a 2D block of rows is carried so the sum is the full 2D field
  x = 0:0.002:40; y = [0 0.5];
  [X, Y] = meshgrid(x, y); T = zeros(size(X));
  for i = 1:N
    for j = 1:N
      if strcmp(typ, 'pw')
        u = sin(span * pi / 180) * t(i); v = sin(span * pi / 180) * t(j);
        T = T + exp(1i * kk * (u * X + v * Y));
      else
        xs = S * t(i); ys = S * t(j);
        r = sqrt((X - xs).^2 + (Y - ys).^2 + (z + zv)^2); r0 = sqrt(xs^2 + ys^2 + (z + zv)^2);
        T = T + exp(1i * kk * (r0 - r));
      end
    end
  end
  T = abs(T(1, :)) / N^2;                           % row y = 0
  Rr = abs(sin(pi * D * x / (lam * z) + 1e-30) ./ (pi * D * x / (lam * z) + 1e-30)); Rr(1) = 1;
  wT = Inf; wTR = Inf; rep = Inf; lvl = NaN;
  i1 = find(T < 0.5, 1); if ~isempty(i1), wT = 2 * (x(i1 - 1) + (T(i1 - 1) - 0.5) / (T(i1 - 1) - T(i1)) * (x(i1) - x(i1 - 1))); end
  P = T .* Rr; i2 = find(P < 0.5, 1); wTR = 2 * (x(i2 - 1) + (P(i2 - 1) - 0.5) / (P(i2 - 1) - P(i2)) * (x(i2) - x(i2 - 1)));
  if N > 1
    if strcmp(typ, 'pw'), rep = lam / (2 * sin(span * pi / 180) / (N - 1)); else rep = lam * (z + zv) / (2 * S / (N - 1)); end
    w = abs(x - rep) <= wT / 2; lvl = dB(max(P(w)));
  end
  if strcmp(typ, 'pw'), d = dB(lam * z / D^2); else d = dB(zv / (zv + z) * lam * z / D^2); end
  after = d + 10 * log10(N^2); rate = c / (2 * z / 1000) / N^2;
  store(k, :) = [wT wTR rep lvl d after rate zv];
  if strcmp(typ, 'pw'), ang = span; else ang = atan(S / (z + zv)) * 180 / pi; end   % angle of the outermost wave seen from the focal point
  foot = z * tand_(ang); if foot <= D / 2 + 1e-9, fl = 'ok'; else fl = 'NO: focal point in the shadow'; end
  fprintf('%-3s %2d %5.1f %4.1f %4.0f %5.1f %5.0f %5.1f | %8.4f %8.4f %9.3f %9.2f | %8.2f %8.2f %9.1f | %.2f vs %.2f %s\n', typ, N, D, f, z, span, Th, S, wT, wTR, rep, lvl, d, after, rate, foot, D / 2, fl);
end

%% figures: transmit PSF of 3 x 3 and 9 x 9 diverging waves (2D map) and the lateral cuts
D = 9.6; f = 5; z = 50; lam = c / (f * 1e6) * 1e3; kk = 2 * pi / lam; zv = D / 2; S = 4.8;
xg = -12:0.1:12; [X, Y] = meshgrid(xg, xg);
figure(1); set(gcf, 'Position', [50 50 900 380]);
nn = [3 9];
for q = 1:2
  N = nn(q); t = linspace(-1, 1, N); T = zeros(size(X));
  for i = 1:N, for j = 1:N
      xs = S * t(i); ys = S * t(j); r = sqrt((X - xs).^2 + (Y - ys).^2 + (z + zv)^2); r0 = sqrt(xs^2 + ys^2 + (z + zv)^2);
      T = T + exp(1i * kk * (r0 - r)); end, end
  subplot(1, 2, q); imagesc(xg, xg, max(-50, dB(abs(T) / N^2 + 1e-9)), [-40 0]); axis image; colorbar;
  title(sprintf('%d x %d diverging waves: |transmit PSF| (dB)', N, N)); xlabel('x (mm)'); ylabel('y (mm)');
end
figure(2); set(gcf, 'Position', [60 60 700 380]); hold on;
xc = 0:0.02:20; Rc = abs(sin(pi * D * xc / (lam * z) + 1e-30) ./ (pi * D * xc / (lam * z) + 1e-30)); Rc(1) = 1;
cols = {'b', 'r'}; for q = 1:2
  N = nn(q); t = linspace(-1, 1, N); T = zeros(size(xc));
  for i = 1:N, for j = 1:N
      xs = S * t(i); ys = S * t(j); r = sqrt((xc - xs).^2 + ys^2 + (z + zv)^2); r0 = sqrt(xs^2 + ys^2 + (z + zv)^2);
      T = T + exp(1i * kk * (r0 - r)); end, end
  plot(xc, max(-80, dB(abs(T) / N^2 .* Rc + 1e-9)), cols{q}, 'LineWidth', 1.3);
end
plot(xc, max(-80, dB(Rc + 1e-9)), 'k--'); ylim([-60 3]); grid on; xlabel('x (mm)'); ylabel('two-way (dB)');
legend('3 x 3 sources', '9 x 9 sources', 'receive only', 'Location', 'northeast'); title('lateral cut through the focus, y = 0');
