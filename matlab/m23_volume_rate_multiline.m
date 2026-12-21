%% m23_volume_rate_multiline.m  --  volume-rate budget of a matrix array and the multiline artifact
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : (1) the line count and volume rate of a focused 3D scan, equations (23.23) and (23.24):
%               N_lines = [2 sin(Tx/2)(Dt+Dr)/lam] [2 sin(Ty/2)(Dt+Dr)/lam],  f_vol = PRF Mx My/(N_lines Nc),
%               four probe cases, 1/4/16/64 lines per transmit, the 20 vol/s target, and the shortcuts
%               (narrow transmit aperture, one-way Rayleigh spacing, circular sector, unfocused waves).
%           (2) multiline acquisition, equations (23.25) and (23.26): the echo of a point target is the product of
%               the transmit pattern sinc(Dt x/lam) and the receive pattern sinc(Dr (x - o)/lam) of a line at offset o
%               from the transmit axis. Units: x in lam/Dr. For every line of a group the peak of the product is
%               searched directly (coarse grid, then fminbnd): its height is the line gain against a line on the
%               transmit axis, its position minus the line label is the warp (inward positive, in line spacings).
%               Remedies: broadened transmit (Dt/Dr), synthetic transmit beams (STB, linear weights over the two nearest
%               transmits) and RTB-like weights (cubic Lagrange over four transmits, same narrowband model).
%           (3) the Gaussian closed forms (23.25), (23.26) against the exact sinc numbers; center-line width and sidelobe
%               versus the transmit aperture; the transmit-pressure price.
%           The printed "validation block" lists the settings that the Demo 23.9 and 23.10 readouts are compared with.
% Change  : the cases in section (1), the group size M, Dt/Dr, the line spacing q, the combination mode.
% Expect  : 19.2 mm at 2.5 MHz, 90 x 90 deg, 16 cm: 7772 lines, PRF 4.81 kHz, 0.62 / 2.48 / 9.91 / 39.6 vol/s at
%           1 / 4 / 16 / 64 lines per transmit; 240 transmits and 32 lines per transmit for 20 vol/s. Four lines per
%           transmit with the full transmit aperture: gains -4.22, -0.45 dB, ripple 3.77 dB, warp 0.75 line spacings;
%           Dt = Dr/2: 1.47 dB, 0.31; Dt = Dr/4: 0.42 dB, 0.09. STB at Dt = Dr fails (ripple 7.79 dB, warp 0.86) because
%           the transmit axes are 2 lam/Dt apart; at Dt = Dr/4 the warp falls to 0.005. Gaussian formulas: -0.45 / -4.0 dB
%           and warp 0.25 / 0.75 line spacings against the exact -0.45 / -4.22 dB and 0.25 / 0.75.
% Base MATLAB only; runs in MATLAB R2019b+ and GNU Octave 8.
clear; close all;

%% (1) line count and volume rate
c = 1540;                                           % m/s
cases = {'19.2 mm, 2.5 MHz, 90x90, 16 cm', 19.2, 2.5, 90, 90, 16; ...
         '19.2 mm, 2.5 MHz, 60x60, 16 cm', 19.2, 2.5, 60, 60, 16; ...
         ' 9.6 mm, 5.0 MHz, 90x90, 12 cm',  9.6, 5.0, 90, 90, 12; ...
         ' 9.6 mm, 5.0 MHz, 60x60, 10 cm',  9.6, 5.0, 60, 60, 10};
fprintf('--- (1) volume-rate budget, equations (23.23) and (23.24) ---\n');
fprintf('%-34s %7s %7s %8s | %7s %7s %7s %7s  (vol/s at 1/4/16/64 lines per transmit)\n', 'case', 'Nx', 'lines', 'PRF kHz', '1', '4', '16', '64');
for k = 1:size(cases, 1)
  D = cases{k, 2}; f = cases{k, 3}; Tx = cases{k, 4}; Ty = cases{k, 5}; z = cases{k, 6};
  lam = c / (f * 1e6) * 1e3;                         % mm
  du = lam / (D + D);                                % Nyquist spacing in direction sine
  Nx = 2 * sin(Tx * pi / 360) / du; Ny = 2 * sin(Ty * pi / 360) / du; N = Nx * Ny;
  prf = c / (2 * z / 100);
  fprintf('%-34s %7.2f %7.0f %8.2f | %7.2f %7.2f %7.2f %7.2f\n', cases{k, 1}, Nx, N, prf / 1e3, prf / N, 4 * prf / N, 16 * prf / N, 64 * prf / N);
end
D = 19.2; f = 2.5; z = 16; lam = c / (f * 1e6) * 1e3; du = lam / (2 * D); N = (2 * sin(pi / 4) / du)^2; prf = c / (2 * z / 100);
fprintf('first case: lambda %.3f mm, D/lambda %.2f, spacing %.5f = %.3f deg = %.2f mm at 16 cm\n', lam, D / lam, du, asin(du) * 180 / pi, du * z * 10);
fprintf('20 vol/s: %.1f transmits per volume allowed, %.1f lines per transmit (%.2f per axis)\n', prf / 20, N / (prf / 20), sqrt(N / (prf / 20)));
fprintf('circular sector (pi/4): %.0f lines, %.2f vol/s;  81 waves: %.2f vol/s (= %.0f lines per transmit)\n', pi / 4 * N, prf / (pi / 4 * N), prf / 81, N / 81);
Nq = (2 * sin(pi / 4) / (lam / (1.25 * D)))^2; fprintf('Dt = Dr/4: %.0f lines, %.2f vol/s;  one-way Rayleigh spacing: %.0f lines, %.2f vol/s\n', Nq, prf / Nq, (2 * sin(pi / 4) / (lam / D))^2, prf / (2 * sin(pi / 4) / (lam / D))^2);
fprintf('8x8 lines, each group transmitted twice (Nc = 2): %.2f vol/s\n', prf * 64 / (N * 2));

%% (2) multiline: exact sinc beams
sc = @(x) sin(pi * x + 1e-30) ./ (pi * x + 1e-30);  % sinc(x), x in units of lam/D
cubic = @(a) [a * (a - 1) * (a - 2) / (-1 * -2 * -3), (a + 1) * (a - 1) * (a - 2) / (1 * -1 * -2), (a + 1) * a * (a - 2) / (2 * 1 * -1), (a + 1) * a * (a - 1) / (3 * 2 * 1)];  % nodes -1, 0, 1, 2
nodes = [-1 0 1 2];
fprintf('\n--- (2) multiline, exact sinc beams: gain of each line (dB, against a line on the transmit axis), ripple, outer warp ---\n');
cfg = [2 1; 4 1; 4 .5; 4 .25; 4 .125; 8 1; 8 .25];
modes = {'none', 'STB', 'RTB-like'};
q = 1;                                              % line spacing in units of lam/(2 Dr)
res = zeros(size(cfg, 1), 3, 3);                    % ripple, warp, spacing ratio
for ic = 1:size(cfg, 1)
  M = cfg(ic, 1); r = cfg(ic, 2); s = q / 2; St = M * s;
  for im = 1:3
    g = zeros(1, M); wp = zeros(1, M);
    for i = 1:M
      o = (i - 1 - (M - 1) / 2) * s; sg = 1; if o < 0, sg = -1; end; a = abs(o) / St;
      if im == 1, w = 1; xt = 0;
      elseif im == 2, w = [1 - a, a]; xt = sg * [0, 1] * St;
      else w = cubic(a); xt = sg * nodes * St; end
      P = @(x) abs(sum(repmat(w(:), 1, numel(x)) .* sc(r * (repmat(x(:)', numel(w), 1) - repmat(xt(:), 1, numel(x)))), 1) .* sc(x(:)' - o));
      lo = min(0, o) - 1.5; hi = max(0, o) + 1.5; xg = lo:0.0005:hi; pg = P(xg); [~, ib] = max(pg);
      xb = fminbnd(@(x) -P(x), xg(max(ib - 2, 1)), xg(min(ib + 2, numel(xg))), optimset('TolX', 1e-10));
      g(i) = 20 * log10(P(xb)); wp(i) = sg * (o - xb) / s;
    end
    res(ic, im, :) = [max(g) - min(g), max(abs(wp)), M * s * r];
    fprintf('M=%d Dt/Dr=%-5.3f %-8s gains [%s] ripple %5.2f dB, warp %.3f, transmit spacing %.2f x lam/Dt\n', M, r, modes{im}, sprintf('%.2f ', g(1:ceil(M / 2))), max(g) - min(g), max(abs(wp)), M * s * r);
  end
end

fprintf('\n--- (3) Gaussian closed forms (23.25), (23.26), sigma = sqrt(3)/pi lam/D = 0.551, against the exact sinc numbers ---\n');
sg0 = sqrt(3) / pi;
for d = [0.25 0.75 1.75]
  G = exp(-d^2 / (2 * (sg0^2 + sg0^2)));
  P = @(x) abs(sc(x) .* sc(x - d)); xb = fminbnd(@(x) -P(x), -0.2, d + 0.2, optimset('TolX', 1e-10));
  fprintf('delta = %.2f lam/Dr: Gaussian gain %.2f dB, warp %.3f line spacings | exact gain %.2f dB, warp %.3f line spacings (line spacing 0.5)\n', d, 20 * log10(G), d / 2 / 0.5, 20 * log10(P(xb)), (d - xb) / 0.5);
end
for r = [1 .5 .25 .125]
  x = 0:0.0005:14; P = abs(sc(r * x) .* sc(x)); ih = find(P >= 0.5, 1, 'last'); w6 = 2 * x(ih); psl = 20 * log10(max(P(x > 1)));
  fprintf('Dt/Dr = %5.3f: center-line -6 dB width %.3f lam F#, peak sidelobe %.2f dB, transmit pressure %.1f dB (2D) / %.1f dB (1D); warp factor Dt^2/(Dt^2+Dr^2) = %.4f\n', r, w6, psl, 40 * log10(r), 20 * log10(r), r^2 / (1 + r^2));
end

%% (4) two refinements of the 3D case
% (a) block ripple: the two axes multiply, so the line gains add in dB; corner line = 2 x outer gain, inner line = 2 x inner gain (4 x 4 group)
fprintf('\n--- (4a) 4 x 4 group in 3D: gains add in dB (separable) ---\n');
for ic = 2:4
  M = cfg(ic, 1); r = cfg(ic, 2); s = q / 2; g = zeros(1, M);
  for i = 1:M, o = (i - 1 - (M - 1) / 2) * s; P = @(x) abs(sc(r * x) .* sc(x - o)); xb = fminbnd(@(x) -P(x), min(0, o) - 1, max(0, o) + 1, optimset('TolX', 1e-10)); g(i) = 20 * log10(P(xb)); end
  fprintf('Dt/Dr = %.2f: per axis outer %.2f, inner %.2f dB (ripple %.2f); corner %.2f, edge %.2f, inner %.2f dB: block ripple %.2f dB\n', r, g(1), g(2), g(2) - g(1), 2 * g(1), g(1) + g(2), 2 * g(2), 2 * (g(2) - g(1)));
end
% (b) synthetic transmit beams in a 3D raster: the slow-axis neighbor is one row of transmits later; two-event loss and speed for the lambda/8 convention of (23.22)
fprintf('\n--- (4b) slow-axis lag of synthetic transmit beams, 19.2 mm, 2.5 MHz, 90 x 90 deg, 16 cm ---\n');
D = 19.2; f = 2.5; lam = c / (f * 1e6) * 1e3; prf = c / (2 * 0.16); Nx = 2 * sin(pi / 4) / (lam / (2 * D));
fprintf('consecutive events: lag %.3f ms, speed for -0.69 dB (lambda/16 between the two) %.0f mm/s\n', 1e3 / prf, lam / 16 * prf);
for M = [4 8]
  per = round(Nx / M); lag = per / prf;
  fprintf('%d x %d lines per transmit: %d transmits per row, %d transmits, slow-axis lag %.2f ms, two-event limit %.1f mm/s; at 0.1 m/s the target moves %.2f lambda, sum %.1f dB\n', ...
    M, M, per, per^2, lag * 1e3, lam / 16 / lag, 0.1e3 * lag / lam, 20 * log10(abs(cos(2 * pi * 0.1e3 * lag / lam))));
end

%% validation block: the settings compared with the demo readouts
fprintf('\n--- validation block (lines per axis, lines, vol/s) ---\n');
vb = [19.2 2.5 90 90 16 1 1 1 1; 19.2 2.5 90 90 16 4 1 1 1; 19.2 2.5 90 90 16 8 1 1 1; 19.2 2.5 90 90 16 1 .25 1 1; 19.2 2.5 90 90 16 1 1 0 1; 9.6 5 60 60 10 4 1 1 1; 19.2 2.5 90 90 16 4 1 1 2];
for k = 1:size(vb, 1)
  D = vb(k, 1); f = vb(k, 2); lam = c / (f * 1e6) * 1e3; rr = vb(k, 7); nyq = vb(k, 8);
  if nyq, du = lam / (D * rr + D); else du = lam / D; end
  Nx = max(1, 2 * sin(vb(k, 3) * pi / 360) / du); Ny = max(1, 2 * sin(vb(k, 4) * pi / 360) / du); N = Nx * Ny; prf = c / (2 * vb(k, 5) / 100);
  per = min(vb(k, 6)^2, N); ntx = N / per * vb(k, 9);
  fprintf('D %.1f f %.1f sector %d z %d M %d Dt/Dr %.2f nyquist %d Nc %d: Nx %.2f lines %.0f PRF %.2f kHz transmits %.1f vol/s %.3f\n', D, f, vb(k, 3), vb(k, 5), vb(k, 6), rr, nyq, vb(k, 9), Nx, N, prf / 1e3, ntx, prf / ntx);
end

%% figures
figure(1); s = 0.5; M = 4; r = 1; x = -4 * s:0.002:4 * s; col = lines(4);
plot(x / s, sc(r * x), '--', 'Color', [.5 .5 .5]); hold on
for i = 1:M
  o = (i - 1 - (M - 1) / 2) * s; p = sc(r * x) .* sc(x - o); plot(x / s, p, 'Color', col(i, :), 'LineWidth', 1.5);
  [pm, ib] = max(abs(p)); plot(x(ib) / s, pm, 'o', 'Color', col(i, :), 'MarkerFaceColor', col(i, :)); plot([o o] / s, [-0.3 -0.2], 'Color', col(i, :));
end
grid on; xlabel('lateral position (line spacings from the transmit axis)'); ylabel('echo amplitude'); title('Four lines, full transmit aperture: peaks pulled toward the transmit axis (dots), ticks: line labels');

figure(2); rv = [1 .5 .25 .125]; sel = [1 2 3];
for im = 1:3, rip = zeros(1, 4); war = zeros(1, 4);
  for ic = 2:5, rip(ic - 1) = res(ic, im, 1); war(ic - 1) = res(ic, im, 2); end
  subplot(1, 2, 1); semilogx(rv, rip, '-o', 'LineWidth', 1.4); hold on; subplot(1, 2, 2); semilogx(rv, war, '-o', 'LineWidth', 1.4); hold on;
end
subplot(1, 2, 1); grid on; xlabel('D_t/D_r'); ylabel('gain ripple (dB)'); title('four lines per transmit'); legend(modes, 'Location', 'northeast');
subplot(1, 2, 2); grid on; xlabel('D_t/D_r'); ylabel('largest line warp (line spacings)'); title('warp: STB removes it once the transmits are sampled');
