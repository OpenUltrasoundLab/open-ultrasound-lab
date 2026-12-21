% m41_ct_to_acoustic.m -- Module 41: from a CT section to acoustic maps and a phase screen
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Open Ultrasound Lab. Base MATLAB / GNU Octave, no toolboxes, anonymous functions only.
% No patient data: the CT section is synthetic (three layers, smooth thickness variation).
%  1. Synthetic CT section in Hounsfield units (HU) across a 100 mm aperture
%  2. Porosity model (41.8): density, speed, attenuation
%  3. Travel time and phase screen per column (41.1), rms phase, focal loss (41.6)
%  4. Five published speed mappings applied to the same section
%  5. CT blur: what a 1 mm reconstruction does to the tables and to the travel time
%  6. Skull density ratio, ray by ray (minimum over the mean of the two cortical maxima)
clear; clc;
rng(41);                                   % reproducible
f = 0.65e6; cw = 1500; rw = 1000;          % frequency, water
dz = 0.02e-3;                              % sample step through the bone (m)
x = linspace(-50e-3, 50e-3, 64);           % 64 columns (rays) across the aperture
% ---- 1. synthetic section: smooth random thicknesses (mm) ----
smooth = @(v, n) conv(v, ones(1, n)/n, 'same');
g = @(n) smooth(randn(1, numel(x) + 40), 9);  g0 = g(0); g0 = g0(21:end-20); g0 = g0/std(g0);
g1 = g(0); g1 = g1(21:end-20); g1 = g1/std(g1); g2 = g(0); g2 = g2(21:end-20); g2 = g2/std(g2);
to = 1.6 + 0.2*g0;  td = 3.2 + 0.8*g1 + 8*x;  ti = 1.4 + 0.2*g2;   % outer, diploe, inner (mm); diploe thickens to one side
td = max(td, 0.8);
g3 = g(0); g3 = g3(21:end-20); g3 = g3/std(g3);
Hd = 400 + 80*g3; Ht = 950;                % HU of diploe (varies across the aperture) and of the tables
zmax = 12e-3; z = (0:dz:zmax)';            % depth through the section
HU = zeros(numel(z), numel(x)) - 0;        % water = 0 HU
for k = 1:numel(x)
  e1 = to(k)*1e-3; e2 = e1 + td(k)*1e-3; e3 = e2 + ti(k)*1e-3;
  col = zeros(size(z)); col(z < e1) = Ht; col(z >= e1 & z < e2) = Hd(k); col(z >= e2 & z < e3) = Ht;
  col = col + 60*randn(size(z)).*(z < e3);         % texture
  HU(:, k) = col;
end
fprintf('1. Synthetic section: total thickness %.2f +- %.2f mm (min %.2f, max %.2f)\n', mean(to+td+ti), std(to+td+ti), min(to+td+ti), max(to+td+ti));
% ---- 2. porosity model (41.8), Aubry et al. 2003; here H is mapped with HU_bone = 1000 ----
phi = min(max(1 - HU/1000, 0), 1);
rho = phi*rw + (1 - phi)*2100;  c = phi*cw + (1 - phi)*2900;
amin = 0.2; amax = 8; beta = 0.5;                 % dB/mm at 1.5 MHz (original work)
adb = amin + (amax - amin)*phi.^beta;  adb(HU < 50) = 0;
fprintf('2. Porosity model: 700 HU -> %.0f m/s, %.0f kg/m3; 400 HU -> %.0f m/s, %.0f kg/m3\n', ...
  0.3*cw + 0.7*2900, 0.3*rw + 0.7*2100, 0.6*cw + 0.4*2900, 0.6*rw + 0.4*2100);
% ---- 3. travel-time advance and phase screen ----
bone = HU > 50;
adv = sum(bone.*(1/cw - 1./c), 1)*dz;             % s, advance relative to water (41.1)
ph = 2*pi*f*adv; ph0 = ph - mean(ph);
sig = std(ph0);
fprintf('3. Advance %.2f to %.2f us; rms phase across the aperture %.2f rad -> exp(-sig^2) = %.3f\n', min(adv)*1e6, max(adv)*1e6, sig, exp(-sig^2));
G = abs(mean(exp(1i*ph0)))^2;
fprintf('   this one screen: |mean(exp(i phi))|^2 = %.3f (one realization, not an average)\n', G);
% ---- 4. five published speed mappings for the same section ----
maps = {@(H) 1410 + 0.78*H, @(H) 1330 + 1.7*H, @(H) 1080 + 1.1*H, @(H) 1270 + 0.81*H, @(H) 1410 + 1.0*H};
names = {'1410+0.78H', '1330+1.7H', '1080+1.1H', '1270+0.81H', '1410+1.0H'};
fprintf('4. Five fits of Webb et al. 2018 at 1000 HU: '); fprintf('%.0f ', cellfun(@(m) m(1000), maps)); fprintf('m/s\n');
for m = 1:numel(maps)
  cm = maps{m}(HU); cm(~bone) = cw; advm = sum(bone.*(1/cw - 1./cm), 1)*dz; phm = 2*pi*f*advm;
  d = angle(exp(1i*(phm - ph))); d = d - mean(d);
  fprintf('   %-11s mean advance %.2f us (porosity model %.2f us); rms phase difference from the porosity model %.2f rad\n', names{m}, mean(advm)*1e6, mean(adv)*1e6, std(d));
end
% ---- 5. CT blur: Gaussian of 1.0 mm FWHM along the ray ----
s = 1.0e-3/2.3548; kz = -4*s:dz:4*s; ker = exp(-kz.^2/(2*s^2)); ker = ker/sum(ker);
HB = zeros(size(HU)); for k = 1:numel(x), HB(:, k) = conv(HU(:, k), ker', 'same'); end
pk = max(HU(1:round(3e-3/dz), :)); pkB = max(HB(1:round(3e-3/dz), :));
phiB = min(max(1 - HB/1000, 0), 1); cB = phiB*cw + (1 - phiB)*2900; boneB = HB > 50;
advB = sum(boneB.*(1/cw - 1./cB), 1)*dz;
thk = sum(bone, 1)*dz*1e3; thkB = sum(boneB, 1)*dz*1e3;
fprintf('5. Blur 1 mm FWHM: outer-table peak %.0f -> %.0f HU; bone thickness %.2f -> %.2f mm; advance %.3f -> %.3f us (%.1f %%)\n', ...
  mean(pk), mean(pkB), mean(thk), mean(thkB), mean(adv)*1e6, mean(advB)*1e6, 100*(mean(advB)/mean(adv) - 1));
% ---- 6. skull density ratio per ray (Chang et al. 2019 definition), on the blurred image ----
sdr = zeros(1, numel(x));
for k = 1:numel(x)
  v = HB(:, k); n = numel(v); mid = round(n/2);
  [~, i1] = max(v(1:round((to(k) + td(k)/2)*1e-3/dz)));          % outer-table maximum
  e2 = round((to(k) + td(k))*1e-3/dz); [~, i2] = max(v(e2-round(1e-3/dz):min(n, e2+round(3e-3/dz)))); i2 = i2 + e2 - round(1e-3/dz) - 1;
  sdr(k) = min(v(i1:i2))/mean([v(i1) v(i2)]);
end
fprintf('6. Skull density ratio (blurred image): %.2f +- %.2f across the rays (min %.2f, max %.2f)\n', mean(sdr), std(sdr), min(sdr), max(sdr));
fprintf('   correlation of SDR with the diploe CT value %.2f, with the diploe thickness %.2f\n', corr(Hd(:), sdr(:)), corr(td(:), sdr(:)));
% ---- figure ----
figure; subplot(2,1,1); imagesc(x*1e3, z*1e3, HU); axis ij; colorbar; xlabel('x (mm)'); ylabel('depth (mm)'); title('synthetic CT (HU)');
subplot(2,1,2); plot(x*1e3, ph0, 'b-', x*1e3, sdr*5 - 2, 'r--'); xlabel('x (mm)'); ylabel('rad'); legend('phase screen (rad)', '5 x SDR - 2'); grid on;
