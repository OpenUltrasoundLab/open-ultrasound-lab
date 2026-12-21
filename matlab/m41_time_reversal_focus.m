% m41_time_reversal_focus.m -- Module 41: focusing through an absorbing, heterogeneous bone layer
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Open Ultrasound Lab. Base MATLAB / GNU Octave, no toolboxes, anonymous functions only.
% 2-D FDTD (2nd order, staggered grid, as in the Module 15 lab) with a loss term of equal rate on
% pressure and velocity (alpha = a/c, no dispersion). A 32-element linear array focuses at 20 mm
% through a bone layer of varying thickness and speed. Four drives, each with the same emitted energy:
%   water   : geometric delays, no layer (reference)
%   none    : geometric delays through the layer (no correction)
%   delays  : delays measured from a source at the target (phase correction, equal amplitudes)
%   TR      : time reversal of the recorded signals (amplitude and waveform)
clear; clc; tic;
f0 = 1e6; cw = 1500; rw = 1000;
dx = 0.1e-3; nx = 320; nz = 260; x = ((0:nx-1) - (nx-1)/2)*dx; z = (0:nz-1)*dx;
[X, Z] = meshgrid(x, z);                                   % arrays are nz x nx
% ---- bone layer: two wavy faces, speed 2400-2900 m/s, 1850 kg/m3, 150 Np/m at 1 MHz ----
z1 = 6e-3 + 0.6e-3*sin(2*pi*X/15e-3);  z2 = z1 + 4e-3 + 1.0e-3*sin(2*pi*X/9e-3 + 1);
layer = (Z >= z1) & (Z <= z2);
cl = 2650 + 250*sin(2*pi*X/7e-3 + 0.5).*cos(2*pi*Z/3e-3);
alpha = 150;                                               % Np/m
mk = @(on) deal(cw + on*(layer.*(cl - cw)), rw + on*layer*(1850 - rw), on*layer.*alpha.*cl);
% ---- sponge boundary (20 cells) ----
nb = 20; [I, J] = meshgrid(1:nx, 1:nz);
dd = max(max(nb + 1 - I, I - (nx - nb)), max(nb + 1 - J, J - (nz - nb))); dd = max(dd, 0)/nb;
sponge = 3e6*dd.^2;                                       % 1/s
cmax = 2900; dt = 0.4*dx/cmax; nt = round(26e-6/dt); t = (0:nt-1)*dt;
pulse = @(tt) sin(2*pi*f0*tt).*exp(-((tt - 1.5/f0)/(0.6/f0)).^2);   % about 3 cycles
el = round(linspace(-12e-3, 12e-3, 32)/dx + (nx+1)/2); ez = round(2e-3/dx) + 1; nE = numel(el);
tz = round(20e-3/dx) + 1; tx = round((nx+1)/2);
eIdx = sub2ind([nz nx], ez*ones(nE, 1), el(:)); tIdx = sub2ind([nz nx], tz, tx);
win = abs(Z - 20e-3) < 3e-3 & abs(X) < 6e-3; E = @(S) sum(S(:).^2);
P = @(r) r*exp(1i*2*pi*f0*t(:));                             % complex amplitude at f0
names = {'water', 'none', 'delays', 'TR'}; pk = zeros(1,4); shift = pk; dz = pk;
% six runs: 1-2 record a source at the target through the layer and in water; 3-6 the four drives
for run = 1:6
  if run == 1 || run >= 4, [c, rho, a] = mk(1); else, [c, rho, a] = mk(0); end
  if run <= 2
    srcIdx = tIdx; S = 1e6*pulse(t); recIdx = eIdx;
  else
    if run == 3                                               % build the drives once
      tw = zeros(nE,1); for k = 1:nE, [~, i] = max(abs(recW(k,:))); tw(k) = t(i); end
      xc = real(ifft(fft(recB, [], 2).*conj(fft(recW, [], 2)), [], 2));   % cross-correlation, layer vs water
      [~, lag] = max(xc, [], 2); lag = lag - 1; lag(lag > nt/2) = lag(lag > nt/2) - nt;
      tb = tw + lag*dt;                                           % arrival through the layer
      fprintf('Layer advance at the elements: %.2f to %.2f us (cross-correlation with the water recording)\n', min(tw - tb)*1e6, max(tw - tb)*1e6);
      geo = tw - min(tw); dl = tb - min(tb); Sgeo = zeros(nE, nt); Sdel = Sgeo;
      for k = 1:nE, Sgeo(k,:) = pulse(t - (max(geo) - geo(k))); Sdel(k,:) = pulse(t - (max(dl) - dl(k))); end
      Str = fliplr(recB); Str = Str*sqrt(E(Sgeo)/E(Str)); Sdel = Sdel*sqrt(E(Sgeo)/E(Sdel));
      drives = {Sgeo, Sgeo, Sdel, Str};
    end
    m = run - 2; srcIdx = eIdx; S = 1e6*drives{m}; recIdx = tIdx;
  end
  % ---- FDTD: staggered grid, loss rate a on p and v, sponge at the edges ----
  p = zeros(nz,nx); vx = zeros(nz,nx+1); vz = zeros(nz+1,nx); rec = zeros(numel(recIdx), nt); peakmap = zeros(nz,nx);
  K = rho.*c.^2; d1 = 1 + dt*(a + sponge)/2; d2 = 1 - dt*(a + sponge)/2;
  avx = @(q) [q(:,1) (q(:,1:end-1) + q(:,2:end))/2 q(:,end)]; avz = @(q) [q(1,:); (q(1:end-1,:) + q(2:end,:))/2; q(end,:)];
  rx = avx(rho); rz = avz(rho); ax = avx(d1); bx = avx(d2); az = avz(d1); bz = avz(d2);
  for n = 1:nt
    vx(:,2:end-1) = (bx(:,2:end-1).*vx(:,2:end-1) - dt./rx(:,2:end-1).*diff(p,1,2)/dx)./ax(:,2:end-1);
    vz(2:end-1,:) = (bz(2:end-1,:).*vz(2:end-1,:) - dt./rz(2:end-1,:).*diff(p,1,1)/dx)./az(2:end-1,:);
    p = (d2.*p - dt*K.*(diff(vx,1,2) + diff(vz,1,1))/dx)./d1;
    p(srcIdx) = p(srcIdx) + dt*S(:,n);
    rec(:,n) = p(recIdx); if run > 2, peakmap = max(peakmap, abs(p)); end
  end
  if run == 1, recB = rec; elseif run == 2, recW = rec; else
    pk(m) = max(abs(rec)); pm = peakmap.*win; [~, i] = max(pm(:)); shift(m) = X(i)*1e3; dz(m) = Z(i)*1e3 - 20;
  end
end
% run 3 is the water reference (geometric delays, no layer)
fprintf('Peak pressure at the target relative to water (same emitted energy), and where the largest peak lies:\n');
for m = 1:4
  fprintf('  %-7s %5.1f %% of water (intensity %5.1f %%); largest peak at x = %+.1f mm, z - 20 mm = %+.1f mm\n', names{m}, 100*pk(m)/pk(1), 100*(pk(m)/pk(1))^2, shift(m), dz(m));
end
fprintf('Runtime %.0f s\n', toc);
figure; imagesc(x*1e3, z*1e3, layer + 0.5*(peakmap/max(peakmap(:)))); axis image; xlabel('x (mm)'); ylabel('z (mm)'); title('bone layer and peak pressure of the last drive (TR)');
