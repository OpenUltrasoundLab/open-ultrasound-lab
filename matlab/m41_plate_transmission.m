% m41_plate_transmission.m -- Module 41: transmission of sound through bone plates
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Open Ultrasound Lab. Base MATLAB / GNU Octave, no toolboxes, anonymous functions only.
%  1. Three-layer formula (41.4) against the impedance recursion (transfer matrix), lossless
%  2. Three-layer skull (outer 1.5 / diploe 4.0 / inner 1.0 mm) against frequency
%  3. Solid plate: 6 x 6 boundary system against the closed form (symmetric and
%     antisymmetric impedances); fluid against solid plate versus angle
%  4. Far skull wall seen from the brain: reflection |R| and standing-wave ratio (41.12)
% Time convention exp(-i w t); attenuation alpha in Np/m makes k = w/c + i*alpha.
clear; clc;
cw = 1500; rw = 1000;                   % water
cb = 2800; rb = 1850; ab = 92;          % cortical bone, Np/m per MHz (4 dB/cm at 0.5 MHz)
ct = 2300; rt = 1700; at = 184;         % trabecular bone (diploe)
cs = 1500; as = 260;                    % shear speed, shear attenuation (Np/m per MHz)
cbr = 1560; rbr = 1040;                 % brain
kzf = @(c, a, w, kx) sqrt((w./c + 1i*a).^2 - kx.^2);   % vertical wavenumber
fixim = @(s) s .* (1 - 2*(imag(s) < 0));               % choose Im >= 0
% Fluid layers use the impedance recursion (equivalent to transfer matrices, stable beyond the
% critical angle): Z_in = p/v at each face, from the last layer back to the first. Anonymous
% functions cannot loop, so the recursion is written out where it is used.

%% 1. three-layer formula (41.4) against the recursion, lossless 6.5 mm plate
d = 6.5e-3; m = rb*cb/(rw*cw);
fprintf('1. Lossless 6.5 mm plate, normal incidence: (41.4) against the recursion\n');
for f = [0.2154 0.3231 0.5 0.6462 1.0]*1e6
  kb = 2*pi*f/cb;
  T41 = 4/(4*cos(kb*d)^2 + (m + 1/m)^2*sin(kb*d)^2);
  % recursion: one layer between water half-spaces
  w = 2*pi*f; kx = 0; Zl = rw*w/fixim(kzf(cw,0,w,kx)); s = fixim(kzf(cb,0,w,kx)); Z = rb*w/s;
  r = (Zl - Z)/(Zl + Z); e = exp(1i*s*d); p0 = 1 + r*e^2; pd = e*(1 + r); v0 = (1 - r*e^2)/Z;
  Zin = p0/v0; Z1 = rw*w/fixim(kzf(cw,0,w,kx)); R = (Zin - Z1)/(Zin + Z1); T = (1 + R)*pd/p0;
  fprintf('   f = %.4f MHz   (41.4) %.6f   recursion %.6f   |R|^2+|T|^2-1 = %.1e\n', f/1e6, T41, abs(T)^2, abs(R)^2 + abs(T)^2 - 1);
end
fprintf('   resonances n*c/(2d): %.1f %.1f %.1f kHz; quarter-wave minimum 4/(m+1/m)^2 = %.4f\n', (1:3)*cb/(2*d)/1e3, 4/(m+1/m)^2);

%% 2. three-layer skull, water on both sides, normal incidence, attenuation on
fprintf('\n2. Three-layer skull (outer 1.5, diploe 4.0, inner 1.0 mm), intensity transmission\n');
for fM = [0.22 0.5 0.65 1.0 2.0]
  f = fM*1e6; w = 2*pi*f; kx = 0;
  L = [1.5e-3 cb rb ab*fM; 4.0e-3 ct rt at*fM; 1.0e-3 cb rb ab*fM];
  Zl = rw*w/fixim(kzf(cw,0,w,kx)); tf = 1;
  for k = size(L,1):-1:1
    s = fixim(kzf(L(k,2), L(k,4), w, kx)); Z = L(k,3)*w/s; r = (Zl - Z)/(Zl + Z); e = exp(1i*s*L(k,1));
    p0 = 1 + r*e^2; pd = e*(1 + r); v0 = (1 - r*e^2)/Z; Zl = p0/v0; tf = tf*pd/p0;
  end
  Z1 = rw*w/fixim(kzf(cw,0,w,kx)); R = (Zl - Z1)/(Zl + Z1); T = (1 + R)*tf;
  Lp = [6.5e-3 cb rb ab*fM]; s = fixim(kzf(cb, ab*fM, w, 0)); Z = rb*w/s; Zl2 = rw*w/fixim(kzf(cw,0,w,0));
  r = (Zl2 - Z)/(Zl2 + Z); e = exp(1i*s*6.5e-3); p0 = 1 + r*e^2; pd = e*(1 + r); v0 = (1 - r*e^2)/Z; Zi = p0/v0; R2 = (Zi - Z1)/(Zi + Z1); T2 = (1 + R2)*pd/p0;
  fprintf('   %.2f MHz: three layers %.4f   homogeneous 6.5 mm plate %.4f\n', fM, abs(T)^2, abs(T2)^2);
end

%% 3. solid plate: 6 x 6 system and closed form
fprintf('\n3. Solid plate 6.5 mm, 0.65 MHz, attenuation on: 6x6 system, closed form, fluid model\n');
d = 6.5e-3; fM = 0.65; f = fM*1e6; w = 2*pi*f;
aL = ab*fM; aS = as*fM;
angs = [0 4 8 10 12 16 20 24 25 30 35 40 45];
for th = angs
  kx = w/cw*sind(th); kL = w/cb + 1i*aL; kS = w/cs + 1i*aS;
  mu = rb*(w/kS)^2; lam = rb*(w/kL)^2 - 2*mu;
  al = fixim(sqrt(kL^2 - kx^2)); be = fixim(sqrt(kS^2 - kx^2)); k1 = fixim(kzf(cw,0,w,kx));
  P = @(s) [1i*s*rw*w^2; -lam*(kx^2 + s^2) - 2*mu*s^2; -2*mu*kx*s];  % rho_w w^2 uz, szz, sxz of a P wave
  S = @(s) [1i*kx*rw*w^2; -2*mu*kx*s; mu*(s^2 - kx^2)];              % the same for an S wave
  Fl = @(s) [1i*s; -1; 0];                                           % fluid wave (rows scaled alike)
  eA = exp(1i*al*d); eB = exp(1i*be*d);
  A = zeros(6); b = zeros(6,1);
  c0 = [P(al), P(-al)*eA, S(be), S(-be)*eB]; cd = [P(al)*eA, P(-al), S(be)*eB, S(-be)];
  refl = Fl(-k1); inc = Fl(k1);
  A(1:3,1) = [refl(1:2); 0]; A(1:3,2:5) = -c0; b(1:3) = [-inc(1:2); 0];
  A(4:6,2:5) = cd; tr = Fl(k1); A(4:6,6) = -[tr(1:2); 0];
  x = A\b; R6 = x(1); T6 = x(6);
  % closed form (symmetric / antisymmetric impedances)
  ZL = rb*w/al; ZS = rb*w/be; Z1 = rw*w/k1; s2 = (kx/kS)^2; c2 = 1 - 2*s2; q2 = 4*s2*(1 - s2);
  Zs = 1i*(ZL*c2^2*cot(al*d/2) + ZS*q2*cot(be*d/2)); Za = -1i*(ZL*c2^2*tan(al*d/2) + ZS*q2*tan(be*d/2));
  Tc = Z1*(Zs - Za)/((Zs + Z1)*(Za + Z1));
  % fluid plate (no shear) at the same angle
  s = fixim(kzf(cb, aL, w, kx)); Z = rb*w/s; Zl = rw*w/k1; r = (Zl - Z)/(Zl + Z); e = exp(1i*s*d);
  p0 = 1 + r*e^2; pd = e*(1 + r); v0 = (1 - r*e^2)/Z; Zi = p0/v0; Rf = (Zi - Z1)/(Zi + Z1); Tf = (1 + Rf)*pd/p0;
  fprintf('   %2d deg: solid %.4f (closed form %.4f, |dT| %.1e)   fluid %.4f   fluid/solid %.3f\n', th, abs(T6)^2, abs(Tc)^2, abs(T6 - Tc), abs(Tf)^2, abs(Tf)^2/abs(T6)^2);
end
fprintf('   critical angles: %.2f deg (1500/2800), %.2f deg (1540/2820), %.2f deg (1500/2300)\n', asind(1500/2800), asind(1540/2820), asind(1500/2300));

%% 4. far wall seen from the brain: brain | inner 1.0, diploe 4.0, outer 1.5 mm | water
fprintf('\n4. Far skull wall from the brain, normal incidence, attenuation on\n');
fs = linspace(0.2, 0.7, 1001); R3 = zeros(size(fs)); RP = R3;
for i = 1:numel(fs)
  fM = fs(i); w = 2*pi*fM*1e6;
  for mdl = 1:2
    if mdl == 1, L = [1.0e-3 cb rb ab*fM; 4.0e-3 ct rt at*fM; 1.5e-3 cb rb ab*fM]; else, L = [6.5e-3 cb rb ab*fM]; end
    Zl = rw*cw; for k = size(L,1):-1:1
      s = fixim(kzf(L(k,2), L(k,4), w, 0)); Z = L(k,3)*w/s; r = (Zl - Z)/(Zl + Z); e = exp(1i*s*L(k,1));
      Zl = (1 + r*e^2)/((1 - r*e^2)/Z); end
    Z1 = rbr*cbr; R = abs((Zl - Z1)/(Zl + Z1)); if mdl == 1, R3(i) = R; else, RP(i) = R; end
  end
end
sw = @(r) (1 + r)./(1 - r);
pick = @(v, f0) v(find(abs(fs - f0) == min(abs(fs - f0)), 1));
fprintf('   three layers: |R| = %.2f %.2f %.2f %.2f at 0.22 0.30 0.50 0.65 MHz\n', pick(R3,0.22), pick(R3,0.30), pick(R3,0.50), pick(R3,0.65));
[mn, i1] = min(R3); [mx, i2] = max(R3);
fprintf('   three layers 0.2-0.7 MHz: min %.2f at %.3f MHz, max %.2f at %.3f MHz -> ratio at the wall %.1f to %.1f\n', mn, fs(i1), mx, fs(i2), sw(mn), sw(mx));
[mn, i1] = min(RP); [mx, i2] = max(RP);
fprintf('   6.5 mm plate 0.2-0.7 MHz: min %.2f at %.3f MHz, max %.2f at %.3f MHz -> ratio %.1f to %.1f\n', mn, fs(i1), mx, fs(i2), sw(mn), sw(mx));
fprintf('   half-space brain|cortical bone: |R| = %.2f -> ratio %.1f\n', (rb*cb - rbr*cbr)/(rb*cb + rbr*cbr), sw((rb*cb - rbr*cbr)/(rb*cb + rbr*cbr)));
for fM = [0.3 0.65]
  att = exp(-2*6.9*fM*0.15); fprintf('   150 mm from the wall at %.2f MHz: brain factor %.3f, ratio %.2f with |R| = 0.68\n', fM, att, sw(0.68*att));
end
