% m43_fwi_2d_frequency.m -- Module 43: frequency-domain full-waveform inversion on a ring
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Open Ultrasound Lab. Base MATLAB / GNU Octave, no toolboxes, anonymous functions only.
% Helmholtz equation (lap + w^2 m) u = -f with m = 1/c^2, fourth-order Laplacian, quadratic absorbing sponge.
% Part 1: data from a finer grid (0.3 mm, wider sponge) than the inversion grid (0.5 mm): no inverse crime.
% Part 2: adjoint-state gradient with source-amplitude estimation, checked by central finite differences.
% Part 3: inversion by gradient descent with Barzilai-Borwein steps, low to high frequency (150-300 kHz),
%         from water; then from a wrong start (1650 m/s) at 300 kHz only, and with frequency continuation.
clear; clc; tic;
cw = 1500; NE = 40; Rr = 0.020; ang = 2*pi*((0:NE-1)' + 0.5)/NE; EL = [Rr*cos(ang) Rr*sin(ang)];
freqs = [150 200 250 300]*1e3;
ph = @(X, Y) 1./sqrt(((X.^2 + Y.^2) <= 0.015^2).*(1/1420^2 - 1/cw^2) + (((X-0.004).^2 + (Y-0.003).^2) <= 0.003^2).*(1/1550^2 - 1/1420^2) + 1/cw^2);
% grid builder: half-width, step, sponge width, sponge strength -> struct fields via deal
mkgrid = @(half, h, sp, eta) deal(round(2*half/h) + 1, -half + h*(0:round(2*half/h)));
BUILD = ['n = numel(xg); [X, Y] = meshgrid(xg, xg); ' ...
  'e1 = ones(n,1); D = spdiags([-e1/12 16*e1/12 -30*e1/12 16*e1/12 -e1/12], -2:2, n, n)/h^2; I = speye(n); Lap = kron(I, D) + kron(D, I); ' ...
  'dd = max(max(abs(X), abs(Y)) - (half - sp), 0)/sp; et = etam*dd.^2; et = et''; et = et(:); ' ...
  'Pw = sparse(NE, n*n); for q = 1:NE, fi = (EL(q,1) + half)/h; fj = (EL(q,2) + half)/h; i0 = floor(fi); j0 = floor(fj); u = fi - i0; v = fj - j0; ' ...
  '  Pw(q, j0*n + i0 + 1) = (1-u)*(1-v); Pw(q, j0*n + i0 + 2) = u*(1-v); Pw(q, (j0+1)*n + i0 + 1) = (1-u)*v; Pw(q, (j0+1)*n + i0 + 2) = u*v; end; ' ...
  'Fsrc = -full(Pw'')/h^2;'];
%% Part 1. data on a finer grid (h = 0.3 mm), inversion grid h = 0.5 mm
half = 0.045; h = 0.3e-3; sp = 0.018; etam = 1.5; xg = -half + h*(0:round(2*half/h)); eval(BUILD);
cg = ph(X, Y); mt = (1./cg.^2)'; mt = mt(:); dobs = cell(1, numel(freqs));
for q = 1:numel(freqs), w = 2*pi*freqs(q); A = Lap + spdiags(w^2*mt.*(1 + 1i*et).^2, 0, n*n, n*n); dobs{q} = Pw*(A\Fsrc); end
tdat = toc; ndat = n;
half = 0.04; h = 0.5e-3; sp = 0.015; etam = 1.0; xg = -half + h*(0:round(2*half/h)); eval(BUILD);
msk = (X.^2 + Y.^2) <= 0.018^2; msk = msk'; idx = find(msk(:)); mw = 1/cw^2;
cg = ph(X, Y); mtr = (1./cg.^2)'; mtr = mtr(:); xt = mtr(idx)/mw - 1;     % true model on the inversion grid, as x = m/mw - 1
Wd = 1 - eye(NE);                                                        % the transmitting element does not record its own shot
% misfit, source factor and gradient at frequency q for model vector x (unknowns inside the mask)
FG = ['m = mw*ones(n*n,1); m(idx) = mw*(1 + x); w = 2*pi*freqs(q); A = Lap + spdiags(w^2*m.*(1 + 1i*et).^2, 0, n*n, n*n); ' ...
  '[Lf, Uf, Pf, Qf] = lu(A); U = Qf*(Uf\(Lf\(Pf*Fsrc))); Dm = Pw*U; d = dobs{q}; ' ...
  'al = sum(sum(conj(Wd.*Dm).*d))/sum(sum(Wd.*abs(Dm).^2)); r = Wd.*(al*Dm - d); nd = sum(sum(Wd.*abs(d).^2)); J = 0.5*sum(abs(r(:)).^2)/nd; ' ...
  'if wantg, V = Pf''*(Lf''\(Uf''\(Qf''*(conj(al)*(Pw''*r))))); gm = -real(sum(conj(V).*U, 2))*w^2; g = gm(idx)*mw/nd; end;'];
% note: A'' is the conjugate transpose, so the line above solves A^H V = conj(al) R^T r with the same LU factors
fprintf('Part 1: data grid %d x %d (0.3 mm), inversion grid %d x %d (0.5 mm); %d elements on a %.0f mm ring; %d frequencies; data in %.1f s\n', ndat, ndat, n, n, NE, Rr*1e3, numel(freqs), tdat);
x = xt; q = 1; wantg = false; eval(FG); fprintf('  misfit of the TRUE model against the independent data: J = %.2e at 150 kHz (not zero: model error of the coarser grid)\n', J);
q = 4; eval(FG); fprintf('                                                       J = %.2e at 300 kHz\n', J);
%% Part 2. gradient check (43.20)
randn('seed', 3); x0 = 0.5*xt + 0.01*randn(size(xt)); dx = 1e-3*randn(size(xt)); q = 2; wantg = true; x = x0; eval(FG); g0 = g;
wantg = false; fprintf('Part 2: central differences against the adjoint gradient (200 kHz)\n');
for ep = [1 1e-1 1e-2 1e-3]
  x = x0 + ep*dx; eval(FG); Jp = J; x = x0 - ep*dx; eval(FG); Jm = J; fd = (Jp - Jm)/(2*ep);
  fprintf('  eps %-6g finite difference %.6e  adjoint %.6e  relative difference %.1e\n', ep, fd, g0'*dx, abs(fd - g0'*dx)/abs(g0'*dx));
end
%% Part 3. inversion: gradient descent with Barzilai-Borwein steps and box bounds
lo = (cw/1700)^2 - 1; hi = (cw/1350)^2 - 1; cof = @(x) cw./sqrt(1 + x); rmsc = @(x) sqrt(mean((cof(x) - cof(xt)).^2));
cen = find(idx == (round((0.003 + half)/h))*n + round((0.004 + half)/h) + 1);   % node at the 1550 m/s inclusion center
runs = {'water start, 150 -> 300 kHz', 1500, 1:4, 6; 'start 1650 m/s, 300 kHz only', 1650, 4, 24; 'start 1650 m/s, 150 -> 300 kHz', 1650, 1:4, 6};
% delay error of the 1650 m/s start on the 30 mm diameter of fat: 0.03*(1/1420 - 1/1650) = 2.94 us; T/2 = 1.67 us at 300 kHz, 3.33 us at 150 kHz (43.21)
for rr = 1:3
  x = ((cw/runs{rr,2})^2 - 1)*ones(size(xt)); nev = 0; fprintf('Part 3, %s: start rms speed error %.1f m/s\n', runs{rr,1}, rmsc(x));
  for q = runs{rr,3}
    wantg = true; eval(FG); nev = nev + 1; J0 = J; xo = x; go = g; st = 0.05/max(abs(g));
    for it = 1:runs{rr,4}
      xn = min(max(x - st*g, lo), hi); xs = x; gs = g; Js = J; x = xn; eval(FG); nev = nev + 1;
      bt = 0; while J > Js && bt < 6, st = st/4; x = min(max(xs - st*gs, lo), hi); eval(FG); nev = nev + 1; bt = bt + 1; end
      s1 = x - xs; y1 = g - gs; if s1'*y1 > 0, st = (s1'*s1)/(s1'*y1); end
    end
    fprintf('    %3.0f kHz: J %.2e -> %.2e; rms speed error %.1f m/s; inclusion center %.0f m/s (true 1550)\n', freqs(q)/1e3, J0, J, rmsc(x), cof(x(cen)));
  end
  fprintf('    %d misfit evaluations\n', nev);
  if rr == 1, xa = x; end
end
figure; img = cw*ones(n); v = cw*ones(n*n,1); v(idx) = cof(xa); img = reshape(v, n, n)'; imagesc(xg*1e3, xg*1e3, img, [1400 1580]); axis image xy; colorbar; title('FWI, water start, 150-300 kHz: speed (m/s)');
fprintf('runtime %.1f s\n', toc);
