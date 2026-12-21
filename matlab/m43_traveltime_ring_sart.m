% m43_traveltime_ring_sart.m -- Module 43: straight-ray travel-time tomography, coverage and filtered back-projection
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Open Ultrasound Lab. Base MATLAB / GNU Octave, no toolboxes, anonymous functions only.
% Part 1: exact straight-ray system matrices (cell chord lengths) for three acquisitions over the same
%         24 x 24 grid (100 mm square, unknowns inside r <= 47 mm): a ring of 32 elements (all pairs),
%         two opposed linear arrays of 32 (all pairs), and one array with rays within +-25 deg (echo-like), sampled at
%         11 angles (352 rays, fewer than the 392 unknowns) and at 41 angles (1312 rays).
%         Singular values: how many directions of the image each geometry measures, and how fast they decay.
% Part 2: one inclusion (+40 m/s, radius 8 mm at (10, -5) mm), data = exact chords through the disc
%         (not the cell model), reconstructed by Tikhonov with a gradient penalty (as in Demo 43.2) and by SART.
% Part 3: filtered back-projection of an ellipse phantom from its analytic Radon transform.
clear; clc; tic;
R = 0.05; nx = 24; h = 2*R/nx; cb = 1500; rin = 0.047;
xc = -R + ((1:nx) - 0.5)*h; [XC, YC] = meshgrid(xc, xc); inside = hypot(XC, YC) <= rin;
map = zeros(nx); map(inside') = 1:nnz(inside); map = map';    % unknown index of each cell (0 = not an unknown)
nU = nnz(inside);
% exact chord lengths of a segment through the cells (Siddon): parametric crossings with all grid lines
grid_l = -R + (0:nx)*h;
chords = @(x0, y0, x1, y1) deal(0);   % placeholder (redefined in the loop below for clarity)
geoms = {'ring', 'pair', 'echo', 'echo41'}; A = cell(1, 4); RAYS = cell(1, 4);
for g = 1:4
  switch geoms{g}
    case 'ring', t = 2*pi*((0:31) + 0.5)/32; P = [R*cos(t); R*sin(t)]';   % elements on the circle of radius R
      [I, J] = find(triu(ones(32), 1)); rays = [P(I, :) P(J, :)];
    case 'pair', xe = -R + ((0:31) + 0.5)*2*R/32; [I, J] = meshgrid(1:32, 1:32);
      rays = [xe(I(:))' R*ones(numel(I), 1) xe(J(:))' -R*ones(numel(I), 1)];
    case {'echo', 'echo41'}, nang = 11 + 30*(g == 4); xe = -R + ((0:31) + 0.5)*2*R/32; th = linspace(-25, 25, nang)*pi/180; rays = zeros(32*nang, 4); q = 0;
      for i = 1:32, for k = 1:nang
        tt = 2*R/cos(th(k)); xend = xe(i) + tt*sin(th(k));
        if xend > R, tt = (R - xe(i))/sin(th(k)); elseif xend < -R, tt = (-R - xe(i))/sin(th(k)); end
        q = q + 1; rays(q, :) = [xe(i) R xe(i) + tt*sin(th(k)) R - tt*cos(th(k))];
      end, end
  end
  M = size(rays, 1); rows = []; cols = []; vals = [];
  for r = 1:M
    x0 = rays(r, 1); y0 = rays(r, 2); dx = rays(r, 3) - x0; dy = rays(r, 4) - y0; L = hypot(dx, dy);
    a = [0 1];
    if abs(dx) > 1e-15, a = [a (grid_l - x0)/dx]; end
    if abs(dy) > 1e-15, a = [a (grid_l - y0)/dy]; end
    a = sort(a(a >= 0 & a <= 1)); a = a([true diff(a) > 1e-12]);
    am = (a(1:end-1) + a(2:end))/2; ii = floor((x0 + am*dx + R)/h) + 1; jj = floor((y0 + am*dy + R)/h) + 1; ln = diff(a)*L;
    ok = ii >= 1 & ii <= nx & jj >= 1 & jj <= nx; ii = ii(ok); jj = jj(ok); ln = ln(ok);
    u = map(sub2ind([nx nx], jj, ii)); keep = u > 0;
    rows = [rows r*ones(1, nnz(keep))]; cols = [cols u(keep)]; vals = [vals ln(keep)];
  end
  A{g} = sparse(rows, cols, vals, M, nU); RAYS{g} = rays;
end
fprintf('Part 1: %d unknown cells of %.2f mm\n', nU, h*1e3);
for g = 1:4
  s = svd(full(A{g})); s = s/s(1);
  fprintf('  %-5s %4d rays: rank %3d (s > 1e-6 s1); singular values above 1e-2: %3d, above 1e-3: %3d; s at 50 %% of the unknowns %.3g\n', geoms{g}, size(A{g}, 1), nnz(s > 1e-6), nnz(s > 1e-2), nnz(s > 1e-3), s(round(nU/2)));
end
%% Part 2. one inclusion
cx = 0.010; cy = -0.005; a = 0.008; ci = 1540; ds = 1/ci - 1/cb;           % slowness contrast, s/m
chordDisc = @(x0, y0, x1, y1) max(0, min(hypot(x1-x0, y1-y0), -((x0-cx)*(x1-x0) + (y0-cy)*(y1-y0))/hypot(x1-x0, y1-y0) + sqrt(max(0, (((x0-cx)*(x1-x0) + (y0-cy)*(y1-y0))/hypot(x1-x0, y1-y0))^2 - ((x0-cx)^2 + (y0-cy)^2 - a^2)))) ...
                                  - max(0, -((x0-cx)*(x1-x0) + (y0-cy)*(y1-y0))/hypot(x1-x0, y1-y0) - sqrt(max(0, (((x0-cx)*(x1-x0) + (y0-cy)*(y1-y0))/hypot(x1-x0, y1-y0))^2 - ((x0-cx)^2 + (y0-cy)^2 - a^2)))));
% gradient operator between neighboring unknown cells
Gr = []; Gc = []; Gv = []; q = 0;
for j = 1:nx, for i = 1:nx
  p = map(j, i); if p == 0, continue; end
  if i < nx && map(j, i+1) > 0, q = q + 1; Gr = [Gr q q]; Gc = [Gc p map(j, i+1)]; Gv = [Gv 1 -1]; end
  if j < nx && map(j+1, i) > 0, q = q + 1; Gr = [Gr q q]; Gc = [Gc p map(j+1, i)]; Gv = [Gv 1 -1]; end
end, end
Gm = sparse(Gr, Gc, Gv, q, nU);
truth = zeros(nU, 1); for j = 1:nx, for i = 1:nx, if map(j, i) > 0, truth(map(j, i)) = (hypot(XC(j, i) - cx, YC(j, i) - cy) <= a)*ds; end, end, end
lam = 0.02;  % gradient-penalty weight, m (rows are lengths in m)
fprintf('Part 2: inclusion %+d m/s, radius %.0f mm at (%.0f, %.0f) mm; Tikhonov lambda = %.3f; data = exact chords, no noise\n', ci - cb, a*1e3, cx*1e3, cy*1e3, lam);
for g = 1:4
  rays = RAYS{g}; d = zeros(size(rays, 1), 1); for r = 1:numel(d), d(r) = ds*chordDisc(rays(r,1), rays(r,2), rays(r,3), rays(r,4)); end
  xt = (A{g}'*A{g} + lam^2*(Gm'*Gm)) \ (A{g}'*d);
  % SART (relaxation 1, 60 sweeps)
  rs = full(sum(A{g}, 2)); rs(rs == 0) = 1; cs = full(sum(A{g}, 1))'; cs(cs == 0) = 1; xs = zeros(nU, 1);
  for it = 1:60, xs = xs + (A{g}'*((d - A{g}*xs)./rs))./cs; end
  cval = @(x) 1./(1/cb + x); [~, k0] = min(hypot(XC(inside') - cx, YC(inside') - cy));
  % index of the cell nearest the inclusion center, in unknown order
  [jj, ii] = find(map == map(round((cy + R)/h + 0.5), round((cx + R)/h + 0.5)));
  kc = map(round((cy + R)/h + 0.5), round((cx + R)/h + 0.5));
  rmsT = sqrt(mean((cval(xt) - cval(truth)).^2)); rmsS = sqrt(mean((cval(xs) - cval(truth)).^2));
  fprintf('  %-5s max |d| %5.0f ns | Tikhonov: speed at the center %.1f m/s, rms error %.2f m/s | SART: %.1f m/s, rms %.2f m/s\n', geoms{g}, max(abs(d))*1e9, cval(xt(kc)), rmsT, cval(xs(kc)), rmsS);
  if g == 1, xr = xt; end
  if g == 3, xe3 = xt; end
end
figure; img = nan(nx); img(map > 0) = 1./(1/cb + xr(map(map > 0))); imagesc(xc*1e3, xc*1e3, img); axis image xy; colorbar; title('ring, Tikhonov: speed (m/s)');
%% Part 3. filtered back-projection of an ellipse phantom (slowness perturbation, ns/mm)
dsf = @(c) (1./c - 1/cb)*1e6;
E = [0 0 0.045 0.038 0 dsf(1460); 0.006 0.004 0.026 0.018 0.5 dsf(1520)-dsf(1460); 0.010 0.006 0.005 0.005 0 dsf(1560)-dsf(1520); -0.025 -0.020 0.004 0.004 0 dsf(1560)-dsf(1460)];
W = 0.05; nDet = 129; tau = 2*W/(nDet - 1); tdet = -W + (0:nDet-1)*tau; n = 100; xg = -W + ((1:n) - 0.5)*2*W/n; [Xg, Yg] = meshgrid(xg, xg);
truthI = zeros(n); for e = 1:4, u = (Xg - E(e,1))*cos(E(e,5)) + (Yg - E(e,2))*sin(E(e,5)); v = -(Xg - E(e,1))*sin(E(e,5)) + (Yg - E(e,2))*cos(E(e,5)); truthI = truthI + E(e,6)*((u/E(e,3)).^2 + (v/E(e,4)).^2 <= 1); end
k = -(nDet-1):(nDet-1); ker = zeros(size(k)); ker(k == 0) = 1/(4*tau^2); odd = mod(k, 2) ~= 0; ker(odd) = -1./(pi^2*k(odd).^2*tau^2);   % Ram-Lak (Kak and Slaney)
for nAng = [180 45 20]
  img = zeros(n);
  for ia = 0:nAng-1
    th = pi*ia/nAng; p = zeros(1, nDet);
    for e = 1:4
      gph = th - E(e,5); a2 = (E(e,3)*cos(gph))^2 + (E(e,4)*sin(gph))^2; tt = tdet - E(e,1)*cos(th) - E(e,2)*sin(th);
      in = tt.^2 < a2; p(in) = p(in) + 2*E(e,6)*E(e,3)*E(e,4)*sqrt(a2 - tt(in).^2)/a2;
    end
    q = conv(p, ker, 'same')*tau;
    img = img + interp1(tdet, q, Xg*cos(th) + Yg*sin(th), 'linear', 0)*pi/nAng;
  end
  cs = @(v) 1./(1/cb + v*1e-6); at = @(x, y) img(floor((y + W)/(2*W)*n) + 1, floor((x + W)/(2*W)*n) + 1);
  fprintf('Part 3: FBP with %3d angles: rms error %.2f ns/mm; tumor in gland %.1f m/s, small inclusion in fat %.1f m/s, fat %.1f m/s (true 1560, 1560, 1460)\n', nAng, sqrt(mean((img(:) - truthI(:)).^2)), cs(at(0.010, 0.006)), cs(at(-0.025, -0.020)), cs(at(-0.03, 0.02)));
end
figure; imagesc(xg*1e3, xg*1e3, 1./(1/cb + img*1e-6), [1430 1590]); axis image xy; colorbar; title('FBP, 20 angles: speed (m/s)');
fprintf('runtime %.1f s\n', toc);
