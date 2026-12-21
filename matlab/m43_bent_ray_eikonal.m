% m43_bent_ray_eikonal.m -- Module 43: first arrivals by the eikonal equation, bent rays and Gauss-Newton tomography
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Open Ultrasound Lab. Base MATLAB / GNU Octave, no toolboxes, anonymous functions only.
% The factored eikonal equation |grad(T0 tau)| = s, T0 = s0 |x - xs| (Fomel, Luo and Zhao 2009) is solved by
% fast sweeping (four alternating sweeps, first-order upwind), vectorized over all sources at once.
% Where the two-sided update is not causal, the ordinary one-sided update T = T_neighbor + s h is used.
% Part 1: accuracy against the exact travel time in a linear speed gradient.
% Part 2: straight against bent-ray travel times through a disc inclusion.
% Part 3: travel-time tomography in a ring of 32 elements: data from a 3x finer grid, differenced against a
%         water shot; straight rays (one linear step) against bent rays (Gauss-Newton, rays traced down grad T).
clear; clc; tic;
% ---- solver: s (ny x nx slowness on nodes), h, sources S (ns x 2, coordinates from node (1,1)) -> T (ns x ny*nx) ----
% (written as a script block reused through eval of a string, since scripts here may not define functions)
EIK = [ ...
 'N = nx*ny; ns = size(S,1); [IX, JY] = meshgrid(0:nx-1, 0:ny-1); IX = IX''; JY = JY''; IX = IX(:)''; JY = JY(:)''; sv = s''; sv = sv(:)''; ' ...
 'ic = min(max(round(S(:,1)/h), 0), nx-1); jc = min(max(round(S(:,2)/h), 0), ny-1); s0 = sv(jc*nx + ic + 1)''; ' ...
 'DX = IX*h - S(:,1); DY = JY*h - S(:,2); D = hypot(DX, DY); T0 = s0.*D; Tx = s0.*DX./max(D,1e-300); Ty = s0.*DY./max(D,1e-300); ' ...
 'tau = 1e30*ones(ns, N); fx = false(ns, N); ' ...
 'for q = 1:ns, for jj = floor(S(q,2)/h):floor(S(q,2)/h)+1, for ii = floor(S(q,1)/h):floor(S(q,1)/h)+1, ' ...
 '  if ii>=0 && jj>=0 && ii<nx && jj<ny, k = jj*nx+ii+1; if D(q,k) < 1e-15, tau(q,k) = 1; else, tau(q,k) = 0.5*(1 + sv(k)/s0(q)); end; fx(q,k) = true; end, end, end, end; ' ...
 'for itE = 1:4, for sw = 0:3, ' ...
 '  if bitand(sw,1), irng = nx-1:-1:0; else, irng = 0:nx-1; end; if bitand(sw,2), jrng = ny-1:-1:0; else, jrng = 0:ny-1; end; ' ...
 '  for j = jrng, for i = irng, k = j*nx+i+1; ' ...
 '    tl = inf(ns,1); tr = tl; td = tl; tu = tl; ' ...
 '    if i>0, tl = tau(:,k-1).*T0(:,k-1); tl(tau(:,k-1)>1e29) = inf; end; if i<nx-1, tr = tau(:,k+1).*T0(:,k+1); tr(tau(:,k+1)>1e29) = inf; end; ' ...
 '    if j>0, td = tau(:,k-nx).*T0(:,k-nx); td(tau(:,k-nx)>1e29) = inf; end; if j<ny-1, tu = tau(:,k+nx).*T0(:,k+nx); tu(tau(:,k+nx)>1e29) = inf; end; ' ...
 '    useL = tl <= tr; tx = min(tl, tr); sx = 2*useL - 1; kx = k - 1 + 2*(~useL); kx = min(max(kx, 1), N); ' ...
 '    useD = td <= tu; ty = min(td, tu); sy = 2*useD - 1; ky = k - nx + 2*nx*(~useD); ky = min(max(ky, 1), N); ' ...
 '    hx = isfinite(tx); hy = isfinite(ty); if ~any(hx | hy), continue; end; ' ...
 '    tkx = tau(sub2ind([ns N], (1:ns)'', kx)); tky = tau(sub2ind([ns N], (1:ns)'', ky)); sk = sv(k); ' ...
 '    ax = Tx(:,k) + T0(:,k).*sx/h; bx = T0(:,k).*sx.*tkx/h; ay = Ty(:,k) + T0(:,k).*sy/h; by = T0(:,k).*sy.*tky/h; ' ...
 '    QA = ax.^2+ay.^2; QB = -2*(ax.*bx+ay.*by); QC = bx.^2+by.^2-sk^2; Dq = QB.^2-4*QA.*QC; t2 = (-QB+sqrt(max(Dq,0)))./(2*QA); ' ...
 '    ok2 = hx & hy & Dq >= 0 & (ax.*t2-bx).*sx >= -1e-15 & (ay.*t2-by).*sy >= -1e-15 & t2.*T0(:,k) >= tx-1e-15 & t2.*T0(:,k) >= ty-1e-15; ' ...
 '    best = (min(tx, ty) + sk*h)./max(T0(:,k), 1e-300); best(ok2) = t2(ok2); upd = ~fx(:,k) & best < tau(:,k); tau(upd,k) = best(upd); ' ...
 '  end, end, end, end; T = tau.*T0;'];
%% Part 1. linear speed gradient v = 1450 + 1000 y (m/s), exact T = acosh(1 + g^2 r^2/(2 v v0))/g
fprintf('Part 1: factored fast sweeping against the exact travel time in a linear gradient (100 mm square, source at the center)\n');
for n = [49 97]
  nx = n; ny = n; h = 0.1/(n-1); [Xn, Yn] = meshgrid((0:n-1)*h, (0:n-1)*h); v = 1450 + 1000*Yn; s = 1./v; S = [0.05 0.05];
  eval(EIK); Xr = Xn'; Yr = Yn'; vr = v'; Te = acosh(1 + 1000^2*((Xr(:)'-0.05).^2 + (Yr(:)'-0.05).^2)./(2*vr(:)'*(1450+1000*0.05)))/1000;
  m = hypot(Xr(:)'-0.05, Yr(:)'-0.05) > 0.03; e = abs(T - Te);
  fprintf('  h = %.3f mm: max error %.1f ns, rms %.1f ns (beyond 30 mm from the source)\n', h*1e3, max(e(m))*1e9, sqrt(mean(e(m).^2))*1e9);
end
%% common ring set-up
R = 0.05; nx = 51; ny = nx; h = 2*R/(nx-1); Rr = 0.045; NE = 32; cb = 1500; ctr = R;
te = 2*pi*((0:NE-1)' + 0.5)/NE; P = [ctr + Rr*cos(te), ctr + Rr*sin(te)];
[I, J] = find(triu(ones(NE), 1)); npair = numel(I);
disc = [0.008 -0.005 0.010 1550];                               % center x, y (m), radius (m), speed (m/s)
mk = @(n, hh, dd) 1/cb + 0.5*(1 - tanh((hypot(repmat((0:n-1)*hh - ctr, n, 1) - dd(1), repmat(((0:n-1)*hh - ctr)', 1, n) - dd(2)) - dd(3))/0.0005))*(1/dd(4) - 1/cb);
% bilinear sampling of T (ns x N) at points (x, y) for sources q
bilT = @(T, n, hh, q, x, y) (1-(x/hh-floor(x/hh))).*(1-(y/hh-floor(y/hh))).*T(sub2ind(size(T), q, floor(y/hh)*n+floor(x/hh)+1)) + (x/hh-floor(x/hh)).*(1-(y/hh-floor(y/hh))).*T(sub2ind(size(T), q, floor(y/hh)*n+floor(x/hh)+2)) ...
  + (1-(x/hh-floor(x/hh))).*(y/hh-floor(y/hh)).*T(sub2ind(size(T), q, (floor(y/hh)+1)*n+floor(x/hh)+1)) + (x/hh-floor(x/hh)).*(y/hh-floor(y/hh)).*T(sub2ind(size(T), q, (floor(y/hh)+1)*n+floor(x/hh)+2));
%% Part 2. data on a 3x finer grid, differenced against a water shot
nf = 3*(nx-1)+1; hf = h/3; S = P;
nxs = nx; ny0 = ny; nx = nf; ny = nf; hs = h; h = hf;
s = mk(nf, hf, disc); eval(EIK); To = T; s = ones(nf)/cb; eval(EIK); Tw = T;
d = bilT(To, nf, hf, I, P(J,1), P(J,2)) - bilT(Tw, nf, hf, I, P(J,1), P(J,2));
nx = nxs; ny = ny0; h = hs;
chord = @(x0,y0,x1,y1) max(0, min(1, (-( (x0-ctr-disc(1)).*(x1-x0)+(y0-ctr-disc(2)).*(y1-y0)) + sqrt(max(0,((x0-ctr-disc(1)).*(x1-x0)+(y0-ctr-disc(2)).*(y1-y0)).^2 - ((x1-x0).^2+(y1-y0).^2).*((x0-ctr-disc(1)).^2+(y0-ctr-disc(2)).^2-disc(3)^2))))./((x1-x0).^2+(y1-y0).^2)) ...
  - max(0, (-( (x0-ctr-disc(1)).*(x1-x0)+(y0-ctr-disc(2)).*(y1-y0)) - sqrt(max(0,((x0-ctr-disc(1)).*(x1-x0)+(y0-ctr-disc(2)).*(y1-y0)).^2 - ((x1-x0).^2+(y1-y0).^2).*((x0-ctr-disc(1)).^2+(y0-ctr-disc(2)).^2-disc(3)^2))))./((x1-x0).^2+(y1-y0).^2))).*hypot(x1-x0, y1-y0);
dstr = chord(P(I,1), P(I,2), P(J,1), P(J,2))*(1/disc(4) - 1/cb);
fprintf('Part 2: disc %+d m/s, radius %.0f mm; %d pairs. First-arrival delay (fine grid, minus water) against the straight-ray chord delay:\n', disc(4)-cb, disc(3)*1e3, npair);
fprintf('  largest |delay|: first arrival %.1f ns, straight ray %.1f ns; rms difference over all pairs %.1f ns\n', max(abs(d))*1e9, max(abs(dstr))*1e9, sqrt(mean((d - dstr).^2))*1e9);
%% Part 3. tomography: straight rays against bent rays
mask = hypot(repmat((0:nx-1)*h - ctr, nx, 1), repmat(((0:nx-1)*h - ctr)', 1, nx)) <= Rr; idx = find(mask'); nU = numel(idx);   % node index k = j*nx+i+1
map = zeros(1, nx*nx); map(idx) = 1:nU;
Gr = []; Gc = []; Gv = []; q = 0;
for k = idx', i = mod(k-1, nx); j = floor((k-1)/nx);
  if i < nx-1 && map(k+1), q = q+1; Gr = [Gr q q]; Gc = [Gc map(k) map(k+1)]; Gv = [Gv 1 -1]; end
  if j < nx-1 && map(k+nx), q = q+1; Gr = [Gr q q]; Gc = [Gc map(k) map(k+nx)]; Gv = [Gv 1 -1]; end
end
Gm = sparse(Gr, Gc, Gv, q, nU); lam = 0.02; sb = ones(nx)/cb;
truth = mk(nx, h, disc); tv = truth'; tv = tv(:)';
% bilinear "add a segment" weights: rows of the ray matrix accumulated with accumarray
segW = @(x0,y0,x1,y1) deal([floor(((y0+y1)/2)/h)*nx + floor(((x0+x1)/2)/h) + 1, ...
  floor(((y0+y1)/2)/h)*nx + floor(((x0+x1)/2)/h) + 2, (floor(((y0+y1)/2)/h)+1)*nx + floor(((x0+x1)/2)/h) + 1, (floor(((y0+y1)/2)/h)+1)*nx + floor(((x0+x1)/2)/h) + 2], ...
  [(1-((x0+x1)/2/h - floor((x0+x1)/2/h))).*(1-((y0+y1)/2/h - floor((y0+y1)/2/h))), ((x0+x1)/2/h - floor((x0+x1)/2/h)).*(1-((y0+y1)/2/h - floor((y0+y1)/2/h))), ...
   (1-((x0+x1)/2/h - floor((x0+x1)/2/h))).*((y0+y1)/2/h - floor((y0+y1)/2/h)), ((x0+x1)/2/h - floor((x0+x1)/2/h)).*((y0+y1)/2/h - floor((y0+y1)/2/h))].*hypot(x1-x0, y1-y0));
for mode = 1:2      % 1 straight, 2 bent
  sv2 = sb; nit = 1 + 3*(mode == 2); hist = zeros(1, nit+1);
  for it = 1:nit+1
    bent = mode == 2;
    % rays: all pairs traced together; straight rays sampled in 0.5 h steps
    if bent, s = sv2; S = P; eval(EIK); Tm = T; end
    x = P(J,1); y = P(J,2); nst = 8*(nx+ny); st = 0.5*h; rr = []; cc = []; vv = []; done = false(npair, 1);
    xs = P(I,1); ys = P(I,2); L0 = hypot(xs - x, ys - y);
    for stp = 1:nst
      dS = hypot(x - xs, y - ys); fin = ~done & dS <= st;
      if bent
        fi = min(max(x/h, 0), nx-1.000001); fj = min(max(y/h, 0), nx-1.000001); i0 = floor(fi); j0 = floor(fj); u = fi - i0; w = fj - j0; k0 = j0*nx + i0 + 1;
        g = @(kk) Tm(sub2ind(size(Tm), I, kk));
        gx = ((g(k0+1) - g(k0)).*(1-w) + (g(k0+nx+1) - g(k0+nx)).*w)/h; gy = ((g(k0+nx) - g(k0)).*(1-u) + (g(k0+nx+1) - g(k0+1)).*u)/h; gn = hypot(gx, gy);
        ux = -gx./gn; uy = -gy./gn; bad = gn < 1e-12; ux(bad) = (xs(bad) - x(bad))./dS(bad); uy(bad) = (ys(bad) - y(bad))./dS(bad);
      else
        ux = (xs - x)./max(dS, 1e-300); uy = (ys - y)./max(dS, 1e-300);
      end
      x2 = x + st*ux; y2 = y + st*uy; x2(fin) = xs(fin); y2(fin) = ys(fin); act = ~done;
      [kk, ww] = segW(x(act), y(act), x2(act), y2(act)); ra = find(act);
      rr = [rr; repmat(ra, 4, 1)]; cc = [cc; kk(:)]; vv = [vv; ww(:)];
      x(act) = x2(act); y(act) = y2(act); done = done | fin; if all(done), break; end
    end
    Afull = sparse(rr, cc, vv, npair, nx*nx);
    if bent, tc = bilT(Tm, nx, h, I, P(J,1), P(J,2)); s = sb; S = P; eval(EIK); Tw0 = T; tw = bilT(Tw0, nx, h, I, P(J,1), P(J,2));
    else, svec = sv2'; tc = Afull*svec(:); swv = sb'; tw = Afull*swv(:); end
    if bent, rres = d - (tc - tw); else, rres = d - (tc - tw); end
    hist(it) = sqrt(mean(rres.^2));
    if it == nit + 1, break; end
    A = Afull(:, idx); s1 = sv2'; s1 = s1(:); dsv = s1(idx) - 1/cb;
    dx = (A'*A + lam^2*(Gm'*Gm)) \ (A'*rres - lam^2*(Gm'*(Gm*dsv)));
    s1(idx) = s1(idx) + dx; sv2 = reshape(s1, nx, nx)';
  end
  cvec = 1./sv2'; cvec = cvec(:); ct = 1./tv(:); cc = 1/interp2((0:nx-1)*h, (0:nx-1)*h, sv2, disc(1)+ctr, disc(2)+ctr);   % bilinear slowness at the disc center
  names = {'straight', 'bent'};
  fprintf('  %-8s rays: rms residual by iteration (ns): %s | speed at the disc center %.1f m/s (true %d); rms speed error %.2f m/s\n', names{mode}, sprintf('%.1f ', hist*1e9), cc, disc(4), sqrt(mean((cvec(idx) - ct(idx)).^2)));
end
fprintf('runtime %.1f s\n', toc);
