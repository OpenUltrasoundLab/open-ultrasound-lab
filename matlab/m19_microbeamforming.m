%% m19_microbeamforming.m  --  sub-array (micro-) beamforming: subarray factor x coarse array factor
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : a 48-element line (one axis of a 48 x 48 matrix) at pitch d is grouped into
%           subarrays of m elements. Fine delays inside each subarray steer it to u0 = sin(th0)
%           (pre-steer); coarse delays between subarray centers steer to us = sin(ths). The
%           receive pattern factorizes exactly: P(u) = CAF(u - us) * SF(u - u0), where CAF has
%           grating lobes at us +- p lambda/(m d) and SF has nulls at u0 +- p lambda/(m d).
%           (1) checks the factorization against the direct element sum; (2) tabulates the
%           main-lobe loss SF(delta) and the highest coarse grating lobe versus the pre-steer
%           error delta = ths - th0 for m = 2, 3, 4; (3) the fine-delay span and the curvature
%           error inside a subarray; (4) rounding of the fine delays to a step tq: lobes on the coarse
%           lattice, worst and rms over a +-45 deg pre-steer sweep, and randomized rounding (19.12);
%           (5) two-way lobes of an M x M group of lines for a transmit aperture A/M, and the
%           pair of events pre-steered at +-a (19.13); (6) 2D patterns of the 48 x 48 matrix (separable).
% Change  : m, d/lambda (dl), delta values, N, R; the steps den, the group sizes M and the pair table in (4), (5).
% Expect  : factorization error ~1e-15. d = lambda/2, 3 x 3: delta = 5 deg: -0.22 dB, lobe -15.2 dB;
%           10 deg: -0.88 dB, -8.3 dB; 20 deg: -3.73 dB, lobe above the main lobe (+0.4 dB).
%           2 x 2 at 10 deg: -0.33 dB, -11.1 dB. 4 x 4 at 10 deg: -1.69 dB, -5.2 dB.
%           Channels of a 48 x 48 matrix: 2304 -> 256 (3 x 3). Fine-delay span (m-1) d sin(th0)/c
%           for 3 x lambda/2 at 37 deg, 5 MHz: 120 ns. Curvature phase pi (m d/2)^2/(lambda R) at
%           R = 20 mm: 0.027 rad.
%           (4) 3 x 3, step T/6 (33 ns at 5 MHz): worst lobe -8.7 dB, rms -14.3 dB, main-lobe loss -0.81 dB;
%           T/4 -4.1 / -10.2; T/8 -11.7 / -16.5; T/16 -18.4 / -23.1; T/32 -24.7 / -29.6. 4 x 4 at T/6: -7.8 / -12.4.
%           At 30 deg (3 x 3, T/6) the lobe is -8.7 dB (order -2 replica); randomized rounding: -22.0 dB.
%           (5a) 3 x 3: 16 lines per transmit -24.7 dB one-way, -50.8 dB two-way; 64 lines -16.9 / -35.2; 256 lines -9.4 / -19.7.
%           (5a) lines spaced lambda/(2A): denser than the Nyquist spacing lambda/(Dt + A) = lambda/(A(1 + 1/M)) of (23.23) by 1.6 to 1.9.
%           (5a2) 3 x 3 at the Nyquist spacing: outer lines 2.9, 7.4, 17.1 deg; two-way -42.2, -23.7, -3.9 dB (2 x 2: -47.7 / -30.2 / -28.2; 4 x 4: -37.4 / -26.6 / +4.5, near transmit nulls).
%           (5b) 3 x 3, +-5 deg: -14.9 dB for one event, -29.7 dB for the pair; +-3 deg -19.3 / -31.3; +-10 deg -8.2 / -23.8.
%               Two-way (transmit Dt = A/4 centered on each pre-steer): +-5 deg -31.4 / -33.3; Dt = A/8 -30.7 / -33.2; +-3 deg, A/4 -39.6 / -42.3.
% Base MATLAB only; runs in MATLAB R2019b+ and GNU Octave 8.
clear; close all; rng(1);

c = 1540; f0 = 5e6; lam = c/f0;                     % m/s, Hz, m
N = 48; dl = 0.5; d = dl*lam;                        % elements, pitch in lambda, pitch (m)
u = linspace(-1, 1, 4001);
SF = @(u, m) abs(sin(m*pi*dl*u) ./ (m*sin(pi*dl*u) + (abs(sin(pi*dl*u)) < 1e-12))) .* (abs(sin(pi*dl*u)) >= 1e-12) + (abs(sin(pi*dl*u)) < 1e-12);

%% (1) Direct element sum versus CAF x SF
m = 3; K = N/m; u0 = sin(0*pi/180); us = sin(10*pi/180);
n = 0:N-1; k = floor(n/m); xi = mod(n, m) - (m-1)/2; Xk = (k + 0.5)*m - N/2;   % positions in pitch units
w = exp(-1i*2*pi*dl*(xi*u0 + Xk*us));                                        % fine + coarse steering
Pdir = abs(exp(1i*2*pi*dl*u(:)*(Xk + xi)) * w(:)).' / N;
CAF  = abs(exp(1i*2*pi*dl*(u(:) - us)*(((0:K-1) + 0.5)*m - N/2)) * ones(K, 1)).' / K;
Pfac = CAF .* SF(u - u0, m);
fprintf('(1) max |direct - CAF*SF| = %.1e  (m = %d, delta = 10 deg)\n', max(abs(Pdir - Pfac)), m);

%% (2) Loss and grating lobe versus pre-steer error (th0 = 0)
dels = [0 5 10 15 20];
fprintf('\n(2) d = %.2f lambda: main-lobe loss / highest coarse grating lobe re main (dB)\n   delta', dl);
fprintf('       m = %d      ', 2:4); fprintf('\n');
for dd = dels
    fprintf('   %4.0f   ', dd);
    for m = 2:4
        ust = sin(dd*pi/180); loss = 20*log10(SF(ust, m)); gl = -Inf;
        for p = [-2*m:-1, 1:2*m]
            if mod(p, m) == 0, continue; end
            ug = ust + p/(m*dl);
            if abs(ug) <= 1, gl = max(gl, 20*log10(SF(ug, m) + 1e-15) - loss); end
        end
        if gl < -100, fprintf('%6.2f / none    ', loss); else, fprintf('%6.2f / %+5.1f   ', loss, gl); end
    end
    fprintf('\n');
end
fprintf('   channels for 48 x 48: %d -> %d (2x2), %d (3x3), %d (4x4)\n', N^2, (N/2)^2, (N/3)^2, (N/4)^2);

%% (3) Fine-delay span and curvature error
th0 = 37*pi/180; R = 20e-3;
fprintf('\n(3) fine-delay span (m-1) d sin(th0)/c, 3 x lambda/2 at 37 deg: %.0f ns\n', 2*d*sin(th0)/c*1e9);
for mm = [3 4 8]
    fprintf('    curvature phase pi (m d/2)^2/(lambda R), m = %d: R = 5 mm %.3f rad, R = 20 mm %.3f rad\n', ...
        mm, pi*(mm*d/2)^2/(lam*5e-3), pi*(mm*d/2)^2/(lam*R));
end

%% (4) Delay quantization (19.12): rounding that repeats in every subarray lands on the coarse lobes
% Centered ideal fine delay of element i: tau_i = xi_i*dl*u0 (in periods T); rounded to a multiple of fq (fraction of T), ties away from zero.
rnd0 = @(x) sign(x).*floor(abs(x) + 0.5 + 1e-9);
sincf = @(x) (abs(x) < 1e-12) + (abs(x) >= 1e-12).*sin(pi*x)./(pi*x + (abs(x) < 1e-12));
fprintf('\n(4) rounding of the fine delays: one-way lobes on the coarse lattice, beam on the pre-steer, d = lambda/2,\n');
fprintf('    pre-steer swept -45..45 deg in 0.1 deg steps; worst / rms lobe (dB), main-lobe loss (dB); rule 2*pi*f0*tq/sqrt(12 m)\n');
fprintf('    step    ns@5MHz   3x3 worst / rms     3x3 rule   3x3 loss    4x4 worst / rms\n');
tsw = -45:0.1:45;
for den = [4 6 8 16 32]
    fq = 1/den; res = zeros(2, 4);
    for im = 1:2
        mm = 2 + im; xi = (0:mm-1) - (mm-1)/2; L = zeros(size(tsw)); ML = zeros(size(tsw));
        pp = [-4*mm:-1, 1:4*mm]; dus = pp/(mm*dl);
        for it = 1:numel(tsw)
            u0 = sin(tsw(it)*pi/180); tau = xi*dl*u0; ep = rnd0(tau/fq)*fq - tau;
            sfq = @(du) abs(sum(exp(1i*2*pi*(xi(:)*dl*du - ep(:))), 1))/mm;
            main = sfq(0); lev = sfq(dus)/main; lev(abs(u0 + dus) > 1) = 0; L(it) = max(lev); ML(it) = main;
        end
        res(im, :) = [20*log10(max(L)), 10*log10(mean(L.^2)), 20*log10(min(ML)), 20*log10(2*pi*fq/sqrt(12*mm))];
    end
    fprintf('    T/%-3d   %6.1f    %6.1f / %6.1f     %6.1f    %6.2f     %6.1f / %6.1f\n', den, 200/den, res(1,1), res(1,2), res(1,4), res(1,3), res(2,1), res(2,2));
end
tq6 = 1/6; mm = 3; xi = (0:mm-1) - (mm-1)/2; u0 = 0.5; ep = rnd0(xi*dl*u0/tq6)*tq6 - xi*dl*u0;
Kq = N/mm; nq = 0:N-1; kq = floor(nq/mm); xq = mod(nq, mm) - (mm-1)/2; Xq = (kq + 0.5)*mm - N/2;
wq = exp(-1i*2*pi*(dl*(xq*u0 + Xq*u0) + ep(mod(nq, mm) + 1)));                % direct 48-element weights, beam on the pre-steer
Pq = @(uu) abs(sum(wq.*exp(1i*2*pi*dl*(Xq + xq)*uu), 2))/N;
ugl = u0 - [1 2]/(mm*dl); sfq = @(du) abs(sum(exp(1i*2*pi*(xi*dl*du - ep))))/mm;      % the replicas of order -1, -2 are visible; +1 (u = 1.167) is not
for iq = 1:2
    fprintf('    check at 30 deg, 3x3, T/6, replica order -%d at u = %.3f: direct 48-element sum %.2f dB, closed form SFq %.2f dB\n', iq, ugl(iq), ...
        20*log10(Pq(ugl(iq))/Pq(u0)), 20*log10(sfq(ugl(iq) - u0)/sfq(0)));
end
% randomized rounding: each subarray rounds on a grid shifted by hash(k)*fq (the same fixed hash as Demo 19.6); lobe = peak within lambda/(N d) of each replica
nonvis = @(v) v(abs(v) <= 1);
mbHash = @(k) mod(sin(k*12.9898 + 78.233)*43758.5453, 1);
wr = zeros(1, N);
for kk = 1:Kq, ix = (kk-1)*mm + (1:mm); off = mbHash(kk)*tq6; epk = rnd0((xi*dl*u0 + off)/tq6)*tq6 - off - xi*dl*u0; wr(ix) = exp(-1i*2*pi*(dl*(xq(ix)*u0 + Xq(ix)*u0) + epk)); end
Pr = @(uu) abs(sum(wr.*exp(1i*2*pi*dl*(Xq + xq)*uu), 2))/N;
pk = @(P, c) max([0 arrayfun(P, nonvis(linspace(c - 1/(N*dl), c + 1/(N*dl), 41)))]);   % peak over the visible part of the window
fprintf('    3x3, T/6, 30 deg, worst lobe peak near the replicas: identical rounding %.1f dB, randomized rounding %.1f dB\n', ...
    20*log10(max(pk(Pq, ugl(1)), pk(Pq, ugl(2)))/Pq(u0)), 20*log10(max(pk(Pr, ugl(1)), pk(Pr, ugl(2)))/Pr(u0)));

%% (5) Two-way view and pre-steer pairs (19.13): direct sums over the 48 elements, beam at u = 0
% (a) lines per transmit: outer line of an M x M group (spacing lambda/(2A), A = N d = 24 lambda), uniform transmit aperture Dt = A/M
A = N*dl; fprintf('\n(5a) outer line of a group, one axis: one-way receive / two-way (uniform transmit Dt = A/M), lobe at the replica center (dB)\n');
fprintf('    lines   off pre-steer     2x2 Rx / 2-way     3x3 Rx / 2-way     4x4 Rx / 2-way\n');
for M = [4 8 16]
    uo = (M - 1)/2/(2*A); Dt = A/M; row = zeros(1, 6);
    for im = 1:3
        mm = im + 1; Kk = N/mm; nn = 0:N-1; kk = floor(nn/mm); xx = mod(nn, mm) - (mm-1)/2; XX = (kk + 0.5)*mm - N/2;
        w0 = exp(-1i*2*pi*dl*(XX*uo));                                    % pre-steer u0 = 0, beam at uo
        P1 = @(uu) abs(sum(w0.*exp(1i*2*pi*dl*(XX + xx)*uu), 2))/N;
        best1 = -300; best2 = -300;
        for p = [-4*mm:-1, 1:4*mm]
            ug = uo + p/(mm*dl); if abs(ug) > 1, continue; end
            r1 = 20*log10(P1(ug)/P1(uo)); r2 = r1 + 20*log10(abs(sincf(Dt*ug))/abs(sincf(Dt*uo)));
            best1 = max(best1, r1); best2 = max(best2, r2);
        end
        row(2*im-1:2*im) = [best1 best2];
    end
    fprintf('    %3d     %5.1f deg      %6.1f / %6.1f    %6.1f / %6.1f    %6.1f / %6.1f\n', M^2, asin(uo)*180/pi, row);
end
% (a2) the same groups spaced at the Nyquist step of (23.23) for this transmit, lambda/(Dt + A) = lambda/(A(1 + 1/M)): coarser, so the outer line is further out
fprintf('\n(5a2) same groups at the Nyquist spacing lambda/(Dt + A): outer line, one-way / two-way (dB), lobe at the replica center\n');
fprintf('    lines   off pre-steer     2x2 Rx / 2-way     3x3 Rx / 2-way     4x4 Rx / 2-way\n');
for M = [4 8 16]
    Dt = A/M; uo = (M - 1)/2/(A + Dt); row = zeros(1, 6);
    for im = 1:3
        mm = im + 1; nn = 0:N-1; kk = floor(nn/mm); xx = mod(nn, mm) - (mm-1)/2; XX = (kk + 0.5)*mm - N/2;
        w0 = exp(-1i*2*pi*dl*(XX*uo));
        P1 = @(uu) abs(sum(w0.*exp(1i*2*pi*dl*(XX + xx)*uu), 2))/N;
        best1 = -300; best2 = -300;
        for p = [-4*mm:-1, 1:4*mm]
            ug = uo + p/(mm*dl); if abs(ug) > 1, continue; end
            r1 = 20*log10(P1(ug)/P1(uo)); r2 = r1 + 20*log10(abs(sincf(Dt*ug))/abs(sincf(Dt*uo)));
            best1 = max(best1, r1); best2 = max(best2, r2);
        end
        row(2*im-1:2*im) = [best1 best2];
    end
    fprintf('    %3d     %5.1f deg      %6.1f / %6.1f    %6.1f / %6.1f    %6.1f / %6.1f\n', M^2, asin(uo)*180/pi, row);
end
% (b) pair of events pre-steered at -a and +a, line at u = 0: lobe = peak within lambda/(N d) of each replica
fprintf('\n(5b) one event pre-steered at +a versus the equal-weight pair at +-a (dB, one-way, lobe peak)\n');
fprintf('    m   a (deg)   single    pair\n');
pairs = [3 3; 3 5; 3 10; 4 5; 2 3; 2 10];
for ip = 1:size(pairs, 1)
    mm = pairs(ip, 1); a = pairs(ip, 2); nn = 0:N-1; kk = floor(nn/mm); xx = mod(nn, mm) - (mm-1)/2; XX = (kk + 0.5)*mm - N/2;
    wev = @(u0) exp(-1i*2*pi*dl*(xx*u0));                                 % fine delays toward u0, coarse delays toward 0
    Pa = @(uu) abs(sum(wev(sin(a*pi/180)).*exp(1i*2*pi*dl*(XX + xx)*uu), 2))/N;
    Pp = @(uu) abs(sum((wev(sin(a*pi/180)) + wev(-sin(a*pi/180))).*exp(1i*2*pi*dl*(XX + xx)*uu), 2))/(2*N);
    reps = []; for p = [-4*mm:-1, 1:4*mm], if abs(p/(mm*dl)) <= 1, reps(end+1) = p/(mm*dl); end, end
    ls = -300; lp = -300;
    for c = reps, ls = max(ls, 20*log10(pk(Pa, c)/Pa(0))); lp = max(lp, 20*log10(pk(Pp, c)/Pp(0))); end
    fprintf('    %d   %5.0f    %6.1f   %6.1f\n', mm, a, ls, lp);
end
% two-way version of the same pair: each event is weighted by its own uniform transmit (aperture Dt = A*r, centered on its own pre-steer), line at u = 0
fprintf('    two-way (pulse-echo), transmit Dt = A*r centered on each pre-steer: lobe peak (dB)\n');
fprintf('    m   a (deg)   Dt/A    single    pair\n');
tw = [3 5 1/4; 3 5 1/8; 3 3 1/4];
for it = 1:size(tw, 1)
    mm = tw(it, 1); a = tw(it, 2); r = tw(it, 3); Dt = r*A; ua = sin(a*pi/180); nn = 0:N-1; kk = floor(nn/mm); xx = mod(nn, mm) - (mm-1)/2; XX = (kk + 0.5)*mm - N/2;
    wev = @(u0) exp(-1i*2*pi*dl*(xx*u0));
    Ev = @(u0, uu) sum(wev(u0).*exp(1i*2*pi*dl*(XX + xx)*uu), 2);
    Pa2 = @(uu) abs(Ev(ua, uu)*sincf(Dt*(uu - ua)))/N;
    Pp2 = @(uu) abs(Ev(ua, uu)*sincf(Dt*(uu - ua)) + Ev(-ua, uu)*sincf(Dt*(uu + ua)))/(2*N);
    reps = []; for p = [-4*mm:-1, 1:4*mm], if abs(p/(mm*dl)) <= 1, reps(end+1) = p/(mm*dl); end, end
    ls = -300; lp = -300;
    for c = reps, ls = max(ls, 20*log10(pk(Pa2, c)/Pa2(0))); lp = max(lp, 20*log10(pk(Pp2, c)/Pp2(0))); end
    fprintf('    %d   %5.0f    1/%-3d  %6.1f   %6.1f\n', mm, a, round(1/r), ls, lp);
end

%% (6) Figures: 1D cuts and 2D patterns for delta = 0 and 10 deg (m = 3)
m = 3; K = N/m; k = floor(n/m); xi = mod(n, m) - (m-1)/2; Xk = (k + 0.5)*m - N/2;
Pof = @(u0, us) abs(exp(1i*2*pi*dl*u(:)*(Xk + xi)) * exp(-1i*2*pi*dl*(xi*u0 + Xk*us)).').' / N;
P0 = Pof(0, 0); P10 = Pof(0, sin(10*pi/180));
figure('Name', 'Micro-beamforming cuts');
subplot(2, 1, 1); plot(u, 20*log10(P0 + 1e-6), 'b', u, 20*log10(SF(u, m) + 1e-6), 'r--'); ylim([-50 0]); grid on;
title('3 x 3 at \lambda/2, beam = pre-steer (\delta = 0)'); ylabel('dB');
subplot(2, 1, 2); plot(u, 20*log10(P10 + 1e-6), 'b', u, 20*log10(SF(u, m) + 1e-6), 'r--'); ylim([-50 0]); grid on;
title('\delta = 10 deg: subarray factor no longer nulls the coarse lobes'); xlabel('u = sin \theta'); ylabel('dB');
[UU, VV] = meshgrid(u(1:20:end), u(1:20:end));
vis = (UU.^2 + VV.^2) <= 1;
img = @(Pu) max(20*log10(Pu(1:20:end).' * P0(1:20:end) + 1e-9), -40) .* vis - 45*(~vis);
figure('Name', 'Micro-beamforming 2D');
subplot(1, 2, 1); imagesc(u(1:20:end), u(1:20:end), img(P0).');  axis image; caxis([-40 0]); xlabel('u'); ylabel('v'); title('\delta = 0');
subplot(1, 2, 2); imagesc(u(1:20:end), u(1:20:end), img(P10).'); axis image; caxis([-40 0]); xlabel('u'); title('\delta = 10 deg in u'); colorbar;
