%% m19_sparse_2d_array.m  --  2D matrix array: full, periodic and random sparse layouts
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : narrowband far-field pattern of a 32 x 32 lambda/2 matrix by 2D FFT, in sine space
%           (u, v) = (sin th cos phi, sin th sin phi). Compares the fully populated aperture, a
%           periodic layout (every 2nd element in x and y) and random layouts with K elements.
%           For random layouts the mean sidelobe power relative to the peak is predicted by the
%           random-walk formula (N^2 - K)/(K (N^2 - 1)) ~ 1/K.
% Change  : K values, number of random draws, pad size P; spiral taper wfun, aperture R.
% Expect  : full PSL -13.3 dB (rect, along the axes; -13.4 on this FFT grid); periodic every-2nd: grating lobes
%           at 0 dB at endfire (|u| = 1), and at u = -0.5 when steered to u0 = 0.5;
%           random K = 128 / 256 / 512 (20 draws): mean sidelobe about -21.6 / -25.0 / -29.2 dB vs
%           -21.6 / -25.3 / -30.1 dB predicted; peak sidelobe of a single draw about -9 to -15 dB.
%           Channel count of the full aperture: 1024; data rate 1024 x 40 MHz x 12 bit = 492 Gb/s.
%           Off-grid layouts, 256 elements on a 10 mm aperture at 5 MHz (direct sum): random on a 64 x 64
%           lambda/2 grid, Fermat spiral, density-tapered spiral: mean sidelobe about -24.4 / -24.8 / -24.4 dB
%           (1/K = -24.1 dB), PSL -15.3 / -13.8 / -15.1 dB, -6 dB main-lobe width 0.037 / 0.043 / 0.051 in u.
%           Demo 19.4 cell (4): energy price 30 log10(K/N^2) dB and (N^2/K)^3 emissions (-18.1 dB, 64 at K = 256);
%           spirals of 256 elements in a disc of D = 32.5 / 16 wavelengths: mean sidelobe -24.8 / -31.8 dB, PSL -13.8 / -17.5 dB,
%           -6 dB width 0.043 / 0.088; spectral ring of the spiral at |u| 0.4-0.6 (D = 32.5) and 1.0-1.2 (D = 16);
%           steered to u0 = 0 / 0.3 / 0.5 the D = 16 spiral floor is -31.8 / -26.8 / -25.6 dB (the ring enters the visible circle); D = 32.5 stays near -24.8 to -24.3 dB;
%           random 32 x 32 grid, mean of 20 draws, one-way / two-way same set / two-way independent set, against prediction.
%           Integrated sidelobe energy over main-lobe energy (visible region, K = 256 of 1024): one-way +4.9 dB (closed form (N^2 - K)/K = 3, +4.8 dB), two-way same set -13.7 dB, independent -16.3 dB; full aperture two-way -22.2 dB.
% Base MATLAB only; runs in MATLAB R2019b+ and GNU Octave 8.
clear; close all; rng(1);

N = 32; P = 256;                                     % elements per side, FFT size
fprintf('Full matrix: %d elements; raw data %.0f Gb/s at 40 MHz, 12 bit\n', N^2, N^2*40e6*12/1e9);
uu = ((0:P-1) - P/2) / P * 2;                        % u for d = lambda/2: u = (lambda/d) f = 2 f
[U, V] = meshgrid(uu, uu);
vis  = (U.^2 + V.^2) <= 1;                           % visible region
ml   = 2/N;                                          % first null of the full aperture (u = lambda/(N d))
main = (abs(U) < ml) & (abs(V) < ml);
side = vis & ~main;
pat  = @(mask) fftshift(abs(fft2(mask, P, P)));      % |array factor|, unnormalized

%% Full and periodic layouts
A = pat(ones(N)); A = A / max(A(:));
fprintf('full aperture        : PSL %6.1f dB, mean sidelobe %6.1f dB\n', 20*log10(max(A(side))), 10*log10(mean(A(side).^2)));
mp = zeros(N); mp(1:2:end, 1:2:end) = 1;
Ap = pat(mp); Ap = Ap / max(Ap(:));
fprintf('periodic every 2nd   : %d elements, highest lobe outside main %5.1f dB (grating lobes at endfire, |u| = 1)\n', sum(mp(:)), 20*log10(max(Ap(side))));
u0 = 0.5; ramp = repmat(exp(1i*pi*u0*(0:N-1)), N, 1);   % steer to u0 along x (d = lambda/2: phase pi u0 per element)
Aps = pat(mp .* ramp); Aps = Aps / max(Aps(:));
sides = vis & ~((abs(U - u0) < ml) & (abs(V) < ml));
[~, ig] = max(Aps(:) .* sides(:));
fprintf('periodic, steered u0 = %.1f: highest lobe %5.1f dB at u = %.2f (grating lobe at u0 - 1)\n', u0, 20*log10(Aps(ig)), U(ig));

%% Random layouts
Ks = [128 256 512]; nd = 20;
fprintf('\n   K   mean SL (sim)   predicted   PSL mean (min..max)\n');
for K = Ks
    msl = zeros(1, nd); psl = zeros(1, nd);
    for t = 1:nd
        m = zeros(N); idx = randperm(N^2); m(idx(1:K)) = 1;
        Ar = pat(m); Ar = Ar / max(Ar(:));
        msl(t) = 10*log10(mean(Ar(side).^2)); psl(t) = 20*log10(max(Ar(side)));
        if K == 256 && t == 1, m256 = m; A256 = Ar; end
    end
    fprintf('%5d     %6.1f        %6.1f      %5.1f (%5.1f..%5.1f)\n', K, mean(msl), 10*log10((N^2 - K)/(K*(N^2 - 1))), mean(psl), min(psl), max(psl));
end

%% Off-grid layouts with 256 elements on a 10 mm aperture (same layouts as the page drawing)
% Direct phasor sum (positions are not on a grid, so no FFT): P(u,v) = sum exp(j 2 pi (x u + y v)/lambda).
lam = 0.308; R = 5; Ke = 256; n = (0:Ke-1)'; ga = pi*(3 - sqrt(5));   % mm, golden angle 137.5 deg
rF = R*sqrt((n + 0.5)/Ke);                                           % Fermat spiral: uniform density
wfun = @(r) 0.25 + 0.75*0.5*(1 + cos(pi*r/R));                       % density taper (pedestal + raised cosine)
rr = linspace(0, R, 4001); cw = [0, cumsum(wfun((rr(1:end-1) + rr(2:end))/2) .* 2*pi.*(rr(1:end-1) + rr(2:end))/2 .* diff(rr))];
rT = interp1(cw, rr, (n + 0.5)/Ke*cw(end));                          % invert the cumulative count
idx = randperm(64^2, Ke)'; gx = (mod(idx - 1, 64) - 31.5)*0.154; gy = (floor((idx - 1)/64) - 31.5)*0.154;
lay = {gx, gy; rF.*cos(n*ga), rF.*sin(n*ga); rT.*cos(n*ga), rT.*sin(n*ga)};
names = {'random 256 of 64 x 64 (lambda/2)', 'Fermat spiral, 10 mm', 'density-tapered spiral'};
ug = linspace(-1, 1, 161); [Ug, Vg] = meshgrid(ug, ug); visg = (Ug.^2 + Vg.^2) <= 1;
uc = linspace(-0.15, 0.15, 601);                                      % fine cut for the main lobe
fprintf('\n10 mm aperture, 256 elements, 5 MHz (1/K = %.1f dB):\n', 10*log10(1/Ke));
fprintf('   layout                              PSL     mean SL   -6 dB width (u)\n');
Aoff = cell(1, 3);
for k = 1:3
    x = lay{k, 1}; y = lay{k, 2};
    A2 = abs(exp(1i*2*pi/lam*(Ug(:)*x' + Vg(:)*y')) * ones(Ke, 1)) / Ke; A2 = reshape(A2, size(Ug));
    ac = abs(exp(1i*2*pi/lam*(uc(:)*x')) * ones(Ke, 1)) / Ke;
    w6 = 2*max(uc(ac >= 0.5));                                        % full -6 dB width of the main lobe
    sideg = visg & (sqrt(Ug.^2 + Vg.^2) > 1.5*w6);                     % exclude the main lobe
    fprintf('   %-34s %6.1f    %6.1f      %.4f\n', names{k}, 20*log10(max(A2(sideg))), 10*log10(mean(A2(sideg).^2)), w6);
    Aoff{k} = A2;
end

%% (4) Demo 19.4: the energy price of thinning, spirals in a disc of D wavelengths, two-way floors
% Energy price: transmit pressure ~ K, receive power SNR ~ K (uncorrelated noise): dSNR2 = 30 log10(K/N^2) dB, recovered by (N^2/K)^3 emissions.
fprintf('\nEnergy price against 1024 elements (Tx pressure / Rx SNR / echo SNR, emissions to recover, 1/K floor):\n');
for K = [512 256 128 64]
    fprintf('  K = %3d: %6.1f / %6.1f / %6.1f dB, %4d emissions, mean floor %6.1f dB\n', K, 20*log10(K/1024), 10*log10(K/1024), 30*log10(K/1024), round((1024/K)^3), 10*log10((1024 - K)/(K*1023)));
end
% Spirals in a disc of diameter D (wavelengths): Fermat r = R sqrt((n + 1/2)/K), angle n*golden; main lobe excluded out to 1.22 lambda/D.
P4 = 128; u4 = 2*((0:P4-1) - P4/2)/P4; [U4, V4] = meshgrid(u4, u4); vis4 = (U4.^2 + V4.^2) <= 1;
fprintf('\nSpiral layouts, K = 256, one-way, u0 = 0 (direct sum, 128 x 128 grid in (u, v)):\n');
fprintf('   layout             D (lambda)   PSL     mean SL   -6 dB width (u)\n');
for D = [32.5 16]
    for tp = 0:1
        f = (n + 0.5)/Ke; if tp == 0, rr4 = sqrt(f); else, rr4 = interp1(cw/cw(end), rr/R, f); end   % taper: same cumulative-count inversion as above, radius as a fraction of R
        xs4 = D/2*rr4.*cos(n*ga); ys4 = D/2*rr4.*sin(n*ga);
        A4 = reshape(abs(exp(1i*2*pi*(U4(:)*xs4' + V4(:)*ys4')) * ones(Ke, 1))/Ke, size(U4));
        ex = hypot(U4, V4) < 1.22/D; m4 = vis4 & ~ex;
        uq = linspace(0, 0.2, 4001); cq = abs(exp(1i*2*pi*(uq(:)*xs4')) * ones(Ke, 1))/Ke; iq = find(cq < 0.5, 1);
        w4 = 2*(uq(iq-1) + (uq(iq) - uq(iq-1))*(cq(iq-1) - 0.5)/(cq(iq-1) - cq(iq)));   % full -6 dB width, interpolated crossing
        fprintf('   %-18s %6.1f    %6.1f   %6.1f      %.4f\n', {'Fermat spiral', 'density-tapered'}{tp+1}, D, 20*log10(max(A4(m4))), 10*log10(mean(A4(m4).^2)), w4);
        if tp == 0
            R4 = hypot(U4, V4); ed = 0:0.2:1.0; pw = zeros(1, numel(ed));
            ug2 = linspace(-1.6, 1.6, 161); [Ub, Vb] = meshgrid(ug2, ug2); Pb = reshape(abs(exp(1i*2*pi*(Ub(:)*xs4' + Vb(:)*ys4')) * ones(Ke, 1)).^2/Ke^2, size(Ub)); Rb = hypot(Ub, Vb);
            bands = 0.2:0.2:1.6; pb = arrayfun(@(a) 10*log10(Ke*mean(Pb(Rb >= a & Rb < a + 0.2 & Rb > 1.22/D))), bands); [~, ib] = max(pb);
            fprintf('      spectral ring: highest band |u| = %.1f-%.1f (%+.1f dB re 1/K)\n', bands(ib), bands(ib) + 0.2, pb(ib));
        end
    end
end
% Steering: the spectral ring moves with u0 and enters the visible circle (Fermat spiral, K = 256, mean floor outside the main lobe at (u0, 0))
fprintf('\nFermat spiral, K = 256, steered to u0 (mean floor, dB):\n   D (lambda)   u0 = 0     0.3     0.5\n');
for D = [16 32.5]
    xs4 = D/2*sqrt((n + 0.5)/Ke).*cos(n*ga); ys4 = D/2*sqrt((n + 0.5)/Ke).*sin(n*ga); fl = zeros(1, 3);
    for iu = 1:3
        u00 = [0 0.3 0.5](iu);
        A4 = reshape(abs(exp(1i*2*pi*((U4(:) - u00)*xs4' + V4(:)*ys4')) * ones(Ke, 1))/Ke, size(U4));
        m4 = vis4 & (hypot(U4 - u00, V4) >= 1.22/D); fl(iu) = 10*log10(mean(A4(m4).^2));
    end
    fprintf('   %6.1f      %6.1f  %6.1f  %6.1f\n', D, fl);
end
% Random layouts on the 32 x 32 grid: one-way, two-way same set (squared), two-way independent set; mean of 20 draws, K = 256
nd4 = 20; K4 = 256; res4 = zeros(nd4, 3); isl = zeros(nd4, 3);
for t = 1:nd4
    m1 = zeros(N); i1 = randperm(N^2); m1(i1(1:K4)) = 1; m2 = zeros(N); i2 = randperm(N^2); m2(i2(1:K4)) = 1;
    a1 = pat(m1); a1 = a1/max(a1(:)); a2 = pat(m2); a2 = a2/max(a2(:));
    res4(t, :) = [10*log10(mean(a1(side).^2)), 10*log10(mean((a1(side).^2).^2)), 10*log10(mean((a1(side).*a2(side)).^2))];
    mv = main & vis;                                  % main lobe (box to the first null) and the visible-region sidelobes: energy ratio, what a cyst collects
    isl(t, :) = 10*log10([sum(a1(side).^2)/sum(a1(mv).^2), sum(a1(side).^4)/sum(a1(mv).^4), sum((a1(side).*a2(side)).^2)/sum((a1(mv).*a2(mv)).^2)]);
end
pr = 10*log10((N^2 - K4)/(K4*(N^2 - 1)));
fprintf('\nRandom K = 256 on the 32 x 32 grid, mean of %d draws: one-way %.1f (predicted %.1f), two-way same set %.1f (predicted %.1f), independent set %.1f (predicted %.1f) dB\n', ...
    nd4, mean(res4(:, 1)), pr, mean(res4(:, 2)), 2*pr + 10*log10(2), mean(res4(:, 3)), 2*pr);
% Integrated sidelobe energy over main-lobe energy (visible region): the floor is low, its total is not
fprintf('Integrated sidelobe energy / main-lobe energy, same draws: one-way %+.1f, two-way same set %+.1f, two-way independent set %+.1f dB; full aperture two-way %+.1f dB\n', ...
    mean(isl(:, 1)), mean(isl(:, 2)), mean(isl(:, 3)), 10*log10(sum(A(side).^4)/sum(A(main & vis).^4)));
fprintf('   visible region holds about pi (D/lambda)^2 = %.0f main-lobe areas for D = 16 lambda; one-way (N^2 - K)/K = %.1f -> %+.1f dB\n', pi*16^2, (N^2 - K4)/K4, 10*log10((N^2 - K4)/K4));

%% Figures
dBimg = @(X) max(20*log10(X + 1e-12), -40) .* vis - 45*(~vis);
figure('Name', 'Sparse 2D arrays');
subplot(2, 3, 1); imagesc(ones(N)); axis image; title('full 32 x 32'); colormap(gray);
subplot(2, 3, 2); imagesc(mp); axis image; title('periodic every 2nd');
subplot(2, 3, 3); imagesc(m256); axis image; title('random K = 256');
subplot(2, 3, 4); imagesc(uu, uu, dBimg(A));    axis image; caxis([-40 0]); xlabel('u'); ylabel('v'); title('full (dB)');
subplot(2, 3, 5); imagesc(uu, uu, dBimg(Aps));  axis image; caxis([-40 0]); xlabel('u'); title('periodic, steered u_0 = 0.5');
subplot(2, 3, 6); imagesc(uu, uu, dBimg(A256)); axis image; caxis([-40 0]); xlabel('u'); title('random 256 (dB)'); colorbar;
figure('Name', 'Cuts v = 0');
plot(uu, 20*log10(A(P/2+1, :) + 1e-12), 'k', uu, 20*log10(A256(P/2+1, :) + 1e-12), 'b'); hold on;
plot([-1 1], 10*log10((N^2 - 256)/(256*(N^2 - 1)))*[1 1], 'r--');
ylim([-60 0]); grid on; xlabel('u = sin \theta (v = 0)'); ylabel('dB'); legend('full', 'random K = 256', '1/K floor');
figure('Name', 'Off-grid 256-element layouts on 10 mm');
dBg = @(X) max(20*log10(X + 1e-12), -40) .* visg - 45*(~visg);
for k = 1:3
    subplot(2, 3, k); plot(lay{k, 1}, lay{k, 2}, '.', 'MarkerSize', 6); axis image; axis([-5.2 5.2 -5.2 5.2]); xlabel('x (mm)'); ylabel('y (mm)'); title(names{k});
    subplot(2, 3, 3 + k); imagesc(ug, ug, dBg(Aoff{k})); axis image; caxis([-40 0]); xlabel('u'); ylabel('v'); title('|P(u,v)| (dB)');
end
colormap(gray); colorbar;
