% m40_passive_acoustic_map.m  -  Module 40, Section 40.11
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Passive acoustic maps of point sources of broadband noise with a 64-element linear array.
% Part 1: maps from the expected covariance matrix R(f) (many snapshots): delay and sum (40.18)
%         and Capon (40.20).  R is built and inverted directly here; Demo 40.6 uses the Woodbury
%         identity, so the two are independent implementations of the same model.
% Part 2: arrival-time errors that the steering vectors do not know, and diagonal loading; the last rows
%         give the Capon source energy against the signal-to-noise ratio (0, 10, 20, 30 dB at 5 ns) and against the error (1, 2, 5 ns at 20 dB).
% Part 3: delay and sum from simulated time signals (random noise source, finite record).
% Base MATLAB / Octave, no toolboxes.
clear; close all;
N = 64; pitch = 0.3e-3; c = 1540; xe = ((0:N-1) - (N-1)/2)*pitch;      % array along x at z = 0
f1 = 3e6; f2 = 7e6; nf = 8; fs = f1 + (f2 - f1)*((1:nf) - 0.5)/nf;       % 8 frequency bins
D = N*pitch; lam = c/5e6;
% reproducible zero-mean, unit-rms numbers (Park-Miller generator, sum of 12 uniforms; same as the page)
x = 40; u = zeros(1, N);
for i = 1:N, s = 0; for k = 1:12, x = mod(x*16807, 2147483647); s = s + x/2147483647; end, u(i) = s - 6; end
u = u - mean(u); u = u/sqrt(mean(u.^2));

cases = [40 0 20 0 -40; 20 0 20 0 -40; 60 0 20 0 -40; 40 8 20 0 -40; 40 0 0 0 -40; ...
         40 0 20 5 -40; 40 0 20 5 0; 40 0 20 5 10; 40 0 20 5 20; 40 0 20 10 10; ...
         40 0 0 5 -40; 40 0 10 5 -40; 40 0 30 5 -40; 40 0 20 1 -40; 40 0 20 2 -40];   % last five rows: Capon cancellation against SNR and time error, no loading   % zs (mm), second source (mm behind), SNR (dB), time error rms (ns), loading (dB)
fprintf('Parts 1 and 2: expected covariance. Aperture %.1f mm, lambda = %.3f mm at 5 MHz\n', D*1e3, lam*1e3);
fprintf('   zs   dz2  SNR  tau  load | delay and sum: length (mm), 7.4 lam (z/D)^2 | Capon: length (mm) | source energy: DAS, Capon\n');
for q = 1:size(cases, 1)
    zs = cases(q, 1)*1e-3; dz = cases(q, 2)*1e-3; s2 = 10^(-cases(q, 3)/10); tau = u*cases(q, 4)*1e-9;
    if cases(q, 5) <= -40, load = 0; else, load = 10^(cases(q, 5)/10); end
    src = zs; if dz > 0, src = [zs, zs + dz]; end
    z = zs + (-60:60)*0.5e-3; z = z(z >= 4e-3); nz = numel(z);
    tea = zeros(1, nz); cap = zeros(1, nz);
    for f = fs
        k = 2*pi*f/c; R = s2*eye(N);
        for zz = src
            d = sqrt(xe.^2 + zz^2); g = (zs./d).*exp(-1i*(k*d + 2*pi*f*tau)); g = g(:);   % signal of the source, with the time errors
            R = R + g*g';
        end
        Rl = R + load*real(trace(R))/N*eye(N);                                             % diagonal loading
        Ri = inv(Rl);
        for iz = 1:nz
            d = sqrt(xe.^2 + z(iz)^2); a = (zs./d).*exp(-1i*k*d); a = a(:)*sqrt(N)/norm(a); % steering vector: no errors, |a|^2 = N
            tea(iz) = tea(iz) + real(a'*R*a)/N^2;
            w = Ri*a/(a'*Ri*a); cap(iz) = cap(iz) + real(w'*R*w);
        end
    end
    fl = s2/N*nf; tea = max(tea - fl, 0);
    d = sqrt(xe.^2 + zs^2); ref = mean((zs./d).^2)*nf; is = find(abs(z - zs) < 1e-9);
    % -3 dB lengths by linear interpolation around the maximum
    W = zeros(1, 2); M = {tea, cap};
    for m = 1:2
        y = M{m}; [pk, ip] = max(y); l = ip; while l > 1 && y(l) > pk/2, l = l - 1; end; r = ip; while r < nz && y(r) > pk/2, r = r + 1; end
        if y(l) > pk/2 || y(r) > pk/2, W(m) = NaN; else
            W(m) = (z(r-1) + (y(r-1) - pk/2)/(y(r-1) - y(r))*(z(r) - z(r-1))) - (z(l) + (pk/2 - y(l))/(y(l+1) - y(l))*(z(l+1) - z(l))); end
    end
    fprintf('  %4.0f %4.0f %4.0f %4.0f %5.0f | %8.2f %14.2f          | %8.2f           | %6.3f  %8.4f\n', cases(q, :), W(1)*1e3, 7.4*lam*(zs/D)^2*1e3, W(2)*1e3, tea(is)/ref, max(cap(is) - fl, 0)/ref);
    if q == 1, zk = z; teak = tea; capk = cap; end
end
figure; plot(zk*1e3, 10*log10(max(teak, 1e-12)/max(teak)), zk*1e3, 10*log10(capk/max(capk)), '--', 'LineWidth', 1.3); grid on; ylim([-30 3]);
xlabel('depth z (mm)'); ylabel('level (dB re peak)'); legend('delay and sum', 'Capon', 'Location', 'south'); title('Passive map along depth, source at 40 mm');

% ---------- Part 3: delay and sum from simulated time signals ----------
% One source at 40 mm emits band-limited random noise.  Channel signals are made in the frequency
% domain (exact fractional delays), noise is added, and the map (40.18) is the energy of the delayed sum.
zs = 40e-3; fsamp = 40e6; nt = 4096; nrec = 24; s2 = 0.01;
ff = (0:nt-1)*fsamp/nt; band = find(ff >= f1 & ff <= f2);
seed = 12345; z = zs + (-60:60)*0.5e-3; nz = numel(z); tea_t = zeros(1, nz);
d0 = sqrt(xe.^2 + zs^2);
for rec = 1:nrec
    % complex Gaussian spectrum of the source in the band (Park-Miller uniforms, Box-Muller)
    nb = numel(band); uu = zeros(1, 2*nb + 2*nb*N);
    for i = 1:numel(uu), seed = mod(seed*16807, 2147483647); uu(i) = seed/2147483647; end
    S = sqrt(-log(uu(1:nb))).*exp(2i*pi*uu(nb+1:2*nb));                                    % E|S|^2 = 1
    nz1 = reshape(sqrt(-log(uu(2*nb+1:2*nb+nb*N))).*exp(2i*pi*uu(2*nb+nb*N+1:end)), N, nb)*sqrt(s2);
    X = (zs./d0(:)).*exp(-2i*pi*d0(:)*ff(band)/c).*S + nz1;                                % N x nb channel spectra
    for iz = 1:nz
        d = sqrt(xe.^2 + z(iz)^2); a = (zs./d(:)).*exp(-2i*pi*d(:)*ff(band)/c); a = a*sqrt(N)./sqrt(sum(abs(a).^2, 1));
        y = sum(conj(a).*X, 1)/N;                                                           % delay, weight and sum, per frequency
        tea_t(iz) = tea_t(iz) + sum(abs(y).^2);                                             % Parseval: energy of the beamformed signal
    end
end
tea_t = tea_t/(nrec*numel(band)) - s2/N; [pk, ip] = max(tea_t); l = ip; while tea_t(l) > pk/2, l = l - 1; end; r = ip; while tea_t(r) > pk/2, r = r + 1; end
Wt = (z(r-1) + (tea_t(r-1) - pk/2)/(tea_t(r-1) - tea_t(r))*(z(r) - z(r-1))) - (z(l) + (pk/2 - tea_t(l))/(tea_t(l+1) - tea_t(l))*(z(l+1) - z(l)));
fprintf('\nPart 3: random signals, %d records of %d frequency lines in 3-7 MHz, SNR 20 dB per element:\n', nrec, numel(band));
fprintf('   delay-and-sum length %.2f mm (expected covariance, 8 bins: 9.91 mm); source energy %.3f (true value 1)\n', Wt*1e3, tea_t(z == zs)/mean((zs./d0).^2));
