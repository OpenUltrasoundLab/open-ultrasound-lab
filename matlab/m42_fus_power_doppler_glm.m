% m42_fus_power_doppler_glm.m  -  Module 42, Sections 42.4 and 42.5
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Part 1: how noisy is one power Doppler (PD) value? Exact variance for correlated blood samples, checked by Monte Carlo.
% Part 2: the smallest blood-volume change one pixel can detect in a block design.
% Part 3: a synthetic functional session: block design, gamma hemodynamic response, GLM t-map, three thresholds.
% Part 4: what temporal autocorrelation does to the false-positive rate of an ordinary least-squares GLM, and prewhitening.
% Base MATLAB only. Runs in MATLAB R2019b+ and GNU Octave 8.  Runtime about 3 s.
clear; close all; rand('seed', 1); randn('seed', 1);   % legacy seeding works in MATLAB and Octave

% helpers (anonymous functions, so the script runs unchanged in MATLAB and Octave)
pinv2 = @(X) [0 1 0]*((X'*X)\(X'));                     % row that extracts the response coefficient
tstat = @(X, Y) ((pinv2(X)*Y) ./ sqrt(sum((Y - X*((X'*X)\(X'*Y))).^2, 1)/(size(X,1)-size(X,2)) * ([0 1 0]*((X'*X)\[0;1;0]))))';
pup = @(t, nu) (t >= 0).*(0.5*betainc(nu./(nu + t.^2), nu/2, 0.5)) + (t < 0).*(1 - 0.5*betainc(nu./(nu + t.^2), nu/2, 0.5));   % upper tail of Student t

%% Part 1. Statistics of one PD value
% Blood after the clutter filter: circular complex Gaussian, power Pb, correlation rho^k between frames (AR(1)).
% Noise: white, power Pn. PD = mean(|s|^2) over N frames. Exact (Isserlis):
%   var(PD) = [N (Pb+Pn)^2 + 2 sum_{k=1}^{N-1} (N-k) Pb^2 rho^(2k)] / N^2       (42.3)
fr = 500; tau_b = 10e-3; rho = exp(-1/(fr*tau_b));      % 500 compounded frames/s, decorrelation time 10 ms (assumed)
Pb = 10^(6/10); Pn = 1;                                   % blood 6 dB above noise (assumed)
cvx = @(N, rho) sqrt(N*(Pb+Pn)^2 + 2*sum((N-(1:N-1)).*Pb^2.*rho.^(2*(1:N-1))))/N/(Pb+Pn);
Ns = [50 100 250 500 1000];
fprintf('Part 1: rho = %.4f (frame interval %.1f ms, tau_b %.0f ms)\n', rho, 1e3/fr, 1e3*tau_b);
for N = Ns, c = cvx(N, rho); fprintf('  N = %4d: CV of one PD value %.4f (independent samples: %.4f), N_eff = %.1f\n', N, c, 1/sqrt(N), 1/c^2); end
% Monte Carlo check at N = 250
M = 4000; N = 250; w = (randn(M,N) + 1i*randn(M,N))/sqrt(2); b = zeros(M,N); b(:,1) = w(:,1);
for n = 2:N, b(:,n) = rho*b(:,n-1) + sqrt(1-rho^2)*w(:,n); end
s = sqrt(Pb)*b + sqrt(Pn)*(randn(M,N) + 1i*randn(M,N))/sqrt(2); PD = mean(abs(s).^2, 2);
fprintf('  Monte Carlo (%d trials), N = 250: mean %.3f (exact %.3f), CV %.4f (exact %.4f)\n', M, mean(PD), Pb+Pn, std(PD)/mean(PD), cvx(250, rho));

%% Part 2. Smallest detectable relative blood-volume change (42.4)
% PD ~ Pb + Pn; a change delta of blood volume scales Pb. With nt task and nr rest images (independent),
% delta_min = z * CVtot * sqrt(1/nt + 1/nr) / (Pb/(Pb+Pn)),  CVtot^2 = CV^2 + s_phys^2
z = 3.1; c = cvx(250, rho); frac = Pb/(Pb+Pn);
fprintf('Part 2: z = %.1f, one-pixel CV %.4f, blood share of PD %.3f\n', z, c, frac);
for sphys = [0 0.05]
  for nimg = [10 30 100]
    ct = sqrt(c^2 + sphys^2); fprintf('  physiological fluctuation %2.0f %%, %3d images per condition: %.1f %%\n', 100*sphys, nimg, 100*z*ct*sqrt(2/nimg)/frac);
  end
end

%% Part 3. A synthetic functional session (one image per second)
% Gamma hemodynamic kernel h(t) = (t-p3)^(p1-1) p2^p1 exp(-p2 (t-p3)) / Gamma(p1), Aydin et al. (2020), Table 1:
% calcium -> single-voxel fUS: p1 = 1.99, p2 = 1.27 1/s, p3 = 0.11 s.  "Single-gamma HRF" in the same table: 6, 1, 0.
rest = 20; task = 10; cyc = 6; dt = 1; T = cyc*(rest+task) + rest; hfine = 0.01; t = ((1:round(T/hfine)) - 0.5)*hfine;
ph = mod(t, rest+task); box = (floor(t/(rest+task)) < cyc) & (ph >= rest);
th = ((1:round(40/hfine)) - 0.5)*hfine;
hk = @(p) max(th-p(3),0).^(p(1)-1) .* p(2)^p(1) .* exp(-p(2)*max(th-p(3),0)) / gamma(p(1));
k1 = hk([1.99 1.27 0.11]); k1 = k1/sum(k1); k2 = hk([6 1 0]); k2 = k2/sum(k2);
[~, i1] = max(k1); [~, i2] = max(k2); fprintf('Part 3: kernel peaks at %.2f s (fUS kernel) and %.2f s (single gamma)\n', th(i1), th(i2));
y1 = conv(double(box), k1); y1 = y1(1:numel(t)); per = round(dt/hfine); n = round(T/dt);
x = mean(reshape(y1(1:n*per), per, n), 1)';           % regressor, plateau 1
X = [ones(n,1) x ((1:n)'-(n+1)/2)/n];                   % constant, response, linear drift
NX = 32; [jj, ii] = meshgrid(0:NX-1, 0:NX-1); act = ((jj-12).^2 + (ii-15).^2) <= 16; act = act(:); P = NX*NX;
amp = 0.04; sig = 0.05; phi = 0.3;                      % 4 % response, 5 % noise per image, AR(1) 0.3
E = zeros(n, P); E(1,:) = sig*randn(1,P); for i = 2:n, E(i,:) = phi*E(i-1,:) + sig*sqrt(1-phi^2)*randn(1,P); end
Y = 1 + x*(amp*act') + E;
tm = tstat(X, Y); pv = pup(tm, n-3); m = P;
ps = sort(pv); kk = find(ps <= (1:m)'*0.05/m, 1, 'last'); if isempty(kk), pbh = 0; else, pbh = ps(kk); end
fprintf('  %d images, %d pixels, %d active. t max %.1f\n', n, P, sum(act), max(tm));
thr = [0.001, 0.05/m, pbh]; nm = {'uncorrected p<0.001', 'Bonferroni 0.05', 'Benjamini-Hochberg q=0.05'};
for q = 1:3, sel = pv <= thr(q); fprintf('  %-26s true %2d of %d, false %2d (threshold p = %.2g)\n', nm{q}, sum(sel & act), sum(act), sum(sel & ~act), thr(q)); end
figure; subplot(1,2,1); imagesc(reshape(tm, NX, NX)); axis image; colorbar; title('t map (OLS)');
subplot(1,2,2); plot(1:n, Y(:, find(act,1)), 1:n, 1 + amp*x, 'LineWidth', 1.5); xlabel('time (s)'); ylabel('PD / baseline'); title('one active pixel');

%% Part 4. False positives and temporal autocorrelation (null data: no activation)
fprintf('Part 4: false-positive rate at p < 0.001 on null data (%d pixels x 10 maps)\n', P);
for phi = [0 0.3 0.6]
  fp = 0; fpw = 0;
  for r = 1:10
    E = zeros(n, P); E(1,:) = sig*randn(1,P); for i = 2:n, E(i,:) = phi*E(i-1,:) + sig*sqrt(1-phi^2)*randn(1,P); end
    pv = pup(tstat(X, 1 + E), n-3); fp = fp + sum(pv <= 0.001);
    % prewhitening with the true phi: W y = W X b + white noise (Cochrane-Orcutt / Prais-Winsten form)
    W = eye(n); for i = 2:n, W(i,i-1) = -phi; end; W(1,1) = sqrt(1-phi^2);
    pw = pup(tstat(W*X, W*(1 + E)), n-3); fpw = fpw + sum(pw <= 0.001);
  end
  fprintf('  phi = %.1f: OLS %.5f, prewhitened %.5f (nominal 0.001)\n', phi, fp/(10*P), fpw/(10*P));
end
