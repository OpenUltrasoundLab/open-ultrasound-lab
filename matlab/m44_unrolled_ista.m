% m44_unrolled_ista.m -- Module 44: iterative versus unrolled sparse deconvolution (model-based deep learning)
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Open Ultrasound Lab. Base MATLAB / GNU Octave, no toolboxes, anonymous functions only.
% A 64-sample RF line is a sparse reflectivity x convolved with a pulse (matrix H) plus noise. ISTA (Module 13,
% Section 13.6) solves min 0.5||Hx - y||^2 + lam||x||_1 with a fixed step 1/L. The unrolled version keeps the same
% physics (H and H') but learns one step size and one threshold per iteration, for K = 1..10 iterations, by
% backpropagation through the iterations (written out below, as in Module 14, Section 14.6).
% Part 1: ISTA, choice of lam. Part 2: train the unrolled networks. Part 3: test, and test at other noise levels.
% Saves m44_unrolled.json (step sizes and thresholds for K = 1..10, and a check signal) in the current folder.
clear; clc; tic;
%% 0. Random numbers that are the same in MATLAB and Octave (Park-Miller, exact in doubles)
Mlcg = 2147483647; Alcg = 16807; Bl = 4096;
mulmod = @(p, q) mod(mod(p*floor(q/65536), Mlcg)*65536 + p*mod(q, 65536), Mlcg);
st = zeros(Bl, 1); st(1) = 4412026; for j = 2:Bl, st(j) = mod(Alcg*st(j-1), Mlcg); end
AB = 1; for j = 1:Bl, AB = mod(Alcg*AB, Mlcg); end
%% 1. Forward model
n = 64; fc = 0.15; sg = 3; n0 = 9; tt = -n0:n0;
h = cos(2*pi*fc*tt).*exp(-0.5*(tt/sg).^2);                         % pulse, 19 taps
H = zeros(n); for i = 1:n, for j = -n0:n0, k = i - j; if k >= 1 && k <= n, H(i, k) = h(j + n0 + 1); end, end, end   % 'same' convolution
L = max(eig(H'*H)); HtH = H'*H;
soft = @(v, t) sign(v).*max(abs(v) - t, 0);
pS = 0.06; sigTr = 0.03; nTr = 4000; nTe = 1000; nAll = nTr + nTe;
nb = ceil(3*n*nAll/Bl); U = zeros(Bl, nb); for b = 1:nb, U(:, b) = st; st = mulmod(AB, st); end; U = U(:)/Mlcg;
U1 = reshape(U(1:n*nAll), n, nAll); U2 = reshape(U(n*nAll + (1:n*nAll)), n, nAll); U3 = reshape(U(2*n*nAll + (1:n*nAll)), n, nAll);
Xall = (U1 < pS).*sqrt(-2*log(U2)).*cos(2*pi*U3);                    % sparse spikes with Gaussian amplitudes
nb = ceil(2*n*nAll/Bl); U = zeros(Bl, nb); for b = 1:nb, U(:, b) = st; st = mulmod(AB, st); end; U = U(:)/Mlcg;
E = sqrt(-2*log(reshape(U(1:n*nAll), n, nAll))).*cos(2*pi*reshape(U(n*nAll + (1:n*nAll)), n, nAll));   % unit Gaussian noise
Xtr = Xall(:, 1:nTr); Xte = Xall(:, nTr+1:end); Etr = E(:, 1:nTr); Ete = E(:, nTr+1:end);
nmse = @(Xh, X) 10*log10(sum((Xh(:) - X(:)).^2)/sum(X(:).^2));
fprintf('Pulse energy %.3f, L = ||H||^2 = %.3f, signal power per sample %.4f, noise sigma %.3f (SNR %.1f dB)\n', sum(h.^2), L, ...
  mean(mean((H*Xtr).^2)), sigTr, 10*log10(mean(mean((H*Xtr).^2))/sigTr^2));
%% 2. ISTA with a fixed step 1/L; choose lam on 1000 training signals after 1000 iterations (about 1 dB short of convergence)
Ytr = H*Xtr + sigTr*Etr; Yte = H*Xte + sigTr*Ete;
lams = [0.03 0.05 0.08 0.12 0.2]; best = Inf; HY = H'*Ytr(:, 1:1000);
for lm = lams
  Xh = zeros(n, 1000); for it = 1:1000, Xh = soft(Xh - (HtH*Xh - HY)/L, lm/L); end
  e = nmse(Xh, Xtr(:, 1:1000)); fprintf('  ISTA, lam = %.3f: training NMSE after 1000 iterations %.2f dB\n', lm, e);
  if e < best, best = e; lam = lm; end
end
nK = [1 2 3 5 10 20 50 100 200 500 1000]; eI = zeros(size(nK)); Xh = zeros(n, nTe); k0 = 0; HY = H'*Yte;
for q = 1:numel(nK), for it = k0+1:nK(q), Xh = soft(Xh - (HtH*Xh - HY)/L, lam/L); end, k0 = nK(q); eI(q) = nmse(Xh, Xte); end
fprintf('ISTA (lam = %.3f) on the test set: ', lam); fprintf('%d it: %.2f dB; ', [nK; eI]); fprintf('\n');
%% 3. Unrolled ISTA: learn (mu_k, theta_k) for K = 1..10 by backpropagation through the iterations
P = cell(1, 10); eU = zeros(1, 10);
for K = 1:10
  th = [ones(K, 1)/L, lam/L*ones(K, 1)]; m1 = 0*th; v1 = 0*th; nIt = 800; bs = 250;
  for it = 1:nIt
    bi = mod((it - 1)*bs + (0:bs-1)*17, nTr) + 1; X = Xtr(:, bi); Y = Ytr(:, bi);
    xs = cell(1, K + 1); vs = cell(1, K); rs = cell(1, K); xs{1} = zeros(n, bs);
    for k = 1:K, rs{k} = H'*(H*xs{k} - Y); vs{k} = xs{k} - th(k, 1)*rs{k}; xs{k+1} = soft(vs{k}, th(k, 2)); end
    gx = 2*(xs{K+1} - X)/bs; g = 0*th;                                  % d(loss)/d(x_K), loss = mean ||x_K - x||^2
    for k = K:-1:1
      act = abs(vs{k}) > th(k, 2); gv = gx.*act;
      g(k, 2) = -sum(sum(gx.*sign(vs{k}).*act)); g(k, 1) = -sum(sum(gv.*rs{k}));
      gx = gv - th(k, 1)*(HtH*gv);
    end
    lr = 1e-2*(0.1^(it/nIt)); m1 = 0.9*m1 + 0.1*g; v1 = 0.999*v1 + 0.001*g.^2; th = th - lr*(m1/(1 - 0.9^it))./(sqrt(v1/(1 - 0.999^it)) + 1e-8);
    th = max(th, 0);
  end
  P{K} = th; Xh = zeros(n, nTe); for k = 1:K, Xh = soft(Xh - th(k, 1)*(H'*(H*Xh - Yte)), th(k, 2)); end; eU(K) = nmse(Xh, Xte);
end
% gradient check for K = 3 at the trained values: backpropagation against central differences
K = 3; th = P{3}; X = Xtr(:, 1:100); Y = Ytr(:, 1:100);
xs = cell(1, K + 1); vs = cell(1, K); rs = cell(1, K); xs{1} = zeros(n, 100);
for k = 1:K, rs{k} = H'*(H*xs{k} - Y); vs{k} = xs{k} - th(k, 1)*rs{k}; xs{k+1} = soft(vs{k}, th(k, 2)); end
gx = 2*(xs{K+1} - X)/100; g = 0*th;
for k = K:-1:1, act = abs(vs{k}) > th(k, 2); gv = gx.*act; g(k, 2) = -sum(sum(gx.*sign(vs{k}).*act)); g(k, 1) = -sum(sum(gv.*rs{k})); gx = gv - th(k, 1)*(HtH*gv); end
gerr = 0;
for q = 1:6
  e = zeros(3, 2); e(q) = 1e-6; Lp = 0; Lm = 0;
  for sgn = [1 -1]
    t3 = th + sgn*e; xk = zeros(n, 100); for k = 1:3, xk = soft(xk - t3(k, 1)*(H'*(H*xk - Y)), t3(k, 2)); end
    if sgn > 0, Lp = sum(sum((xk - X).^2))/100; else, Lm = sum(sum((xk - X).^2))/100; end
  end
  gerr = max(gerr, abs((Lp - Lm)/2e-6 - g(q))/max(abs(g(q)), 1e-3));
end
fprintf('Gradient check (K = 3, all 6 parameters): max relative difference %.1e\n', gerr);
fprintf('Unrolled (learned steps and thresholds), test NMSE: '); fprintf('K=%d: %.2f dB; ', [1:10; eU]); fprintf('\n');
fprintf('Learned steps for K = 10 (in units of 1/L): '); fprintf('%.2f ', P{10}(:, 1)*L); fprintf('\nLearned thresholds for K = 10 (ISTA uses lam/L = %.4f): ', lam/L); fprintf('%.3f ', P{10}(:, 2)); fprintf('\n');
itEq = interp1(eI, nK, eU(10)); fprintf('ISTA needs about %.0f iterations to match the 10-step unrolled result (%.2f dB)\n', itEq, eU(10));
%% 4. The same networks at other noise levels (trained at sigma = 0.03 only)
sgs = [0.01 0.03 0.06 0.1]; fprintf('%8s %14s %16s\n', 'sigma', 'ISTA 1000 it', 'unrolled K=10');
for s = sgs
  Y = H*Xte + s*Ete; HY = H'*Y; Xi = zeros(n, nTe); for it = 1:1000, Xi = soft(Xi - (HtH*Xi - HY)/L, lam/L); end
  Xu = zeros(n, nTe); for k = 1:10, Xu = soft(Xu - P{10}(k, 1)*(H'*(H*Xu - Y)), P{10}(k, 2)); end
  fprintf('%8.2f %11.2f dB %13.2f dB\n', s, nmse(Xi, Xte), nmse(Xu, Xte));
end
%% 4b. A shift in the signals instead of the noise: spikes three times larger (same H, same noise level, nothing retrained)
Y = H*(3*Xte) + sigTr*Ete; HY = H'*Y; Xi = zeros(n, nTe); for it = 1:300, Xi = soft(Xi - (HtH*Xi - HY)/L, lam/L); end
Xu = zeros(n, nTe); for k = 1:10, Xu = soft(Xu - P{10}(k, 1)*(H'*(H*Xu - Y)), P{10}(k, 2)); end
fprintf('Spikes x3 (noise 0.03): ISTA 300 it %.2f dB, unrolled K=10 %.2f dB (a gradient step is stable only below 2/L; the learned last step is %.1f/L)\n', nmse(Xi, 3*Xte), nmse(Xu, 3*Xte), P{10}(10, 1)*L);
figure(1); clf; semilogx(nK, eI, 'o-', 1:10, eU, 's-', 'linewidth', 1.5); xlabel('iterations (ISTA) or layers (unrolled)'); ylabel('test NMSE (dB)'); legend('ISTA, step 1/L', 'unrolled, learned steps and thresholds'); grid on;
%% 5. Save (rounded to 9 significant digits; the check output uses the rounded values)
rnd = @(v) sscanf(sprintf('%.9g ', v), '%f'); vec = @(v) ['[' strjoin(arrayfun(@(x) sprintf('%.9g', x), v(:)', 'UniformOutput', false), ',') ']'];
s = ['{"n":64,"fc":0.15,"sg":3,"n0":9,"L":' sprintf('%.9g', L) ',"lam":' sprintf('%.9g', lam) ',"sigma":' sprintf('%.9g', sigTr) ',"pS":' sprintf('%.9g', pS) ',"steps":['];
for K = 1:10, t2 = reshape(rnd(P{K}), K, 2); s = [s '[' strjoin(arrayfun(@(k) ['[' sprintf('%.9g', t2(k, 1)) ',' sprintf('%.9g', t2(k, 2)) ']'], 1:K, 'UniformOutput', false), ',') ']' repmat(',', 1, K < 10)]; P{K} = t2; end
yck = Yte(:, 1); xu = zeros(n, 1); for k = 1:10, xu = soft(xu - P{10}(k, 1)*(H'*(H*xu - yck)), P{10}(k, 2)); end
s = [s '],"check_y":' vec(yck) ',"check_x10":' vec(xu) ',"ista_test_db":' vec(eI) ',"ista_iters":' vec(nK) ',"unrolled_test_db":' vec(eU) '}'];
fid = fopen('m44_unrolled.json', 'w'); fprintf(fid, '%s\n', s); fclose(fid);
fprintf('Saved m44_unrolled.json. Total time %.1f s\n', toc);
