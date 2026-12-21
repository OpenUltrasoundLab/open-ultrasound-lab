% m45_metrics_with_ci.m -- Module 45: performance metrics with honest uncertainty
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Open Ultrasound Lab. Base MATLAB / GNU Octave, no toolboxes, anonymous functions only.
% A synthetic test set of 400 patients (30 % with the disease) with 1 to 4 images each, scored by two models.
% Part 1  sensitivity and specificity per image: Wald, Wilson and exact (Clopper-Pearson) intervals,
%         then a bootstrap that resamples patients, and the design effect that clustering causes
% Part 2  AUC as the Mann-Whitney statistic; DeLong variance and the paired comparison of two models
%         (one score per patient, so the cases are independent)
% Part 3  calibration: reliability table, expected calibration error (ECE) and Brier score, before and after
%         temperature scaling fitted on a separate half of 4000 new patients
% Part 4  agreement of a measurement with its reference: Bland-Altman limits and the intraclass correlation ICC(A,1)
% All data are simulated; the numbers are not those of any real device or study.
clear; clc; tic;
%% Random numbers (Park-Miller, the same in MATLAB and Octave): one pool, used in order
Mlcg = 2147483647; Alcg = 16807; Bl = 4096;
mulmod = @(p, q) mod(mod(p*floor(q/65536), Mlcg)*65536 + p*mod(q, 65536), Mlcg);  % p*q mod M without overflow
st = zeros(Bl, 1); st(1) = 4545; for j = 2:Bl, st(j) = mod(Alcg*st(j-1), Mlcg); end
AB = 1; for j = 1:Bl, AB = mod(Alcg*AB, Mlcg); end
nb = 2^9; Up = zeros(Bl, nb); for b = 1:nb, Up(:, b) = st; st = mulmod(AB, st); end; Up = Up(:)/Mlcg; ptr = 0;  % 2.1 million uniforms
Phi = @(x) 0.5*erfc(-x/sqrt(2)); z95 = sqrt(2)*erfinv(0.95);          % standard normal CDF; z = 1.95996
%% The test set
nPat = 400; prev = 0.3; nPos = round(prev*nPat); y = [ones(nPos, 1); zeros(nPat - nPos, 1)];
u = Up(ptr + (1:nPat)); ptr = ptr + nPat; m = 1 + floor(4*u);              % images per patient, 1 to 4
u = Up(ptr + (1:2*nPat)); ptr = ptr + 2*nPat; b = sqrt(-2*log(u(1:nPat))).*cos(2*pi*u(nPat+1:end));  % patient effect
pid = repelem((1:nPat)', m); yi = y(pid); nIm = numel(pid);
u = Up(ptr + (1:4*nIm)); ptr = ptr + 4*nIm; e1 = sqrt(-2*log(u(1:nIm))).*cos(2*pi*u(nIm+1:2*nIm)); e2 = sqrt(-2*log(u(2*nIm+1:3*nIm))).*cos(2*pi*u(3*nIm+1:end));
mu = 1.6; sb = 0.8; se = 0.6;                                         % class separation, patient and image standard deviations
sA = mu*yi + sb*b(pid) + se*e1;                                       % model A score per image
sB = 0.8*mu*yi + sb*b(pid) + se*(0.6*e1 + 0.8*e2);                    % model B: weaker, errors correlated with A
fprintf('Test set: %d patients (%d with disease), %d images (%.2f per patient)\n', nPat, nPos, nIm, nIm/nPat);
%% Part 1: sensitivity per image with three intervals, then a patient bootstrap
thr = 0.8; x = sum(sA(yi == 1) > thr); n = sum(yi == 1); p = x/n;
wald = p + [-1 1]*z95*sqrt(p*(1 - p)/n);
wil = ((x + z95^2/2) + [-1 1]*z95*sqrt(x*(n - x)/n + z95^2/4))/(n + z95^2);
cpI = [betaincinv(0.025, x, n - x + 1), betaincinv(0.975, x + 1, n - x)];   % exact (Clopper-Pearson)
fprintf('\nPart 1  threshold %.1f: sensitivity per image %d/%d = %.3f\n', thr, x, n, p);
fprintf('  95%% intervals that treat images as independent: Wald %.3f-%.3f, Wilson %.3f-%.3f, exact %.3f-%.3f\n', wald, wil, cpI);
xs = sum(sA(yi == 0) <= thr); ns = sum(yi == 0); ws = ((xs + z95^2/2) + [-1 1]*z95*sqrt(xs*(ns - xs)/ns + z95^2/4))/(ns + z95^2);
fprintf('  specificity per image %d/%d = %.3f, Wilson %.3f-%.3f\n', xs, ns, xs/ns, ws);
% bootstrap: resample patients with replacement within each class, keep all images of each drawn patient
nBoot = 2000; iPos = find(y == 1); iNeg = find(y == 0); hitP = accumarray(pid, (sA > thr).*yi, [nPat 1]); nP_i = accumarray(pid, yi, [nPat 1]);
u = Up(ptr + (1:nBoot*nPos)); ptr = ptr + nBoot*nPos; Ib = iPos(1 + floor(nPos*reshape(u, nPos, nBoot)));
seB = sum(hitP(Ib), 1)./sum(nP_i(Ib), 1); seB = sort(seB);
ciB = seB([round(0.025*nBoot), round(0.975*nBoot)]);
DE = var(seB)/(p*(1 - p)/n); mbar = n/nPos;
mt = sum(nP_i(iPos).^2)/n;                                            % size-weighted cluster size (unequal clusters): DE is about 1 + (mt - 1)*rho
rhoHat = (DE - 1)/(mt - 1);
fprintf('  patient bootstrap (%d resamples): 95%% interval %.3f-%.3f, width %.3f against %.3f for Wilson\n', nBoot, ciB, diff(ciB), diff(wil));
fprintf('  design effect (bootstrap variance / binomial variance) = %.2f; with a size-weighted %.2f images per positive patient (plain mean %.2f) this is a within-patient correlation of about %.2f\n', DE, mt, mbar, rhoHat);
neff = n/DE; wilE = ((p*neff + z95^2/2) + [-1 1]*z95*sqrt(p*(1 - p)*neff + z95^2/4))/(neff + z95^2);
fprintf('  Wilson with the effective sample size n/DE = %.0f: %.3f-%.3f\n', neff, wilE);
%% Part 2: AUC as the Mann-Whitney statistic, DeLong comparison (one score per patient: the mean of its images)
pA = accumarray(pid, sA, [nPat 1])./m; pB = accumarray(pid, sB, [nPat 1])./m;
psi = @(X, Y) (X > Y) + 0.5*(X == Y);                                  % kernel of the Mann-Whitney statistic
X = [pA(y == 1) pB(y == 1)]; Y = [pA(y == 0) pB(y == 0)]; n1 = size(X, 1); n0 = size(Y, 1);
V10 = zeros(n1, 2); V01 = zeros(n0, 2); auc = zeros(1, 2);
for k = 1:2
  P = psi(repmat(X(:, k), 1, n0), repmat(Y(:, k)', n1, 1));            % n1 x n0 comparisons
  auc(k) = mean(P(:)); V10(:, k) = mean(P, 2); V01(:, k) = mean(P, 1)';
end
S = cov(V10)/n1 + cov(V01)/n0;                                        % DeLong covariance of the two AUCs
seAuc = sqrt(diag(S))'; dA = auc(1) - auc(2); sdD = sqrt([1 -1]*S*[1; -1]); zD = dA/sdD;
fprintf('\nPart 2  patient-level AUC: model A %.4f (SE %.4f), model B %.4f (SE %.4f); correlation of the two estimates %.2f\n', auc(1), seAuc(1), auc(2), seAuc(2), S(1, 2)/prod(seAuc));
[M1, M2] = meshgrid(1:4, 1:4); aucX = mean(mean(Phi(mu./sqrt(2*sb^2 + se^2./M1 + se^2./M2))));   % exact expected AUC under the generator
fprintf('  expected AUC of model A under the generator (average over image counts): %.4f\n', aucX);
fprintf('  difference A - B = %.4f, DeLong SE %.4f, 95%% CI %.4f to %.4f, z = %.2f, two-sided p = %.4f\n', dA, sdD, dA + [-1 1]*z95*sdD, zD, 2*(1 - Phi(abs(zD))));
fprintf('  if the two AUCs were treated as independent, the SE of the difference would be %.4f\n', sqrt(sum(seAuc.^2)));
% bootstrap check of the DeLong standard errors (resample patients within class)
u = Up(ptr + (1:nBoot*(n1 + n0))); ptr = ptr + nBoot*(n1 + n0); aB = zeros(nBoot, 2);
for t = 1:nBoot
  i1 = 1 + floor(n1*u((t - 1)*(n1 + n0) + (1:n1))); i0 = 1 + floor(n0*u((t - 1)*(n1 + n0) + n1 + (1:n0)));
  for k = 1:2, aB(t, k) = mean(mean(psi(repmat(X(i1, k), 1, n0), repmat(Y(i0, k)', n1, 1)))); end
end
fprintf('  bootstrap SEs: A %.4f, B %.4f, difference %.4f (DeLong %.4f, %.4f, %.4f)\n', std(aB(:, 1)), std(aB(:, 2)), std(aB(:, 1) - aB(:, 2)), seAuc, sdD);
%% Part 3: calibration on a larger set of 4000 new patients (one output per patient), drawn from the same generator.
% The model outputs a probability whose log-odds are twice the true posterior log-odds: it is overconfident.
nC = 4000; yC = [ones(round(prev*nC), 1); zeros(nC - round(prev*nC), 1)];
u = Up(ptr + (1:3*nC)); ptr = ptr + 3*nC; mC = 1 + floor(4*u(1:nC)); sC = sqrt(sb^2 + se^2./mC);
xC = mu*yC + sC.*sqrt(-2*log(u(nC+1:2*nC))).*cos(2*pi*u(2*nC+1:end));   % a patient's mean score
trueLogit = (mu*xC - mu^2/2)./sC.^2 + log(prev/(1 - prev));           % exact posterior log-odds under the generator
lg0 = 2*trueLogit; q0 = 1./(1 + exp(-lg0)); qT = 1./(1 + exp(-trueLogit));
isCal = (1:nC)' <= nC/2 & mod((1:nC)', 2) == 0 | (1:nC)' > nC/2 & mod((1:nC)', 2) == 1;   % alternate patients: half to fit, half to test
ece = @(q, yy) sum(arrayfun(@(k) abs(sum(yy(min(10, floor(10*q) + 1) == k)) - sum(q(min(10, floor(10*q) + 1) == k))), 1:10))/numel(q);
brier = @(q, yy) mean((q - yy).^2);
Ts = 0.5:0.01:4; nll = zeros(size(Ts));
for k = 1:numel(Ts), qq = 1./(1 + exp(-lg0(isCal)/Ts(k))); nll(k) = -mean(yC(isCal).*log(qq) + (1 - yC(isCal)).*log(1 - qq)); end
[~, kb] = min(nll); Tb = Ts(kb); q1 = 1./(1 + exp(-lg0/Tb)); te = ~isCal;
aucq = @(q, yy) mean(mean(psi(repmat(q(yy == 1), 1, sum(yy == 0)), repmat(q(yy == 0)', sum(yy == 1), 1))));
fprintf('\nPart 3  calibration on %d test patients (10 equal-width bins); temperature fitted on %d other patients\n', sum(te), sum(isCal));
fprintf('  overconfident model: ECE %.3f, Brier %.4f\n', ece(q0(te), yC(te)), brier(q0(te), yC(te)));
fprintf('  after temperature scaling (T = %.2f; the true factor is 2): ECE %.3f, Brier %.4f\n', Tb, ece(q1(te), yC(te)), brier(q1(te), yC(te)));
fprintf('  the exact posterior (reference): ECE %.3f, Brier %.4f\n', ece(qT(te), yC(te)), brier(qT(te), yC(te)));
fprintf('  AUC before and after scaling (a monotone map leaves it unchanged): %.4f and %.4f\n', aucq(q0(te), yC(te)), aucq(q1(te), yC(te)));
fprintf('  reliability table (test half): bin, cases, mean output, observed fraction, before | after\n');
for k = 1:10
  i0 = te & min(10, floor(10*q0) + 1) == k; i1 = te & min(10, floor(10*q1) + 1) == k;
  fprintf('   %3.1f-%3.1f  %4d %5.2f %5.2f  | %4d %5.2f %5.2f\n', (k - 1)/10, k/10, sum(i0), mean(q0(i0)), mean(yC(i0)), sum(i1), mean(q1(i1)), mean(yC(i1)));
end
%% Part 4: agreement. An automatic ejection fraction (EF, %) against the reference reading in 120 patients
nM = 120; u = Up(ptr + (1:4*nM)); ptr = ptr + 4*nM;
ref = 55 + 10*sqrt(-2*log(u(1:nM))).*cos(2*pi*u(nM+1:2*nM));
ai = ref + 2 + 0.1*(ref - 55) + 4*sqrt(-2*log(u(2*nM+1:3*nM))).*cos(2*pi*u(3*nM+1:end));   % +2 points bias, 10 % proportional error, noise SD 4
d = ai - ref; mm = (ai + ref)/2; bias = mean(d); sd = std(d); loa = bias + [-1 1]*1.96*sd;
seLoA = sqrt(3*sd^2/nM);                                              % approximate standard error of each limit (Bland and Altman 1986)
cf = [ones(nM, 1) mm]\d;                                              % slope of the differences on the means: a prompt to look for proportional error, not a measure of it
cr = [ones(nM, 1) ref]\d;                                             % slope on the reference (exact here): near the true 0.10
fprintf('\nPart 4  Bland-Altman, %d patients: bias %.2f points (95%% CI %.2f to %.2f), SD of differences %.2f\n', nM, bias, bias + [-1 1]*z95*sd/sqrt(nM), sd);
fprintf('  limits of agreement %.2f to %.2f points, each +-%.2f (95%% CI); slope of difference on mean %.3f, on reference %.3f\n', loa, z95*seLoA, cf(2), cr(2));
Ym = [ref ai]; k = 2; gm = mean(Ym(:)); MSR = k*var(mean(Ym, 2)); MSC = nM*sum((mean(Ym, 1) - gm).^2)/(k - 1);
SSE = sum(sum((Ym - mean(Ym, 2) - mean(Ym, 1) + gm).^2)); MSE = SSE/((nM - 1)*(k - 1));
icc = (MSR - MSE)/(MSR + (k - 1)*MSE + k*(MSC - MSE)/nM);             % ICC(A,1): two-way, absolute agreement, single measurement
r = corrcoef(ref, ai); fprintf('  ICC(A,1) = %.3f; Pearson r = %.3f (r ignores the bias; the ICC and the limits do not)\n', icc, r(1, 2));
fprintf('\nDone in %.1f s (%d random numbers used)\n', toc, ptr);
