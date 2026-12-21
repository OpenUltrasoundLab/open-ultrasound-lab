% m45_leakage_and_shift.m -- Module 45: data leakage, distribution shift, subgroups and monitoring
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Open Ultrasound Lab. Base MATLAB / GNU Octave, no toolboxes, anonymous functions only.
% Part 1  leakage: frames of one patient split between training and test (the model of Demo 45.1), and the
%         optimism of picking the best of many models on the test set
% Part 2  shift: a threshold set at the development site, used at a site whose scores are lower and whose
%         prevalence is different; sensitivity, specificity, PPV and calibration, and the prior-shift correction
% Part 3  subgroups: how often a real sensitivity gap is detected (Newcombe interval for a difference)
% Part 4  monitoring: a CUSUM chart on verified cases, false-alarm rate against detection delay
% All data are simulated.
clear; clc; tic;
%% Random numbers (Park-Miller, the same in MATLAB and Octave), drawn in blocks of 4096
Mlcg = 2147483647; Alcg = 16807; Bl = 4096;
mulmod = @(p, q) mod(mod(p*floor(q/65536), Mlcg)*65536 + p*mod(q, 65536), Mlcg);
st = zeros(Bl, 1); st(1) = 4646; for j = 2:Bl, st(j) = mod(Alcg*st(j-1), Mlcg); end
AB = 1; for j = 1:Bl, AB = mod(Alcg*AB, Mlcg); end
Phi = @(x) 0.5*erfc(-x/sqrt(2)); zq = @(p) -sqrt(2)*erfcinv(2*p);      % normal CDF and its inverse
%% Part 1: leakage. N patients, F frames each; score s = +-delta/2 + patient effect + frame change; 1-nearest-neighbor model
N = 200; delta = 1.5; tau = 0.2; nRep = 200; Fs = [1 2 3 10];
sigmaGrid = linspace(-14, 14, 28001); hS = sigmaGrid(2) - sigmaGrid(1);
nnAsym = @(sg) 1 - hS*sum(0.5*(exp(-0.5*((sigmaGrid - delta/2)/sg).^2) + exp(-0.5*((sigmaGrid + delta/2)/sg).^2))/(sg*sqrt(2*pi)) ...
         .* 2./(1 + exp(-delta*sigmaGrid/sg^2)).*(1 - 1./(1 + exp(-delta*sigmaGrid/sg^2))));   % Cover-Hart limit, 1 - E[2 eta (1 - eta)]
pSeen = @(F, T) 1 - prod((T - (1:F-1))./(N*F - (1:F-1)));             % P(another frame of the same patient is in training)
fprintf('Part 1  leakage: %d patients, separation %.1f, test fraction %.1f, %d data sets per row, 1-NN on the score\n', N, delta, tau, nRep);
fprintf('  Bayes accuracy (best possible on new patients) %.3f; 1-NN limit on new patients (Cover-Hart) %.3f\n', Phi(delta/2), nnAsym(1));
fprintf('  frames  frame split: simulated  closed form   P(seen)  |  patient split: simulated\n');
for F = Fs
  acc = zeros(nRep, 2); seen = zeros(nRep, 1);
  for r = 1:nRep
    nb = ceil((3*N + 2*N*F)/Bl); U = zeros(Bl, nb); for b = 1:nb, U(:, b) = st; st = mulmod(AB, st); end; U = U(:)/Mlcg;
    y = [ones(N/2, 1); zeros(N/2, 1)]; bp = sqrt(-2*log(U(1:N))).*cos(2*pi*U(N+1:2*N));
    pid = repelem((1:N)', F); s = (2*y(pid) - 1)*delta/2 + bp(pid);       % frames of one patient identical (sigma_e = 0)
    for sp = 1:2
      if sp == 1, [~, o] = sort(U(2*N + (1:N*F))); te = false(N*F, 1); te(o(1:round(tau*N*F))) = true;   % random frames to test
      else, [~, o] = sort(U(2*N + N*F + (1:N))); tp = false(N, 1); tp(o(1:round(tau*N))) = true; te = tp(pid); end   % random patients to test
      tr = find(~te); [ts, io] = sort(s(tr)); [tsu, iu] = unique(ts); lab = y(pid(tr(io(iu))));
      j = interp1(tsu, (1:numel(tsu))', s(te), 'nearest', 'extrap');     % nearest training score
      acc(r, sp) = mean(lab(j) == y(pid(te)));
      if sp == 1, seen(r) = mean(ismember(pid(te), pid(tr))); end
    end
  end
  T = round(tau*N*F); ps = pSeen(F, T); if F == 1, ps = 0; end
  fprintf('  %4d        %.3f            %.3f        %.3f    |   %.3f\n', F, mean(acc(:, 1)), ps + (1 - ps)*nnAsym(1), mean(seen), mean(acc(:, 2)));
end
% frames that change from one to the next: sigma_e > 0 (10 frames per patient, 20 data sets each)
fprintf('  frame-to-frame change (10 frames): sigma_e, frame-split accuracy, patient-split accuracy\n');
for sigE = [0.003 0.01 0.03 0.1 0.3]
  F = 10; acc = zeros(20, 2);
  for r = 1:20
    nb = ceil((3*N + 3*N*F)/Bl); U = zeros(Bl, nb); for b = 1:nb, U(:, b) = st; st = mulmod(AB, st); end; U = U(:)/Mlcg;
    y = [ones(N/2, 1); zeros(N/2, 1)]; bp = sqrt(-2*log(U(1:N))).*cos(2*pi*U(N+1:2*N)); pid = repelem((1:N)', F);
    ef = sqrt(-2*log(U(2*N + N + (1:N*F)))).*cos(2*pi*U(2*N + N + N*F + (1:N*F))); s = (2*y(pid) - 1)*delta/2 + bp(pid) + sigE*ef;
    for sp = 1:2
      if sp == 1, [~, o] = sort(U(2*N + (1:N*F))); te = false(N*F, 1); te(o(1:round(tau*N*F))) = true;
      else, [~, o] = sort(U(2*N + (1:N))); tp = false(N, 1); tp(o(1:round(tau*N))) = true; te = tp(pid); end
      tr = find(~te); [ts, io] = sort(s(tr)); lab = y(pid(tr(io)));
      j = interp1(ts, (1:numel(ts))', s(te), 'nearest', 'extrap'); acc(r, sp) = mean(lab(j) == y(pid(te)));
    end
  end
  fprintf('    %.3f   %.3f   %.3f\n', sigE, mean(acc(:, 1)), mean(acc(:, 2)));
end
% test-set reuse: K models of equal true accuracy 0.80, each scored on the same 200 test cases; report the best
K = 20; nT = 200; pT = 0.8; nRep2 = 2000;
nb = ceil(K*nT*nRep2/Bl); U = zeros(Bl, nb); for b = 1:nb, U(:, b) = st; st = mulmod(AB, st); end; U = U(:)/Mlcg;
accK = reshape(sum(reshape(U(1:K*nT*nRep2) < pT, nT, K*nRep2), 1)/nT, K, nRep2); best = max(accK, [], 1);
xg = linspace(-8, 8, 16001); emax = trapz(xg, xg.*K.*Phi(xg).^(K - 1).*exp(-xg.^2/2)/sqrt(2*pi));   % E[max of K standard normals]
fprintf('  best of %d equally good models (true accuracy %.2f) on one %d-case test set: mean reported %.3f; normal approximation %.3f (E max of %d normals = %.3f)\n', K, pT, nT, mean(best), pT + emax*sqrt(pT*(1 - pT)/nT), K, emax);
%% Part 2: shift. Scores N(2.5, 1) in disease and N(0, 1) without at the development site
mu = 2.5; thr = mu - zq(0.90); prevD = 0.30;
fprintf('\nPart 2  threshold %.3f set for sensitivity 0.90 at the development site (specificity %.3f)\n', thr, Phi(thr));
nS = 20000; nb = ceil(2*nS/Bl); U = zeros(Bl, nb); for b = 1:nb, U(:, b) = st; st = mulmod(AB, st); end; U = U(:)/Mlcg;
g = sqrt(-2*log(U(1:nS))).*cos(2*pi*U(nS+1:2*nS));                     % one set of normal draws reused for every site
ece = @(q, yy) sum(arrayfun(@(k) abs(sum(yy(min(10, floor(10*q) + 1) == k)) - sum(q(min(10, floor(10*q) + 1) == k))), 1:10))/numel(q);
sites = {'development', 0, 0.30; 'lower scores (-0.5)', -0.5, 0.30; 'lower prevalence (5 %)', 0, 0.05; 'both', -0.5, 0.05};
fprintf('  site                       Se exp/sim     Sp exp/sim     PPV exp   ECE as is  ECE prior-corrected\n');
for k = 1:size(sites, 1)
  sh = sites{k, 2}; pv = sites{k, 3}; nP = round(pv*nS); yy = [ones(nP, 1); zeros(nS - nP, 1)];
  sc = mu*yy + sh + g; q = 1./(1 + exp(-(mu*sc - mu^2/2 + log(prevD/(1 - prevD)))));   % output calibrated for the development site
  a = q*pv/prevD; bq = (1 - q)*(1 - pv)/(1 - prevD); qc = a./(a + bq);              % prior-shift correction (45.23)
  SeE = Phi(mu + sh - thr); SpE = Phi(thr - sh); ppv = SeE*pv/(SeE*pv + (1 - SpE)*(1 - pv));
  fprintf('  %-24s  %.3f/%.3f    %.3f/%.3f    %.3f     %.3f      %.3f\n', sites{k, 1}, SeE, mean(sc(yy == 1) > thr), SpE, mean(sc(yy == 0) <= thr), ppv, ece(q, yy), ece(qc, yy));
end
%% Part 3: subgroups. 400 positives, a share f in a subgroup whose sensitivity is lower by d (true values)
nPos = 400; seM = 0.92; z = zq(0.975); nRep3 = 2000;
wil = @(x, n) [((x + z^2/2) - z*sqrt(x.*(n - x)./n + z^2/4))./(n + z^2), ((x + z^2/2) + z*sqrt(x.*(n - x)./n + z^2/4))./(n + z^2)];
fprintf('\nPart 3  subgroup gap, %d positives, main sensitivity %.2f, 95%% Newcombe interval for the difference\n', nPos, seM);
fprintf('  share  gap   subgroup n   detected: simulated  exact   power (normal formula)   positives needed for 80 %% power (formula)\n');
lbin = @(x, n, p) gammaln(n + 1) - gammaln(x + 1) - gammaln(n - x + 1) + x*log(p) + (n - x)*log(1 - p);   % log binomial probability
for cfg = [0.1 0; 0.1 0.05; 0.1 0.10; 0.25 0.05; 0.25 0.10]'
  f = cfg(1); d = cfg(2); n2 = round(f*nPos); n1 = nPos - n2; p2 = seM - d;
  nb = ceil(nPos*nRep3/Bl); U = zeros(Bl, nb); for b = 1:nb, U(:, b) = st; st = mulmod(AB, st); end; U = U(:)/Mlcg;
  Uu = reshape(U(1:nPos*nRep3), nPos, nRep3); x1 = sum(Uu(1:n1, :) < seM, 1)'; x2 = sum(Uu(n1+1:end, :) < p2, 1)';
  W1 = wil(x1, n1); W2 = wil(x2, n2); dd = x1/n1 - x2/n2;
  L = dd - sqrt((x1/n1 - W1(:, 1)).^2 + (W2(:, 2) - x2/n2).^2);         % Newcombe lower limit
  pw = Phi(d/sqrt(seM*(1 - seM)/n1 + p2*(1 - p2)/n2) - z); nNeed = (z + zq(0.8))^2*(seM*(1 - seM)/(1 - f) + p2*(1 - p2)/f)/d^2;
  a1 = (0:n1)'; a2 = 0:n2; V1 = wil(a1, n1); V2 = wil(a2', n2);       % exact: sum over every possible pair of counts
  Lx = (a1/n1 - a2/n2) - sqrt((a1/n1 - V1(:, 1)).^2 + (V2(:, 2)' - a2/n2).^2);
  pex = sum(sum(exp(lbin(a1, n1, seM) + lbin(a2, n2, p2)).*(Lx > 0)));
  fprintf('  %.2f   %.2f   %4d          %.3f     %.3f         %.3f                    %.0f\n', f, d, n2, mean(L > 0), pex, pw, ceil(nNeed));
end
%% Part 4: monitoring a sensitivity of 0.90 with a Bernoulli CUSUM on verified positives (a miss counts 1)
p0 = 0.10; p1 = 0.20; wm = log(p1/p0); wh = log((1 - p1)/(1 - p0));   % log-likelihood-ratio increments for a miss and a hit
nRun = 1000; nStep = 40000; hs = [2.5 3.5 4.5];
fprintf('\nPart 4  CUSUM for misses: increment %+.3f per miss, %+.3f per detected case; %d simulated streams\n', wm, wh, nRun);
fprintf('  threshold h   cases to false alarm (in control, miss rate %.2f)   cases to alarm after the drop to sensitivity %.2f\n', p0, 1 - p1);
ncens = 0;
for h = hs
  rl = zeros(2, 1); cens = zeros(2, 1);
  for c = 1:2
    pm = [p0 p1]; pm = pm(c); W = zeros(nRun, 1); RL = nStep*ones(nRun, 1); alive = true(nRun, 1);
    for t = 1:nStep
      nb = ceil(nRun/Bl); U = zeros(Bl, nb); for b = 1:nb, U(:, b) = st; st = mulmod(AB, st); end; U = U(:)/Mlcg;
      miss = U(1:nRun) < pm; W = max(0, W + miss*wm + ~miss*wh); hit = alive & W > h; RL(hit) = t; alive(hit) = false;
      if ~any(alive), break; end
    end
    rl(c) = mean(RL); cens(c) = sum(alive); if c == 2, SR = sort(RL); dmed = (SR(500) + SR(501))/2; dp90 = SR(900); end
  end
  fprintf('     %.1f              %6.0f                                          %5.0f\n', h, rl(1), rl(2)); ncens = ncens + sum(cens);
  fprintf('       delay after the drop: median %.1f, 90th percentile %d cases (the distribution is skewed)\n', dmed, dp90);
end
fprintf('  (streams that had not alarmed after %d cases would be counted as %d: %d of %d; the mean run length is skewed, so the cap is set high)\n', nStep, nStep, ncens, 6*nRun);
fprintf('\nDone in %.1f s\n', toc);
