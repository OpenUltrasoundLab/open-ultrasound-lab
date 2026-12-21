% m42_decoder_crossval.m  -  Module 42, Section 42.8
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Part 1: decoding pure noise. Feature selection on all trials (circular) against selection inside each fold.
% Part 2: the same pipeline with a real but weak effect; accuracy against the number of trials.
% Part 3: folds that hold one class only; why folds must be stratified.
% Part 4: information transfer rate (Wolpaw et al. 2002) for accuracies reported in Section 42.8.
% Base MATLAB only. Runs in MATLAB R2019b+ and GNU Octave 8.  Runtime about 3 s.
clear; close all; rand('seed', 2); randn('seed', 2);
% classifier: diagonal linear discriminant (pooled variance per voxel); features: top K voxels by |two-sample t|
tsc = @(X, y) (mean(X(y==1,:),1) - mean(X(y==0,:),1)) ./ sqrt(((sum((X(y==0,:)-mean(X(y==0,:),1)).^2,1) + sum((X(y==1,:)-mean(X(y==1,:),1)).^2,1))/(numel(y)-2)) * (1/sum(y==0) + 1/sum(y==1)));
pvar = @(X, y) (sum((X(y==0,:)-mean(X(y==0,:),1)).^2,1) + sum((X(y==1,:)-mean(X(y==1,:),1)).^2,1))/(numel(y)-2);
score = @(Xtr, ytr, Xte, F) (Xte(:,F) - 0.5*(mean(Xtr(ytr==1,F),1) + mean(Xtr(ytr==0,F),1))) * ((mean(Xtr(ytr==1,F),1) - mean(Xtr(ytr==0,F),1)) ./ pvar(Xtr(:,F), ytr))';
nPer = 20; V = 500; K = 20; kf = 10; R = 40;
y = mod((0:2*nPer-1)', 2);                          % classes interleaved
fold = zeros(2*nPer,1); i0 = find(y==0); i1 = find(y==1);
fold(i0) = mod(0:nPer-1, kf) + 1; fold(i1) = mod(0:nPer-1, kf) + 1;   % stratified: each fold has both classes
acc = zeros(R, 2);
for r = 1:R
  X = randn(2*nPer, V);                              % pure noise
  [~, o] = sort(-abs(tsc(X, y))); Fc = o(1:K);       % circular: selected on ALL trials, labels included
  ok = [0 0];
  for f = 1:kf
    te = fold == f; tr = ~te;
    [~, o] = sort(-abs(tsc(X(tr,:), y(tr)))); F = o(1:K);
    ok(1) = ok(1) + sum((score(X(tr,:), y(tr), X(te,:), F) > 0) == y(te));
    ok(2) = ok(2) + sum((score(X(tr,:), y(tr), X(te,:), Fc) > 0) == y(te));
  end
  acc(r,:) = ok/(2*nPer);
end
fprintf('Part 1: noise only, %d trials per class, %d voxels, top %d, %d-fold stratified, %d data sets\n', nPer, V, K, kf, R);
fprintf('  selection inside each fold: %.3f +/- %.3f\n', mean(acc(:,1)), std(acc(:,1)));
fprintf('  selection on all trials (circular): %.3f +/- %.3f\n', mean(acc(:,2)), std(acc(:,2)));
fprintf('  binomial 95 %% band for one data set of %d trials at chance: %.3f to %.3f\n', 2*nPer, 0.5 - 1.96*sqrt(0.25/(2*nPer)), 0.5 + 1.96*sqrt(0.25/(2*nPer)));

%% Part 2. A weak real effect: 20 informative voxels, shift d between classes (noise SD = 1)
d = 0.5; k = 20;
fprintf('Part 2: %d informative voxels of %d, shift %.1f SD\n', k, V, d);
for nPer2 = [10 20 40 80]
  y2 = mod((0:2*nPer2-1)', 2); f2 = zeros(2*nPer2,1); f2(y2==0) = mod(0:nPer2-1, kf) + 1; f2(y2==1) = mod(0:nPer2-1, kf) + 1; a = zeros(R,1);
  for r = 1:R
    X = randn(2*nPer2, V); X(:,1:k) = X(:,1:k) + (y2 - 0.5)*d; ok = 0;
    for f = 1:kf, te = f2 == f; tr = ~te; [~, o] = sort(-abs(tsc(X(tr,:), y2(tr)))); F = o(1:K); ok = ok + sum((score(X(tr,:), y2(tr), X(te,:), F) > 0) == y2(te)); end
    a(r) = ok/(2*nPer2);
  end
  fprintf('  %3d trials per class: %.3f +/- %.3f\n', nPer2, mean(a), std(a));
end

%% Part 3. Folds that hold one class only (trials sorted by class, two contiguous folds)
ys = [zeros(nPer,1); ones(nPer,1)]; X = randn(2*nPer, V); X(:,1:k) = X(:,1:k) + (ys - 0.5)*1.0;
fprintf('Part 3: trials sorted by class; fold 1 = first half (class 0 only)\n');
tr = (1:2*nPer)' > nPer;
fprintf('  training set of fold 1 holds classes: %s -> a two-class discriminant cannot be trained\n', mat2str(unique(ys(tr))'));

%% Part 4. Information transfer rate, bits per selection (Wolpaw et al. 2002)
B = @(N, P) log2(N) + P.*log2(P) + (1-P).*log2((1-P)./(N-1));
fprintf('Part 4: bits per selection\n');
cases = {'2 targets, 90 %%', 2, 0.90; '4 targets, 65 %%', 4, 0.65; 'two directions, 78.6 %% (saccades, Norman 2021)', 2, 0.786; ...
         'two directions, 88.5 %% (reaches, Norman 2021)', 2, 0.885; 'eight directions, 37 %% (example session, Griggs 2024)', 8, 0.37; 'rest vs draw, 84.7 %% (Rabut 2024)', 2, 0.847};
for c = 1:size(cases,1), fprintf(['  ' cases{c,1} ': %.3f bits\n'], B(cases{c,2}, cases{c,3})); end
tsel = [2 5 10];
fprintf('  bits per minute for 2 targets at 80 %% with %s s per selection: %s\n', mat2str(tsel), mat2str(round(B(2,0.8)*60./tsel*100)/100));
