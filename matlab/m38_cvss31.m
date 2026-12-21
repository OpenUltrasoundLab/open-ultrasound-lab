%% m38_cvss31.m  CVSS v3.1 base score from the specification's equations and weights
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : Equations (38.2)-(38.4) of Module 38. Computes the Common Vulnerability Scoring
%           System v3.1 base score and its impact and exploitability sub-scores for a list of
%           vectors, with the specification's Roundup function (Appendix A, integer form,
%           which avoids floating-point artifacts such as 4.000000001 -> 4.1).
%           Weights: FIRST, CVSS v3.1 Specification Document, section 7.4 (Table 16).
%           Formulas: section 7.1. Severity bands: section 5.
% Change  : the vectors in the list V (fixed layout AV:x/AC:x/PR:x/UI:x/S:x/C:x/I:x/A:x).
% Expected: 9.8, 7.5, 8.8, 6.8, 7.8, 10.0, 6.5 for the seven listed vectors; attack-vector sweep
%           with AC:L/PR:N/UI:N/S:U/C:H/I:H/A:H gives N 9.8, A 8.8, L 8.4, P 6.8. Environmental block
%           (section 7.3, scope unchanged): 6.5 with IR:H -> 8.3; 9.8 with MAV:A -> 8.8; 9.8 with MAV:L, MPR:H -> 6.7.
% Base MATLAB / GNU Octave only (anonymous functions, no toolboxes). Runtime < 1 s.
clear; close all;

%% Weights (spec section 7.4): value letters and weights per metric
AVl = 'NALP'; AVw = [0.85 0.62 0.55 0.20];
ACl = 'LH';   ACw = [0.77 0.44];
PRl = 'NLH';  PRwU = [0.85 0.62 0.27]; PRwC = [0.85 0.68 0.50];   % scope unchanged / changed
UIl = 'NR';   UIw = [0.85 0.62];
CIl = 'HLN';  CIw = [0.56 0.22 0.00];                            % C, I and A share weights

%% Roundup (Appendix A integer form) and severity names (section 5)
ri = @(x) round(x * 100000);
roundup = @(x) (mod(ri(x), 10000) == 0) * ri(x) / 100000 + (mod(ri(x), 10000) ~= 0) * (floor(ri(x) / 10000) + 1) / 10;
sevname = {'None', 'Low', 'Medium', 'High', 'Critical'};
sev = @(b) sevname{1 + (b > 0) + (b >= 4) + (b >= 7) + (b >= 9)};

%% Vectors: the seven quoted on the page, then two more for the attack-vector sweep
V = {
 'AV:N/AC:L/PR:N/UI:N/S:U/C:H/I:H/A:H', 'remote, unauthenticated full compromise';
 'AV:N/AC:L/PR:N/UI:N/S:U/C:H/I:N/A:N', 'remote read of data only';
 'AV:N/AC:L/PR:L/UI:N/S:U/C:H/I:H/A:H', 'needs a low-privilege account';
 'AV:P/AC:L/PR:N/UI:N/S:U/C:H/I:H/A:H', 'needs physical access';
 'AV:L/AC:L/PR:N/UI:R/S:U/C:H/I:H/A:H', 'local file opened by a user';
 'AV:N/AC:L/PR:N/UI:N/S:C/C:H/I:H/A:H', 'scope changed (escapes its component)';
 'AV:A/AC:L/PR:N/UI:N/S:U/C:N/I:H/A:N', 'adjacent network, integrity only';
 'AV:A/AC:L/PR:N/UI:N/S:U/C:H/I:H/A:H', 'sweep: adjacent';
 'AV:L/AC:L/PR:N/UI:N/S:U/C:H/I:H/A:H', 'sweep: local'};
nV = size(V, 1);
B = zeros(nV, 1); ISS = B; IMP = B; EXP = B;
for k = 1:nV
  v = V{k, 1};
  av = v(4); ac = v(9); pr = v(14); ui = v(19); s = v(23); c = v(27); i = v(31); a = v(35);
  changed = (s == 'C');
  if changed, prw = PRwC(PRl == pr); else, prw = PRwU(PRl == pr); end
  ISS(k) = 1 - (1 - CIw(CIl == c)) * (1 - CIw(CIl == i)) * (1 - CIw(CIl == a));
  if changed
    IMP(k) = 7.52 * (ISS(k) - 0.029) - 3.25 * (ISS(k) - 0.02)^15;
  else
    IMP(k) = 6.42 * ISS(k);
  end
  EXP(k) = 8.22 * AVw(AVl == av) * ACw(ACl == ac) * prw * UIw(UIl == ui);
  if IMP(k) <= 0
    B(k) = 0;
  elseif changed
    B(k) = roundup(min(1.08 * (IMP(k) + EXP(k)), 10));
  else
    B(k) = roundup(min(IMP(k) + EXP(k), 10));
  end
end

fprintf('CVSS v3.1 base scores (FIRST specification, sections 5, 7.1, 7.4, Appendix A)\n');
fprintf('%-37s %7s %8s %8s %5s  %-8s %s\n', 'vector', 'ISS', 'Impact', 'Exploit', 'Base', 'Severity', 'meaning');
for k = 1:7
  fprintf('%-37s %7.4f %8.4f %8.4f %5.1f  %-8s %s\n', V{k, 1}, ISS(k), IMP(k), EXP(k), B(k), sev(B(k)), V{k, 2});
end

idx = [1 8 9 4]; sw = B(idx); names = {'network', 'adjacent', 'local', 'physical'};
fprintf('\nAttack-vector sweep, AC:L/PR:N/UI:N/S:U/C:H/I:H/A:H\n');
for k = 1:4
  fprintf('  AV:%s (%-8s) exploitability %.4f  base %4.1f\n', AVl(k), names{k}, EXP(idx(k)), sw(k));
end

fprintf('\nRoundup checks: 4.00 -> %.1f, 4.02 -> %.1f, 4.000000001 (float noise) -> %.1f\n', ...
        roundup(4.00), roundup(4.02), roundup(4.0 + 1e-9));
fprintf('Impact sub-score %.4f is the same in rows 1, 3, 4 and 5: their bases differ only through exploitability.\n', IMP(1));

%% Environmental score (CVSS v3.1 section 7.3, scope unchanged): restate a base vector for one deployment
% Requirements CR, IR, AR: High 1.5, Medium 1, Low 0.5. Modified metrics replace the base value where a control or the
% deployment changes the fact. MISS = min(1 - (1 - CR wC)(1 - IR wI)(1 - AR wA), 0.915); Modified Impact = 6.42 MISS;
% Env = Roundup(Roundup(min(Modified Impact + Modified Exploitability, 10)) x E x RL x RC), temporal factors 1 if undefined.
fprintf('\nEnvironmental score (section 7.3), scope unchanged\n');
fprintf('%-40s %7s %8s %8s %6s\n', 'case', 'MISS', 'ModImp', 'ModExpl', 'Env');
E_ = {  1, 'IR:H on the 6.5 vector',             'A', 'L', 'N', 'N', [1 1.5 1];
        2, 'MAV:A on the 9.8 vector',            'A', 'L', 'N', 'N', [1 1 1];
        3, 'MAV:L, MPR:H on the 9.8 vector',     'L', 'L', 'H', 'N', [1 1 1]};
srcRow = [7 1 1];
for k = 1:3
  av = E_{k, 3}; ac = E_{k, 4}; pr = E_{k, 5}; ui = E_{k, 6}; rq = E_{k, 7};
  v0 = V{srcRow(k), 1};
  wc = CIw(CIl == v0(27)); wi = CIw(CIl == v0(31)); wa = CIw(CIl == v0(35));
  miss = min(1 - (1 - rq(1) * wc) * (1 - rq(2) * wi) * (1 - rq(3) * wa), 0.915);
  mimp = 6.42 * miss;
  mexp = 8.22 * AVw(AVl == av) * ACw(ACl == ac) * PRwU(PRl == pr) * UIw(UIl == ui);
  env = roundup(roundup(min(mimp + mexp, 10)));
  fprintf('%-40s %7.4f %8.4f %8.4f %6.1f\n', E_{k, 2}, miss, mimp, mexp, env);
end

figure('Color', 'w');
bar(sw); set(gca, 'XTickLabel', names); ylim([0 10.5]); ylabel('CVSS v3.1 base score');
title('Same impact (C:H/I:H/A:H), different attack vector');
for k = 1:4, text(k, sw(k) + 0.35, sprintf('%.1f', sw(k)), 'HorizontalAlignment', 'center'); end
