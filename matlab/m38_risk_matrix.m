%% m38_risk_matrix.m  Security risk before and after controls: 5 x 5 exploitability x severity
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : Section 38.6 of Module 38, equation (38.1). Applies the running case's control set to a threat list
%           drawn from its data-flow diagram (the same list as the default of Demo 38.1) and
%           counts threats per risk level before and after controls.
%           Rules (the module's convention; FDA's guidance asks for exploitability-based assessment and does not fix a scoring rule):
%             - exploitability, not probability, is scored (1 = very hard ... 5 = trivial);
%             - a flow that crosses a trust boundary gets exploitability + 1 (capped at 5);
%             - a control lowers EXPLOITABILITY by its delta; in this model it never lowers SEVERITY
%               (a convention: a resiliency control such as C13 acts on severity in practice);
%             - residual exploitability = max(1, before - sum of deltas of enabled controls):
%               no control removes a threat class.
%           Banding (THE AUTHOR'S ILLUSTRATIVE CHOICE; no standard fixes one):
%             score = exploitability x severity; Low 1-4, Medium 5-9, High 10-25.
%             "Uncontrolled" here = High after controls (a stand-in for the postmarket
%             guidance's "unacceptable residual risk of patient harm").
%           Severity scale: 1 negligible, 2 minor (delay, inconvenience), 3 serious (one
%           patient's data exposed, a delayed exam), 4 critical (wrong-patient or altered result,
%           many patients' data), 5 catastrophic (harm to many patients at once).
% Data for Demo 38.1 (copy these tables):
%   Elements: EE = external entity, P = process, DS = data store, F = data flow.
%   Controls C1..C14 (name; family in the FDA guidance's Appendix 1):
%     C1 secure boot (code, data and execution integrity)    C2 signed updates (firmware and software updates)
%     C3 disk and export encryption (confidentiality)        C4 role-based login with emergency access (authentication, authorization)
%     C5 TLS with mutual authentication (authentication, confidentiality)
%     C6 application allow-listing (code, data and execution integrity)
%     C7 audit log off-device with time sync (event detection and logging)
%     C8 close unused ports and services (authorization)      C9 USB content checks (code, data and execution integrity)
%     C10 session timeout and screen lock (authorization)     C11 per-device service credentials (authentication)
%     C12 input validation and parser fuzzing (code, data and execution integrity)
%     C13 local buffering, backup and fail-safe scan mode (resiliency and recovery)
%     C14 vulnerability monitoring of the SBOM (firmware and software updates)
%   Running-case control set: all except C6 (the tablet's operating system is not under the
%   manufacturer's control, so application allow-listing is not available on it).
% Change  : sev, expl0, cross, the mitigation lists, the control set 'on', the banding edges.
% Expected: 20 threats; before: Low 0, Medium 5, High 15; after (running-case set):
%           Low 14, Medium 6, High 0; with all 14 controls: Low 16, Medium 4, High 0.
%           Highest residual: T20 ransomware blocks scanning, score 8 (2 x 4).
% Base MATLAB / GNU Octave only. Deterministic. Runtime < 1 s.
clear; close all;

%% Threat list: id, element (type), STRIDE letter, scenario, harm, severity, base exploitability,
%% boundary crossing (1 = flow crosses a trust boundary), mitigations {control, delta; ...}
T = {
'T01','imaging app (P)','S','someone acting as the logged-in user opens the patient list on an unattended, unlocked tablet','confidentiality',3,4,0,{4,2;10,1};
'T02','patient database (DS)','I','stolen tablet: database read directly from storage','confidentiality',4,4,0,{3,3};
'T03','image store (DS)','T','stored images or measurements altered by malware on the tablet','integrity',4,2,0,{6,1;1,1};
'T04','DICOM store and worklist (F)','I','images and demographics read in clear text on the hospital network','confidentiality',3,3,1,{5,3};
'T05','DICOM store and worklist (F)','T','man in the middle alters an image or a measurement in transit','integrity',4,2,1,{5,2};
'T06','DICOM service (P)','D','malformed association or dataset crashes the receiver or runs code','availability',4,4,0,{12,2;8,1};
'T07','worklist provider (EE)','S','rogue worklist server supplies wrong demographics: wrong-patient images','safety',4,3,0,{5,2};
'T08','update download (F)','T','tampered update installed on the fleet','safety',5,2,1,{2,2;1,1};
'T09','update agent (P)','E','update agent running with full privileges is abused to gain control','integrity',4,3,0,{6,1;12,1;8,1};
'T10','remote-service agent (P)','S','attacker logs in with a shared default service password','integrity',4,5,0,{11,3;8,1};
'T11','service session (F)','I','service session exposes more patient data than the task needs','confidentiality',3,2,1,{4,1};
'T12','service engineer (EE)','R','a configuration change cannot be attributed to anyone later','integrity',2,4,0,{7,3};
'T13','audit log (DS)','T','attacker deletes or edits log entries to hide tampering','integrity',3,3,0,{7,1;6,1};
'T14','configuration and keys (DS)','I','device private key extracted from storage; attacker impersonates the device','confidentiality',4,3,0,{3,1;1,1};
'T15','USB export (F)','I','unencrypted USB stick with exams is lost','confidentiality',3,4,0,{3,2};
'T16','USB export (F)','T','crafted file imported from a USB stick (for example a DICOM preamble carrying code) executes','integrity',4,3,0,{9,2;6,1};
'T17','wireless link (F)','D','Wi-Fi jamming or deauthentication interrupts upload during an exam','availability',2,4,1,{13,2};
'T18','cloud upload (F)','I','stolen cloud token allows bulk download of many patients'' studies','confidentiality',4,2,1,{5,1;3,1};
'T19','probe link (F)','T','counterfeit probe or tampered probe firmware injects false data (a wireless variant adds an unauthenticated link)','integrity',4,2,0,{1,1};
'T20','imaging app (P)','D','ransomware on the tablet blocks scanning','availability',4,4,0,{6,2;13,1;14,1}};
n = size(T, 1);
sev = cell2mat(T(:, 6)); expl0 = cell2mat(T(:, 7)); cross = cell2mat(T(:, 8));
eBefore = min(5, expl0 + cross);

%% Control sets
nC = 14;
onCase = true(1, nC); onCase(6) = false;      % running case: no allow-listing on the tablet
onAll  = true(1, nC);

%% Banding (illustrative)
band = @(s) 1 + (s >= 5) + (s >= 10);          % 1 Low, 2 Medium, 3 High
lvl = {'Low', 'Medium', 'High'};

resid = @(on) arrayfun(@(k) max(1, eBefore(k) - sum(cellfun(@(c, d) d * on(c), T{k, 9}(:, 1), T{k, 9}(:, 2)))), (1:n)');
eCase = resid(onCase); eAll = resid(onAll);
sB = eBefore .* sev; sC = eCase .* sev; sA = eAll .* sev;
bB = arrayfun(band, sB); bC = arrayfun(band, sC); bA = arrayfun(band, sA);

fprintf('Threat list: %d threats from the running case''s data-flow diagram\n', n);
fprintf('%-4s %-30s %s %-15s %3s %4s %4s %5s %5s  %-7s %-7s\n', 'id', 'element', 'S', 'harm', 'sev', 'eB', 'eA', 'scB', 'scA', 'before', 'after');
for k = 1:n
  fprintf('%-4s %-30s %s %-15s %3d %4d %4d %5d %5d  %-7s %-7s\n', T{k, 1}, T{k, 2}, T{k, 3}, T{k, 5}, ...
          sev(k), eBefore(k), eCase(k), sB(k), sC(k), lvl{bB(k)}, lvl{bC(k)});
end
cnt = @(b) [sum(b == 1) sum(b == 2) sum(b == 3)];
% Threats per element type and per STRIDE letter (quoted in Section 38.5)
typ = char(cellfun(@(x) double(x(end-1)), T(:, 2)));  % double() keeps cellfun uniform in every Octave/MATLAB version
fprintf('\nThreats by element type: process %d, data store %d, external entity %d, data flow %d\n', ...
        sum(typ == 'P'), sum(typ == 'S'), sum(typ == 'E'), sum(typ == 'F'));
L = char(T(:, 3)); L = L(:, 1)';
fprintf('Threats by STRIDE letter: S %d, T %d, R %d, I %d, D %d, E %d\n', sum(L == 'S'), sum(L == 'T'), sum(L == 'R'), sum(L == 'I'), sum(L == 'D'), sum(L == 'E'));
fprintf('\nCounts (Low, Medium, High)\n');
fprintf('  before controls          : %2d %2d %2d\n', cnt(bB));
fprintf('  after running-case set   : %2d %2d %2d   (uncontrolled = High after controls: %d)\n', cnt(bC), sum(bC == 3));
fprintf('  after all 14 controls    : %2d %2d %2d\n', cnt(bA));
fprintf('  severity unchanged by any control (this model): sum of severities before %d, after %d\n', sum(sev), sum(sev));

[~, ord] = sort(sC + 0.01 * sev, 'descend');
fprintf('\nResidual threats at Medium or above (running-case set), highest score first:\n');
for k = ord(bC(ord) >= 2)'
  fprintf('  %s  %-30s score %2d (exploitability %d x severity %d)  %s\n', T{k, 1}, T{k, 2}, sC(k), eCase(k), sev(k), T{k, 4});
end
fprintf('Severity-5 threats can never fall below Medium in this banding (1 x 5 = 5): only design removes them.\n\n');

% Matrices of counts: rows exploitability 5..1, columns severity 1..5
M0 = zeros(5); M1 = zeros(5);
for k = 1:n
  M0(6 - eBefore(k), sev(k)) = M0(6 - eBefore(k), sev(k)) + 1;
  M1(6 - eCase(k), sev(k)) = M1(6 - eCase(k), sev(k)) + 1;
end
fprintf('\nCount matrix before (rows exploitability 5..1, columns severity 1..5):\n'); disp(M0);
fprintf('Count matrix after (running-case set):\n'); disp(M1);

figure('Color', 'w');
for p = 1:2
  subplot(1, 2, p);
  if p == 1, M = M0; ttl = 'before controls'; else, M = M1; ttl = 'after running-case controls'; end
  [S, E] = meshgrid(1:5, 5:-1:1);
  imagesc(1:5, 1:5, arrayfun(band, S .* E)); colormap([0.75 0.9 0.75; 1 0.9 0.6; 1 0.7 0.7]); caxis([1 3]);
  for r = 1:5, for c = 1:5, if M(r, c) > 0, text(c, r, sprintf('%d', M(r, c)), 'HorizontalAlignment', 'center', 'FontWeight', 'bold'); end, end, end
  set(gca, 'YTick', 1:5, 'YTickLabel', {'5', '4', '3', '2', '1'}); xlabel('severity'); ylabel('exploitability'); title(ttl);
end
