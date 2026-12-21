%% m37_uid_from_uuid.m  DICOM UID from a UUID: 2.25.<decimal value of the 128 bits>, and back
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : Section 37.2 of Module 37. PS3.5 Annex B.2 lets an application form a UID from a
%           UUID as the root "2.25." followed by the UUID's 128-bit value written as an
%           unsigned decimal integer without leading zeros. 128 bits exceed double precision
%           (53 bits), so this script does the base conversion with digit arrays (long
%           arithmetic), checks the PS3.5 section 9.1 rules (digits and dots only, no leading
%           zero in a component, at most 64 characters) and converts a UID back to its UUID.
%           PS3.5 B.2 gives the rule but no worked example; the examples here are computed.
% Change  : the UUID strings in U (any case, with or without hyphens).
% Expected: f81d4fae-7dec-11d0-a765-00a0c91e6bf6 -> 2.25.329800735698586629295641978511506172918
%           (39 digits, 44 characters); all-ones UUID -> 39 digits, 44 characters (the maximum);
%           a UUID with leading zero bits gives a shorter UID.
% Base MATLAB / GNU Octave only (no toolboxes, no symbolic or big-integer types). Runtime < 1 s.
clear; close all;

%% Helpers on digit arrays (most significant digit first)
% hex string -> decimal digit vector: for each nibble, d = 16*d + nibble with carries
U = {'f81d4fae-7dec-11d0-a765-00a0c91e6bf6', 'example UUID from RFC 4122 (version 1)';
     'ffffffff-ffff-ffff-ffff-ffffffffffff', 'all 128 bits set: largest value';
     '00000000-0000-4000-8000-000000000001', 'leading zero bits: shorter UID';
     '84f2d4c1-21b6-4f2b-a7f1-0c3a9e5d7b10', 'random-style version-4 UUID (made up for this page)'};

for k = 1:size(U, 1)
  h = lower(strrep(U{k, 1}, '-', ''));
  d = 0;                                           % decimal digits, most significant first
  for c = h
    nib = hex2dec(c);
    d = [0, d * 16];                               % shift left by one hex digit; room for carry
    d(end) = d(end) + nib;
    for i = numel(d):-1:2                          % propagate carries base 10
      q = floor(d(i) / 10); d(i) = d(i) - 10 * q; d(i - 1) = d(i - 1) + q;
    end
    while d(1) >= 10                               % carry out of the leading digit
      q = floor(d(1) / 10); d(1) = d(1) - 10 * q; d = [q, d];
    end
    while numel(d) > 1 && d(1) == 0, d(1) = []; end
  end
  dec = char('0' + d);
  uid = ['2.25.', dec];
  % PS3.5 9.1 checks
  comps = strsplit(uid, '.');
  okchars = all(ismember(uid, '0123456789.'));
  oklead = all(cellfun(@(x) numel(x) == 1 || x(1) ~= '0', comps));
  oklen = numel(uid) <= 64;
  % back: decimal digits -> hex by repeated division by 16
  r = d; hx = '';
  while ~(numel(r) == 1 && r(1) == 0)
    rem16 = 0; q = zeros(size(r));
    for i = 1:numel(r)
      cur = rem16 * 10 + r(i); q(i) = floor(cur / 16); rem16 = cur - 16 * q(i);
    end
    hx = [dec2hex(rem16), hx]; %#ok<AGROW>
    while numel(q) > 1 && q(1) == 0, q(1) = []; end
    r = q;
  end
  hx = lower([repmat('0', 1, 32 - numel(hx)), hx]);
  fprintf('%s  (%s)\n', U{k, 1}, U{k, 2});
  fprintf('  UID      : %s\n', uid);
  fprintf('  digits   : %d   UID length: %d characters (limit 64)   version nibble: %s\n', ...
          numel(dec), numel(uid), h(13));
  fprintf('  rules    : digits/dots %d, no leading zeros %d, length <= 64 %d   round trip ok %d\n\n', ...
          okchars, oklead, oklen, strcmp(hx, h));
end

%% Lengths that matter in a header
fprintf('Maximum UID length from a UUID : 5 (root "2.25.") + 39 digits = %d characters\n', 5 + 39);
fprintf('Bytes in a UI element value     : %d (even, so no NULL pad; a 43-character UID would get one)\n', 44);
fprintf('Explicit-VR element size        : 8-byte header + 44 = %d bytes per such UID\n', 52);
fprintf('2^128 has %d decimal digits (log10 = %.4f)\n', floor(128 * log10(2)) + 1, 128 * log10(2));
