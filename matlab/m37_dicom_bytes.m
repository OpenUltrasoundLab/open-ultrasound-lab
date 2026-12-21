%% m37_dicom_bytes.m  Build, write, read back and parse a minimal DICOM ultrasound file, byte by byte
% Open Ultrasound Lab -- https://openultrasoundlab.org
% Copyright (c) 2026 M. Nguyen. MIT License (see LICENSE in the repository).
% If you use this code, please cite: M. Nguyen, Open Ultrasound Lab (2026), https://openultrasoundlab.org
% Purpose : Section 37.3-37.4 of Module 37. Builds a Part 10 file in a uint8 vector:
%           128-byte preamble (all 00H), "DICM", the File Meta Information group (0002) in
%           explicit VR little endian, then a data set for one Ultrasound Image (SOP class
%           1.2.840.10008.5.1.4.1.1.6.1) holding a 64 x 48 MONOCHROME2 synthetic image and one
%           ultrasound region (0018,6011). Writes it to tempdir, reads it back, walks every
%           element and prints a table of offset, tag, VR and length. Repeats the build with
%           the data set in implicit VR little endian and prints the size difference.
%           Byte rules: PS3.10 section 7.1 (preamble, prefix, meta group), PS3.5 section 7.1.2
%           (explicit VR: 2-byte length for 21 VRs, 2 reserved bytes + 4-byte length for the
%           others), 7.1.3 (implicit VR), 7.5 (items), 9.1 (UID padding with one NULL).
% Change  : the image size (NR, NC), the region's Physical Delta (DLT, cm per pixel), the
%           patient fields. All identifiers are synthetic (DOE^JANE, OUL-0001).
% Expected: file size 4072 bytes (explicit) and 4062 bytes (implicit data set); "DICM" at
%           byte offset 128; group length 222; first data set element at offset 366; pixel
%           data value 3072 bytes = 48 x 64 x 1. Figure: the parsed image.
% UIDs   : the implementation class UID written here uses the "2.25." form for convenience;
%           a product should use a root registered to its manufacturer (PS3.5 section 9.1).
% Base MATLAB / GNU Octave only (no toolboxes). Deterministic (Park-Miller generator, seed 37).
% Little-endian host assumed for typecast of the two FD values. Runtime < 1 s.
clear; close all;

%% Helpers: little-endian integers, padded strings
le16 = @(v) uint8([mod(v, 256), floor(v / 256)]);
le32 = @(v) uint8([mod(v, 256), mod(floor(v / 256), 256), mod(floor(v / 65536), 256), floor(v / 16777216)]);
rd16 = @(b, o) double(b(o + 1)) + 256 * double(b(o + 2));                 % o = 0-based offset
rd32 = @(b, o) rd16(b, o) + 65536 * rd16(b, o + 2);
padsp = @(s) uint8([s, repmat(' ', 1, mod(numel(s), 2))]);                % text VRs: pad with space
padnul = @(s) uint8([double(s), zeros(1, mod(numel(s), 2))]);             % UI: pad with one NULL
LONGVR = {'OB', 'OD', 'OF', 'OL', 'OV', 'OW', 'SQ', 'SV', 'UC', 'UN', 'UR', 'UT', 'UV'};

%% Synthetic image: speckle-like texture (Park-Miller LCG), depth decay, one dark cyst
NR = 48; NC = 64; DLT = 0.05;                     % rows, columns, Physical Delta in cm per pixel
s = 37; u = zeros(1, NR * NC);
for k = 1:NR * NC, s = mod(16807 * s, 2147483647); u(k) = s / 2147483647; end
[cc, rr] = meshgrid(0:NC - 1, 0:NR - 1);
img = 40 + 170 * reshape(u, NC, NR)' .* exp(-rr / 70);
img(hypot(cc - 32, rr - 26) < 8) = 8;             % anechoic cyst, 8 px radius = 0.40 cm
img = uint8(round(img));
pix = reshape(img', 1, []);                       % row by row, left to right (PS3.5 8.1)

%% UIDs (2.25 + UUID decimal; fixed so the bytes match the page's annotated figure)
UID_SOP   = '1.2.840.10008.5.1.4.1.1.6.1';                      % Ultrasound Image Storage
UID_INST  = '2.25.176782267826771570892022388466588249569';
UID_STUDY = '2.25.310491806473611704116691286175621932259';
UID_SER   = '2.25.109270961654779965762604624403643477261';
UID_IMPL  = '2.25.313507406131930870468914004937312040113';     % implementation class UID
TS_EXPL = '1.2.840.10008.1.2.1'; TS_IMPL = '1.2.840.10008.1.2';

%% Element lists {group, element, VR, value bytes}; values already even length
region = {
 '0018','6012','US', le16(1);   '0018','6014','US', le16(1);   '0018','6016','UL', le32(0);
 '0018','6018','UL', le32(0);   '0018','601A','UL', le32(0);
 '0018','601C','UL', le32(NC-1); '0018','601E','UL', le32(NR-1);
 '0018','6024','US', le16(3);   '0018','6026','US', le16(3);         % 3 = cm
 '0018','602C','FD', typecast(DLT, 'uint8'); '0018','602E','FD', typecast(DLT, 'uint8')};
dataset = {
 '0008','0008','CS', padsp('ORIGINAL\PRIMARY\\0001');
 '0008','0016','UI', padnul(UID_SOP);
 '0008','0018','UI', padnul(UID_INST);
 '0008','0020','DA', padsp('20261203');
 '0008','0030','TM', padsp('101500');
 '0008','0050','SH', padsp('ACC-OUL-0042');
 '0008','0060','CS', padsp('US');
 '0010','0010','PN', padsp('DOE^JANE');
 '0010','0020','LO', padsp('OUL-0001');
 '0010','0030','DA', padsp('19700101');
 '0010','0040','CS', padsp('F');
 '0018','6011','SQ', [];                                   % filled with the encoded item below
 '0020','000D','UI', padnul(UID_STUDY);
 '0020','000E','UI', padnul(UID_SER);
 '0020','0010','SH', padsp('1');
 '0020','0011','IS', padsp('1');
 '0020','0013','IS', padsp('1');
 '0028','0002','US', le16(1);
 '0028','0004','CS', padsp('MONOCHROME2');
 '0028','0010','US', le16(NR);
 '0028','0011','US', le16(NC);
 '0028','0100','US', le16(8);
 '0028','0101','US', le16(8);
 '0028','0102','US', le16(7);
 '0028','0103','US', le16(0);
 '0028','2110','CS', padsp('00');
 '7FE0','0010','OB', pix};

%% Encode: meta group always explicit; data set explicit (pass 1) or implicit (pass 2)
sizes = zeros(1, 2); files = cell(1, 2); glen = zeros(1, 2);
for pass = 1:2
  explicit = (pass == 1);
  lists = {region, dataset}; enc = cell(1, 2);
  for L = 1:2
    E = lists{L}; out = uint8([]);
    for k = 1:size(E, 1)
      g = hex2dec(E{k, 1}); e = hex2dec(E{k, 2}); vr = E{k, 3}; val = E{k, 4};
      if strcmp(vr, 'SQ')                                   % one item, defined lengths
        val = [le16(65534), le16(57344), le32(numel(enc{1})), enc{1}];   % (FFFE,E000)
      end
      n = numel(val);
      if ~explicit
        out = [out, le16(g), le16(e), le32(n), val];
      elseif any(strcmp(vr, LONGVR))
        out = [out, le16(g), le16(e), uint8(vr), uint8([0 0]), le32(n), val];
      else
        out = [out, le16(g), le16(e), uint8(vr), le16(n), val];
      end
    end
    enc{L} = out;
  end
  ts = TS_EXPL; if ~explicit, ts = TS_IMPL; end
  meta = {'0001','OB', uint8([0 1]); '0002','UI', padnul(UID_SOP); '0003','UI', padnul(UID_INST);
          '0010','UI', padnul(ts); '0012','UI', padnul(UID_IMPL); '0013','SH', padsp('OUL_DICOM_1');
          '0016','AE', padsp('OUL_HANDHELD')};
  mb = uint8([]);
  for k = 1:size(meta, 1)
    vr = meta{k, 2}; val = meta{k, 3}; e = hex2dec(meta{k, 1});
    if any(strcmp(vr, LONGVR)), mb = [mb, le16(2), le16(e), uint8(vr), uint8([0 0]), le32(numel(val)), val];
    else,                       mb = [mb, le16(2), le16(e), uint8(vr), le16(numel(val)), val]; end
  end
  glen(pass) = numel(mb);
  gl = [le16(2), le16(0), uint8('UL'), le16(4), le32(numel(mb))];
  files{pass} = [zeros(1, 128, 'uint8'), uint8('DICM'), gl, mb, enc{2}];
  sizes(pass) = numel(files{pass});
end

%% Write the explicit file, read it back
fn = fullfile(tempdir, 'm37_us_explicit.dcm');
fid = fopen(fn, 'w'); fwrite(fid, files{1}, 'uint8'); fclose(fid);
fid = fopen(fn, 'r'); b = fread(fid, Inf, 'uint8=>uint8')'; fclose(fid);
fn2 = fullfile(tempdir, 'm37_us_implicit.dcm');
fid = fopen(fn2, 'w'); fwrite(fid, files{2}, 'uint8'); fclose(fid);
fprintf('Wrote %s\n      %s\n', fn, fn2);
fprintf('File size, explicit VR data set : %d bytes\n', numel(b));
fprintf('File size, implicit VR data set : %d bytes (difference %d bytes)\n', sizes(2), sizes(1) - sizes(2));
fprintf('  of which meta group shorter by %d bytes (transfer syntax UID %d vs %d characters + pad)\n', ...
        glen(1) - glen(2), numel(TS_EXPL), numel(TS_IMPL));
fprintf('  and data set shorter by %d bytes = 4 bytes x %d long-VR elements (SQ, OB)\n', ...
        (sizes(1) - sizes(2)) - (glen(1) - glen(2)), ((sizes(1) - sizes(2)) - (glen(1) - glen(2))) / 4);
% One short-VR element in both encodings: Rows (0028,0010) = 192 takes 10 bytes either way
rowsEx = {[le16(40), le16(16), uint8('US'), le16(2), le16(192)], [le16(40), le16(16), le32(2), le16(192)]};
fprintf('Rows (0028,0010) = 192, explicit VR: %s (%d bytes)\n', sprintf('%02X ', rowsEx{1}), numel(rowsEx{1}));
fprintf('Rows (0028,0010) = 192, implicit VR: %s (%d bytes)\n', sprintf('%02X ', rowsEx{2}), numel(rowsEx{2}));
fprintf('Preamble bytes 0-127 all zero   : %d\n', all(b(1:128) == 0));
fprintf('Offset of "DICM"                : %d (text read back: %s)\n', 128, char(b(129:132)));

%% Parse element by element (explicit VR little endian throughout this file)
o = 132; gval = rd32(b, o + 8);
fprintf('Meta group length (0002,0000)   : %d bytes\n', gval);
first = o + 12 + gval;
fprintf('First data set element offset   : 132 + 12 + %d = %d\n', gval, first);
fprintf('\n offset  tag          VR  length  note\n');
depth = 0; pixoff = -1; pixlen = -1; nel = 0;
while o < numel(b)
  g = rd16(b, o); e = rd16(b, o + 2);
  if g == 65534                                     % item tags (FFFE,xxxx): implicit form
    n = rd32(b, o + 4);
    fprintf('%7d  (FFFE,%04X)  --  %6d  item\n', o, e, n);
    o = o + 8; continue;
  end
  vr = char(b(o + 5:o + 6));
  if any(strcmp(vr, LONGVR)), n = rd32(b, o + 8); h = 12; else, n = rd16(b, o + 6); h = 8; end
  note = '';
  if any(strcmp(vr, {'UI','CS','DA','TM','SH','LO','PN','IS','AE'})) && n <= 64
    note = deblank(char(b(o + h + 1:o + h + n))); note(note == 0) = [];
  elseif strcmp(vr, 'US'), note = sprintf('%d', rd16(b, o + h));
  elseif strcmp(vr, 'UL'), note = sprintf('%d', rd32(b, o + h));
  elseif strcmp(vr, 'FD'), note = sprintf('%.4f', typecast(b(o + h + 1:o + h + 8), 'double'));
  end
  fprintf('%7d  (%04X,%04X)  %s  %6d  %s\n', o, g, e, vr, n, note);
  nel = nel + 1;
  if g == 32736 && e == 16, pixoff = o + h; pixlen = n; end
  if strcmp(vr, 'SQ'), o = o + h; else, o = o + h + n; end   % step into sequences
end
fprintf('\nElements parsed (meta + data set, items not counted): %d\n', nel);
fprintf('Pixel data value offset         : %d\n', pixoff);
fprintf('Pixel data length               : %d bytes = %d rows x %d columns x 1 sample\n', pixlen, NR, NC);
fprintf('Last byte offset                : %d (pixel offset + length - 1 = %d)\n', numel(b) - 1, pixoff + pixlen - 1);

%% First 16 bytes after the preamble, as the page's annotated figure shows them
fprintf('\nBytes 128-147: '); fprintf('%02X ', b(129:148)); fprintf('\n');

%% Figure: the parsed image with its region calibration
im = reshape(b(pixoff + 1:pixoff + pixlen), NC, NR)';
figure('visible', 'off');
imagesc((0:NC - 1) * DLT, (0:NR - 1) * DLT, im); colormap(gray(256)); axis image;
xlabel('x (cm), from Physical Delta X'); ylabel('depth (cm), from Physical Delta Y');
title('m37\_dicom\_bytes: pixel data read back from the file');
