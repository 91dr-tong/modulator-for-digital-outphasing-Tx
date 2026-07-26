clear; clc; close all;

%% Simple CORDIC fractional-bit and arcsin-LUT address sweep
% x-axis: CORDIC phase fractional bits N
% curves : LUT address bits = 7, 8, 9
% y-axis: CORDIC-stage EVM after reconstructing A*exp(j*phi)

inputIFile = 'qam_input_i.txt';
inputQFile = 'qam_input_q.txt';

inputWidth = 10;
inputFrac = 8;
zeroTailSamples = 4096;

interpCoeff1 = 85;
interpCoeff2 = 171;
interpFrac = 8;

cordicFracList = 1:10;
lutAddrBitsList = [7 8 9];
selectedCordicFrac = 8;
selectedLutAddrBits = 8;

guardSamples = 32;
maxSweepPoints = 200000;

fprintf('Reading input files...\n');
[iInt, ~] = read_signed_hex_q(inputIFile, inputWidth, inputFrac);
[qInt, ~] = read_signed_hex_q(inputQFile, inputWidth, inputFrac);

fprintf('Building 3x interpolated CORDIC input...\n');
iUpsInt = rtl_upsample3_int(iInt, zeroTailSamples, interpCoeff1, interpCoeff2, interpFrac);
qUpsInt = rtl_upsample3_int(qInt, zeroTailSamples, interpCoeff1, interpCoeff2, interpFrac);
cordicIn = (double(iUpsInt) + 1j*double(qUpsInt)) / 2^inputFrac;
cordicIn = cordicIn(:);

threshold = max(0.5 / 2^inputFrac, 1e-4 * max(abs(cordicIn)));
sampleIdx = (0:numel(cordicIn)-1).';
active = (abs(cordicIn) > threshold) & ...
    (sampleIdx >= guardSamples) & ...
    (sampleIdx < numel(cordicIn) - guardSamples);
ref = cordicIn(active);

if numel(ref) > maxSweepPoints
    pick = round(linspace(1, numel(ref), maxSweepPoints));
    ref = ref(pick);
end

amp = min(abs(ref), 1);
phi = angle(ref);

cordicFracBits = [];
lutAddrBits = [];
pointCount = [];
evmPercent = [];
evmDb = [];

fprintf('Sweeping CORDIC N=%d..%d and LUT address bits [%s] over %d points...\n', ...
    min(cordicFracList), max(cordicFracList), num2str(lutAddrBitsList), numel(ref));

for nFrac = cordicFracList
    phiQ = round(phi * 2^nFrac) / 2^nFrac;

    for addrBits = lutAddrBitsList
        ampAddr = min(floor(amp * 2^addrBits), 2^addrBits - 1);
        ampQ = ampAddr / 2^addrBits;
        alphaQ = asin(ampQ);
        meas = sin(alphaQ) .* exp(1j * phiQ);

        [evmPct, ~] = evm_with_complex_gain(ref, meas);

        cordicFracBits(end+1, 1) = nFrac; %#ok<SAGROW>
        lutAddrBits(end+1, 1) = addrBits; %#ok<SAGROW>
        pointCount(end+1, 1) = numel(ref); %#ok<SAGROW>
        evmPercent(end+1, 1) = evmPct; %#ok<SAGROW>
        evmDb(end+1, 1) = 20*log10(evmPct/100 + eps); %#ok<SAGROW>
    end
end

T = table(cordicFracBits, lutAddrBits, pointCount, evmPercent, evmDb, ...
    'VariableNames', {'cordic_frac_bits', 'lut_addr_bits', ...
    'point_count', 'evm_percent', 'evm_db'});
writetable(T, 'cordic_frac_lut_addr_sweep_simple.csv');

selectedMask = (T.cordic_frac_bits == selectedCordicFrac) & ...
    (T.lut_addr_bits == selectedLutAddrBits);
selectedRow = T(selectedMask, :);

fig = figure('Color', 'w');
ax = axes(fig);
hold(ax, 'on');
lineStyles = {'-o', '--s', ':^'};
grayColors = [0.00 0.00 0.00; 0.35 0.35 0.35; 0.65 0.65 0.65];

for ii = 1:numel(lutAddrBitsList)
    addrBits = lutAddrBitsList(ii);
    sub = T(T.lut_addr_bits == addrBits, :);
    plot(ax, sub.cordic_frac_bits, sub.evm_percent, lineStyles{ii}, ...
        'Color', grayColors(ii, :), ...
        'LineWidth', 1.25, ...
        'MarkerSize', 5, ...
        'MarkerFaceColor', 'w', ...
        'DisplayName', sprintf('LUT addr = %d bits', addrBits));
end

if ~isempty(selectedRow)
    plot(ax, selectedRow.cordic_frac_bits, selectedRow.evm_percent, ...
        'p', 'Color', [0.80 0.10 0.10], ...
        'MarkerFaceColor', [0.80 0.10 0.10], ...
        'MarkerSize', 9, ...
        'DisplayName', 'Selected N=8, LUT=8');
end

grid(ax, 'on');
box(ax, 'on');
xlabel(ax, 'CORDIC phase fractional bits, N');
ylabel(ax, 'EVM (%)');
set(ax, 'YScale', 'log');
xticks(ax, cordicFracList);
legend(ax, 'Location', 'northeast', 'Box', 'off');
title(ax, 'CORDIC phase fractional bits and arcsin-LUT address sweep');

exportgraphics(fig, 'fig_cordic_frac_lut_addr_sweep_simple.pdf', ...
    'ContentType', 'vector');
exportgraphics(fig, 'fig_cordic_frac_lut_addr_sweep_simple.png', ...
    'Resolution', 300);

summaryText = sprintf([ ...
    'Simple CORDIC fractional-bit and LUT-address EVM sweep\n' ...
    'Input files             : %s, %s\n' ...
    'Active points used      : %d\n' ...
    'CORDIC frac sweep       : %d..%d\n' ...
    'LUT address bit sweep   : %s\n' ...
    'Selected point          : CORDIC N=%d, LUT addr=%d bits, EVM=%.6f %% (%.2f dB)\n'], ...
    inputIFile, inputQFile, numel(ref), ...
    min(cordicFracList), max(cordicFracList), num2str(lutAddrBitsList), ...
    selectedCordicFrac, selectedLutAddrBits, ...
    selectedRow.evm_percent(1), selectedRow.evm_db(1));

fid = fopen('cordic_frac_lut_addr_sweep_simple_summary.txt', 'w');
fprintf(fid, '%s\n', summaryText);
fprintf(fid, '%s\n', evalc('disp(T)'));
fclose(fid);

fprintf('%s\n', summaryText);
disp(T);

function [xInt, xReal] = read_signed_hex_q(fileName, width, frac)
    fid = fopen(fileName, 'r');
    if fid < 0
        error('Cannot open %s.', fileName);
    end
    raw = textscan(fid, '%s');
    fclose(fid);

    values = hex2dec(raw{1});
    signThreshold = 2^(width - 1);
    fullScale = 2^width;
    signedValues = values;
    signedValues(values >= signThreshold) = signedValues(values >= signThreshold) - fullScale;

    xInt = double(signedValues(:));
    xReal = xInt / 2^frac;
end

function y = rtl_upsample3_int(x, zeroTail, coeff1, coeff2, coeffFrac)
    x = [double(x(:)); zeros(zeroTail, 1)];
    y = zeros(3*numel(x), 1);
    prev = 0;
    p = 1;
    for k = 1:numel(x)
        curr = x(k);
        delta = curr - prev;
        y(p) = prev;
        y(p+1) = prev + floor((delta * coeff1) / 2^coeffFrac);
        y(p+2) = prev + floor((delta * coeff2) / 2^coeffFrac);
        prev = curr;
        p = p + 3;
    end
end

function [evmPercent, gain] = evm_with_complex_gain(ref, meas)
    ref = ref(:);
    meas = meas(:);
    gain = (meas' * ref) / (meas' * meas + eps);
    err = gain * meas - ref;
    evmPercent = sqrt(mean(abs(err).^2) / (mean(abs(ref).^2) + eps)) * 100;
end
