clear; clc;

%% RTL check using the same receiver/evaluation configuration as
% D:\study\research\thesis\matlab_signal_analyse\figure\receiver_demo_quantitized.m

rtlOutputFile = newest_existing_file( ...
    {'tx_output_stream.csv', 'tx_output_stream_signfix.csv'}, ...
    'tx_output_stream.csv');

fs = 1e9;
fc = 105e6;
N = 4096 * 1024;
ofdmFftLen = 4 * 4096;
cpLen = 512;
activeSubcarrierOffsets = [-4:-1 1:4];
txInputScale = 0.9;
qtxModPhaseFrac = 16;
signPhaseFrac = 8;
lpfCutoff = 30e6;
lpfOrder = 256;
guardSamples = 5 * lpfOrder;
maxDelaySamples = 300;
offsetSearch = 0:64;

%% Recreate the exact OFDM reference waveform from receiver_demo_quantitized.m
fprintf('Generating receiver_demo reference OFDM...\n');
rng(1);
symLen = ofdmFftLen + cpLen;
numSubcarriers = numel(activeSubcarrierOffsets);
numOfdmSymbols = ceil(N / symLen);
ofdmBaseband = zeros(1, numOfdmSymbols * symLen);
centerBin = ofdmFftLen/2 + 1;
activeBins = centerBin + activeSubcarrierOffsets;

for k = 1:numOfdmSymbols
    iIdx = randi([0 7], 1, numSubcarriers);
    qIdx = randi([0 7], 1, numSubcarriers);
    iLevel = 2*iIdx - 7;
    qLevel = 2*qIdx - 7;
    qam64Symbols = (iLevel + 1j*qLevel) / sqrt(42);

    Xshift = zeros(1, ofdmFftLen);
    Xshift(activeBins) = qam64Symbols;
    xNoCp = ifft(ifftshift(Xshift)) * sqrt(ofdmFftLen);
    xWithCp = [xNoCp(end-cpLen+1:end), xNoCp];

    idx = (k-1)*symLen + (1:symLen);
    ofdmBaseband(idx) = xWithCp;
end

ofdmBaseband = ofdmBaseband(1:N);
ofdmBaseband = ofdmBaseband / max(abs(ofdmBaseband) + eps);
zRefBb = txInputScale * ofdmBaseband(:);

%% Same NCO and filters as receiver_demo_quantitized.m
[carrierPhaseRef, txNcoActualFc] = phase_accum_quantized(fc, fs, N, qtxModPhaseFrac);
carrierPhaseRef = carrierPhaseRef(:);

lpfCoeff = fir1(lpfOrder, lpfCutoff/(fs/2), 'low', hamming(lpfOrder+1));
signalOccupiedBwApprox = (max(activeSubcarrierOffsets) - ...
    min(activeSubcarrierOffsets) + 1) * (fs / ofdmFftLen);
txBpfCutoff = min(2.0 * signalOccupiedBwApprox, 0.25*(2*fc));
txBpfCoeff = fir1(lpfOrder, txBpfCutoff/(fs/2), 'low', hamming(lpfOrder+1));

zRefLpf = filtfilt(lpfCoeff, 1, zRefBb);
[refLpfOfdmEvm, refLpfOfdmDb] = ofdm_subcarrier_evm_at_offset( ...
    zRefBb, zRefLpf, ofdmFftLen, cpLen, activeSubcarrierOffsets, ...
    guardSamples, 'perSubcarrier', 0);

%% Read RTL sign output and apply the same TX-BPF/downconversion/RX-LPF chain
fprintf('Reading RTL output CSV: %s...\n', rtlOutputFile);
rtl = readmatrix(rtlOutputFile, 'NumHeaderLines', 1);
rtlYi = rtl(:, 7);
rtlYq = rtl(:, 8);
clear rtl;

rtlIf = rtlYi + 1j*rtlYq;
rtlLen = numel(rtlIf);
[carrierPhaseRtl, rtlNcoActualFc] = phase_accum_quantized(fc, fs, rtlLen, qtxModPhaseFrac);
carrierPhaseRtl = carrierPhaseRtl(:);

fprintf('Applying receiver_demo TX-BPF and RX-LPF to RTL output...\n');
rtlRawBb = filtfilt(txBpfCoeff, 1, rtlIf .* exp(-1j * carrierPhaseRtl));
rtlRxBb = filtfilt(lpfCoeff, 1, rtlRawBb);

%% Align the fixed hardware latency, then run the OFDM active-subcarrier EVM
fprintf('Aligning RTL output and calculating OFDM EVM...\n');
[delaySamples, refAligned, rtlAligned, refIdxAligned, rtlIdxAligned] = ...
    align_by_correlation(zRefBb, rtlRxBb, maxDelaySamples);
payloadMask = refIdxAligned < N;
refAligned = refAligned(payloadMask);
rtlAligned = rtlAligned(payloadMask);
refIdxAligned = refIdxAligned(payloadMask);
rtlIdxAligned = rtlIdxAligned(payloadMask);

[tdEvm, tdGain] = evm_with_complex_gain( ...
    refAligned(guardSamples+1:end-guardSamples), ...
    rtlAligned(guardSamples+1:end-guardSamples));

[rtlNoOffsetEvm, rtlNoOffsetDb] = ofdm_subcarrier_evm_at_offset( ...
    refAligned, rtlAligned, ofdmFftLen, cpLen, activeSubcarrierOffsets, ...
    guardSamples, 'perSubcarrier', 0);

[rtlBestEvm, rtlBestDb, rtlBestOffset, rtlSymbols] = ...
    ofdm_subcarrier_evm_search_offsets(refAligned, rtlAligned, ...
    ofdmFftLen, cpLen, activeSubcarrierOffsets, guardSamples, ...
    'perSubcarrier', offsetSearch);

[rtlPerSymbolEvm, rtlPerSymbolDb, rtlPerSymbolOffset] = ...
    ofdm_subcarrier_evm_search_offsets(refAligned, rtlAligned, ...
    ofdmFftLen, cpLen, activeSubcarrierOffsets, guardSamples, ...
    'perSymbol', offsetSearch);

summaryText = sprintf([ ...
    'receiver_demo_quantitized RTL configuration comparison\n' ...
    'RTL output file                  : %s\n' ...
    'Reference MATLAB script          : receiver_demo_quantitized.m\n' ...
    'Reference MATLAB OFDM EVM        : 4.618 %% (-26.71 dB), perSubcarrier\n' ...
    'fs / target fc                   : %.6f MHz / %.6f MHz\n' ...
    'Q phase frac / sign phase frac   : %d / %d\n' ...
    'TX NCO actual fc, reference      : %.6f MHz\n' ...
    'TX NCO actual fc, RTL analysis   : %.6f MHz\n' ...
    'OFDM FFT / CP / active           : %d / %d / %d\n' ...
    'OFDM symbols generated/reference : %d\n' ...
    'Receiver FIR                     : fir1 Hamming, order=%d, cutoff=%.6f MHz\n' ...
    'TX BPF equivalent BB cutoff      : %.6f MHz\n' ...
    'Guard samples                    : %d\n' ...
    'RTL samples read                 : %d\n' ...
    'Alignment delay RTL vs ref       : %d samples\n' ...
    'Aligned ref index range          : %d..%d\n' ...
    'Aligned RTL index range          : %d..%d\n' ...
    'Ref through same FIR OFDM EVM    : %.6f %% (%.2f dB)\n' ...
    'RTL time-domain EVM after FIR    : %.6f %%  |gain|=%.6f phase=%.3f deg\n' ...
    'RTL OFDM EVM, offset=0           : %.6f %% (%.2f dB)\n' ...
    'RTL OFDM EVM, best offset        : %.6f %% (%.2f dB), offset=%d, symbols=%d\n' ...
    'RTL OFDM EVM, per-symbol EQ      : %.6f %% (%.2f dB), offset=%d\n'], ...
    rtlOutputFile, fs/1e6, fc/1e6, qtxModPhaseFrac, signPhaseFrac, ...
    txNcoActualFc/1e6, rtlNcoActualFc/1e6, ofdmFftLen, cpLen, ...
    numel(activeSubcarrierOffsets), numOfdmSymbols, lpfOrder, ...
    lpfCutoff/1e6, txBpfCutoff/1e6, guardSamples, rtlLen, ...
    delaySamples, min(refIdxAligned), max(refIdxAligned), ...
    min(rtlIdxAligned), max(rtlIdxAligned), refLpfOfdmEvm, ...
    refLpfOfdmDb, tdEvm, abs(tdGain), angle(tdGain)*180/pi, ...
    rtlNoOffsetEvm, rtlNoOffsetDb, rtlBestEvm, rtlBestDb, ...
    rtlBestOffset, rtlSymbols, rtlPerSymbolEvm, rtlPerSymbolDb, ...
    rtlPerSymbolOffset);

fid = fopen('receiver_demo_rtl_compare_results.txt', 'w');
fprintf(fid, '%s', summaryText);
fclose(fid);
fprintf('%s', summaryText);

function fileName = newest_existing_file(candidates, fallback)
    fileName = fallback;
    newestTime = -inf;
    for ii = 1:numel(candidates)
        info = dir(candidates{ii});
        if isempty(info)
            continue;
        end
        if info.datenum > newestTime
            newestTime = info.datenum;
            fileName = candidates{ii};
        end
    end
end

function [phase, actualFc] = phase_accum_quantized(fc, fs, nSamples, frac)
    wrapQ = round(2*pi * 2^frac);
    omegaQ = round((2*pi*fc/fs) * 2^frac);
    phaseQ = mod((0:nSamples-1).' * omegaQ, wrapQ);
    phase = phaseQ / 2^frac;
    actualFc = omegaQ / wrapQ * fs;
end

function [bestDelay, refAligned, measAligned, refIdxAligned, measIdxAligned] = ...
    align_by_correlation(ref, meas, maxDelay)

    ref = ref(:);
    meas = meas(:);
    maxDelay = min(maxDelay, min(numel(ref), numel(meas)) - 2);
    delayCandidates = -maxDelay:maxDelay;
    score = -inf(size(delayCandidates));
    maxScorePoints = 10000;
    stride = max(1, ceil(min(numel(ref), numel(meas)) / maxScorePoints));

    for ii = 1:numel(delayCandidates)
        d = delayCandidates(ii);
        [refSeg, measSeg] = slice_for_delay(ref, meas, d);
        refSeg = refSeg(1:stride:end);
        measSeg = measSeg(1:stride:end);
        refSeg = refSeg - mean(refSeg);
        measSeg = measSeg - mean(measSeg);
        score(ii) = abs(sum(conj(measSeg) .* refSeg)) / ...
            (norm(refSeg) * norm(measSeg) + eps);
    end

    [~, bestIdx] = max(score);
    bestDelay = delayCandidates(bestIdx);
    [refAligned, measAligned, refIdxAligned, measIdxAligned] = ...
        slice_for_delay(ref, meas, bestDelay);
end

function [refSeg, measSeg, refIdx, measIdx] = slice_for_delay(ref, meas, delaySamples)
    if delaySamples >= 0
        n = min(numel(ref), numel(meas) - delaySamples);
        refIdx = (1:n).';
        measIdx = (1+delaySamples:n+delaySamples).';
    else
        advance = -delaySamples;
        n = min(numel(ref) - advance, numel(meas));
        refIdx = (1+advance:n+advance).';
        measIdx = (1:n).';
    end
    refSeg = ref(refIdx);
    measSeg = meas(measIdx);
    refIdx = refIdx - 1;
    measIdx = measIdx - 1;
end

function [evmPercent, gain, measCal] = evm_with_complex_gain(ref, meas)
    ref = ref(:);
    meas = meas(:);
    gain = sum(conj(meas) .* ref) / (sum(abs(meas).^2) + eps);
    measCal = gain * meas;
    evmPercent = 100 * sqrt(sum(abs(measCal - ref).^2) / ...
        (sum(abs(ref).^2) + eps));
end

function [bestEvm, bestDb, bestOffset, bestSymbols] = ...
    ofdm_subcarrier_evm_search_offsets(refBb, rxBb, fftLen, cpLen, ...
    activeOffsets, guardSamples, eqMode, offsetCandidates)

    bestEvm = inf;
    bestDb = inf;
    bestOffset = 0;
    bestSymbols = 0;
    for offset = offsetCandidates
        try
            [evm, db, ~, nSym] = ofdm_subcarrier_evm_at_offset( ...
                refBb, rxBb, fftLen, cpLen, activeOffsets, ...
                guardSamples, eqMode, offset);
        catch
            continue;
        end
        if evm < bestEvm
            bestEvm = evm;
            bestDb = db;
            bestOffset = offset;
            bestSymbols = nSym;
        end
    end
end

function [evmPercent, evmDb, eqGain, numUsedSymbols] = ...
    ofdm_subcarrier_evm_at_offset(refBb, rxBb, fftLen, cpLen, activeOffsets, ...
    guardSamples, eqMode, offsetSamples)

    refBb = refBb(:).';
    rxBb = rxBb(:).';
    n = min(numel(refBb), numel(rxBb));
    refBb = refBb(1:n);
    rxBb = rxBb(1:n);

    symLen = fftLen + cpLen;
    numSymbols = floor((n - offsetSamples) / symLen);
    centerBin = fftLen/2 + 1;
    activeBins = centerBin + activeOffsets;
    refGrid = zeros(numel(activeBins), numSymbols);
    rxGrid = zeros(numel(activeBins), numSymbols);
    used = false(1, numSymbols);

    for kk = 1:numSymbols
        symStart = offsetSamples + (kk-1)*symLen + 1;
        symEnd = symStart + symLen - 1;
        if symStart <= guardSamples || symEnd > n - guardSamples
            continue;
        end

        dataIdx = symStart + cpLen + (0:fftLen-1);
        refX = fftshift(fft(refBb(dataIdx)) / sqrt(fftLen));
        rxX = fftshift(fft(rxBb(dataIdx)) / sqrt(fftLen));
        refGrid(:, kk) = refX(activeBins).';
        rxGrid(:, kk) = rxX(activeBins).';
        used(kk) = true;
    end

    refActive = refGrid(:, used);
    rxActive = rxGrid(:, used);
    numUsedSymbols = nnz(used);
    if numUsedSymbols == 0
        error('No complete OFDM symbols remain after guard removal.');
    end

    switch lower(eqMode)
        case 'common'
            eqGain = sum(conj(rxActive(:)) .* refActive(:)) / ...
                (sum(abs(rxActive(:)).^2) + eps);
            rxActiveCal = eqGain * rxActive;
        case 'persubcarrier'
            eqGain = sum(conj(rxActive) .* refActive, 2) ./ ...
                (sum(abs(rxActive).^2, 2) + eps);
            rxActiveCal = rxActive .* eqGain;
        case 'persymbol'
            eqGain = sum(conj(rxActive) .* refActive, 1) ./ ...
                (sum(abs(rxActive).^2, 1) + eps);
            rxActiveCal = rxActive .* eqGain;
        otherwise
            error('Unknown OFDM equalizer mode: %s.', eqMode);
    end

    err = rxActiveCal(:) - refActive(:);
    evm = sqrt(sum(abs(err).^2) / (sum(abs(refActive(:)).^2) + eps));
    evmPercent = 100 * evm;
    evmDb = 20*log10(evm + eps);
end
