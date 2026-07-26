clear; clc;

%% Generate RTL qam_input_i/q.txt from the same 20 MHz WiFi OFDM parameters
% used by receiver_demo_quantitized_wifi_standard.m:
%   nominal FFT/CP = 64/16
%   active tones   = 52 = 48 data + 4 pilots
%   fsOut          = 1 GHz, oversample = 50, simulation FFT/CP = 3200/800
% The RTL input clock is fsOut/3, so this writes every third fsOut sample.

fsOut = 1e9;
fsIn = fsOut / 3;
inputSampleCount = 60000; % matches tb_top_digitaltx.sv SEQ_LENGTH for quick RTL EVM test
inputWidth = 10;
inputFrac = 8;
targetPeak = 0.9;
rng(1);

wifiChannelBandwidthMHz = 20;
wifiNominalFs = 20e6;
wifiFftLen = 64;
wifiCpLen = 16;
wifiOversample = fsOut / wifiNominalFs;
if abs(wifiOversample - round(wifiOversample)) > 1e-9
    error('fsOut/wifiNominalFs must be an integer.');
end
wifiOversample = round(wifiOversample);

ofdmFftLen = wifiFftLen * wifiOversample;
cpLen = wifiCpLen * wifiOversample;
symbolLen = ofdmFftLen + cpLen;

pilotSubcarrierOffsets = [-21 -7 7 21];
dataSubcarrierOffsets = [-26:-22 -20:-8 -6:-1 1:6 8:20 22:26];
pilotSymbols = [1 1 1 -1];
activeSubcarrierOffsets = sort([dataSubcarrierOffsets pilotSubcarrierOffsets]);

outputSampleCount = 3 * inputSampleCount;
numOfdmSymbols = ceil(outputSampleCount / symbolLen) + 2;
ofdmBaseband = zeros(numOfdmSymbols * symbolLen, 1);
centerBin = ofdmFftLen/2 + 1;

for symIdx = 1:numOfdmSymbols
    iIdx = randi([0 7], 1, numel(dataSubcarrierOffsets));
    qIdx = randi([0 7], 1, numel(dataSubcarrierOffsets));
    qam64Symbols = ((2*iIdx - 7) + 1j*(2*qIdx - 7)) / sqrt(42);

    Xshift = zeros(ofdmFftLen, 1);
    Xshift(centerBin + dataSubcarrierOffsets) = qam64Symbols(:);
    Xshift(centerBin + pilotSubcarrierOffsets) = pilotSymbols(:);

    xNoCp = ifft(ifftshift(Xshift)) * sqrt(ofdmFftLen);
    xWithCp = [xNoCp(end-cpLen+1:end); xNoCp];
    dst = (symIdx-1)*symbolLen + (1:symbolLen);
    ofdmBaseband(dst) = xWithCp;
end

ofdmBaseband = ofdmBaseband(1:outputSampleCount);
ofdmBaseband = targetPeak * ofdmBaseband / max(abs(ofdmBaseband) + eps);

txInputRate = ofdmBaseband(1:3:end);
txInputRate = txInputRate(1:inputSampleCount);

iInt = quantize_signed(real(txInputRate), inputWidth, inputFrac);
qInt = quantize_signed(imag(txInputRate), inputWidth, inputFrac);
txQuant = (double(iInt) + 1j*double(qInt)) / 2^inputFrac;

write_hex_q('qam_input_i_wifi20_standard_64_16_52.txt', iInt, inputWidth);
write_hex_q('qam_input_q_wifi20_standard_64_16_52.txt', qInt, inputWidth);
write_hex_q('qam_input_i.txt', iInt, inputWidth);
write_hex_q('qam_input_q.txt', qInt, inputWidth);

ofdmSubcarrierSpacing = fsOut / ofdmFftLen;
occupiedBwApprox = (max(activeSubcarrierOffsets) - min(activeSubcarrierOffsets) + 1) * ...
    ofdmSubcarrierSpacing;
activeEdge = max(abs(activeSubcarrierOffsets)) * ofdmSubcarrierSpacing;

[bw90, bw95, bw99, bw999, powerWithinChannel] = ...
    estimate_bandwidth(txQuant, fsIn, wifiChannelBandwidthMHz * 1e6 / 2);

summaryText = sprintf([ ...
    'WiFi standard 64QAM OFDM RTL input generation\n' ...
    'Channel bandwidth            : %.0f MHz\n' ...
    'Nominal WiFi Fs              : %.6f MHz\n' ...
    'RTL input Fs                 : %.6f MHz\n' ...
    'RTL output Fs                : %.6f MHz\n' ...
    'Nominal FFT/CP               : %d / %d\n' ...
    'Simulation FFT/CP            : %d / %d\n' ...
    'Data/pilot/active carriers   : %d / %d / %d\n' ...
    'Subcarrier spacing           : %.6f kHz\n' ...
    'Active edge frequency        : %.6f MHz\n' ...
    'Occupied BW approx           : %.6f MHz\n' ...
    'Input sample count           : %d\n' ...
    'Output-rate sample count     : %d\n' ...
    'OFDM symbols generated       : %d\n' ...
    'Input-rate conversion        : 1 GHz WiFi OFDM, keep every third sample for RTL input\n' ...
    'Target peak                  : %.6f\n' ...
    'Quantized max |I+jQ|         : %.6f\n' ...
    'Symmetric BW 90%% power       : %.6f MHz\n' ...
    'Symmetric BW 95%% power       : %.6f MHz\n' ...
    'Symmetric BW 99%% power       : %.6f MHz\n' ...
    'Symmetric BW 99.9%% power     : %.6f MHz\n' ...
    'Power within channel BW      : %.6f %%\n' ...
    'Wrote active qam_input files : 1\n'], ...
    wifiChannelBandwidthMHz, wifiNominalFs/1e6, fsIn/1e6, fsOut/1e6, ...
    wifiFftLen, wifiCpLen, ofdmFftLen, cpLen, ...
    numel(dataSubcarrierOffsets), numel(pilotSubcarrierOffsets), ...
    numel(activeSubcarrierOffsets), ofdmSubcarrierSpacing/1e3, ...
    activeEdge/1e6, occupiedBwApprox/1e6, inputSampleCount, ...
    outputSampleCount, numOfdmSymbols, targetPeak, max(abs(txQuant)), ...
    bw90/1e6, bw95/1e6, bw99/1e6, bw999/1e6, powerWithinChannel);

fid = fopen('wifi_ofdm_input_summary_wifi20_standard_64_16_52.txt', 'w');
fprintf(fid, '%s', summaryText);
fclose(fid);

fid = fopen('wifi_ofdm_input_summary.txt', 'w');
fprintf(fid, '%s', summaryText);
fclose(fid);

fprintf('%s', summaryText);

function y = quantize_signed(x, width, frac)
    scale = 2^frac;
    qMin = -2^(width-1);
    qMax = 2^(width-1) - 1;
    q = round(x * scale);
    q = min(max(q, qMin), qMax);
    y = q;
end

function write_hex_q(fileName, values, width)
    mask = 2^width - 1;
    fid = fopen(fileName, 'w');
    if fid < 0
        error('Cannot open %s for writing.', fileName);
    end
    for k = 1:numel(values)
        fprintf(fid, '%0*X\n', ceil(width/4), bitand(int64(values(k)), int64(mask)));
    end
    fclose(fid);
end

function [bw90, bw95, bw99, bw999, powerWithinChannel] = ...
    estimate_bandwidth(x, fs, channelHalfBw)
    x = x(:);
    nFft = 2^nextpow2(numel(x));
    win = hann(numel(x));
    X = fftshift(fft(x .* win, nFft));
    f = ((-nFft/2):(nFft/2-1)).' * fs / nFft;
    p = abs(X).^2;
    totalPower = sum(p) + eps;

    [~, order] = sort(abs(f));
    cumulative = cumsum(p(order));
    bw90 = abs(f(order(find(cumulative >= 0.90*totalPower, 1))));
    bw95 = abs(f(order(find(cumulative >= 0.95*totalPower, 1))));
    bw99 = abs(f(order(find(cumulative >= 0.99*totalPower, 1))));
    bw999 = abs(f(order(find(cumulative >= 0.999*totalPower, 1))));
    powerWithinChannel = 100 * sum(p(abs(f) <= channelHalfBw)) / totalPower;
end
