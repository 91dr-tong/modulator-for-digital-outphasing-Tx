clear; clc; close all;

runSweepOnly = true;
if runSweepOnly
    run_wifi_fc_ratio_sweep();
    return;
end

%% ============================================================
%  Discrete-time implementation of:
%
%  I path:
%  yI[n] = 0.5*sgn(sin(theta[n] + asin(A[n])))
%        - 0.5*sgn(sin(theta[n] - asin(A[n])))
%
%  Q path:
%  yQ[n] = -(0.5*sgn(cos(theta[n] + asin(A[n])))
%         - 0.5*sgn(cos(theta[n] - asin(A[n]))))
%
%  where:
%  theta[n] = 2*pi*fc*n/fs + phi[n]
%
%  Fundamental components:
%  yI1[n] = (4/pi) * A[n] * cos(theta[n])
%  yQ1[n] = (4/pi) * A[n] * sin(theta[n])
%% ============================================================

%% Parameters
fs = 1.0e9;          % sampling frequency, Hz; integer multiple of 20/40 MHz WiFi nominal Fs
fc = 100e6;        % carrier frequency, Hz
N  = 4096*128;         % number of samples

n = 0:N-1;
t = n / fs;

%% Example baseband amplitude A[n] and phase phi[n]
% A[n] must satisfy 0 <= A[n] <= 1.
% Keep exactly one case active. Other cases are commented out for testing.

% % Case 0: constant amplitude and constant phase
% A = 0.6 * ones(1, N);
% phi = zeros(1, N);

% % Case 1: slow single-tone amplitude and phase modulation
% fA = 1e6;
% fphi = 1e6;
% A = 0.55 + 0.35*cos(2*pi*fA*t);       % range roughly [0.20, 0.90]
% phi = 0.6*sin(2*pi*fphi*t);           % slow phase modulation, rad

% % Case 2: high-frequency single-tone amplitude and phase modulation
% fA = 35e6;
% fphi = 28e6;
% A = 0.55 + 0.30*cos(2*pi*fA*t);       % range roughly [0.25, 0.85]
% phi = 0.8*sin(2*pi*fphi*t);           % high-frequency phase modulation, rad

% % Case 3: high-frequency signal cluster for A[n] and phi[n]
% fA_cluster = [22e6 31e6 43e6];
% fphi_cluster = [18e6 37e6 52e6];
% A = 0.55 ...
%     + 0.12*cos(2*pi*fA_cluster(1)*t) ...
%     + 0.10*cos(2*pi*fA_cluster(2)*t + 0.4) ...
%     + 0.08*cos(2*pi*fA_cluster(3)*t + 1.1);
% phi = 0.35*sin(2*pi*fphi_cluster(1)*t) ...
%     + 0.25*sin(2*pi*fphi_cluster(2)*t + 0.7) ...
%     + 0.20*sin(2*pi*fphi_cluster(3)*t + 1.5);

signalMode = 'ofdm64qam';   % 'ofdm64QAM' or 'singleCarrier64QAM'

% Case 4: low-frequency narrowband 64QAM OFDM complex envelope mapped to A[n] and phi[n]
% This uses A[n] = normalized magnitude and phi[n] = angle of the
% OFDM complex baseband signal. No Communications Toolbox is required.
% OFDM is still a stress test here: envelope nulls make phi[n] change fast.
% The parameters below keep the occupied baseband bandwidth low enough
% for fc = 10 MHz and the default bw = 20 MHz extraction bandwidth.
rng(1);

switch lower(signalMode)
    case 'ofdm64qam'
        % 802.11 OFDM 64QAM baseband waveform.
        % The nominal WiFi waveform is oversampled to the simulation fs by
        % scaling the FFT/CP lengths. This preserves the standard subcarrier
        % spacing and OFDM symbol duration while keeping the rest of the
        % transmitter model at fs.
        wifiChannelBandwidthMHz = 20;        % 20: 802.11a/g/ac 20 MHz; 40: 802.11n/ac 40 MHz-style
        wifiUsePilots = true;                % 20 MHz: 48 data + 4 pilot = 52 active tones

        switch wifiChannelBandwidthMHz
            case 20
                wifiNominalFs = 20e6;
                wifiFftLen = 64;
                wifiCpLen = 16;              % 0.8 us long guard interval
                pilotSubcarrierOffsets = [-21 -7 7 21];
                dataSubcarrierOffsets = [-26:-22 -20:-8 -6:-1 1:6 8:20 22:26];
                pilotSymbols = [1 1 1 -1];

            case 40
                wifiNominalFs = 40e6;
                wifiFftLen = 128;
                wifiCpLen = 32;              % 0.8 us long guard interval
                % Keep the 108 data-tone configuration used by the previous
                % WiFi-standard comparison setup. Pilot insertion can be
                % added here if a specific 802.11n/ac pilot map is required.
                dataSubcarrierOffsets = [-54:-1 1:54];
                pilotSubcarrierOffsets = [];
                pilotSymbols = [];

            otherwise
                error('Unsupported wifiChannelBandwidthMHz=%g. Use 20 or 40.', ...
                    wifiChannelBandwidthMHz);
        end

        wifiOversample = fs / wifiNominalFs;
        if abs(wifiOversample - round(wifiOversample)) > 1e-9
            error('fs/wifiNominalFs must be an integer. fs=%.6g, nominal Fs=%.6g.', ...
                fs, wifiNominalFs);
        end
        wifiOversample = round(wifiOversample);

        if ~wifiUsePilots
            dataSubcarrierOffsets = sort([dataSubcarrierOffsets pilotSubcarrierOffsets]);
            pilotSubcarrierOffsets = [];
            pilotSymbols = [];
        end

        activeSubcarrierOffsets = sort([dataSubcarrierOffsets pilotSubcarrierOffsets]);
        ofdmFftLen = wifiFftLen * wifiOversample;
        cpLen = wifiCpLen * wifiOversample;
        ofdmSubcarrierSpacing = fs / ofdmFftLen;
        ofdmOccupiedBwApprox = (max(activeSubcarrierOffsets) - ...
            min(activeSubcarrierOffsets) + 1) * ofdmSubcarrierSpacing;
        numDataSubcarriers = numel(dataSubcarrierOffsets);
        numPilotSubcarriers = numel(pilotSubcarrierOffsets);
        numSubcarriers = numel(activeSubcarrierOffsets);
        numOfdmSymbols = ceil(N / (ofdmFftLen + cpLen));
        ofdmBaseband = zeros(1, numOfdmSymbols*(ofdmFftLen + cpLen));
        centerBin = ofdmFftLen/2 + 1;

        fprintf('\nGenerated 802.11-style 64QAM OFDM baseband:\n');
        fprintf('  channel BW = %.0f MHz, nominal Fs = %.3f MHz, oversample = %d\n', ...
            wifiChannelBandwidthMHz, wifiNominalFs/1e6, wifiOversample);
        fprintf('  nominal FFT/CP = %d/%d, simulation FFT/CP = %d/%d\n', ...
            wifiFftLen, wifiCpLen, ofdmFftLen, cpLen);
        fprintf('  data/pilot/active subcarriers = %d/%d/%d, spacing = %.3f kHz\n', ...
            numDataSubcarriers, numPilotSubcarriers, numSubcarriers, ...
            ofdmSubcarrierSpacing/1e3);

        for k = 1:numOfdmSymbols
            iIdx = randi([0 7], 1, numDataSubcarriers);
            qIdx = randi([0 7], 1, numDataSubcarriers);
            iLevel = 2*iIdx - 7;
            qLevel = 2*qIdx - 7;
            qam64Symbols = (iLevel + 1j*qLevel) / sqrt(42);

            Xshift = zeros(1, ofdmFftLen);
            Xshift(centerBin + dataSubcarrierOffsets) = qam64Symbols;
            if numPilotSubcarriers > 0
                Xshift(centerBin + pilotSubcarrierOffsets) = pilotSymbols;
            end
            xNoCp = ifft(ifftshift(Xshift)) * sqrt(ofdmFftLen);
            xWithCp = [xNoCp(end-cpLen+1:end), xNoCp];

            idx = (k-1)*(ofdmFftLen + cpLen) + (1:(ofdmFftLen + cpLen));
            ofdmBaseband(idx) = xWithCp;
        end
        ofdmBaseband = ofdmBaseband(1:N);
        ofdmBaseband = ofdmBaseband / max(abs(ofdmBaseband) + eps);

        %% Generated 64QAM OFDM complex-baseband spectrum
        ofdmSpecWin = hann(N).';
        ofdmFreq = (-N/2:N/2-1) * fs / N;
        ofdmSpec = fftshift(fft(ofdmBaseband .* ofdmSpecWin));
        ofdmSpec_dB = 20*log10(abs(ofdmSpec) / (max(abs(ofdmSpec)) + eps) + 1e-12);

        figure;
        plot(ofdmFreq/1e6, ofdmSpec_dB, 'LineWidth', 1.2);
        grid on;
        xlabel('Frequency (MHz)');
        ylabel('Magnitude (dB, normalized)');
        title('Generated 64QAM OFDM complex-baseband spectrum');
        xlim(1.5 * [-ofdmOccupiedBwApprox ofdmOccupiedBwApprox] / 1e6);
        hold on;
        yl = ylim;
        activeFreqs = activeSubcarrierOffsets * ofdmSubcarrierSpacing;
        plot(activeFreqs/1e6, yl(1)*ones(size(activeFreqs)), 'r.', 'MarkerSize', 12);
        line([-ofdmOccupiedBwApprox/2 -ofdmOccupiedBwApprox/2]/1e6, yl, ...
            'Color', [0.2 0.6 0.2], 'LineStyle', '--');
        line([ofdmOccupiedBwApprox/2 ofdmOccupiedBwApprox/2]/1e6, yl, ...
            'Color', [0.2 0.6 0.2], 'LineStyle', '--');
        legend('OFDM baseband spectrum', 'Active subcarrier centers', ...
            'Approx occupied BW edge');

        txBaseband = ofdmBaseband;
        signalOccupiedBwApprox = ofdmOccupiedBwApprox;

    case 'singlecarrier64qam'
        % Single-carrier bandwidth control:
        %   scBandwidthMode = 'targetOccupiedBw' sets approximate occupied
        %   BW directly using BW ~= (1 + rolloff) * symbolRate.
        %   scBandwidthMode = 'manualSymbolRate' uses scManualSymRate.
        % Because sps must be an integer, the actual symbol rate/BW are
        % rounded to fs/scSps and printed later.
        scBandwidthMode = 'targetOccupiedBw';
        scTargetOccupiedBw = 10e6;
        scManualSymRate = 20e6;
        scRrcBeta = 0.25;
        scRrcSpan = 8;

        switch lower(scBandwidthMode)
            case 'targetoccupiedbw'
                scSymRate = scTargetOccupiedBw / (1 + scRrcBeta);
            case 'manualsymbolrate'
                scSymRate = scManualSymRate;
            otherwise
                error('Unknown scBandwidthMode: %s', scBandwidthMode);
        end

        scSps = round(fs / scSymRate);
        scSymRate = fs / scSps;
        scNumSymbols = ceil(N / scSps) + scRrcSpan + 8;

        iIdx = randi([0 7], 1, scNumSymbols);
        qIdx = randi([0 7], 1, scNumSymbols);
        scTxSymbols = ((2*iIdx - 7) + 1j*(2*qIdx - 7)) / sqrt(42);

        scRrcPulse = rrc_pulse(scRrcBeta, scRrcSpan, scSps);
        scUpsampled = zeros(1, scNumSymbols*scSps);
        scUpsampled(1:scSps:end) = scTxSymbols;
        singleCarrierBaseband = filter(scRrcPulse, 1, scUpsampled);
        scFilterDelay = floor(numel(scRrcPulse)/2);
        singleCarrierBaseband = singleCarrierBaseband(scFilterDelay+1:scFilterDelay+N);
        singleCarrierBaseband = singleCarrierBaseband / ...
            max(abs(singleCarrierBaseband) + eps);

        scOccupiedBwApprox = (1 + scRrcBeta) * scSymRate;
        txBaseband = singleCarrierBaseband;
        signalOccupiedBwApprox = scOccupiedBwApprox;

        %% Generated 64QAM single-carrier complex-baseband spectrum
        scSpecWin = hann(N).';
        scFreq = (-N/2:N/2-1) * fs / N;
        scSpec = fftshift(fft(txBaseband .* scSpecWin));
        scSpec_dB = 20*log10(abs(scSpec) / (max(abs(scSpec)) + eps) + 1e-12);

        figure;
        plot(scFreq/1e6, scSpec_dB, 'LineWidth', 1.2);
        grid on;
        xlabel('Frequency (MHz)');
        ylabel('Magnitude (dB, normalized)');
        title('Generated 64QAM single-carrier RRC baseband spectrum');
        xlim(1.5 * [-scOccupiedBwApprox scOccupiedBwApprox] / 1e6);

    otherwise
        error('Unknown signalMode: %s', signalMode);
end

%% Transmitter fixed-point / RTL-like quantization model
% RTL reference:
%   input I/Q           : signed Q2.8, DATA_WIDTH = 10
%   CORDIC phase        : signed Q*.16, CORDIC_PHASE_WIDTH = 19
%   CORDIC amplitude    : unsigned Q2.8-ish, DATA_WIDTH = 10
%   arcsin(A) LUT       : 8-bit address, output Q*.8, ARCSIN_WIDTH = 10
%   zero_crossing phase : Q*.16 internally, truncated to Q*.8 for sign()
%
% z_ref_bb is the intended unquantized transmitted baseband. Quantized
% signals below are used only inside the transmitter model.
txInputScale = 0.9;
z_ref_bb = txInputScale * txBaseband;

qtx.enable = true;
qtx.inputIqEnable = true;
qtx.inputIqWidth = 10;
qtx.inputIqFrac = 8;

qtx.cordicAmpEnable = true;
qtx.cordicAmpWidth = 10;
qtx.cordicAmpFrac = 8;

qtx.cordicPhaseEnable = true;
qtx.cordicPhaseWidth = 19;
qtx.cordicPhaseFrac = 16;

qtx.arcsinLutEnable = true;
qtx.arcsinAddrBits = 8;
qtx.arcsinOutFrac = 8;

qtx.carrierPhaseAccumEnable = true;
qtx.modPhaseFrac = 16;

qtx.signPhaseQuantEnable = true;
qtx.signPhaseFrac = 8;

z_cordic_in = z_ref_bb;
if qtx.enable && qtx.inputIqEnable
    z_cordic_in = quantize_signed(real(z_cordic_in), ...
        qtx.inputIqWidth, qtx.inputIqFrac) + ...
        1j * quantize_signed(imag(z_cordic_in), ...
        qtx.inputIqWidth, qtx.inputIqFrac);
end

A = abs(z_cordic_in);
phi = angle(z_cordic_in);

if qtx.enable && qtx.cordicAmpEnable
    A = quantize_unsigned(A, qtx.cordicAmpWidth, qtx.cordicAmpFrac);
end
A = min(max(A, 0), 1);

if qtx.enable && qtx.cordicPhaseEnable
    phi = quantize_signed(phi, qtx.cordicPhaseWidth, qtx.cordicPhaseFrac);
end

if qtx.enable && qtx.arcsinLutEnable
    alpha = arcsin_lut_quantized(A, qtx.arcsinAddrBits, qtx.arcsinOutFrac);
else
    alpha = asin(A);
end

z_tx_command_bb = A .* exp(1j*phi);
[txQuantEvmPercent, txQuantEvmDb] = calculate_evm( ...
    real(z_ref_bb), imag(z_ref_bb), real(z_tx_command_bb), imag(z_tx_command_bb));

fprintf('\nTX quantization settings:\n');
fprintf('  enable=%d, input I/Q Q%d.%d, amp Q%d.%d, phase frac=%d, arcsin frac=%d, sign phase frac=%d\n', ...
    qtx.enable, qtx.inputIqWidth-qtx.inputIqFrac, qtx.inputIqFrac, ...
    qtx.cordicAmpWidth-qtx.cordicAmpFrac, qtx.cordicAmpFrac, ...
    qtx.cordicPhaseFrac, qtx.arcsinOutFrac, qtx.signPhaseFrac);
fprintf('  Quantized command-vector EVM before DEM/sign = %.3f %% (%.2f dB)\n', ...
    txQuantEvmPercent, txQuantEvmDb);

% % Case 5: slow constant-envelope CPFSK/GMSK-like signal
% % This is usually much friendlier to this A[n]/phi[n] model than OFDM:
% % A[n] is almost constant and information is carried by a smooth phi[n].
% % Comment out Case 4 above before enabling this case.
% rng(2);
% symRate = 0.5e6;
% sps = round(fs / symRate);
% numSyms = ceil(N / sps) + 8;
% bits = 2*randi([0 1], 1, numSyms) - 1;
% freqPulse = repelem(bits, sps);
% freqPulse = freqPulse(1:N);
% 
% gaussLen = 8*sps + 1;
% tau = (-floor(gaussLen/2):floor(gaussLen/2)) / sps;
% BT = 0.5;
% gaussPulse = exp(-2*(pi*BT*tau).^2);
% gaussPulse = gaussPulse / sum(gaussPulse);
% freqPulse = conv(freqPulse, gaussPulse, 'same');
% 
% fdev = 0.25e6;
% A = 0.75 * ones(1, N);
% phi = 2*pi*cumsum(fdev * freqPulse) / fs;



% % Case 6: scaled single-carrier QPSK / 16QAM with RRC pulse shaping
% % Uses the current fs/fc scaling. Set modulationOrder = 4 or 16.
% % Comment out the active case above before enabling this case.
% rng(3);
% modulationOrder = 4;          % 4 = QPSK, 16 = 16QAM
% symRate = 1e6;
% rrcBeta = 0.25;
% rrcSpan = 8;                  % span in symbols
% sps = round(fs / symRate);
% numSyms = ceil(N / sps) + rrcSpan + 4;
% 
% qamSide = sqrt(modulationOrder);
% if abs(qamSide - round(qamSide)) > eps
%     error('modulationOrder must be a square QAM order, e.g. 4 or 16.');
% end
% iIdx = randi([0 qamSide-1], 1, numSyms);
% qIdx = randi([0 qamSide-1], 1, numSyms);
% iLevel = 2*iIdx - (qamSide - 1);
% qLevel = 2*qIdx - (qamSide - 1);
% qamSymbols = iLevel + 1j*qLevel;
% qamSymbols = qamSymbols / sqrt(mean(abs(qamSymbols).^2));
% 
% rrcTau = (-rrcSpan*sps/2:rrcSpan*sps/2) / sps;
% rrcPulse = zeros(size(rrcTau));
% for kk = 1:numel(rrcTau)
%     u = rrcTau(kk);
%     if abs(u) < 1e-12
%         rrcPulse(kk) = 1 + rrcBeta*(4/pi - 1);
%     elseif abs(abs(4*rrcBeta*u) - 1) < 1e-10
%         rrcPulse(kk) = (rrcBeta/sqrt(2)) * ...
%             ((1 + 2/pi)*sin(pi/(4*rrcBeta)) + ...
%             (1 - 2/pi)*cos(pi/(4*rrcBeta)));
%     else
%         rrcPulse(kk) = (sin(pi*u*(1-rrcBeta)) + ...
%             4*rrcBeta*u*cos(pi*u*(1+rrcBeta))) / ...
%             (pi*u*(1 - (4*rrcBeta*u)^2));
%     end
% end
% rrcPulse = rrcPulse / sqrt(sum(abs(rrcPulse).^2));
% 
% symbolUpsampled = zeros(1, numSyms*sps);
% symbolUpsampled(1:sps:end) = qamSymbols;
% singleCarrierBaseband = conv(symbolUpsampled, rrcPulse, 'same');
% singleCarrierBaseband = singleCarrierBaseband(1:N);
% singleCarrierBaseband = singleCarrierBaseband / ...
%     max(abs(singleCarrierBaseband) + eps);
% A = 0.9 * abs(singleCarrierBaseband);
% phi = unwrap(angle(singleCarrierBaseband));



% % Case 7: scaled Zigbee-like O-QPSK with half-sine pulse shaping
% % This is a simplified O-QPSK/chip-stream model, not the full 802.15.4 DSSS
% % symbol-to-chip lookup. Uses chipRate = 2 Mchip/s at the current fs/fc.
% % Comment out the active case above before enabling this case.
% rng(4);
% chipRate = 2e6;
% spsChip = round(fs / chipRate);
% branchSps = 2*spsChip;
% numBranches = ceil(N / branchSps) + 8;
% 
% iChips = 2*randi([0 1], 1, numBranches) - 1;
% qChips = 2*randi([0 1], 1, numBranches) - 1;
% 
% iUp = zeros(1, numBranches*branchSps);
% qUp = zeros(1, numBranches*branchSps);
% iUp(1:branchSps:end) = iChips;
% qDelay = spsChip;             % half-symbol offset for O-QPSK
% qUp(1+qDelay:branchSps:end) = qChips;
% 
% halfSinePulse = sin(pi*(0:branchSps-1)/branchSps);
% iWave = conv(iUp, halfSinePulse, 'same');
% qWave = conv(qUp, halfSinePulse, 'same');
% oqpskBaseband = iWave(1:N) + 1j*qWave(1:N);
% oqpskBaseband = oqpskBaseband / max(abs(oqpskBaseband) + eps);
% A = 0.85 * abs(oqpskBaseband);
% phi = unwrap(angle(oqpskBaseband));


% 
% % Case 8: scaled BLE-like GFSK
% % Constant-envelope continuous phase signal with BLE-like parameters:
% % symbolRate = 1 Msym/s, BT = 0.5, frequency deviation = 250 kHz.
% % Comment out the active case above before enabling this case.
% rng(5);
% symRate = 1e6;
% sps = round(fs / symRate);
% numSyms = ceil(N / sps) + 8;
% bits = 2*randi([0 1], 1, numSyms) - 1;
% freqPulse = repelem(bits, sps);
% freqPulse = freqPulse(1:N);
% 
% gaussLen = 8*sps + 1;
% tau = (-floor(gaussLen/2):floor(gaussLen/2)) / sps;
% BT = 0.5;
% gaussPulse = exp(-2*(pi*BT*tau).^2);
% gaussPulse = gaussPulse / sum(gaussPulse);
% freqPulse = conv(freqPulse, gaussPulse, 'same');
% 
% fdev = 250e3;
% A = 0.75 * ones(1, N);
% phi = 2*pi*cumsum(fdev * freqPulse) / fs;



% Safety clipping for arcsin
A = min(max(A, 0), 1);

%% Baseband A[n] and phi[n] spectrum check
% phi[n] is detrended before FFT so slow phase drift does not hide
% modulation bandwidth. For OFDM, this plot should look very wide/noisy.
basebandWin = hann(N).';
f_bb = (-N/2:N/2-1) * fs / N;
basebandPlotSpan = min(fs/2, 50e6);

A_ac = A - mean(A);
phi_ac = detrend(unwrap(phi));

A_spec = fftshift(fft(A_ac .* basebandWin));
phi_spec = fftshift(fft(phi_ac .* basebandWin));

A_spec_dB = 20*log10(abs(A_spec) / (max(abs(A_spec)) + eps) + 1e-12);
phi_spec_dB = 20*log10(abs(phi_spec) / (max(abs(phi_spec)) + eps) + 1e-12);

figure;
subplot(2, 1, 1);
plot(f_bb/1e6, A_spec_dB, 'LineWidth', 1.2);
grid on;
xlabel('Frequency (MHz)');
ylabel('Magnitude (dB)');
title('A[n] baseband spectrum');
xlim([-basebandPlotSpan basebandPlotSpan] / 1e6);

subplot(2, 1, 2);
plot(f_bb/1e6, phi_spec_dB, 'LineWidth', 1.2);
grid on;
xlabel('Frequency (MHz)');
ylabel('Magnitude (dB)');
title('Detrended phi[n] baseband spectrum');
xlim([-basebandPlotSpan basebandPlotSpan] / 1e6);

%% Discrete carrier phase
if qtx.enable && qtx.carrierPhaseAccumEnable
    [carrierPhase, txNcoActualFc] = phase_accum_quantized(fc, fs, N, qtx.modPhaseFrac);
else
    carrierPhase = 2*pi*fc*t;
    txNcoActualFc = fc;
end
theta = carrierPhase + phi;
fprintf('  TX carrier NCO target fc = %.6f MHz, actual fc = %.6f MHz, error = %.3f Hz\n', ...
    fc/1e6, txNcoActualFc/1e6, txNcoActualFc - fc);

%% arcsin amplitude term
% alpha is generated in the quantization block above. It is either exact
% asin(A) or a quantized Q*.8 arcsin LUT approximation.

%% Define sign function
% MATLAB sign(0) = 0.
% For a 1-bit digital waveform, sometimes 0 should be mapped to +1.
sgn = @(x) 2*(x >= 0) - 1;

%% Generate I/Q phase-shifted square waves
phasePlus = theta + alpha;
phaseMinus = theta - alpha;
if qtx.enable && qtx.signPhaseQuantEnable
    phasePlus = quantize_phase_mod(phasePlus, qtx.signPhaseFrac);
    phaseMinus = quantize_phase_mod(phaseMinus, qtx.signPhaseFrac);
end

sI_plus  = sgn(sin(phasePlus));
sI_minus = sgn(sin(phaseMinus));
sQ_plus  = sgn(cos(phasePlus));
sQ_minus = sgn(cos(phaseMinus));

%% I/Q DEM outputs
yI = 0.5 * (sI_plus - sI_minus);
yQ = -0.5 * (sQ_plus - sQ_minus);

%% Ideal RF/IF fundamental components
yI_fund = (4/pi) * A .* cos(theta);
yQ_fund = (4/pi) * A .* sin(theta);

%% Ideal baseband IQ signal
y_fund = real(z_ref_bb);
x_fund = imag(z_ref_bb);

%% Optional: normalize output for comparison
% yI and yQ contain values {-1, 0, +1}
% yI_fund/yQ_fund amplitude is (4/pi)*A
% Keep original scaling for theoretical consistency.

%% Plot time-domain waveforms
figure;
subplot(2, 1, 1);
plot(t(1:30000)*1e9, yI(1:30000), 'LineWidth', 1.2); hold on;
plot(t(1:30000)*1e9, yI_fund(1:30000), 'LineWidth', 1.2);
grid on;
xlabel('Time (ns)');
ylabel('Amplitude');
legend('I-path DEM output', 'Ideal I fundamental');
title('I-path time-domain waveform');

subplot(2, 1, 2);
plot(t(1:30000)*1e9, yQ(1:30000), 'LineWidth', 1.2); hold on;
plot(t(1:30000)*1e9, yQ_fund(1:30000), 'LineWidth', 1.2);
grid on;
xlabel('Time (ns)');
ylabel('Amplitude');
legend('Q-path DEM output', 'Ideal Q fundamental');
title('Q-path time-domain waveform');

%% Spectrum analysis
win = hann(N).';
YI = fftshift(fft(yI .* win));
YIfund = fftshift(fft(yI_fund .* win));

f = (-N/2:N/2-1) * fs / N;

YI_dB = 20*log10(abs(YI) / max(abs(YI)) + 1e-12);
YIfund_dB = 20*log10(abs(YIfund) / max(abs(YIfund)) + 1e-12);

figure;
plot(f/1e6, YI_dB, 'LineWidth', 1.2); hold on;
plot(f/1e6, YIfund_dB, '--', 'LineWidth', 1.2);
grid on;
xlabel('Frequency (MHz)');
ylabel('Magnitude (dB, normalized)');
legend('Generated I-path yI[n]', 'Ideal I fundamental only');
title('I-path spectrum comparison');
xlim([0 fs/2/1e6]);

%% Down-convert to baseband and apply FIR low-pass filtering
% This avoids the time-domain ringing caused by an FFT rectangular mask.
% Increase LPF passband only enough to cover the occupied baseband bandwidth.
% After down-conversion, the first strong sign-harmonic image is near 2*fc.
% Keep the stopband edge below 2*fc; otherwise the third-harmonic image
% leaks into the measured baseband and dominates EVM.
%
% filterMode:
%   'firlsWideTransition': flat passband with explicit wide transition band.
%   'fir1Hamming'        : simple Hamming-window FIR using lpfCutoff.
filterMode = 'fir1Hamming';
lpfPassbandEdge = 50e6;    % only used for filterMode = 'firlsWideTransition'
lpfStopbandEdge = 100e6;    % only used for filterMode = 'firlsWideTransition'
lpfCutoff = wifiChannelBandwidthMHz * 1e6;           % used only for filterMode = 'fir1Hamming'
lpfOrder = 1*512;              % larger order gives stronger image rejection
guardSamples = 5*lpfOrder;

maxFiltOrder = floor((N - 1) / 3) - 1;
lpfOrder = min(lpfOrder, maxFiltOrder);

switch lower(filterMode)
    case 'firlswidetransition'
        if lpfPassbandEdge >= lpfStopbandEdge || lpfStopbandEdge >= fs/2
            error('Require 0 < lpfPassbandEdge < lpfStopbandEdge < fs/2.');
        end
        lpfCoeff = firls(lpfOrder, ...
            [0 lpfPassbandEdge lpfStopbandEdge fs/2]/(fs/2), ...
            [1 1 0 0], [1 20]);

    case 'fir1hamming'
        if lpfCutoff >= fs/2
            error('Require lpfCutoff < fs/2.');
        end
        lpfCoeff = fir1(lpfOrder, lpfCutoff/(fs/2), ...
            'low', hamming(lpfOrder+1));

    otherwise
        error('Unknown filterMode: %s', filterMode);
end

[lpfH, lpfFreq] = freqz(lpfCoeff, 1, 8192, fs);
figure;
plot(lpfFreq/1e6, 20*log10(abs(lpfH) + 1e-12), 'LineWidth', 1.2);
grid on;
xlabel('Frequency (MHz)');
ylabel('Magnitude (dB)');
title('Receiver LPF frequency response');
ylim([-120 5]);
xlim([0 min(fs/2, max([3*lpfCutoff, 1.2*lpfStopbandEdge, 2.2*fc])) / 1e6]);
hold on;
yl = ylim;
line([signalOccupiedBwApprox/2 signalOccupiedBwApprox/2]/1e6, yl, ...
    'Color', [0.2 0.6 0.2], 'LineStyle', '--');
line([lpfCutoff lpfCutoff]/1e6, yl, ...
    'Color', [0.85 0.33 0.1], 'LineStyle', '--');
line([2*fc 2*fc]/1e6, yl, ...
    'Color', [0.5 0 0.5], 'LineStyle', '--');
legend('LPF response', 'OFDM occupied BW / 2', 'lpfCutoff', '2fc image');

% The two DEM paths form the complex RF/IF signal. After down-conversion
% and low-pass filtering, the target baseband is proportional to
% A*exp(1j*phi), i.e. I = A*cos(phi), Q = A*sin(phi).
rxLoMode = 'trackTxNco';      % 'trackTxNco' or 'idealFc'
rxLoFreqOffset = 0;           % used only for rxLoMode = 'idealFc'
switch lower(rxLoMode)
    case 'tracktxnco'
        rxLoPhase = carrierPhase;
    case 'idealfc'
        rxLoPhase = 2*pi*(fc + rxLoFreqOffset)*t;
    otherwise
        error('Unknown rxLoMode: %s', rxLoMode);
end

txBpfEnable = true;
txBpfCutoffFactor = 2.0;      % equivalent low-pass cutoff after IF down-conversion
txBpfCutoff = min(txBpfCutoffFactor * signalOccupiedBwApprox, 0.25*(2*fc));
txBpfOrder = lpfOrder;

z_tx_if = yI + 1j*yQ;
if txBpfEnable
    txBpfCoeff = fir1(txBpfOrder, txBpfCutoff/(fs/2), ...
        'low', hamming(txBpfOrder+1));
    z_tx_if_bb = z_tx_if .* exp(-1j*carrierPhase);
    z_tx_if = filtfilt(txBpfCoeff, 1, z_tx_if_bb) .* exp(1j*carrierPhase);
    fprintf('  TX BPF enabled: equivalent BB cutoff = %.3f MHz, order = %d\n', ...
        txBpfCutoff/1e6, txBpfOrder);
end

z_raw_bb = z_tx_if .* exp(-1j*rxLoPhase);
z_bp_bb = filtfilt(lpfCoeff, 1, z_raw_bb);
z_ref_bb = y_fund + 1j*x_fund;
z_ref_lpf = filtfilt(lpfCoeff, 1, z_ref_bb);
z_ideal_fund_bb = (yI_fund + 1j*yQ_fund) .* exp(-1j*rxLoPhase);

yI_bb = real(z_bp_bb);
yQ_bb = imag(z_bp_bb);

validIdx = (1+guardSamples):(N-guardSamples);
if numel(validIdx) < 100
    error('guardSamples is too large for N. Reduce lpfOrder or increase N.');
end
z_ref_bb_eval = z_ref_bb(validIdx);
z_ref_lpf_eval = z_ref_lpf(validIdx);
z_ideal_fund_bb_eval = z_ideal_fund_bb(validIdx);
z_raw_bb_eval = z_raw_bb(validIdx);
z_bp_bb_eval = z_bp_bb(validIdx);
z_tx_command_bb_eval = z_tx_command_bb(validIdx);
t_eval = t(validIdx);

figure;
subplot(2, 1, 1);
numLpfPlot = min(300000, N);
plot(t(1:numLpfPlot)*1e9, yI_bb(1:numLpfPlot), 'LineWidth', 1.2); hold on;
plot(t(1:numLpfPlot)*1e9, y_fund(1:numLpfPlot), '--', 'LineWidth', 1.2);
grid on;
xlabel('Time (ns)');
ylabel('Amplitude');
legend('Down-converted and LPF measured I', 'Ideal I = A cos(phi)');
title('Baseband I low-pass extraction comparison');

subplot(2, 1, 2);
plot(t(1:numLpfPlot)*1e9, yQ_bb(1:numLpfPlot), 'LineWidth', 1.2); hold on;
plot(t(1:numLpfPlot)*1e9, x_fund(1:numLpfPlot), '--', 'LineWidth', 1.2);
grid on;
xlabel('Time (ns)');
ylabel('Amplitude');
legend('Down-converted and LPF measured Q', 'Ideal Q = A sin(phi)');
title('Baseband Q low-pass extraction comparison');

%% Error between extracted fundamental and ideal fundamental
% Alignment settings:
%   alignMode = 'adaptive': estimate integer delay by correlation.
%   alignMode = 'manual'  : use manualDelaySamples.
%   alignMode = 'off'     : no delay correction.
%
% Delay convention:
%   delaySamples > 0 means measured baseband IQ is delayed relative to
%   ideal A*exp(1j*phi).
%
% Gain settings:
%   gainMode = 'adaptiveComplex': least-squares complex IQ gain.
%   gainMode = 'adaptive'       : real least-squares amplitude only.
%   gainMode = 'manual'         : use manualGain.
%   gainMode = 'off'            : no amplitude correction.
%   allowNegativeGain = true also permits 180-degree polarity inversion.
alignMode = 'adaptive';
% alignMode = 'off';
maxDelaySamples = 200;
manualDelaySamples = 0;

gainMode = 'adaptiveComplex';
manualGain = 1.0;
allowNegativeGain = true;

y_meas = real(z_bp_bb_eval(:).');
x_meas = imag(z_bp_bb_eval(:).');
y_ref = real(z_ref_bb_eval(:).');
x_ref = imag(z_ref_bb_eval(:).');

meas_iq = y_meas + 1j*x_meas;
ref_iq = y_ref + 1j*x_ref;

switch lower(alignMode)
    case 'adaptive'
        maxDelaySamples = min(maxDelaySamples, N-2);
        delayCandidates = -maxDelaySamples:maxDelaySamples;
        corrScore = -inf(size(delayCandidates));

        for ii = 1:numel(delayCandidates)
            d = delayCandidates(ii);
            if d >= 0
                measSeg = meas_iq(1+d:end);
                refSeg = ref_iq(1:end-d);
            else
                measSeg = meas_iq(1:end+d);
                refSeg = ref_iq(1-d:end);
            end

            measSeg = measSeg - mean(measSeg);
            refSeg = refSeg - mean(refSeg);
            denom = norm(measSeg) * norm(refSeg) + eps;
            rawCorr = sum(conj(measSeg) .* refSeg) / denom;
            if allowNegativeGain
                corrScore(ii) = abs(rawCorr);
            else
                corrScore(ii) = real(rawCorr);
            end
        end

        [~, bestIdx] = max(corrScore);
        delaySamples = delayCandidates(bestIdx);

    case 'manual'
        delaySamples = round(manualDelaySamples);
        delaySamples = max(min(delaySamples, N-2), -(N-2));

    case 'off'
        delaySamples = 0;

    otherwise
        error('Unknown alignMode: %s', alignMode);
end

if delaySamples >= 0
    y_bp_aligned = y_meas(1+delaySamples:end);
    x_bp_aligned = x_meas(1+delaySamples:end);
    y_fund_aligned = y_ref(1:end-delaySamples);
    x_fund_aligned = x_ref(1:end-delaySamples);
    t_aligned = t_eval(1:end-delaySamples);
else
    y_bp_aligned = y_meas(1:end+delaySamples);
    x_bp_aligned = x_meas(1:end+delaySamples);
    y_fund_aligned = y_ref(1-delaySamples:end);
    x_fund_aligned = x_ref(1-delaySamples:end);
    t_aligned = t_eval(1-delaySamples:end);
end

bp_iq_aligned = y_bp_aligned + 1j*x_bp_aligned;
fund_iq_aligned = y_fund_aligned + 1j*x_fund_aligned;

switch lower(gainMode)
    case 'adaptivecomplex'
        ampGain = sum(conj(bp_iq_aligned) .* fund_iq_aligned) / ...
            (sum(abs(bp_iq_aligned).^2) + eps);

    case 'adaptive'
        ampGain = real(sum(conj(bp_iq_aligned) .* fund_iq_aligned) / ...
            (sum(abs(bp_iq_aligned).^2) + eps));
        if ~allowNegativeGain
            ampGain = max(ampGain, 0);
        end

    case 'manual'
        ampGain = manualGain;

    case 'off'
        ampGain = 1.0;

    otherwise
        error('Unknown gainMode: %s', gainMode);
end

%% 结果

bp_iq_cal = ampGain * bp_iq_aligned;
y_bp_cal = real(bp_iq_cal);
x_bp_cal = imag(bp_iq_cal);

% numAlignedPlot = min(900, numel(t_aligned));
numAlignedPlot = min(30000, numel(t_aligned));
figure;
subplot(2, 1, 1);
plot(t_aligned(1:numAlignedPlot)*1e9, y_bp_cal(1:numAlignedPlot), ...
    'LineWidth', 1.2); hold on;
plot(t_aligned(1:numAlignedPlot)*1e9, y_fund_aligned(1:numAlignedPlot), ...
    '--', 'LineWidth', 1.2);
grid on;
xlabel('Time (ns)');
ylabel('Amplitude');
legend('Aligned measured I', 'Ideal I = A cos(phi)');
title('Aligned baseband I comparison');

subplot(2, 1, 2);
plot(t_aligned(1:numAlignedPlot)*1e9, x_bp_cal(1:numAlignedPlot), ...
    'LineWidth', 1.2); hold on;
plot(t_aligned(1:numAlignedPlot)*1e9, x_fund_aligned(1:numAlignedPlot), ...
    '--', 'LineWidth', 1.2);
grid on;
xlabel('Time (ns)');
ylabel('Amplitude');
legend('Aligned measured Q', 'Ideal Q = A sin(phi)');
title('Aligned baseband Q comparison');

err = y_bp_cal - y_fund_aligned;
rms_err = rms(err);
rms_iq_err = rms((y_bp_cal + 1j*x_bp_cal) - ...
    (y_fund_aligned + 1j*x_fund_aligned));
rms_ref = rms(y_fund_aligned + 1j*x_fund_aligned);

[evmPercent_demo, evmDB_demo] = calculate_evm( ...
    y_fund_aligned, x_fund_aligned, y_bp_cal, x_bp_cal);

fprintf('I-only RMS error = %.6f\n', rms_err);
fprintf('IQ RMS error = %.6f\n', rms_iq_err);
fprintf('Alignment delay = %d samples\n', delaySamples);
fprintf('IQ gain = %.6f %+.6fj, magnitude = %.6f, phase = %.3f deg\n', ...
    real(ampGain), imag(ampGain), abs(ampGain), angle(ampGain)*180/pi);
fprintf('IQ EVM error after down-conversion and FIR LPF = %.3f %%\n', evmPercent_demo);

%% EVM contribution diagnostics
% These numbers use the same style of integer-delay alignment and complex
% gain calibration. Use them to identify which stage dominates EVM.
[evmTxQuant, delayTxQuant, gainTxQuant] = iq_evm_with_calibration( ...
    z_ref_bb_eval, z_tx_command_bb_eval, maxDelaySamples);
[evmIdealFund, delayIdealFund, gainIdealFund] = iq_evm_with_calibration( ...
    z_ref_bb_eval, z_ideal_fund_bb_eval, maxDelaySamples);
[evmRefLpf, delayRefLpf, gainRefLpf] = iq_evm_with_calibration( ...
    z_ref_bb_eval, z_ref_lpf_eval, maxDelaySamples);
[evmRawBb, delayRawBb, gainRawBb] = iq_evm_with_calibration( ...
    z_ref_bb_eval, z_raw_bb_eval, maxDelaySamples);
[evmFirLpf, delayFirLpf, gainFirLpf] = iq_evm_with_calibration( ...
    z_ref_bb_eval, z_bp_bb_eval, maxDelaySamples);

refSpecWin = hann(N).';
ZrefSpec = fftshift(fft(z_ref_bb .* refSpecWin));
ZrefLpfSpec = fftshift(fft(z_ref_lpf .* refSpecWin));
ZrefSpec_dB = 20*log10(abs(ZrefSpec) / (max(abs(ZrefSpec)) + eps) + 1e-12);
ZrefLpfSpec_dB = 20*log10(abs(ZrefLpfSpec) / (max(abs(ZrefSpec)) + eps) + 1e-12);

figure;
plot(f_bb/1e6, ZrefSpec_dB, 'LineWidth', 1.2); hold on;
plot(f_bb/1e6, ZrefLpfSpec_dB, '--', 'LineWidth', 1.2);
grid on;
xlabel('Frequency (MHz)');
ylabel('Magnitude (dB, normalized to ideal baseband)');
legend('Ideal baseband A e^{j\phi}', 'Ideal baseband after same FIR LPF');
title('Ideal baseband spectrum before/after FIR LPF');
xlim([-basebandPlotSpan basebandPlotSpan] / 1e6);

fprintf('\nEVM stage diagnostics with delay/complex-gain calibration:\n');
fprintf('  Quantized TX command A*exp(jphi): %.3f %%  delay=%d  |gain|=%.6f  phase=%.3f deg\n', ...
    evmTxQuant, delayTxQuant, abs(gainTxQuant), angle(gainTxQuant)*180/pi);
fprintf('  Ideal RF fundamental -> baseband: %.3f %%  delay=%d  |gain|=%.6f  phase=%.3f deg\n', ...
    evmIdealFund, delayIdealFund, abs(gainIdealFund), angle(gainIdealFund)*180/pi);
fprintf('  Ideal baseband through same FIR LPF: %.3f %%  delay=%d  |gain|=%.6f  phase=%.3f deg\n', ...
    evmRefLpf, delayRefLpf, abs(gainRefLpf), angle(gainRefLpf)*180/pi);
fprintf('  Sign output after down-conversion, before LPF: %.3f %%  delay=%d  |gain|=%.6f  phase=%.3f deg\n', ...
    evmRawBb, delayRawBb, abs(gainRawBb), angle(gainRawBb)*180/pi);
fprintf('  Sign output after FIR LPF: %.3f %%  delay=%d  |gain|=%.6f  phase=%.3f deg\n', ...
    evmFirLpf, delayFirLpf, abs(gainFirLpf), angle(gainFirLpf)*180/pi);

%% Modulation-oriented symbol EVM
switch lower(signalMode)
    case 'ofdm64qam'
        % Remove CP, FFT, and calculate active-subcarrier EVM.
        ofdmEqMode = 'widelyLinear'; % 'common', 'perSubcarrier', or 'widelyLinear'

        [ofdmEvmPercent, ofdmEvmDb, ofdmEqGain, ofdmNumUsedSymbols, ...
            ofdmRefActive, ofdmRxActiveCal] = ofdm_subcarrier_evm( ...
            z_ref_bb, z_bp_bb, ofdmFftLen, cpLen, activeSubcarrierOffsets, ...
            guardSamples, ofdmEqMode);

        [ofdmRefLpfEvmPercent, ofdmRefLpfEvmDb, ofdmRefLpfEqGain] = ...
            ofdm_subcarrier_evm( ...
            z_ref_bb, z_ref_lpf, ofdmFftLen, cpLen, activeSubcarrierOffsets, ...
            guardSamples, ofdmEqMode);

        fprintf('\nOFDM frequency-domain active-subcarrier EVM:\n');
        fprintf('  Subcarrier spacing = %.3f MHz, occupied BW approx = %.3f MHz\n', ...
            ofdmSubcarrierSpacing/1e6, ofdmOccupiedBwApprox/1e6);
        fprintf('  Ideal baseband through same FIR LPF: %.3f %%  (%.2f dB)\n', ...
            ofdmRefLpfEvmPercent, ofdmRefLpfEvmDb);
        fprintf('  Sign output after FIR LPF: %.3f %%  (%.2f dB)\n', ...
            ofdmEvmPercent, ofdmEvmDb);
        fprintf('  OFDM symbols used = %d, active subcarriers = %d, equalizer = %s\n', ...
            ofdmNumUsedSymbols, numel(activeSubcarrierOffsets), ofdmEqMode);

        channelBwForAclr = ofdmOccupiedBwApprox;
        constellationRef = ofdmRefActive(:);
        constellationRx = ofdmRxActiveCal(:);
        constellationTitle = 'OFDM active-subcarrier constellation';

    case 'singlecarrier64qam'
        [scEvmPercent, scEvmDb, scEqGain, scNumUsedSymbols, ...
            scRefSym, scRxSymCal] = single_carrier_symbol_evm( ...
            z_ref_bb, z_bp_bb, scRrcPulse, scSps, scFilterDelay, guardSamples);

        [scRefLpfEvmPercent, scRefLpfEvmDb] = single_carrier_symbol_evm( ...
            z_ref_bb, z_ref_lpf, scRrcPulse, scSps, scFilterDelay, guardSamples);

        fprintf('\nSingle-carrier 64QAM symbol EVM after matched filtering:\n');
        fprintf('  BW mode = %s, requested BW = %.3f MHz\n', ...
            scBandwidthMode, scTargetOccupiedBw/1e6);
        fprintf('  Symbol rate = %.3f Msym/s, sps = %d, RRC beta = %.2f, actual occupied BW approx = %.3f MHz\n', ...
            scSymRate/1e6, scSps, scRrcBeta, scOccupiedBwApprox/1e6);
        fprintf('  Ideal baseband through same FIR LPF: %.3f %%  (%.2f dB)\n', ...
            scRefLpfEvmPercent, scRefLpfEvmDb);
        fprintf('  Sign output after FIR LPF: %.3f %%  (%.2f dB)\n', ...
            scEvmPercent, scEvmDb);
        fprintf('  Symbols used = %d, EQ gain magnitude = %.6f, phase = %.3f deg\n', ...
            scNumUsedSymbols, abs(scEqGain), angle(scEqGain)*180/pi);

        channelBwForAclr = scOccupiedBwApprox;
        constellationRef = scRefSym(:);
        constellationRx = scRxSymCal(:);
        constellationTitle = 'Single-carrier 64QAM constellation after matched filtering';

    otherwise
        error('Unknown signalMode: %s', signalMode);
end

z_dem_rf_eval = (yI(validIdx) + 1j*yQ(validIdx));
paprRefDb = papr_db(z_ref_bb_eval);
paprRefLpfDb = papr_db(z_ref_lpf_eval);
paprDemRfDb = papr_db(z_dem_rf_eval);
paprRxBbDb = papr_db(z_bp_bb_eval);

[aclrRefLowerDb, aclrRefUpperDb, aclrRefWorstDb] = ...
    aclr_db(z_ref_bb_eval, fs, channelBwForAclr);
[aclrRxLowerDb, aclrRxUpperDb, aclrRxWorstDb] = ...
    aclr_db(z_bp_bb_eval, fs, channelBwForAclr);

fprintf('\nPAPR diagnostics:\n');
fprintf('  Ideal baseband: %.3f dB\n', paprRefDb);
fprintf('  Ideal baseband after FIR LPF: %.3f dB\n', paprRefLpfDb);
fprintf('  DEM RF complex signal yI+j*yQ: %.3f dB\n', paprDemRfDb);
fprintf('  Received baseband after FIR LPF: %.3f dB\n', paprRxBbDb);

fprintf('\nACLR diagnostics, channel BW = %.3f MHz:\n', channelBwForAclr/1e6);
fprintf('  Ideal baseband: lower %.2f dB, upper %.2f dB, worst %.2f dB\n', ...
    aclrRefLowerDb, aclrRefUpperDb, aclrRefWorstDb);
fprintf('  Received baseband after FIR LPF: lower %.2f dB, upper %.2f dB, worst %.2f dB\n', ...
    aclrRxLowerDb, aclrRxUpperDb, aclrRxWorstDb);

figure;
plot(real(constellationRef), imag(constellationRef), 'o', ...
    'MarkerSize', 4); hold on;
plot(real(constellationRx), imag(constellationRx), '.', ...
    'MarkerSize', 8);
axis equal;
grid on;
xlabel('I');
ylabel('Q');
legend('Reference symbols', 'Measured symbols after EQ');
title(constellationTitle);

function [evmPercent, delaySamples, iqGain] = iq_evm_with_calibration(refIq, measIq, maxDelaySamples)
    refIq = refIq(:).';
    measIq = measIq(:).';
    n = min(numel(refIq), numel(measIq));
    refIq = refIq(1:n);
    measIq = measIq(1:n);

    maxDelaySamples = min(maxDelaySamples, n-2);
    delayCandidates = -maxDelaySamples:maxDelaySamples;
    corrScore = -inf(size(delayCandidates));

    for ii = 1:numel(delayCandidates)
        d = delayCandidates(ii);
        if d >= 0
            measSeg = measIq(1+d:end);
            refSeg = refIq(1:end-d);
        else
            measSeg = measIq(1:end+d);
            refSeg = refIq(1-d:end);
        end

        measSeg = measSeg - mean(measSeg);
        refSeg = refSeg - mean(refSeg);
        corrScore(ii) = abs(sum(conj(measSeg) .* refSeg)) / ...
            (norm(measSeg) * norm(refSeg) + eps);
    end

    [~, bestIdx] = max(corrScore);
    delaySamples = delayCandidates(bestIdx);

    if delaySamples >= 0
        measAligned = measIq(1+delaySamples:end);
        refAligned = refIq(1:end-delaySamples);
    else
        measAligned = measIq(1:end+delaySamples);
        refAligned = refIq(1-delaySamples:end);
    end

    iqGain = sum(conj(measAligned) .* refAligned) / ...
        (sum(abs(measAligned).^2) + eps);
    measCal = iqGain * measAligned;

    [evmPercent, ~] = calculate_evm( ...
        real(refAligned), imag(refAligned), real(measCal), imag(measCal));
end

function [evmPercent, evmDb, eqGain, numUsedSymbols, refActive, rxActiveCal] = ...
    ofdm_subcarrier_evm(refBb, rxBb, fftLen, cpLen, activeOffsets, ...
    guardSamples, eqMode)

    refBb = refBb(:).';
    rxBb = rxBb(:).';
    n = min(numel(refBb), numel(rxBb));
    refBb = refBb(1:n);
    rxBb = rxBb(1:n);

    symLen = fftLen + cpLen;
    numSymbols = floor(n / symLen);
    centerBin = fftLen/2 + 1;
    activeBins = centerBin + activeOffsets;

    refGrid = zeros(numel(activeBins), numSymbols);
    rxGrid = zeros(numel(activeBins), numSymbols);
    used = false(1, numSymbols);

    for k = 1:numSymbols
        symStart = (k-1)*symLen + 1;
        symEnd = symStart + symLen - 1;

        % Skip symbols touched by filtfilt/transient guard regions.
        if symStart <= guardSamples || symEnd > n - guardSamples
            continue;
        end

        dataIdx = symStart + cpLen + (0:fftLen-1);
        refX = fftshift(fft(refBb(dataIdx)) / sqrt(fftLen));
        rxX = fftshift(fft(rxBb(dataIdx)) / sqrt(fftLen));

        refGrid(:, k) = refX(activeBins).';
        rxGrid(:, k) = rxX(activeBins).';
        used(k) = true;
    end

    refActive = refGrid(:, used);
    rxActive = rxGrid(:, used);
    numUsedSymbols = nnz(used);
    if numUsedSymbols == 0
        error('No complete OFDM symbols remain after guardSamples removal.');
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

        case {'widelylinear', 'widely_linear', 'widely-linear', 'wl'}
            % Data-aided widely-linear one-tap equalizer:
            %   Xhat[k] = W1[k] * Y[k] + W2[k] * conj(Y[-k])
            % This targets frequency-mirrored image leakage from sign/alias
            % distortion when +/- active subcarriers are both present.
            rxActiveCal = zeros(size(rxActive));
            eqGain = zeros(numel(activeOffsets), 2); % columns: W1, W2

            for sc = 1:numel(activeOffsets)
                mirrorIdx = find(activeOffsets == -activeOffsets(sc), 1);
                yMain = rxActive(sc, :).';
                xTarget = refActive(sc, :).';

                if isempty(mirrorIdx)
                    w1 = sum(conj(yMain) .* xTarget) / ...
                        (sum(abs(yMain).^2) + eps);
                    eqGain(sc, :) = [w1, 0];
                    rxActiveCal(sc, :) = (w1 * yMain).';
                else
                    yImage = conj(rxActive(mirrorIdx, :).');
                    designMat = [yMain, yImage];
                    w = designMat \ xTarget;
                    eqGain(sc, :) = w.';
                    rxActiveCal(sc, :) = (designMat * w).';
                end
            end

        otherwise
            error('Unknown OFDM equalizer mode: %s', eqMode);
    end

    [evmPercent, evmDb] = calculate_evm( ...
        real(refActive(:)).', imag(refActive(:)).', ...
        real(rxActiveCal(:)).', imag(rxActiveCal(:)).');
end

function pulse = rrc_pulse(beta, spanSymbols, sps)
    tau = (-spanSymbols*sps/2:spanSymbols*sps/2) / sps;
    pulse = zeros(size(tau));

    for kk = 1:numel(tau)
        u = tau(kk);
        if abs(u) < 1e-12
            pulse(kk) = 1 + beta*(4/pi - 1);
        elseif abs(abs(4*beta*u) - 1) < 1e-10
            pulse(kk) = (beta/sqrt(2)) * ...
                ((1 + 2/pi)*sin(pi/(4*beta)) + ...
                (1 - 2/pi)*cos(pi/(4*beta)));
        else
            pulse(kk) = (sin(pi*u*(1-beta)) + ...
                4*beta*u*cos(pi*u*(1+beta))) / ...
                (pi*u*(1 - (4*beta*u)^2));
        end
    end

    pulse = pulse / sqrt(sum(abs(pulse).^2));
end

function [evmPercent, evmDb, eqGain, numUsedSymbols, refSym, rxSymCal] = ...
    single_carrier_symbol_evm(refBb, rxBb, rrcPulse, sps, filterDelay, guardSamples)

    refBb = refBb(:).';
    rxBb = rxBb(:).';
    n = min(numel(refBb), numel(rxBb));
    refBb = refBb(1:n);
    rxBb = rxBb(1:n);

    refMfFull = filter(rrcPulse, 1, refBb);
    rxMfFull = filter(rrcPulse, 1, rxBb);
    refMf = refMfFull(filterDelay+1:end);
    rxMf = rxMfFull(filterDelay+1:end);

    nMf = min(numel(refMf), numel(rxMf));
    firstSym = 1 + ceil(guardSamples / sps) * sps;
    lastSym = nMf - guardSamples;
    sampleIdx = firstSym:sps:lastSym;
    if numel(sampleIdx) < 10
        error('Too few single-carrier symbols remain after guardSamples removal.');
    end

    refSym = refMf(sampleIdx);
    rxSym = rxMf(sampleIdx);
    eqGain = sum(conj(rxSym) .* refSym) / (sum(abs(rxSym).^2) + eps);
    rxSymCal = eqGain * rxSym;
    numUsedSymbols = numel(sampleIdx);

    [evmPercent, evmDb] = calculate_evm( ...
        real(refSym), imag(refSym), real(rxSymCal), imag(rxSymCal));
end

function paprDb = papr_db(x)
    x = x(:);
    p = abs(x).^2;
    paprDb = 10*log10(max(p) / (mean(p) + eps) + eps);
end

function [lowerAclrDb, upperAclrDb, worstAclrDb] = aclr_db(x, fs, channelBw)
    x = x(:).';
    n = numel(x);
    win = hann(n).';
    X = fftshift(fft(x .* win));
    f = (-n/2:n/2-1) * fs / n;
    psdLike = abs(X).^2;

    mainMask = abs(f) <= channelBw/2;
    lowerAdjMask = (f >= -3*channelBw/2) & (f < -channelBw/2);
    upperAdjMask = (f > channelBw/2) & (f <= 3*channelBw/2);

    mainPower = sum(psdLike(mainMask)) + eps;
    lowerAdjPower = sum(psdLike(lowerAdjMask)) + eps;
    upperAdjPower = sum(psdLike(upperAdjMask)) + eps;

    lowerAclrDb = 10*log10(mainPower / lowerAdjPower);
    upperAclrDb = 10*log10(mainPower / upperAdjPower);
    worstAclrDb = min(lowerAclrDb, upperAclrDb);
end

function y = quantize_signed(x, width, frac)
    scale = 2^frac;
    qMin = -2^(width-1);
    qMax = 2^(width-1) - 1;
    q = round(x * scale);
    q = min(max(q, qMin), qMax);
    y = q / scale;
end

function y = quantize_unsigned(x, width, frac)
    scale = 2^frac;
    qMin = 0;
    qMax = 2^width - 1;
    q = round(x * scale);
    q = min(max(q, qMin), qMax);
    y = q / scale;
end

function alpha = arcsin_lut_quantized(A, addrBits, outFrac)
    % Approximate the RTL arcsin_lut behavior:
    % address = fractional A bits, output = arcsin(address/2^addrBits)
    % quantized to Q*.outFrac. A is kept below 1.0 because the RTL address
    % ignores the integer bit of Q2.8.
    A = min(max(A, 0), 1 - 2^-addrBits);
    addr = floor(A * 2^addrBits);
    x = addr / 2^addrBits;
    alpha = round(asin(x) * 2^outFrac) / 2^outFrac;
end

function [phase, actualFc] = phase_accum_quantized(fc, fs, N, frac)
    wrapQ = round(2*pi * 2^frac);
    omegaQ = round((2*pi*fc/fs) * 2^frac);
    phaseQ = mod((0:N-1) * omegaQ, wrapQ);
    phase = phaseQ / 2^frac;
    actualFc = omegaQ / wrapQ * fs;
end

function phaseQ = quantize_phase_mod(phase, frac)
    % Emulates taking the Q*.16 normalized phase down to Q*.8 before
    % sign_func_from_phase. The bit slice is a floor/truncation for the
    % nonnegative normalized phase.
    wrap = 2*pi;
    phaseNorm = mod(phase, wrap);
    phaseQ = floor(phaseNorm * 2^frac) / 2^frac;
end

function run_wifi_fc_ratio_sweep()
    %% Sweep fc/fs ratio to expose odd-harmonic fold-back EVM; high-ratio search
    fs = 1.0e9;
    wifiChannelBandwidthMHz = 20;   % 20 or 40. Use 20 MHz for lower-EVM high-ratio search.
    numOfdmSymbols = 64;
    txInputScale = 0.9;
    rng(1);

    switch wifiChannelBandwidthMHz
        case 20
            wifiNominalFs = 20e6;
            wifiFftLen = 64;
            wifiCpLen = 16;
            pilotSubcarrierOffsets = [-21 -7 7 21];
            dataSubcarrierOffsets = [-26:-22 -20:-8 -6:-1 1:6 8:20 22:26];
            pilotSymbols = [1 1 1 -1];
        case 40
            wifiNominalFs = 40e6;
            wifiFftLen = 128;
            wifiCpLen = 32;
            dataSubcarrierOffsets = [-54:-1 1:54];
            pilotSubcarrierOffsets = [];
            pilotSymbols = [];
        otherwise
            error('Unsupported wifiChannelBandwidthMHz=%g.', wifiChannelBandwidthMHz);
    end

    wifiOversample = fs / wifiNominalFs;
    if abs(wifiOversample - round(wifiOversample)) > 1e-9
        error('fs/wifiNominalFs must be integer. fs=%.6g, nominal Fs=%.6g.', fs, wifiNominalFs);
    end
    wifiOversample = round(wifiOversample);
    ofdmFftLen = wifiFftLen * wifiOversample;
    cpLen = wifiCpLen * wifiOversample;
    symLen = ofdmFftLen + cpLen;
    N = numOfdmSymbols * symLen;
    n = 0:N-1;
    t = n / fs;

    activeSubcarrierOffsets = sort([dataSubcarrierOffsets pilotSubcarrierOffsets]);
    activeSubcarrierOffsets = activeSubcarrierOffsets(:).';
    numDataSubcarriers = numel(dataSubcarrierOffsets);
    numPilotSubcarriers = numel(pilotSubcarrierOffsets);
    ofdmSubcarrierSpacing = fs / ofdmFftLen;
    ofdmOccupiedBwApprox = (max(activeSubcarrierOffsets) - min(activeSubcarrierOffsets) + 1) * ofdmSubcarrierSpacing;

    centerBin = ofdmFftLen/2 + 1;
    ofdmBaseband = zeros(1, N);
    for k = 1:numOfdmSymbols
        iIdx = randi([0 7], 1, numDataSubcarriers);
        qIdx = randi([0 7], 1, numDataSubcarriers);
        qam64Symbols = ((2*iIdx - 7) + 1j*(2*qIdx - 7)) / sqrt(42);

        Xshift = zeros(1, ofdmFftLen);
        Xshift(centerBin + dataSubcarrierOffsets) = qam64Symbols;
        if numPilotSubcarriers > 0
            Xshift(centerBin + pilotSubcarrierOffsets) = pilotSymbols;
        end
        xNoCp = ifft(ifftshift(Xshift)) * sqrt(ofdmFftLen);
        xWithCp = [xNoCp(end-cpLen+1:end), xNoCp];
        ofdmBaseband((k-1)*symLen + (1:symLen)) = xWithCp;
    end
    ofdmBaseband = ofdmBaseband / max(abs(ofdmBaseband) + eps);
    z_ref_bb = txInputScale * ofdmBaseband;

    qtx.inputIqWidth = 10;
    qtx.inputIqFrac = 8;
    qtx.cordicAmpWidth = 10;
    qtx.cordicAmpFrac = 8;
    qtx.cordicPhaseWidth = 19;
    qtx.cordicPhaseFrac = 16;
    qtx.arcsinAddrBits = 8;
    qtx.arcsinOutFrac = 8;
    qtx.modPhaseFrac = 16;
    qtx.signPhaseFrac = 8;

    z_cordic_in = quantize_signed(real(z_ref_bb), qtx.inputIqWidth, qtx.inputIqFrac) + ...
        1j * quantize_signed(imag(z_ref_bb), qtx.inputIqWidth, qtx.inputIqFrac);
    A = quantize_unsigned(abs(z_cordic_in), qtx.cordicAmpWidth, qtx.cordicAmpFrac);
    A = min(max(A, 0), 1);
    phi = quantize_signed(angle(z_cordic_in), qtx.cordicPhaseWidth, qtx.cordicPhaseFrac);
    alpha = arcsin_lut_quantized(A, qtx.arcsinAddrBits, qtx.arcsinOutFrac);
    z_tx_command_bb = A .* exp(1j*phi);

    filterMode = 'fir1Hamming';
    lpfCutoff = wifiChannelBandwidthMHz * 1e6;
    lpfOrder = 512;
    guardSamples = 5*lpfOrder;
    lpfCoeff = fir1(lpfOrder, lpfCutoff/(fs/2), 'low', hamming(lpfOrder+1));

    txBpfEnable = true;
    txBpfCutoffFactor = 2.0;
    txBpfOrder = lpfOrder;
    ofdmEqMode = 'widelyLinear';
    maxDelaySamples = 200;
    sgn = @(x) 2*(x >= 0) - 1;

    fsOverFcVec = [9:0.002:10];
    fsOverFcVec = unique(round(fsOverFcVec, 6));
    fcVec = fs ./ fsOverFcVec;
    numSweep = numel(fcVec);

    result = table('Size', [numSweep 14], ...
        'VariableTypes', {'double','double','double','double','double','double','double','double','double','double','double','double','double','double'}, ...
        'VariableNames', {'fs_Hz','fc_target_Hz','fc_actual_Hz','fs_over_fc_target','fs_over_fc_actual', ...
        'ofdm_evm_pct','ofdm_evm_dB','time_fir_evm_pct','ref_lpf_ofdm_evm_pct', ...
        'tx_bpf_cutoff_Hz','alias_min_dist_Hz','alias_min_dist_norm_fc','alias_harmonic','nco_error_Hz'});

    fprintf('\nfc/fs sweep for odd-harmonic fold-back:\n');
    fprintf('  fs = %.3f GHz, WiFi channel = %.0f MHz, occupied BW approx = %.3f MHz\n', ...
        fs/1e9, wifiChannelBandwidthMHz, ofdmOccupiedBwApprox/1e6);
    fprintf('  FFT/CP = %d/%d, symbols = %d, LPF cutoff = %.3f MHz, order = %d\n', ...
        ofdmFftLen, cpLen, numOfdmSymbols, lpfCutoff/1e6, lpfOrder);

    for ii = 1:numSweep
        fc = fcVec(ii);
        [carrierPhase, txNcoActualFc] = phase_accum_quantized(fc, fs, N, qtx.modPhaseFrac);
        theta = carrierPhase + phi;
        phasePlus = quantize_phase_mod(theta + alpha, qtx.signPhaseFrac);
        phaseMinus = quantize_phase_mod(theta - alpha, qtx.signPhaseFrac);

        yI = 0.5 * (sgn(sin(phasePlus)) - sgn(sin(phaseMinus)));
        yQ = -0.5 * (sgn(cos(phasePlus)) - sgn(cos(phaseMinus)));
        z_tx_if = yI + 1j*yQ;

        txBpfCutoff = min(txBpfCutoffFactor * ofdmOccupiedBwApprox, 0.25*(2*txNcoActualFc));
        if txBpfEnable
            txBpfCoeff = fir1(txBpfOrder, txBpfCutoff/(fs/2), 'low', hamming(txBpfOrder+1));
            z_tx_if_bb = z_tx_if .* exp(-1j*carrierPhase);
            z_tx_if = filtfilt(txBpfCoeff, 1, z_tx_if_bb) .* exp(1j*carrierPhase);
        end

        z_raw_bb = z_tx_if .* exp(-1j*carrierPhase);
        z_bp_bb = filtfilt(lpfCoeff, 1, z_raw_bb);
        z_ref_lpf = filtfilt(lpfCoeff, 1, z_ref_bb);

        [ofdmEvmPercent, ofdmEvmDb] = ofdm_subcarrier_evm( ...
            z_ref_bb, z_bp_bb, ofdmFftLen, cpLen, activeSubcarrierOffsets, guardSamples, ofdmEqMode);
        [refLpfOfdmEvmPercent, ~] = ofdm_subcarrier_evm( ...
            z_ref_bb, z_ref_lpf, ofdmFftLen, cpLen, activeSubcarrierOffsets, guardSamples, ofdmEqMode);
        [timeFirEvmPercent, ~, ~] = iq_evm_with_calibration( ...
            z_ref_bb(1+guardSamples:end-guardSamples), z_bp_bb(1+guardSamples:end-guardSamples), maxDelaySamples);

        [aliasMinDistHz, aliasMinDistNorm, aliasHarmonic] = odd_harmonic_alias_distance(txNcoActualFc, fs, 63);

        result.fs_Hz(ii) = fs;
        result.fc_target_Hz(ii) = fc;
        result.fc_actual_Hz(ii) = txNcoActualFc;
        result.fs_over_fc_target(ii) = fs / fc;
        result.fs_over_fc_actual(ii) = fs / txNcoActualFc;
        result.ofdm_evm_pct(ii) = ofdmEvmPercent;
        result.ofdm_evm_dB(ii) = ofdmEvmDb;
        result.time_fir_evm_pct(ii) = timeFirEvmPercent;
        result.ref_lpf_ofdm_evm_pct(ii) = refLpfOfdmEvmPercent;
        result.tx_bpf_cutoff_Hz(ii) = txBpfCutoff;
        result.alias_min_dist_Hz(ii) = aliasMinDistHz;
        result.alias_min_dist_norm_fc(ii) = aliasMinDistNorm;
        result.alias_harmonic(ii) = aliasHarmonic;
        result.nco_error_Hz(ii) = txNcoActualFc - fc;

        if mod(ii, max(1, floor(numSweep/20))) == 0 || ii == 1 || ii == numSweep
            fprintf('  %3d/%3d: fs/fc=%.4f, fc=%.3f MHz, OFDM EVM=%.3f %%, alias h=%d dist=%.3f MHz\n', ...
                ii, numSweep, fs/txNcoActualFc, txNcoActualFc/1e6, ofdmEvmPercent, aliasHarmonic, aliasMinDistHz/1e6);
        end
    end

    result = sortrows(result, 'fs_over_fc_actual');
    [~, bestOrder] = sort(result.ofdm_evm_pct, 'ascend');
    [~, worstOrder] = sort(result.ofdm_evm_pct, 'descend');

    outDir = fileparts(mfilename('fullpath'));
    csvPath = fullfile(outDir, 'wifi_fc_ratio_sweep_results.csv');
    txtPath = fullfile(outDir, 'wifi_fc_ratio_sweep_summary.txt');
    pngPath = fullfile(outDir, 'wifi_fc_ratio_sweep_evm.png');
    writetable(result, csvPath);

    fid = fopen(txtPath, 'w');
    fprintf(fid, 'WiFi fc/fs ratio sweep\n');
    fprintf(fid, 'fs = %.6f GHz\n', fs/1e9);
    fprintf(fid, 'WiFi channel = %.0f MHz\n', wifiChannelBandwidthMHz);
    fprintf(fid, 'Occupied BW approx = %.6f MHz\n', ofdmOccupiedBwApprox/1e6);
    fprintf(fid, 'LPF cutoff = %.6f MHz, order = %d\n', lpfCutoff/1e6, lpfOrder);
    fprintf(fid, 'Symbols = %d, FFT/CP = %d/%d\n\n', numOfdmSymbols, ofdmFftLen, cpLen);

    fprintf(fid, 'Best 12 by OFDM EVM:\n');
    for kk = 1:min(12, numel(bestOrder))
        r = result(bestOrder(kk), :);
        fprintf(fid, '  fs/fc=%8.4f  fc=%9.3f MHz  EVM=%7.3f %%  alias h=%2.0f dist=%8.3f MHz  BPF=%7.3f MHz\n', ...
            r.fs_over_fc_actual, r.fc_actual_Hz/1e6, r.ofdm_evm_pct, r.alias_harmonic, ...
            r.alias_min_dist_Hz/1e6, r.tx_bpf_cutoff_Hz/1e6);
    end

    fprintf(fid, '\nWorst 12 by OFDM EVM:\n');
    for kk = 1:min(12, numel(worstOrder))
        r = result(worstOrder(kk), :);
        fprintf(fid, '  fs/fc=%8.4f  fc=%9.3f MHz  EVM=%7.3f %%  alias h=%2.0f dist=%8.3f MHz  BPF=%7.3f MHz\n', ...
            r.fs_over_fc_actual, r.fc_actual_Hz/1e6, r.ofdm_evm_pct, r.alias_harmonic, ...
            r.alias_min_dist_Hz/1e6, r.tx_bpf_cutoff_Hz/1e6);
    end
    fclose(fid);

    fprintf('\nBest 12 by OFDM EVM:\n');
    disp(result(bestOrder(1:min(12, numel(bestOrder))), ...
        {'fs_over_fc_actual','fc_actual_Hz','ofdm_evm_pct','alias_harmonic','alias_min_dist_Hz','tx_bpf_cutoff_Hz'}));
    fprintf('\nWorst 12 by OFDM EVM:\n');
    disp(result(worstOrder(1:min(12, numel(worstOrder))), ...
        {'fs_over_fc_actual','fc_actual_Hz','ofdm_evm_pct','alias_harmonic','alias_min_dist_Hz','tx_bpf_cutoff_Hz'}));

    figure;
    yyaxis left;
    plot(result.fs_over_fc_actual, result.ofdm_evm_pct, '-o', 'LineWidth', 1.2, 'MarkerSize', 3);
    ylabel('OFDM active-subcarrier EVM (%)');
    yyaxis right;
    plot(result.fs_over_fc_actual, result.alias_min_dist_Hz/1e6, '--', 'LineWidth', 1.2);
    ylabel('Nearest odd-harmonic alias distance to fc (MHz)');
    grid on;
    xlabel('fs / fc');
    title(sprintf('WiFi %.0f MHz OFDM EVM vs carrier ratio, fs = %.1f GHz', wifiChannelBandwidthMHz, fs/1e9));
    xline(10, ':', '10fc');
    xline(12, ':', '12fc');
    xline(14, ':', '14fc');
    xline(16, ':', '16fc');
    exportgraphics(gcf, pngPath, 'Resolution', 200);

    fprintf('\nSaved sweep CSV: %s\n', csvPath);
    fprintf('Saved sweep summary: %s\n', txtPath);
    fprintf('Saved sweep plot: %s\n', pngPath);
end

function [minDistHz, minDistNormFc, bestHarmonic] = odd_harmonic_alias_distance(fc, fs, maxOddHarmonic)
    harmonics = 3:2:maxOddHarmonic;
    aliasFreq = abs(mod(harmonics*fc + fs/2, fs) - fs/2);
    distHz = abs(aliasFreq - fc);
    [minDistHz, idx] = min(distHz);
    bestHarmonic = harmonics(idx);
    minDistNormFc = minDistHz / fc;
end








