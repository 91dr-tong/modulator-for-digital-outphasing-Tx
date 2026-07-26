clearvars -except channelBandwidthMHz receiverLpfCutoffMHz activeSubcarrierCount;
clc;

%% RTL transmitter output EVM against the exact RTL input files
% Main measurement path:
%   qam_input_i/q.txt -> RTL -> tx_output_stream.csv
%   tx_output_stream.csv -> ideal digital down-conversion -> FIR LPF
%   filtered baseband -> delay/gain match -> EVM vs the same input baseband
%
% The reference baseband is generated from the same input files using the
% same 3x interpolation arithmetic as the RTL upsampler.

inputIFile = 'qam_input_i.txt';
inputQFile = 'qam_input_q.txt';
rtlOutputFile = newest_existing_file( ...
    {'tx_output_stream.csv', 'tx_output_stream_signfix.csv'}, ...
    'tx_output_stream.csv');
rtlStageFile = newest_existing_file( ...
    {'rtl_stage_stream.csv', 'rtl_stage_stream_signfix.csv'}, ...
    'rtl_stage_stream.csv');

% RTL I/Q samples are logic signed [9:0] with the binary point after bit 8.
% In other words: stored_integer / 2^8, range [-2, 2).  Some texts call this
% signed Q2.8 when the sign bit is counted as an integer bit, or signed Q1.8
% when it is not.  The important RTL match is width=10 and frac=8.
inputWidth = 10;
inputFrac = 8;
cordicFracPhase = 16;
arcsinFrac = 8;
omegaIdealQ = 43236;        % Effective carrier omega, Q*.16, fc ~= 105 MHz at fs_out = 1 GHz
zeroTailSamples = 4096;     % Matches OUTPUT_ZERO_TAIL_SAMPLES
fsOut = 1e9;
fsIn = fsOut / 3;
if exist('channelBandwidthMHz', 'var') ~= 1
    channelBandwidthMHz = 20;
end
if exist('activeSubcarrierCount', 'var') ~= 1
    activeSubcarrierCount = [];
end
if exist('receiverLpfCutoffMHz', 'var') ~= 1
    receiverLpfCutoffMHz = 50;
end

% These are not I/Q signal formats.  They are the RTL interpolation
% coefficient integers used as 85/2^8 and 171/2^8 before the arithmetic shift.
interpCoeff1 = 85;
interpCoeff2 = 171;
interpFrac = 8;

maxDelaySamples = 2000;
minComparePoints = 100;

% Receiver-side ideal processing.  The low-pass cutoff must be below the
% first image after down-conversion, which appears at 2*fc.  Use an ideal
% FFT brick-wall filter as the main setting so the first question is whether
% any physically allowed receiver bandwidth can preserve the reference.
mainFilterKind = 'idealfft';       % 'idealfft' or 'fir1hamming'
lpfOrderRequested = 256;
lpfCutoffImageFraction = [];
filterGuardFactor = 4;
idealFilterGuardSamples = 256;
cordicGuardSamples = 32;

%% Read the exact fixed-point input used by the RTL testbench
[iInt, iReal] = read_signed_hex_q(inputIFile, inputWidth, inputFrac);
[qInt, qReal] = read_signed_hex_q(inputQFile, inputWidth, inputFrac);

if numel(iInt) ~= numel(qInt)
    error('Input I/Q lengths differ: I=%d, Q=%d.', numel(iInt), numel(qInt));
end

payloadInputSamples = numel(iInt);
inputBaseband = iReal + 1j*qReal;
[zeroRunStart, zeroRunLength] = longest_zero_run(iInt, qInt);

%% Build the reference stream using the same 3x RTL upsample arithmetic
iUpsInt = rtl_upsample3_int(iInt, zeroTailSamples, interpCoeff1, interpCoeff2, interpFrac);
qUpsInt = rtl_upsample3_int(qInt, zeroTailSamples, interpCoeff1, interpCoeff2, interpFrac);

iUps = double(iUpsInt) / 2^inputFrac;
qUps = double(qUpsInt) / 2^inputFrac;
refBaseband = iUps + 1j*qUps;
refLen = numel(refBaseband);

%% Read RTL DEM output stream produced by tb_top_digitaltx.sv
rtl = readtable(rtlOutputFile);
rtlYI = double(rtl.yI(:));
rtlYQ = double(rtl.yQ(:));
rtlDem = rtlYI + 1j*rtlYQ;
rtlLen = numel(rtlDem);

%% Read RTL stage probes for per-stage EVM attribution
stage = readtable(rtlStageFile);
stageLen = height(stage);
cordicIn = (double(stage.cordic_in_i(:)) + 1j*double(stage.cordic_in_q(:))) / 2^inputFrac;
cordicOutValid = logical(stage.cordic_out_valid(:));
cordicOutBb = reconstruct_baseband_from_phase_arcsin( ...
    double(stage.cordic_phi(:)), double(stage.cordic_arcsin(:)), ...
    cordicFracPhase, arcsinFrac);

modInValid = logical(stage.mod_in_valid(:));
modRefBb = reconstruct_baseband_from_phase_arcsin( ...
    double(stage.mod_phi(:)), double(stage.mod_arcsin(:)), ...
    cordicFracPhase, arcsinFrac);

%% Sanity-check that the MATLAB input stream matches the RTL upsampler output
rtlUpsI = read_numeric_column_if_exists('upsampled_i.txt');
rtlUpsQ = read_numeric_column_if_exists('upsampled_q.txt');
upsamplerText = '';
if ~isempty(rtlUpsI) && ~isempty(rtlUpsQ)
    [upsDelayI, iRefUpsAligned, iRtlUpsAligned] = ...
        align_scalar_by_correlation(double(iUpsInt), double(rtlUpsI), maxDelaySamples);
    [upsDelayQ, qRefUpsAligned, qRtlUpsAligned] = ...
        align_scalar_by_correlation(double(qUpsInt), double(rtlUpsQ), maxDelaySamples);

    upsCompareCount = min([numel(iRefUpsAligned), numel(qRefUpsAligned), 3*payloadInputSamples]);
    upsErrI = iRtlUpsAligned(1:upsCompareCount) - iRefUpsAligned(1:upsCompareCount);
    upsErrQ = qRtlUpsAligned(1:upsCompareCount) - qRefUpsAligned(1:upsCompareCount);
    upsamplerText = sprintf([ ...
        'Upsampler I delay samples     : %d, max abs int error = %.0f\n' ...
        'Upsampler Q delay samples     : %d, max abs int error = %.0f\n'], ...
        upsDelayI, max(abs(upsErrI)), upsDelayQ, max(abs(upsErrQ)));
end

%% Ideal receiver processing: down-convert and FIR low-pass filter
carrierOmega = omegaIdealQ / 2^cordicFracPhase;
carrierCyclesPerSample = carrierOmega / (2*pi);
imageCyclesPerSample = 2 * carrierCyclesPerSample;
lpfCutoffCyclesPerSample = receiverLpfCutoffMHz * 1e6 / fsOut;
lpfCutoffNormToNyquist = min(0.98, 2*lpfCutoffCyclesPerSample);

commonLen = min(refLen, rtlLen);
lpfOrder = min(lpfOrderRequested, floor((commonLen - 1) / 3) - 1);
lpfOrder = max(32, 2*floor(lpfOrder/2));  % fir1 order should be even here

if lpfCutoffNormToNyquist <= 0 || lpfCutoffNormToNyquist >= 1
    error('Invalid LPF cutoff %.6f normalized to Nyquist.', lpfCutoffNormToNyquist);
end

nRtl = (0:rtlLen-1).';
rtlMixedBb = rtlDem .* exp(-1j * carrierOmega * nRtl);
[rtlRxBb, mainFilterInfo] = apply_receiver_filter( ...
    rtlMixedBb, mainFilterKind, lpfCutoffCyclesPerSample, ...
    lpfOrder, filterGuardFactor, idealFilterGuardSamples);
[refBasebandLpf, ~] = apply_receiver_filter( ...
    refBaseband, mainFilterKind, lpfCutoffCyclesPerSample, ...
    lpfOrder, filterGuardFactor, idealFilterGuardSamples);
guardSamples = mainFilterInfo.guardSamples;
lpfOrder = mainFilterInfo.order;

%% Stage 1 diagnostic: CORDIC input vs CORDIC output reconstructed baseband
stageActiveThreshold = active_threshold(cordicIn, inputFrac);
[cordicStageEvm, cordicStageDelay, cordicStageGain, ...
    cordicStageCount, cordicStageData] = stage_evm_with_valid_masks( ...
    cordicIn, cordicOutBb, true(size(cordicIn)), cordicOutValid, ...
    cordicGuardSamples, stageActiveThreshold, maxDelaySamples);

cordicGuardSweep = run_cordic_guard_sweep( ...
    cordicIn, cordicOutBb, cordicOutValid, stageActiveThreshold, ...
    min(maxDelaySamples, 300));
writetable(cordicGuardSweep, 'rtl_cordic_guard_sweep.csv');

cordicQuantSweep = run_cordic_quantization_sweep( ...
    cordicIn, stageActiveThreshold, cordicGuardSamples);
writetable(cordicQuantSweep, 'rtl_cordic_quantization_sweep.csv');
currentCordicQuantMask = (cordicQuantSweep.phase_frac_bits == cordicFracPhase) & ...
    (cordicQuantSweep.arcsin_frac_bits == arcsinFrac);
currentCordicQuantEvm = cordicQuantSweep.quantized_phi_arcsin_evm_percent(currentCordicQuantMask);
[bestCordicQuantEvm, bestCordicQuantIdx] = ...
    min(cordicQuantSweep.quantized_phi_arcsin_evm_percent);
bestCordicQuant = cordicQuantSweep(bestCordicQuantIdx, :);

cordicStageTable = table( ...
    cordicStageData.refIdx(:), cordicStageData.measIdx(:), ...
    real(cordicStageData.ref(:)), imag(cordicStageData.ref(:)), ...
    real(cordicStageData.meas(:)), imag(cordicStageData.meas(:)), ...
    real(cordicStageData.measCal(:)), imag(cordicStageData.measCal(:)), ...
    abs(cordicStageData.measCal(:) - cordicStageData.ref(:)), ...
    'VariableNames', { ...
    'cordic_in_idx', 'cordic_out_idx', ...
    'cordic_in_i', 'cordic_in_q', ...
    'cordic_recon_i', 'cordic_recon_q', ...
    'cordic_recon_cal_i', 'cordic_recon_cal_q', ...
    'abs_error_cal'});
writetable(cordicStageTable, 'rtl_cordic_stage_aligned_compare.csv');

%% Stage 2 diagnostic: modulator output after receiver LPF vs modulator input
commonStageLen = min([stageLen, rtlLen, numel(rtlRxBb)]);
modRefBbStage = modRefBb(1:commonStageLen);
modRefValidStage = modInValid(1:commonStageLen);
rtlRxBbStage = rtlRxBb(1:commonStageLen);
modRefLpfStage = apply_receiver_filter( ...
    modRefBbStage, mainFilterKind, lpfCutoffCyclesPerSample, ...
    lpfOrder, filterGuardFactor, idealFilterGuardSamples);

modActiveThreshold = active_threshold(modRefBbStage, inputFrac);
[modStageEvm, modStageDelay, modStageGain, ...
    modStageCount, modStageData] = stage_evm_with_valid_masks( ...
    modRefBbStage, rtlRxBbStage, modRefValidStage, true(size(rtlRxBbStage)), ...
    guardSamples, modActiveThreshold, maxDelaySamples);

[modStageSameLpfEvm, modStageSameLpfDelay, modStageSameLpfGain, ...
    modStageSameLpfCount, ~] = stage_evm_with_valid_masks( ...
    modRefLpfStage, rtlRxBbStage, modRefValidStage, true(size(rtlRxBbStage)), ...
    guardSamples, active_threshold(modRefLpfStage, inputFrac), maxDelaySamples);

[modRefFilterOnlyEvm, modRefFilterOnlyDelay, modRefFilterOnlyGain, ...
    modRefFilterOnlyCount, ~] = stage_evm_with_valid_masks( ...
    modRefBbStage, modRefLpfStage, modRefValidStage, modRefValidStage, ...
    guardSamples, modActiveThreshold, maxDelaySamples);

filterSweep = run_receiver_filter_sweep( ...
    modRefBbStage, modRefValidStage, rtlMixedBb(1:commonStageLen), ...
    imageCyclesPerSample, fsOut, inputFrac, min(maxDelaySamples, 300), ...
    filterGuardFactor, idealFilterGuardSamples);
writetable(filterSweep, 'rtl_receiver_filter_sweep.csv');
[~, bestFilterOnlyIdx] = min(filterSweep.mod_input_filter_only_evm_percent);
[~, bestSameLpfIdx] = min(filterSweep.modulator_vs_same_lpf_ref_evm_percent);
bestFilterOnly = filterSweep(bestFilterOnlyIdx, :);
bestSameLpf = filterSweep(bestSameLpfIdx, :);

modStageTable = table( ...
    modStageData.refIdx(:), modStageData.measIdx(:), ...
    real(modStageData.ref(:)), imag(modStageData.ref(:)), ...
    real(modStageData.meas(:)), imag(modStageData.meas(:)), ...
    real(modStageData.measCal(:)), imag(modStageData.measCal(:)), ...
    abs(modStageData.measCal(:) - modStageData.ref(:)), ...
    'VariableNames', { ...
    'mod_in_idx', 'rtl_rx_idx', ...
    'mod_ref_i', 'mod_ref_q', ...
    'rtl_rx_bb_i', 'rtl_rx_bb_q', ...
    'rtl_rx_bb_cal_i', 'rtl_rx_bb_cal_q', ...
    'abs_error_cal'});
writetable(modStageTable, 'rtl_modulator_stage_aligned_compare.csv');

%% Align filtered RTL baseband to the same-input reference
[delaySamples, refAligned, rtlAligned, refIdxAligned, rtlIdxAligned] = ...
    align_by_correlation(refBaseband, rtlRxBb, maxDelaySamples);

refLpfAligned = refBasebandLpf(refIdxAligned + 1);

activeThreshold = max(0.5 / 2^inputFrac, 1e-4 * max(abs(refBaseband)));
activeMask = abs(refAligned) > activeThreshold;
edgeMask = (refIdxAligned >= guardSamples) & ...
           (refIdxAligned < refLen - guardSamples) & ...
           (rtlIdxAligned >= guardSamples) & ...
           (rtlIdxAligned < rtlLen - guardSamples);

compareMask = activeMask & edgeMask;
guardUsed = guardSamples;
if nnz(compareMask) < minComparePoints
    guardUsed = min(128, floor(min(refLen, rtlLen) / 20));
    edgeMask = (refIdxAligned >= guardUsed) & ...
               (refIdxAligned < refLen - guardUsed) & ...
               (rtlIdxAligned >= guardUsed) & ...
               (rtlIdxAligned < rtlLen - guardUsed);
    compareMask = activeMask & edgeMask;
end

if nnz(compareMask) < minComparePoints
    compareMask = activeMask;
    guardUsed = 0;
end

if nnz(compareMask) < minComparePoints
    error('Too few active comparison points remain after alignment.');
end

refCmp = refAligned(compareMask);
refLpfCmp = refLpfAligned(compareMask);
rtlCmp = rtlAligned(compareMask);
refIdxCmp = refIdxAligned(compareMask);
rtlIdxCmp = rtlIdxAligned(compareMask);

[evmVsInputNoGain, ~] = evm_percent(refCmp, rtlCmp);
[evmVsInputCal, gainVsInput, rtlCalVsInput] = evm_with_complex_gain(refCmp, rtlCmp);
[evmVsInputLpfCal, gainVsInputLpf, rtlCalVsInputLpf] = ...
    evm_with_complex_gain(refLpfCmp, rtlCmp);
[evmFilterOnly, gainFilterOnly, refLpfCal] = ...
    evm_with_complex_gain(refCmp, refLpfCmp);

%% OFDM demodulation EVM: remove CP, FFT, compare active subcarriers
payloadOutputSamples = 3 * payloadInputSamples;
[ofdmRefAlignedFsOut, ofdmRtlAlignedFsOut, ofdmRefIdxFsOut, ~] = ...
    slice_for_delay(refBaseband, rtlRxBb, delaySamples);
ofdmPayloadMask = ofdmRefIdxFsOut < payloadOutputSamples;
ofdmRefAlignedFsOut = ofdmRefAlignedFsOut(ofdmPayloadMask);
ofdmRtlAlignedFsOut = ofdmRtlAlignedFsOut(ofdmPayloadMask);
ofdmRefLpfAlignedFsOut = refBasebandLpf(ofdmRefIdxFsOut(ofdmPayloadMask) + 1);

ofdmGuardFsOut = guardUsed;
ofdmCommon = run_wifi_ofdm_evm( ...
    ofdmRefAlignedFsOut, ofdmRtlAlignedFsOut, fsOut, channelBandwidthMHz, ...
    activeSubcarrierCount, ofdmGuardFsOut, 'common');
ofdmPerSubcarrier = run_wifi_ofdm_evm( ...
    ofdmRefAlignedFsOut, ofdmRtlAlignedFsOut, fsOut, channelBandwidthMHz, ...
    activeSubcarrierCount, ofdmGuardFsOut, 'perSubcarrier');
ofdmRefLpfPerSubcarrier = run_wifi_ofdm_evm( ...
    ofdmRefAlignedFsOut, ofdmRefLpfAlignedFsOut, fsOut, channelBandwidthMHz, ...
    activeSubcarrierCount, ofdmGuardFsOut, 'perSubcarrier');

ofdmSummaryTable = table( ...
    channelBandwidthMHz, ofdmPerSubcarrier.nominalFs/1e6, ...
    ofdmPerSubcarrier.fftLen, ofdmPerSubcarrier.cpLen, ...
    ofdmPerSubcarrier.numActiveSubcarriers, ...
    ofdmPerSubcarrier.subcarrierSpacingHz/1e3, ...
    ofdmPerSubcarrier.downsampleFactor, ...
    ofdmPerSubcarrier.bestOffsetSamples, ...
    ofdmPerSubcarrier.numUsedSymbols, ...
    ofdmCommon.evmPercent, ofdmCommon.evmDb, ...
    ofdmPerSubcarrier.evmPercent, ofdmPerSubcarrier.evmDb, ...
    ofdmRefLpfPerSubcarrier.evmPercent, ofdmRefLpfPerSubcarrier.evmDb, ...
    'VariableNames', { ...
    'channel_bandwidth_mhz', 'nominal_fs_mhz', ...
    'fft_len', 'cp_len', 'active_subcarriers', ...
    'subcarrier_spacing_khz', 'downsample_factor', ...
    'best_symbol_offset_samples', 'used_ofdm_symbols', ...
    'rtl_common_eq_evm_percent', 'rtl_common_eq_evm_db', ...
    'rtl_per_subcarrier_eq_evm_percent', 'rtl_per_subcarrier_eq_evm_db', ...
    'ref_lpf_per_subcarrier_evm_percent', 'ref_lpf_per_subcarrier_evm_db'});
writetable(ofdmSummaryTable, 'rtl_ofdm_evm_summary.csv');

ofdmActiveTable = table( ...
    real(ofdmPerSubcarrier.refActive(:)), imag(ofdmPerSubcarrier.refActive(:)), ...
    real(ofdmPerSubcarrier.rxActiveCal(:)), imag(ofdmPerSubcarrier.rxActiveCal(:)), ...
    abs(ofdmPerSubcarrier.rxActiveCal(:) - ofdmPerSubcarrier.refActive(:)), ...
    'VariableNames', { ...
    'ref_active_i', 'ref_active_q', ...
    'rtl_active_eq_i', 'rtl_active_eq_q', 'abs_error'});
writetable(ofdmActiveTable, 'rtl_ofdm_active_subcarrier_compare.csv');

ofdmText = sprintf([ ...
    'OFDM demod EVM mode           : remove CP, FFT, active subcarriers only\n' ...
    'OFDM nominal Fs               : %.6f MHz\n' ...
    'OFDM FFT/CP/active            : %d / %d / %d\n' ...
    'OFDM subcarrier spacing       : %.6f kHz\n' ...
    'OFDM downsample factor        : %d\n' ...
    'OFDM best symbol offset       : %d nominal-rate samples\n' ...
    'OFDM symbols used             : %d\n' ...
    'OFDM ref-LPF EVM, per-subcar. : %.6f %% (%.2f dB)\n' ...
    'OFDM RTL EVM, common EQ       : %.6f %% (%.2f dB)\n' ...
    'OFDM RTL EVM, per-subcarrier  : %.6f %% (%.2f dB)\n'], ...
    ofdmPerSubcarrier.nominalFs/1e6, ...
    ofdmPerSubcarrier.fftLen, ofdmPerSubcarrier.cpLen, ...
    ofdmPerSubcarrier.numActiveSubcarriers, ...
    ofdmPerSubcarrier.subcarrierSpacingHz/1e3, ...
    ofdmPerSubcarrier.downsampleFactor, ...
    ofdmPerSubcarrier.bestOffsetSamples, ...
    ofdmPerSubcarrier.numUsedSymbols, ...
    ofdmRefLpfPerSubcarrier.evmPercent, ofdmRefLpfPerSubcarrier.evmDb, ...
    ofdmCommon.evmPercent, ofdmCommon.evmDb, ...
    ofdmPerSubcarrier.evmPercent, ofdmPerSubcarrier.evmDb);

%% Save spectrum diagnostics for input, RTL output, and filtered baseband
spectrumText = write_spectrum_outputs( ...
    inputBaseband, fsIn, rtlDem, rtlMixedBb, rtlRxBb, refBasebandLpf, ...
    gainVsInputLpf, fsOut, channelBandwidthMHz, receiverLpfCutoffMHz, ...
    carrierCyclesPerSample, imageCyclesPerSample);

%% Legacy diagnostic: direct DEM-stream comparison against MATLAB ideal DEM
% This is kept only as a stage/debug number. It is not the transmitter EVM.
[directDemEvmCal, directDemDelay] = direct_dem_stream_diagnostic( ...
    refBaseband, rtlDem, carrierOmega, maxDelaySamples);

%% Save the exact point pairs used for receiver-style EVM
compareTable = table( ...
    refIdxCmp(:), rtlIdxCmp(:), ...
    real(refCmp(:)), imag(refCmp(:)), ...
    real(refLpfCmp(:)), imag(refLpfCmp(:)), ...
    real(rtlCmp(:)), imag(rtlCmp(:)), ...
    real(rtlCalVsInput(:)), imag(rtlCalVsInput(:)), ...
    abs(rtlCalVsInput(:) - refCmp(:)), ...
    'VariableNames', { ...
    'ref_idx', 'rtl_idx', ...
    'input_ref_i', 'input_ref_q', ...
    'input_ref_lpf_i', 'input_ref_lpf_q', ...
    'rtl_rx_bb_i', 'rtl_rx_bb_q', ...
    'rtl_rx_bb_cal_i', 'rtl_rx_bb_cal_q', ...
    'abs_error_cal'});
writetable(compareTable, 'rtl_receiver_evm_aligned_compare.csv');

resultText = sprintf([ ...
    'RTL transmitter receiver-style EVM comparison\n' ...
    'Input payload samples          : %d\n' ...
    'I/Q fixed-point format         : signed %d-bit, frac=%d, scale=1/%d\n' ...
    'Interpolator coefficients      : %d/%d and %d/%d\n' ...
    'Phase fixed-point format       : %d-bit, frac=%d, scale=1/%d rad\n' ...
    'Reference 3x samples           : %d\n' ...
    'RTL output samples             : %d\n' ...
    'RTL stage probe samples        : %d\n' ...
    'Input max |I+jQ|               : %.9f\n' ...
    'Longest I/Q zero run           : start=%d, length=%d input samples\n' ...
    'Carrier omega                  : %.9f rad/sample\n' ...
    'Carrier cycles/sample          : %.9f\n' ...
    '2fc image cycles/sample        : %.9f\n' ...
    'Assumed channel bandwidth      : %.6f MHz\n' ...
    'Receiver LPF cutoff            : %.6f MHz\n' ...
    'Main LPF kind                  : %s\n' ...
    'LPF order                      : %d\n' ...
    'LPF cutoff                     : %.9f cycles/sample (%.9f of Nyquist)\n' ...
    'Delay convention               : RTL receiver output delayed vs input reference\n' ...
    'Estimated delay samples        : %d\n' ...
    'Guard samples used             : %d\n' ...
    'Compared ref index range       : %d..%d\n' ...
    'Compared active point count    : %d\n' ...
    '%s' ...
    '%s' ...
    '%s' ...
    'CORDIC stage delay             : %d samples\n' ...
    'CORDIC stage guard             : %d samples\n' ...
    'CORDIC stage active points     : %d\n' ...
    'CORDIC stage gain              : %.9f %+.9fj, |g|=%.9f, phase=%.4f deg\n' ...
    'CORDIC stage EVM               : %.6f %%\n' ...
    'CORDIC current quant floor     : %.6f %%  (phase frac=%d, arcsin frac=%d)\n' ...
    'CORDIC best quant sweep        : %.6f %%  (phase frac=%d, arcsin frac=%d)\n' ...
    'Modulator+filter delay         : %d samples\n' ...
    'Modulator+filter active points : %d\n' ...
    'Modulator+filter gain          : %.9f %+.9fj, |g|=%.9f, phase=%.4f deg\n' ...
    'Modulator+filter EVM           : %.6f %%\n' ...
    'Modulator vs same-LPF ref delay: %d samples\n' ...
    'Modulator vs same-LPF ref pts  : %d\n' ...
    'Modulator vs same-LPF ref gain : %.9f %+.9fj, |g|=%.9f, phase=%.4f deg\n' ...
    'Modulator vs same-LPF ref EVM  : %.6f %%\n' ...
    'Mod-input filter-only delay    : %d samples\n' ...
    'Mod-input filter-only pts      : %d\n' ...
    'Mod-input filter-only gain     : %.9f %+.9fj, |g|=%.9f, phase=%.4f deg\n' ...
    'Mod-input filter-only EVM      : %.6f %%\n' ...
    'Best filter-only sweep         : %s, cutoff=%.6f cycles/sample, guard=%d, EVM=%.6f %%\n' ...
    'Best same-LPF sweep            : %s, cutoff=%.6f cycles/sample, guard=%d, EVM=%.6f %%\n' ...
    'Complex gain vs input          : %.9f %+.9fj, |g|=%.9f, phase=%.4f deg\n' ...
    'EVM vs input, no gain          : %.6f %%\n' ...
    'EVM vs input, complex gain     : %.6f %%\n' ...
    'Complex gain vs LPF input      : %.9f %+.9fj, |g|=%.9f, phase=%.4f deg\n' ...
    'EVM vs same-LPF input          : %.6f %%\n' ...
    'Input filter-only EVM          : %.6f %%  (same LPF applied to input only)\n' ...
    'Input filter-only gain         : %.9f %+.9fj, |g|=%.9f, phase=%.4f deg\n' ...
    'Legacy direct DEM EVM          : %.6f %%  delay=%d samples\n'], ...
    payloadInputSamples, inputWidth, inputFrac, 2^inputFrac, ...
    interpCoeff1, 2^interpFrac, interpCoeff2, 2^interpFrac, ...
    15, cordicFracPhase, 2^cordicFracPhase, ...
    refLen, rtlLen, stageLen, max(abs(inputBaseband)), ...
    zeroRunStart, zeroRunLength, ...
    carrierOmega, carrierCyclesPerSample, imageCyclesPerSample, ...
    channelBandwidthMHz, receiverLpfCutoffMHz, ...
    mainFilterInfo.kind, lpfOrder, lpfCutoffCyclesPerSample, lpfCutoffNormToNyquist, ...
    delaySamples, guardUsed, min(refIdxCmp), max(refIdxCmp), numel(refCmp), ...
    spectrumText, ...
    ofdmText, ...
    upsamplerText, ...
    cordicStageDelay, cordicGuardSamples, cordicStageCount, ...
    real(cordicStageGain), imag(cordicStageGain), ...
    abs(cordicStageGain), angle(cordicStageGain)*180/pi, ...
    cordicStageEvm, ...
    currentCordicQuantEvm, cordicFracPhase, arcsinFrac, ...
    bestCordicQuantEvm, bestCordicQuant.phase_frac_bits, bestCordicQuant.arcsin_frac_bits, ...
    modStageDelay, modStageCount, ...
    real(modStageGain), imag(modStageGain), ...
    abs(modStageGain), angle(modStageGain)*180/pi, ...
    modStageEvm, ...
    modStageSameLpfDelay, modStageSameLpfCount, ...
    real(modStageSameLpfGain), imag(modStageSameLpfGain), ...
    abs(modStageSameLpfGain), angle(modStageSameLpfGain)*180/pi, ...
    modStageSameLpfEvm, ...
    modRefFilterOnlyDelay, modRefFilterOnlyCount, ...
    real(modRefFilterOnlyGain), imag(modRefFilterOnlyGain), ...
    abs(modRefFilterOnlyGain), angle(modRefFilterOnlyGain)*180/pi, ...
    modRefFilterOnlyEvm, ...
    bestFilterOnly.filter_name{1}, ...
    bestFilterOnly.cutoff_cycles_per_sample, bestFilterOnly.guard_samples, ...
    bestFilterOnly.mod_input_filter_only_evm_percent, ...
    bestSameLpf.filter_name{1}, ...
    bestSameLpf.cutoff_cycles_per_sample, bestSameLpf.guard_samples, ...
    bestSameLpf.modulator_vs_same_lpf_ref_evm_percent, ...
    real(gainVsInput), imag(gainVsInput), abs(gainVsInput), angle(gainVsInput)*180/pi, ...
    evmVsInputNoGain, evmVsInputCal, ...
    real(gainVsInputLpf), imag(gainVsInputLpf), ...
    abs(gainVsInputLpf), angle(gainVsInputLpf)*180/pi, ...
    evmVsInputLpfCal, evmFilterOnly, ...
    real(gainFilterOnly), imag(gainFilterOnly), ...
    abs(gainFilterOnly), angle(gainFilterOnly)*180/pi, ...
    directDemEvmCal, directDemDelay);

fid = fopen('rtl_matlab_evm_results.txt', 'w');
fprintf(fid, '%s', resultText);
fclose(fid);

fprintf('%s', resultText);

%% Local helper functions
function fileName = newest_existing_file(candidates, fallback)
    fileName = fallback;
    newestTime = -inf;
    for k = 1:numel(candidates)
        info = dir(candidates{k});
        if isempty(info)
            continue;
        end
        if info.datenum > newestTime
            newestTime = info.datenum;
            fileName = candidates{k};
        end
    end
end

function result = run_wifi_ofdm_evm(refFsOut, rxFsOut, fsOut, ...
    channelBandwidthMHz, activeSubcarrierCount, guardFsOut, eqMode)

    [nominalFs, fftLen, cpLen, activeOffsets] = ...
        wifi_ofdm_params(channelBandwidthMHz, activeSubcarrierCount);
    downsampleFactor = round(fsOut / nominalFs);
    if abs(fsOut / nominalFs - downsampleFactor) > 1e-9
        error('fsOut/nominalFs must be an integer for this OFDM EVM path.');
    end

    refNominal = resample(refFsOut(:), 1, downsampleFactor);
    rxNominal = resample(rxFsOut(:), 1, downsampleFactor);
    guardNominal = ceil(guardFsOut / downsampleFactor);

    [evmPercent, evmDb, eqGain, numUsedSymbols, refActive, ...
        rxActiveCal, bestOffsetSamples] = ofdm_subcarrier_evm_search_offset( ...
        refNominal, rxNominal, fftLen, cpLen, activeOffsets, ...
        guardNominal, eqMode);

    result = struct();
    result.evmPercent = evmPercent;
    result.evmDb = evmDb;
    result.eqGain = eqGain;
    result.numUsedSymbols = numUsedSymbols;
    result.refActive = refActive;
    result.rxActiveCal = rxActiveCal;
    result.bestOffsetSamples = bestOffsetSamples;
    result.nominalFs = nominalFs;
    result.fftLen = fftLen;
    result.cpLen = cpLen;
    result.activeOffsets = activeOffsets;
    result.numActiveSubcarriers = numel(activeOffsets);
    result.subcarrierSpacingHz = nominalFs / fftLen;
    result.downsampleFactor = downsampleFactor;
    result.eqMode = eqMode;
end

function [nominalFs, fftLen, cpLen, activeOffsets] = ...
    wifi_ofdm_params(channelBandwidthMHz, activeSubcarrierCount)

    switch channelBandwidthMHz
        case 20
            nominalFs = 20e6;
            fftLen = 64;
            cpLen = 16;
            activeOffsets = [-26:-1 1:26];

        case 40
            nominalFs = 40e6;
            fftLen = 128;
            cpLen = 32;
            activeOffsets = [-54:-1 1:54];

        otherwise
            error('Unsupported channelBandwidthMHz=%g. Use 20 or 40.', ...
                channelBandwidthMHz);
    end

    if ~isempty(activeSubcarrierCount)
        if mod(activeSubcarrierCount, 2) ~= 0
            error('activeSubcarrierCount must be even.');
        end
        halfActive = activeSubcarrierCount / 2;
        if halfActive > fftLen/2 - 1
            error('activeSubcarrierCount=%d is too large for fftLen=%d.', ...
                activeSubcarrierCount, fftLen);
        end
        activeOffsets = [-halfActive:-1 1:halfActive];
    end
end

function [bestEvmPercent, bestEvmDb, bestEqGain, bestNumUsedSymbols, ...
    bestRefActive, bestRxActiveCal, bestOffsetSamples] = ...
    ofdm_subcarrier_evm_search_offset(refBb, rxBb, fftLen, cpLen, ...
    activeOffsets, guardSamples, eqMode)

    symLen = fftLen + cpLen;
    bestEvmPercent = inf;
    bestEvmDb = inf;
    bestEqGain = [];
    bestNumUsedSymbols = 0;
    bestRefActive = [];
    bestRxActiveCal = [];
    bestOffsetSamples = 0;

    for offsetSamples = 0:(symLen-1)
        try
            [evmPercent, evmDb, eqGain, numUsedSymbols, refActive, rxActiveCal] = ...
                ofdm_subcarrier_evm_at_offset(refBb, rxBb, fftLen, cpLen, ...
                activeOffsets, guardSamples, eqMode, offsetSamples);
        catch
            continue;
        end

        if numUsedSymbols < 2
            continue;
        end

        if evmPercent < bestEvmPercent
            bestEvmPercent = evmPercent;
            bestEvmDb = evmDb;
            bestEqGain = eqGain;
            bestNumUsedSymbols = numUsedSymbols;
            bestRefActive = refActive;
            bestRxActiveCal = rxActiveCal;
            bestOffsetSamples = offsetSamples;
        end
    end

    if ~isfinite(bestEvmPercent)
        error('No valid OFDM symbol timing candidate produced an EVM result.');
    end
end

function [evmPercent, evmDb, eqGain, numUsedSymbols, refActive, rxActiveCal] = ...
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

    for k = 1:numSymbols
        symStart = offsetSamples + (k-1)*symLen + 1;
        symEnd = symStart + symLen - 1;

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

        otherwise
            error('Unknown OFDM equalizer mode: %s.', eqMode);
    end

    [evmPercent, evmDb] = evm_complex_percent_db( ...
        refActive(:), rxActiveCal(:));
end

function [evmPercent, evmDb] = evm_complex_percent_db(ref, meas)
    ref = ref(:);
    meas = meas(:);
    evmRms = sqrt(mean(abs(meas - ref).^2)) / ...
        (sqrt(mean(abs(ref).^2)) + eps);
    evmPercent = 100 * evmRms;
    evmDb = 20*log10(evmRms + eps);
end

function spectrumText = write_spectrum_outputs( ...
    inputBaseband, fsIn, rtlDem, rtlMixedBb, rtlRxBb, refBasebandLpf, ...
    rtlGainForFiltered, fsOut, channelBandwidthMHz, receiverLpfCutoffMHz, ...
    carrierCyclesPerSample, imageCyclesPerSample)

    figuresDir = fullfile(pwd, 'figures');
    if exist(figuresDir, 'dir') ~= 7
        [mkdirOk, mkdirMsg] = mkdir(figuresDir);
        if ~mkdirOk
            error('Cannot create spectrum figure directory %s: %s', ...
                figuresDir, mkdirMsg);
        end
    end

    fcMHz = carrierCyclesPerSample * fsOut / 1e6;
    imageMHz = imageCyclesPerSample * fsOut / 1e6;
    inputSpanMHz = min(fsIn / 2 / 1e6, ...
        max([4 * channelBandwidthMHz, 1.3 * receiverLpfCutoffMHz, 20]));
    filteredSpanMHz = min(fsOut / 2 / 1e6, ...
        max([3 * channelBandwidthMHz, 1.3 * receiverLpfCutoffMHz, 20]));

    [fInputMHz, pInput] = windowed_power_spectrum(inputBaseband, fsIn);
    inputDb = power_to_db(pInput, max(pInput));
    inputSpectrumTable = table(fInputMHz, inputDb, pInput, ...
        'VariableNames', {'freq_mhz', 'power_db_norm', 'power_linear'});
    writetable(inputSpectrumTable, 'rtl_spectrum_input_wifi.csv');

    fig = ieee_spectrum_figure();
    ax = axes(fig);
    plot(ax, fInputMHz, inputDb, 'k-', 'LineWidth', 1.0, ...
        'DisplayName', 'WiFi input');
    format_spectrum_axes(ax, 'Frequency (MHz)', 'Power (dBc)', ...
        [-inputSpanMHz inputSpanMHz], [-90 5]);
    add_vertical_markers(ax, [-channelBandwidthMHz/2 channelBandwidthMHz/2], ...
        [0.25 0.25 0.25], '--');
    legend(ax, 'Location', 'northeast', 'Box', 'off');
    export_spectrum_figure(fig, fullfile(figuresDir, 'fig_wifi_input_spectrum'));

    [fRfMHz, pRf] = windowed_power_spectrum(rtlDem, fsOut);
    rfDb = power_to_db(pRf, max(pRf));
    rfSpectrumTable = table(fRfMHz, rfDb, pRf, ...
        'VariableNames', {'freq_mhz', 'power_db_norm', 'power_linear'});
    writetable(rfSpectrumTable, 'rtl_spectrum_output_rf.csv');

    fig = ieee_spectrum_figure();
    ax = axes(fig);
    plot(ax, fRfMHz, rfDb, 'k-', 'LineWidth', 0.9, ...
        'DisplayName', 'RTL output');
    format_spectrum_axes(ax, 'Frequency (MHz)', 'Power (dBc)', ...
        [-fsOut/2 fsOut/2] / 1e6, [-90 5]);
    add_vertical_markers(ax, [-3*fcMHz -fcMHz fcMHz 3*fcMHz], ...
        [0.55 0.55 0.55], ':');
    legend(ax, 'Location', 'northeast', 'Box', 'off');
    export_spectrum_figure(fig, fullfile(figuresDir, 'fig_rtl_output_spectrum'));

    rtlRxBbGainAligned = rtlGainForFiltered * rtlRxBb;
    nFftFiltered = 2^nextpow2(max([4096, numel(refBasebandLpf), numel(rtlRxBb)]));
    [fFiltMHz, pRefFilt] = windowed_power_spectrum(refBasebandLpf, fsOut, nFftFiltered);
    [~, pRtlFiltRaw] = windowed_power_spectrum(rtlRxBb, fsOut, nFftFiltered);
    [~, pRtlFiltCal] = windowed_power_spectrum(rtlRxBbGainAligned, fsOut, nFftFiltered);
    refPeakPower = max(pRefFilt);
    refFiltDb = power_to_db(pRefFilt, refPeakPower);
    rtlFiltRawDb = power_to_db(pRtlFiltRaw, refPeakPower);
    rtlFiltCalDb = power_to_db(pRtlFiltCal, refPeakPower);

    filteredSpectrumTable = table( ...
        fFiltMHz, refFiltDb, rtlFiltRawDb, rtlFiltCalDb, ...
        pRefFilt, pRtlFiltRaw, pRtlFiltCal, ...
        'VariableNames', { ...
        'freq_mhz', ...
        'ref_lpf_power_db_refnorm', ...
        'rtl_lpf_raw_power_db_refnorm', ...
        'rtl_lpf_gain_aligned_power_db_refnorm', ...
        'ref_lpf_power_linear', ...
        'rtl_lpf_raw_power_linear', ...
        'rtl_lpf_gain_aligned_power_linear'});
    writetable(filteredSpectrumTable, 'rtl_spectrum_filtered_compare.csv');

    fig = ieee_spectrum_figure();
    ax = axes(fig);
    plot(ax, fFiltMHz, refFiltDb, 'k-', 'LineWidth', 1.0, ...
        'DisplayName', 'Reference after LPF');
    hold(ax, 'on');
    plot(ax, fFiltMHz, rtlFiltCalDb, 'Color', [0.00 0.32 0.62], ...
        'LineStyle', '--', 'LineWidth', 1.0, ...
        'DisplayName', 'RTL after DDC+LPF');
    format_spectrum_axes(ax, 'Frequency (MHz)', 'Power (dB, ref. reference peak)', ...
        [-filteredSpanMHz filteredSpanMHz], [-90 10]);
    add_vertical_markers(ax, [-channelBandwidthMHz/2 channelBandwidthMHz/2], ...
        [0.35 0.35 0.35], '--');
    add_vertical_markers(ax, [-receiverLpfCutoffMHz receiverLpfCutoffMHz], ...
        [0.55 0.55 0.55], ':');
    legend(ax, 'Location', 'northeast', 'Box', 'off');
    export_spectrum_figure(fig, fullfile(figuresDir, 'fig_filtered_spectrum_compare'));

    spectrumText = sprintf([ ...
        'Spectrum CSV files           : rtl_spectrum_input_wifi.csv, rtl_spectrum_output_rf.csv, rtl_spectrum_filtered_compare.csv\n' ...
        'Spectrum figure files        : figures/fig_wifi_input_spectrum, figures/fig_rtl_output_spectrum, figures/fig_filtered_spectrum_compare\n' ...
        'Spectrum markers             : fc=%.6f MHz, 3fc=%.6f MHz, 2fc image after DDC=%.6f MHz\n'], ...
        fcMHz, 3*fcMHz, imageMHz);
end

function fig = ieee_spectrum_figure()
    fig = figure('Visible', 'off', 'Color', 'w', ...
        'Units', 'inches', 'Position', [1 1 3.5 2.35]);
end

function format_spectrum_axes(ax, xLabelText, yLabelText, xLimits, yLimits)
    set(ax, 'FontName', 'Arial', 'FontSize', 8.5, ...
        'LineWidth', 0.75, 'Box', 'on', 'TickDir', 'out');
    xlabel(ax, xLabelText, 'FontName', 'Arial', 'FontSize', 9);
    ylabel(ax, yLabelText, 'FontName', 'Arial', 'FontSize', 9);
    xlim(ax, xLimits);
    ylim(ax, yLimits);
    grid(ax, 'on');
    ax.GridAlpha = 0.18;
    ax.MinorGridAlpha = 0.10;
end

function add_vertical_markers(ax, valuesMHz, color, lineStyle)
    yLimits = ylim(ax);
    xLimits = xlim(ax);
    for k = 1:numel(valuesMHz)
        x = valuesMHz(k);
        if x >= xLimits(1) && x <= xLimits(2)
            line(ax, [x x], yLimits, 'Color', color, ...
                'LineStyle', lineStyle, 'LineWidth', 0.75, ...
                'HandleVisibility', 'off');
        end
    end
end

function export_spectrum_figure(fig, baseName)
    [outDir, ~, ~] = fileparts(baseName);
    if ~isempty(outDir) && exist(outDir, 'dir') ~= 7
        [mkdirOk, mkdirMsg] = mkdir(outDir);
        if ~mkdirOk
            error('Cannot create figure directory %s: %s', outDir, mkdirMsg);
        end
    end

    try
        exportgraphics(fig, [baseName '.png'], 'Resolution', 300);
    catch
        print(fig, [baseName '.png'], '-dpng', '-r300');
    end

    try
        exportgraphics(fig, [baseName '.pdf'], 'ContentType', 'vector');
    catch
        print(fig, [baseName '.pdf'], '-dpdf', '-bestfit');
    end
    close(fig);
end

function [freqMHz, powerLinear] = windowed_power_spectrum(x, fsHz, nFft)
    x = x(:);
    x = x - mean(x);
    n = numel(x);
    if nargin < 3 || isempty(nFft)
        nFft = 2^nextpow2(max(4096, n));
    end
    nFft = max(nFft, n);

    if n <= 1
        window = ones(n, 1);
    else
        window = 0.5 - 0.5*cos(2*pi*(0:n-1).'/(n-1));
    end

    X = fftshift(fft(x .* window, nFft));
    powerLinear = abs(X).^2 / (sum(window.^2) + eps);
    freqMHz = ((-nFft/2):(nFft/2-1)).' * (fsHz / nFft) / 1e6;
end

function powerDb = power_to_db(powerLinear, referencePower)
    referencePower = max(referencePower, realmin);
    powerDb = 10*log10(max(powerLinear, realmin) / referencePower);
end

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

function [bestDelay, refAligned, rtlAligned, refIdxAligned, rtlIdxAligned] = ...
    align_by_correlation(ref, rtl, maxDelay)

    ref = ref(:);
    rtl = rtl(:);
    maxDelay = min(maxDelay, min(numel(ref), numel(rtl)) - 2);
    delayCandidates = -maxDelay:maxDelay;
    score = -inf(size(delayCandidates));

    for ii = 1:numel(delayCandidates)
        d = delayCandidates(ii);
        [refSeg, rtlSeg] = slice_for_delay(ref, rtl, d);
        active = abs(refSeg) > max(1e-12, 1e-4*max(abs(ref)));
        refSeg = refSeg(active);
        rtlSeg = rtlSeg(active);
        if numel(refSeg) < 10
            continue;
        end
        refSeg = refSeg - mean(refSeg);
        rtlSeg = rtlSeg - mean(rtlSeg);
        score(ii) = abs(sum(conj(rtlSeg) .* refSeg)) / ...
            (norm(refSeg) * norm(rtlSeg) + eps);
    end

    [~, bestIdx] = max(score);
    bestDelay = delayCandidates(bestIdx);
    [refAligned, rtlAligned, refIdxAligned, rtlIdxAligned] = ...
        slice_for_delay(ref, rtl, bestDelay);
end

function data = read_numeric_column_if_exists(fileName)
    if exist(fileName, 'file') ~= 2
        data = [];
        return;
    end
    data = load(fileName);
    data = data(:);
end

function [bestDelay, refAligned, rtlAligned] = ...
    align_scalar_by_correlation(ref, rtl, maxDelay)

    ref = ref(:);
    rtl = rtl(:);
    maxDelay = min(maxDelay, min(numel(ref), numel(rtl)) - 2);
    delayCandidates = -maxDelay:maxDelay;
    score = -inf(size(delayCandidates));

    for ii = 1:numel(delayCandidates)
        d = delayCandidates(ii);
        [refSeg, rtlSeg] = slice_for_delay(ref, rtl, d);
        refSeg = refSeg - mean(refSeg);
        rtlSeg = rtlSeg - mean(rtlSeg);
        score(ii) = abs(sum(rtlSeg .* refSeg)) / ...
            (norm(refSeg) * norm(rtlSeg) + eps);
    end

    [~, bestIdx] = max(score);
    bestDelay = delayCandidates(bestIdx);
    [refAligned, rtlAligned] = slice_for_delay(ref, rtl, bestDelay);
end

function [refSeg, rtlSeg, refIdx, rtlIdx] = slice_for_delay(ref, rtl, delaySamples)
    if delaySamples >= 0
        n = min(numel(ref), numel(rtl) - delaySamples);
        refIdx = (1:n).';
        rtlIdx = (1+delaySamples:n+delaySamples).';
    else
        advance = -delaySamples;
        n = min(numel(ref) - advance, numel(rtl));
        refIdx = (1+advance:n+advance).';
        rtlIdx = (1:n).';
    end

    refSeg = ref(refIdx);
    rtlSeg = rtl(rtlIdx);
    refIdx = refIdx - 1;
    rtlIdx = rtlIdx - 1;
end

function [evm, gain, measCal] = evm_with_complex_gain(ref, meas)
    ref = ref(:);
    meas = meas(:);
    gain = sum(conj(meas) .* ref) / (sum(abs(meas).^2) + eps);
    measCal = gain * meas;
    evm = 100 * rms(measCal - ref) / (rms(ref) + eps);
end

function [evm, dummyGain] = evm_percent(ref, meas)
    ref = ref(:);
    meas = meas(:);
    dummyGain = 1;
    evm = 100 * rms(meas - ref) / (rms(ref) + eps);
end

function bb = reconstruct_baseband_from_phase_arcsin(phiInt, arcsinInt, phaseFrac, arcsinFrac)
    phi = phiInt(:) / 2^phaseFrac;
    alpha = arcsinInt(:) / 2^arcsinFrac;
    amp = sin(alpha);
    bb = amp .* exp(1j*phi);
end

function threshold = active_threshold(x, inputFrac)
    threshold = max(0.5 / 2^inputFrac, 1e-4 * max(abs(x(:))));
end

function [evm, delaySamples, gain, pointCount, data] = stage_evm_with_valid_masks( ...
    ref, meas, refValid, measValid, guardSamples, threshold, maxDelaySamples)

    ref = ref(:);
    meas = meas(:);
    refValid = logical(refValid(:));
    measValid = logical(measValid(:));

    nCommon = min([numel(ref), numel(meas), numel(refValid), numel(measValid)]);
    ref = ref(1:nCommon);
    meas = meas(1:nCommon);
    refValid = refValid(1:nCommon);
    measValid = measValid(1:nCommon);

    maxDelaySamples = min(maxDelaySamples, nCommon - 2);
    delayCandidates = -maxDelaySamples:maxDelaySamples;
    score = -inf(size(delayCandidates));

    for ii = 1:numel(delayCandidates)
        d = delayCandidates(ii);
        [refSeg, measSeg, refIdx, measIdx] = slice_for_delay(ref, meas, d);
        validMask = refValid(refIdx + 1) & measValid(measIdx + 1) & ...
            (abs(refSeg) > threshold);

        if nnz(validMask) < 10
            continue;
        end

        refScore = refSeg(validMask) - mean(refSeg(validMask));
        measScore = measSeg(validMask) - mean(measSeg(validMask));
        score(ii) = abs(sum(conj(measScore) .* refScore)) / ...
            (norm(refScore) * norm(measScore) + eps);
    end

    [~, bestIdx] = max(score);
    delaySamples = delayCandidates(bestIdx);
    [refAligned, measAligned, refIdxAligned, measIdxAligned] = ...
        slice_for_delay(ref, meas, delaySamples);

    validMask = refValid(refIdxAligned + 1) & measValid(measIdxAligned + 1) & ...
        (abs(refAligned) > threshold);
    edgeMask = (refIdxAligned >= guardSamples) & ...
        (refIdxAligned < numel(ref) - guardSamples) & ...
        (measIdxAligned >= guardSamples) & ...
        (measIdxAligned < numel(meas) - guardSamples);
    compareMask = validMask & edgeMask;

    if nnz(compareMask) < 20
        compareMask = validMask;
    end

    if nnz(compareMask) < 10
        error('Too few valid stage comparison points remain.');
    end

    refCmp = refAligned(compareMask);
    measCmp = measAligned(compareMask);
    refIdxCmp = refIdxAligned(compareMask);
    measIdxCmp = measIdxAligned(compareMask);

    [evm, gain, measCal] = evm_with_complex_gain(refCmp, measCmp);
    pointCount = numel(refCmp);

    data = struct();
    data.refIdx = refIdxCmp;
    data.measIdx = measIdxCmp;
    data.ref = refCmp;
    data.meas = measCmp;
    data.measCal = measCal;
end

function [y, info] = apply_receiver_filter( ...
    x, filterKind, cutoffCyclesPerSample, firOrder, filterGuardFactor, idealGuardSamples)

    x = x(:);
    cutoffNormToNyquist = 2 * cutoffCyclesPerSample;
    if cutoffNormToNyquist <= 0 || cutoffNormToNyquist >= 1
        error('Invalid receiver LPF cutoff %.9f normalized to Nyquist.', ...
            cutoffNormToNyquist);
    end

    switch lower(filterKind)
        case 'idealfft'
            y = ideal_lowpass_fft_padded(x, cutoffCyclesPerSample, idealGuardSamples);
            info.kind = 'idealfft';
            info.order = 0;
            info.guardSamples = idealGuardSamples;

        case 'fir1hamming'
            firOrder = max(32, 2*floor(firOrder/2));
            coeff = fir1(firOrder, cutoffNormToNyquist, ...
                'low', hamming(firOrder+1));
            y = filtfilt(coeff, 1, x);
            info.kind = 'fir1hamming';
            info.order = firOrder;
            info.guardSamples = filterGuardFactor * firOrder;

        otherwise
            error('Unknown filterKind: %s.', filterKind);
    end

    info.cutoffCyclesPerSample = cutoffCyclesPerSample;
    info.cutoffNormToNyquist = cutoffNormToNyquist;
end

function y = ideal_lowpass_fft_padded(x, cutoffCyclesPerSample, padSamples)
    x = x(:);
    n = numel(x);
    padSamples = min(max(round(padSamples), 0), n);
    xPad = [zeros(padSamples, 1); x; zeros(padSamples, 1)];
    nFft = 2^nextpow2(numel(xPad));
    X = fft(xPad, nFft);
    f = (0:nFft-1).' / nFft;
    f(f > 0.5) = f(f > 0.5) - 1;
    mask = abs(f) <= cutoffCyclesPerSample;
    yPad = ifft(X .* mask);
    y = yPad(padSamples + (1:n));
end

function T = run_receiver_filter_sweep( ...
    modRef, modValid, rtlMixed, imageCyclesPerSample, fsOut, inputFrac, ...
    maxDelaySamples, filterGuardFactor, idealGuardSamples)

    modRef = modRef(:);
    modValid = logical(modValid(:));
    rtlMixed = rtlMixed(:);

    filterName = {};
    filterKind = {};
    cutoffFraction = [];
    cutoffMHz = [];
    cutoffCycles = [];
    filterOrder = [];
    guardSamples = [];
    filterOnlyEvm = [];
    sameLpfEvm = [];
    unfilteredRefEvm = [];
    sameLpfGainMag = [];
    sameLpfGainPhase = [];

    idealFractions = [0.05 0.075 0.10 0.15 0.20 0.35 0.50 0.65 0.80 0.90 0.95 0.99];
    for k = 1:numel(idealFractions)
        frac = idealFractions(k);
        name = sprintf('idealfft_%0.2f_x_2fc', frac);
        [fo, sl, ur, gm, gp, info] = eval_receiver_filter_candidate( ...
            modRef, modValid, rtlMixed, 'idealfft', ...
            frac * imageCyclesPerSample, 0, filterGuardFactor, ...
            idealGuardSamples, inputFrac, maxDelaySamples);
        filterName{end+1, 1} = name;
        filterKind{end+1, 1} = info.kind;
        cutoffFraction(end+1, 1) = frac;
        cutoffMHz(end+1, 1) = info.cutoffCyclesPerSample * fsOut / 1e6;
        cutoffCycles(end+1, 1) = info.cutoffCyclesPerSample;
        filterOrder(end+1, 1) = info.order;
        guardSamples(end+1, 1) = info.guardSamples;
        filterOnlyEvm(end+1, 1) = fo;
        sameLpfEvm(end+1, 1) = sl;
        unfilteredRefEvm(end+1, 1) = ur;
        sameLpfGainMag(end+1, 1) = gm;
        sameLpfGainPhase(end+1, 1) = gp;
    end

    idealCutoffMHz = [5 8 10 12 15 20 25 30 40 50 60 80 100 120 140 160 180 190];
    for k = 1:numel(idealCutoffMHz)
        mhz = idealCutoffMHz(k);
        cutoff = mhz * 1e6 / fsOut;
        if cutoff <= 0 || cutoff >= 0.5
            continue;
        end
        name = sprintf('idealfft_%gMHz', mhz);
        [fo, sl, ur, gm, gp, info] = eval_receiver_filter_candidate( ...
            modRef, modValid, rtlMixed, 'idealfft', ...
            cutoff, 0, filterGuardFactor, idealGuardSamples, ...
            inputFrac, maxDelaySamples);
        filterName{end+1, 1} = name;
        filterKind{end+1, 1} = info.kind;
        cutoffFraction(end+1, 1) = info.cutoffCyclesPerSample / imageCyclesPerSample;
        cutoffMHz(end+1, 1) = info.cutoffCyclesPerSample * fsOut / 1e6;
        cutoffCycles(end+1, 1) = info.cutoffCyclesPerSample;
        filterOrder(end+1, 1) = info.order;
        guardSamples(end+1, 1) = info.guardSamples;
        filterOnlyEvm(end+1, 1) = fo;
        sameLpfEvm(end+1, 1) = sl;
        unfilteredRefEvm(end+1, 1) = ur;
        sameLpfGainMag(end+1, 1) = gm;
        sameLpfGainPhase(end+1, 1) = gp;
    end

    firFractions = [0.05 0.075 0.10 0.15 0.20 0.35 0.70 0.85 0.95];
    firOrders = [128 256 512];
    for oi = 1:numel(firOrders)
        for fi = 1:numel(firFractions)
            frac = firFractions(fi);
            order = firOrders(oi);
            name = sprintf('fir1hamming_o%d_%0.2f_x_2fc', order, frac);
            [fo, sl, ur, gm, gp, info] = eval_receiver_filter_candidate( ...
                modRef, modValid, rtlMixed, 'fir1hamming', ...
                frac * imageCyclesPerSample, order, filterGuardFactor, ...
                idealGuardSamples, inputFrac, maxDelaySamples);
            filterName{end+1, 1} = name;
            filterKind{end+1, 1} = info.kind;
            cutoffFraction(end+1, 1) = frac;
            cutoffMHz(end+1, 1) = info.cutoffCyclesPerSample * fsOut / 1e6;
            cutoffCycles(end+1, 1) = info.cutoffCyclesPerSample;
            filterOrder(end+1, 1) = info.order;
            guardSamples(end+1, 1) = info.guardSamples;
            filterOnlyEvm(end+1, 1) = fo;
            sameLpfEvm(end+1, 1) = sl;
            unfilteredRefEvm(end+1, 1) = ur;
            sameLpfGainMag(end+1, 1) = gm;
            sameLpfGainPhase(end+1, 1) = gp;
        end
    end

    T = table(filterName, filterKind, cutoffFraction, cutoffMHz, cutoffCycles, ...
        filterOrder, guardSamples, filterOnlyEvm, sameLpfEvm, ...
        unfilteredRefEvm, sameLpfGainMag, sameLpfGainPhase, ...
        'VariableNames', { ...
        'filter_name', 'filter_kind', 'cutoff_fraction_of_2fc', ...
        'cutoff_mhz', 'cutoff_cycles_per_sample', 'filter_order', 'guard_samples', ...
        'mod_input_filter_only_evm_percent', ...
        'modulator_vs_same_lpf_ref_evm_percent', ...
        'modulator_vs_unfiltered_ref_evm_percent', ...
        'same_lpf_gain_mag', 'same_lpf_gain_phase_deg'});
end

function [filterOnlyEvm, sameLpfEvm, unfilteredRefEvm, sameLpfGainMag, ...
    sameLpfGainPhase, info] = eval_receiver_filter_candidate( ...
    modRef, modValid, rtlMixed, filterKind, cutoffCyclesPerSample, ...
    firOrder, filterGuardFactor, idealGuardSamples, inputFrac, maxDelaySamples)

    [refFilt, info] = apply_receiver_filter( ...
        modRef, filterKind, cutoffCyclesPerSample, firOrder, ...
        filterGuardFactor, idealGuardSamples);
    [rtlFilt, ~] = apply_receiver_filter( ...
        rtlMixed, filterKind, cutoffCyclesPerSample, firOrder, ...
        filterGuardFactor, idealGuardSamples);

    [filterOnlyEvm, ~, ~, ~, ~] = stage_evm_with_valid_masks( ...
        modRef, refFilt, modValid, modValid, info.guardSamples, ...
        active_threshold(modRef, inputFrac), maxDelaySamples);

    [sameLpfEvm, ~, sameLpfGain, ~, ~] = stage_evm_with_valid_masks( ...
        refFilt, rtlFilt, modValid, true(size(rtlFilt)), info.guardSamples, ...
        active_threshold(refFilt, inputFrac), maxDelaySamples);

    [unfilteredRefEvm, ~, ~, ~, ~] = stage_evm_with_valid_masks( ...
        modRef, rtlFilt, modValid, true(size(rtlFilt)), info.guardSamples, ...
        active_threshold(modRef, inputFrac), maxDelaySamples);

    sameLpfGainMag = abs(sameLpfGain);
    sameLpfGainPhase = angle(sameLpfGain) * 180/pi;
end

function T = run_cordic_guard_sweep( ...
    cordicIn, cordicOutBb, cordicOutValid, threshold, maxDelaySamples)

    guardList = [0 16 32 64 128 256 512 1024];
    guardSamples = [];
    delaySamples = [];
    pointCount = [];
    evmPercent = [];
    gainMag = [];
    gainPhaseDeg = [];

    for k = 1:numel(guardList)
        guard = guardList(k);
        [evm, delay, gain, points, ~] = stage_evm_with_valid_masks( ...
            cordicIn, cordicOutBb, true(size(cordicIn)), cordicOutValid, ...
            guard, threshold, maxDelaySamples);
        guardSamples(end+1, 1) = guard;
        delaySamples(end+1, 1) = delay;
        pointCount(end+1, 1) = points;
        evmPercent(end+1, 1) = evm;
        gainMag(end+1, 1) = abs(gain);
        gainPhaseDeg(end+1, 1) = angle(gain) * 180/pi;
    end

    T = table(guardSamples, delaySamples, pointCount, evmPercent, ...
        gainMag, gainPhaseDeg, ...
        'VariableNames', { ...
        'guard_samples', 'delay_samples', 'point_count', ...
        'cordic_stage_evm_percent', 'gain_mag', 'gain_phase_deg'});
end

function T = run_cordic_quantization_sweep(cordicIn, threshold, guardSamples)
    cordicIn = cordicIn(:);
    n = numel(cordicIn);
    idx = (0:n-1).';
    active = (abs(cordicIn) > threshold) & ...
        (idx >= guardSamples) & (idx < n - guardSamples);
    ref = cordicIn(active);

    amp = min(abs(ref), 1);
    phi = angle(ref);
    alpha = asin(amp);

    phaseFracList = [10 11 12 13 14];
    arcsinFracList = [8 9 10 11 12];

    phaseFracBits = [];
    arcsinFracBits = [];
    pointCount = [];
    evmPercent = [];
    gainMag = [];
    gainPhaseDeg = [];

    for pf = phaseFracList
        for af = arcsinFracList
            phiQ = round(phi * 2^pf) / 2^pf;
            alphaQ = round(alpha * 2^af) / 2^af;
            alphaQ = min(max(alphaQ, 0), pi/2);
            quantized = sin(alphaQ) .* exp(1j*phiQ);
            [evm, gain, ~] = evm_with_complex_gain(ref, quantized);

            phaseFracBits(end+1, 1) = pf;
            arcsinFracBits(end+1, 1) = af;
            pointCount(end+1, 1) = numel(ref);
            evmPercent(end+1, 1) = evm;
            gainMag(end+1, 1) = abs(gain);
            gainPhaseDeg(end+1, 1) = angle(gain) * 180/pi;
        end
    end

    T = table(phaseFracBits, arcsinFracBits, pointCount, evmPercent, ...
        gainMag, gainPhaseDeg, ...
        'VariableNames', { ...
        'phase_frac_bits', 'arcsin_frac_bits', 'point_count', ...
        'quantized_phi_arcsin_evm_percent', 'gain_mag', 'gain_phase_deg'});
end

function [runStart, runLength] = longest_zero_run(iInt, qInt)
    isZero = (iInt(:) == 0) & (qInt(:) == 0);
    runStart = -1;
    runLength = 0;
    currentStart = -1;
    currentLength = 0;
    for k = 1:numel(isZero)
        if isZero(k)
            if currentLength == 0
                currentStart = k - 1;
            end
            currentLength = currentLength + 1;
        else
            if currentLength > runLength
                runLength = currentLength;
                runStart = currentStart;
            end
            currentLength = 0;
        end
    end
    if currentLength > runLength
        runLength = currentLength;
        runStart = currentStart;
    end
end

function [evmCalPercent, delaySamples] = direct_dem_stream_diagnostic( ...
    refBaseband, rtlDem, carrierOmega, maxDelaySamples)

    refLen = numel(refBaseband);
    n = (0:refLen-1).';
    amp = min(abs(refBaseband(:)), 1);
    phi = angle(refBaseband(:));
    alpha = asin(amp);
    theta = n * carrierOmega + phi;

    sgn = @(x) 2*(x >= 0) - 1;
    sIPlus  = sgn(sin(theta + alpha));
    sIMinus = sgn(sin(theta - alpha));
    sQPlus  = sgn(cos(theta + alpha));
    sQMinus = sgn(cos(theta - alpha));

    refYI = 0.5 * (sIPlus - sIMinus);
    refYQ = -0.5 * (sQPlus - sQMinus);
    refDem = refYI + 1j*refYQ;

    [delaySamples, refAligned, rtlAligned, refIdxAligned, ~] = ...
        align_by_correlation(refDem, rtlDem, maxDelaySamples);
    activeMask = abs(refBaseband(refIdxAligned + 1)) > ...
        max(1e-12, 1e-4*max(abs(refBaseband)));
    refCmp = refAligned(activeMask);
    rtlCmp = rtlAligned(activeMask);
    [evmCalPercent, ~, ~] = evm_with_complex_gain(refCmp, rtlCmp);
end
