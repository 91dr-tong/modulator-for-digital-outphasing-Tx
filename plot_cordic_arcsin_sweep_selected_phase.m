clear; clc;

%% Plot CORDIC-stage EVM vs arcsin fractional bits for selected phase frac bits
inputCsv = 'cordic_fraction_bits_evm_sweep.csv';
selectedPhaseFrac = [4 6 8];
selectedArcsinFrac = 6:10;

if exist(inputCsv, 'file') ~= 2
    error('Missing %s. Run sweep_cordic_fraction_bits_evm.m first.', inputCsv);
end

T = readtable(inputCsv);
mask = ismember(T.phase_frac_bits, selectedPhaseFrac) & ...
       ismember(T.arcsin_frac_bits, selectedArcsinFrac);
S = T(mask, :);
S = sortrows(S, {'phase_frac_bits', 'arcsin_frac_bits'});

outCsv = 'cordic_arcsin_frac_6_10_phase_4_6_8_evm.csv';
writetable(S, outCsv);

if exist('figures', 'dir') ~= 7
    mkdir('figures');
end

fig = figure('Color', 'w', 'Units', 'inches', ...
    'Position', [1 1 3.5 2.45]);
ax = axes(fig);
hold(ax, 'on');

lineStyles = {'-o', '--s', '-.^'};
grayColors = [0.00 0.00 0.00;
              0.35 0.35 0.35;
              0.00 0.32 0.65];

for ii = 1:numel(selectedPhaseFrac)
    pf = selectedPhaseFrac(ii);
    sub = S(S.phase_frac_bits == pf, :);
    semilogy(ax, sub.arcsin_frac_bits, ...
        sub.cordic_stage_quantized_evm_percent, ...
        lineStyles{ii}, ...
        'Color', grayColors(ii, :), ...
        'LineWidth', 1.2, ...
        'MarkerSize', 5, ...
        'MarkerFaceColor', 'w', ...
        'DisplayName', sprintf('phase frac = %d', pf));
end

grid(ax, 'on');
ax.GridAlpha = 0.18;
ax.MinorGridAlpha = 0.10;
ax.YMinorGrid = 'on';
ax.FontName = 'Arial';
ax.FontSize = 9;
ax.LineWidth = 0.8;
ax.TickDir = 'out';
ax.Box = 'on';
ax.XLim = [min(selectedArcsinFrac) max(selectedArcsinFrac)];
ax.XTick = selectedArcsinFrac;

xlabel(ax, 'Arcsin Fractional Bits');
ylabel(ax, 'CORDIC-stage EVM (%)');
legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', 8);

exportgraphics(fig, fullfile('figures', ...
    'fig_cordic_arcsin_frac_sweep_phase_4_6_8.pdf'), ...
    'ContentType', 'vector');
exportgraphics(fig, fullfile('figures', ...
    'fig_cordic_arcsin_frac_sweep_phase_4_6_8.png'), ...
    'Resolution', 300);

summaryText = sprintf([ ...
    'CORDIC arcsin fractional-bit sweep for selected phase fractional bits\n' ...
    'Input CSV                  : %s\n' ...
    'Selected phase frac bits   : %s\n' ...
    'Selected arcsin frac bits  : %s\n' ...
    'Output data CSV            : %s\n' ...
    'Output figure PDF          : figures/fig_cordic_arcsin_frac_sweep_phase_4_6_8.pdf\n' ...
    'Output figure PNG          : figures/fig_cordic_arcsin_frac_sweep_phase_4_6_8.png\n'], ...
    inputCsv, mat2str(selectedPhaseFrac), mat2str(selectedArcsinFrac), outCsv);

fid = fopen('cordic_arcsin_frac_6_10_phase_4_6_8_summary.txt', 'w');
fprintf(fid, '%s\n', summaryText);
fprintf(fid, '%s\n', evalc('disp(S(:, {''phase_frac_bits'', ''arcsin_frac_bits'', ''cordic_stage_quantized_evm_percent''}))'));
fclose(fid);

fprintf('%s\n', summaryText);
disp(S(:, {'phase_frac_bits', 'arcsin_frac_bits', ...
    'cordic_stage_quantized_evm_percent'}));
