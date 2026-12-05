function run_trsbf_comparison()
% TRSBF с выбранным порогом и три варианта Bit-Flip из прошлых экспериментов.
here = fileparts(mfilename('fullpath'));
experiments = fullfile(here, '..');
addpath(fullfile(experiments, '..'));
resDir = fullfile(here, 'results', 'final');
sweep = load(fullfile(resDir, 'trsbf_thresholds.mat'), 'bestThreshold', 'results');
bestThreshold = sweep.bestThreshold;
p = sweep.results(1).params;

bfFile = fullfile('dyse', 'results', 'bf_family.mat');
bf = load(fullfile(experiments, bfFile), 'results', 'labels');
bfLabels = {'BF', 'WBF', 'MWBF \alpha=0.7'};
[found, indices] = ismember(bfLabels, bf.labels);
assert(all(found), 'В исходном файле нужны кривые BF, WBF и MWBF.');
baselines = bf.results(indices);

for i = 1:numel(baselines)
    r = baselines(i);
    q = r.params;
    assert(q.bgn == p.bgn && q.Zc == p.Zc && q.rate == p.rate && ...
        strcmp(q.modulation, p.modulation) && strcmp(q.code, p.code) && ...
        strcmp(q.channel, p.channel), ...
        'У исходной кривой другие условия канала или кода.');
    assert(isequal(r.EbN0dB, p.EbN0dB), 'Для сравнения нужна общая сетка Eb/N0.');
    assert(all(r.numFrames > 0) && all(isfinite(r.ber)) && all(isfinite(r.fer)), ...
        'В исходной кривой отсутствуют результаты для части точек.');
end
assert(baselines(1).params.maxIter == 50 && ...
    baselines(2).params.wbfMaxFlips == 300 && baselines(3).params.wbfMaxFlips == 300);
assert(baselines(2).params.wbfAlpha == 0 && baselines(3).params.wbfAlpha == 0.7);

p.trsbfThreshold = bestThreshold;
p.maxFrames = 4096;
p.seed = 1701;  % диапазон начальных состояний не пересекается с подбором
trsbf = ldpc_simulate(p);
results = [trsbf, orderfields(baselines, trsbf)];
labels = {sprintf('TRSBF, T = %d, до %d ит.', bestThreshold, p.maxIter), ...
    'BF, до 50 ит.', 'WBF, до 300 ит.', 'MWBF, \alpha = 0.7, до 300 ит.'};
sources = {'Новый прогон', bfFile, bfFile, bfFile};
save(fullfile(resDir, 'trsbf_comparison.mat'), ...
    'results', 'labels', 'sources', 'bestThreshold');

fig = ldpc_plot_results(results, labels, ...
    '5G NR BG2, K = 520, R = 1/2, BPSK, AWGN', ...
    struct('layout', 'column', 'xlim', [p.EbN0dB(1) p.EbN0dB(end)]));
for ax = findobj(fig, 'Type', 'axes').'
    ax.Toolbar.Visible = 'off';
    if strcmp(ax.YLabel.String, 'BER')
        yticks(ax, 10.^(-5:0));
    end
end
exportgraphics(fig, fullfile(resDir, 'trsbf_comparison.png'), 'Resolution', 150);
close(fig);
end
