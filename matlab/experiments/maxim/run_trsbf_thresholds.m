function run_trsbf_thresholds()
% Подбор целочисленного порога TRSBF для 5G NR BG2.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));
resDir = fullfile(here, 'results', 'final');
if ~isfolder(resDir), mkdir(resDir); end

p = ldpc_default_params();
p.algorithm = 'trsbf';
p.maxIter = 300;  % одна инверсия за итерацию, как у WBF и MWBF
p.EbN0dB = 3:0.5:9;
p.maxFrames = 1024;
p.minFrameErrors = Inf;  % одни и те же кадры для всех порогов
p.stopAtZeroFer = false;
p.seed = 701;

K = 10 * p.Zc;
H = nr_ldpc_pcm(p.bgn, p.Zc, round(K / p.rate));
thresholds = 1:full(max(sum(H, 1)));
labels = arrayfun(@(T) sprintf('T = %d', T), thresholds, 'UniformOutput', false);
curves = cell(size(thresholds));
for i = 1:numel(thresholds)
    p.trsbfThreshold = thresholds(i);
    fprintf('\nTRSBF, T = %d\n', p.trsbfThreshold);
    curves{i} = ldpc_simulate(p);
end
results = [curves{:}];

% Средний log10(BER) даёт равный вес каждому уровню Eb/N0 в лог. шкале.
% При нуле ошибок для ранжирования подставляется половина одного отсчёта.
berScore = zeros(size(thresholds));
for i = 1:numel(results)
    r = results(i);
    berFloor = 0.5 ./ (r.K * r.numFrames);
    berScore(i) = mean(log10(max(r.ber, berFloor)));
end
[~, bestIndex] = min(berScore);
bestThreshold = thresholds(bestIndex);
fprintf('Выбран T = %d\n', bestThreshold);
save(fullfile(resDir, 'trsbf_thresholds.mat'), ...
    'results', 'labels', 'thresholds', 'berScore', 'bestThreshold');

fig = ldpc_plot_results(results, labels, 'TRSBF. Подбор порога на 5G NR BG2', ...
    struct('layout', 'column', 'xlim', [3 9]));
exportgraphics(fig, fullfile(resDir, 'trsbf_thresholds.png'), 'Resolution', 150);
close(fig);
end
