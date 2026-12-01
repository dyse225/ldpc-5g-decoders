function [x_hat, success, info] = nms_mwbf_decode(llr, H, opts)
% NMS_MWBF_DECODE  Гибридный LDPC-декодер: мягкое решение (NMS) + жёсткое (MWBF).
%
%   Этап 1 (soft):  Normalized Min-Sum, I_nms итераций, ранний выход по синдрому.
%   Этап 2 (hard):  Modified Weighted Bit Flipping. По блок-схеме статьи
%                   (El Ouakili et al., IJECE 13(2), 2023) на вход MWBF идут
%                   пара (y_hat, y): жёсткие решения после NMS и ИСХОДНЫЕ
%                   канальные значения y_n (не апостериорные LLR).
%                   E_n = sum_{m in C(n)} (2*S_m - 1)*y_m^min - alpha*|y_n|,
%                   y_m^min = min_{n in V(m)} |y_n|; переворачивается бит с MAX E_n.
%
%   Вход:
%     llr  - канальные LLR, вектор N x 1 (знак: LLR>0 -> бит 0)
%     H    - проверочная матрица M x N (sparse или full, 0/1)
%     opts - структура (все поля необязательны):
%        .alpha_nms  коэффициент нормализации NMS            (0.75)
%        .I_nms      iter_max1: итераций NMS                 (3, как в статье)
%        .I_mwbf     iter_max2: итераций MWBF                (2; в Fig.5 статьи
%                    общий бюджет 5 итераций; для практики можно 20-50)
%        .alpha_w    коэффициент alpha в MWBF, подбирается экспериментально (0.5)
%        .n_flip     сколько бит переворачивать за итерацию  (1, как в статье)
%
%   Выход:
%     x_hat   - жёсткое решение N x 1 (0/1)
%     success - true, если синдром нулевой
%     info    - .stage (1 = NMS справился, 2 = MWBF справился, 0 = отказ),
%               .iter_nms, .iter_mwbf

    % ---------- параметры ----------
    if nargin < 3, opts = struct(); end
    alpha_nms = getopt(opts, 'alpha_nms', 0.75);
    I_nms     = getopt(opts, 'I_nms',     3);
    I_mwbf    = getopt(opts, 'I_mwbf',    2);
    alpha_w   = getopt(opts, 'alpha_w',   0.5);
    n_flip    = getopt(opts, 'n_flip',    1);

    H   = sparse(double(H ~= 0));
    llr = llr(:);
    [M, N] = size(H);
    [chk, var] = find(H);           % списки рёбер графа Таннера
    E = numel(chk);

    info = struct('stage', 0, 'iter_nms', 0, 'iter_mwbf', 0);

    % =====================================================================
    % Этап 1: Normalized Min-Sum (flooding)
    % =====================================================================
    v2c = llr(var);                 % начальные сообщения var -> check
    post = llr;
    x_hat = double(post < 0);

    if ~any(mod(H * x_hat, 2))      % уже кодовое слово
        success = true; info.stage = 1; return;
    end

    for it = 1:I_nms
        info.iter_nms = it;

        % ---- обновление проверочных узлов (min1 / min2 / знак) ----
        a = abs(v2c);
        [~, order] = sortrows([chk, a]);          % внутри проверки по возрастанию |v2c|
        chk_sorted = chk(order);
        first = [true; diff(chk_sorted) ~= 0];    % начало групп
        argmin_edge = order(first);               % ребро с минимальным |v2c| в каждой проверке

        min1 = accumarray(chk, a, [M 1], @min);
        a2 = a;  a2(argmin_edge) = inf;
        min2 = accumarray(chk, a2, [M 1], @min);

        mag = min1(chk);                          % модуль "исключая себя"
        mag(argmin_edge) = min2(chk(argmin_edge));
        mag(isinf(mag)) = 0;                      % проверка степени 1

        s = ones(E, 1);  s(v2c < 0) = -1;
        parity = mod(accumarray(chk, double(v2c < 0), [M 1]), 2);
        sgn_tot = 1 - 2 * parity;
        sgn_ext = sgn_tot(chk) .* s;              % произведение знаков без себя

        c2v = alpha_nms * sgn_ext .* mag;         % нормализация

        % ---- обновление переменных узлов ----
        post = llr + accumarray(var, c2v, [N 1]);
        v2c  = post(var) - c2v;

        % ---- жёсткое решение и проверка синдрома ----
        x_hat = double(post < 0);
        if ~any(mod(H * x_hat, 2))
            success = true; info.stage = 1; return;
        end
    end

    % =====================================================================
    % Этап 2: MWBF (жёсткие решения + надёжности из мягкого этапа)
    % =====================================================================
    % по блок-схеме статьи на этап 2 передаются (y_hat, y): берём канальные y_n
    % (LLR отличается от y только положительным масштабом, alpha_w от него не зависит)
    y = abs(llr);

    % y_m^min = min_{n in V(m)} |y_n|   (постоянен, считаем один раз)
    w = accumarray(chk, y(var), [M 1], @min);

    for it = 1:I_mwbf
        info.iter_mwbf = it;

        syn = mod(H * x_hat, 2);                  % M x 1
        if ~any(syn)
            success = true; info.stage = 2; return;
        end

        % формула (6) статьи: E_n = sum_{m in C(n)} (2*S_m - 1)*y_m^min - alpha*|y_n|
        En = H' * ((2 * syn - 1) .* w) - alpha_w * y;

        % переворачиваем n_flip бит с МАКСИМАЛЬНЫМ E_n (формула (4))
        [~, idx] = maxk(En, n_flip);
        x_hat(idx) = 1 - x_hat(idx);
    end

    success = ~any(mod(H * x_hat, 2));
    if success, info.stage = 2; end
end

function v = getopt(s, name, default)
    if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end

% =========================================================================
% Пример использования (закомментирован):
%
%   % H - проверочная матрица (M x N), c - кодовое слово (0/1), EbN0 в дБ
%   % sigma2 = 1 / (2 * R * 10^(EbN0/10));
%   % tx  = 1 - 2*c;                          % BPSK
%   % rx  = tx + sqrt(sigma2)*randn(size(tx));
%   % llr = 2*rx / sigma2;
%   % [x_hat, ok, info] = nms_mwbf_decode(llr, H, struct('I_nms',5,'I_mwbf',30));
%
% Для 5G NR: перед декодированием подставьте нулевые LLR на пунктурированные
% столбцы (первые 2Z) и большие положительные LLR на фиктивные (filler) биты.
% =========================================================================
