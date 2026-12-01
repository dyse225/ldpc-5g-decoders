# LDPC

Моделирование декодеров LDPC в MATLAB. Базовый запуск использует BG2, Zc = 52, K = 520, R = 1/2, BPSK и AWGN. Общая модель также поддерживает BG1, QPSK, 16-QAM, 64-QAM и релеевский канал.

Нужно: MATLAB R2025b, Communications Toolbox, 5G Toolbox.

Описание системы и план экспериментов — `docs/system_description.md`.

## Как запускать

Базовые скрипты лежат в `matlab/` и сохраняют результаты в `matlab/results/`. Командные эксперименты и их результаты лежат в [matlab/experiments](matlab/experiments).

```matlab
cd matlab
run_e1_algorithms      % BP, layered BP, NMS, OMS
```

Одна точка считается до 100 ошибочных кадров (лимит `p.maxFrames = 1e6`), поэтому время прогона зависит от декодера и диапазона Eb/N0. Для пробы ставьте `p.maxFrames = 2e4`.

## Как сделать свой эксперимент

Берёте параметры по умолчанию, меняете нужные, вызываете `ldpc_simulate`:

```matlab
p = ldpc_default_params();
p.algorithm = 'norm-min-sum';
p.scaling = 0.8;
p.EbN0dB = 0:0.25:2;
r = ldpc_simulate(p);

ldpc_plot_results(r, {'NMS 0.8'}, 'NMS');
```

Что можно менять (`ldpc_default_params.m`):

| Параметр | Значения |
|---|---|
| `p.algorithm` | `'bp'`, `'layered-bp'`, `'norm-min-sum'`, `'offset-min-sum'`, `'bit-flip'`, `'wbf'`, `'trsbf'` |
| `p.bgn`, `p.Zc` | базовый граф 1 или 2 и размер подъёма; K = 22·Zc для BG1, 10·Zc для BG2 |
| `p.rate` | скорость кода |
| `p.modulation` | `'bpsk'`, `'qpsk'`, `'16qam'`, `'64qam'` |
| `p.channel` | `'awgn'` или `'rayleigh'` (независимые замирания на символ, коэффициент канала известен приёмнику) |
| `p.maxIter` | максимум итераций для BP, min-sum, BF и TRSBF |
| `p.bfRule`, `p.bfOnFail` | правило BF (`'gallager'` или `'phbf'`) и выход при неудаче (`'final'` или `'channel'`) |
| `p.bfThreshold`, `p.bfMaxFlips` | для Gallager BF отступ от максимума нарушенных проверок и ограничение числа инверсий за шаг |
| `p.wbfAlpha`, `p.wbfMaxFlips` | при `'wbf'` коэффициент 0 задаёт WBF, положительный — MWBF. Лимит инверсий по умолчанию 300 |
| `p.trsbfThreshold` | абсолютный порог числа нарушенных проверок. Значение 5 взято для кода (73,45) из статьи |
| `p.scaling` | α для NMS |
| `p.offset` | β для OMS |
| `p.termination` (встроенные декодеры) | `'early'` — останов по нулевому синдрому, `'max'` — всегда до maxIter |
| `p.EbN0dB` | точки по Eb/N0 |
| `p.minFrameErrors`, `p.maxFrames` | когда заканчивать точку |

Несколько кривых на одном графике: соберите результаты в массив и передайте подписи.

```matlab
res = [r1, r2, r3];
ldpc_plot_results(res, {'5 итер.', '10 итер.', '50 итер.'}, 'NMS');
```

## Скрипты

- `run_e0_uncoded.m` — проверка канала: BER без кодирования против теории
- `run_e1_algorithms.m` — сравнение BP, layered BP, NMS, OMS
- `run_e1b_bitflip.m` — то же плюс bit-flip и MWBF (сначала нужен `run_e1_algorithms`)
- `run_e1c_bf_vs_paper.m` — сверка BF и BP с Kou, Lin, Fossorier (2001) на EG-коде (255,175)
- `run_e2_iterations.m` — влияние числа итераций
- `run_e3_minsum_params.m` — подбор α и β
- `plot_bg2_degrees.m` — базовый граф BG2 со степенями столбцов

## Реализации из экспериментов

| Возможность | Где запускать |
|---|---|
| Min-Sum с квантованием входных LLR. `p.llrBits` задаёт разрядность, `p.llrSat` — уровень насыщения. Внутренние сообщения остаются вещественными | [simulate_quantized](matlab/experiments/matvey/simulate_quantized.m) |
| 256-QAM для BG1 и BG2 | [Расширенный симулятор и пример запуска](matlab/experiments/matvey/qam256_bg1_bg2/README.md) |
| Собственный Layered BP. `p.layerOrder` задаёт прямой, обратный обход, сортировку по степени или явную перестановку слоёв | [Эксперименты с порядком слоёв](matlab/experiments/vova/README.md) |
| TRSBF в общей модели и проверка на коде (73,45) | [Запуск и сравнение со статьёй](matlab/experiments/trsbf/README.md) |

## Источники кода

- `ldpc_bitflip_decode.m` — порт функции `PH_bitflipping` из пакета bf-tests-awgn-egldpc 0.2 (F. Pujaico Rivera, GPL-3), https://github.com/Lcrypto/LDPC-Iterative-Bit-Flipping-family-decoders
- `ldpc_wbf_decode.m` — порт WBF/MWBF из AFF3CT (MIT), https://github.com/aff3ct/aff3ct
- `nr_ldpc_pcm.m` берёт матрицу H из внутренней функции 5G Toolbox (`nr5g.internal.ldpc.getParams`), в других версиях MATLAB она может отличаться.
