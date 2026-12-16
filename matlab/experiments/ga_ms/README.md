# GA-MS

Послойный декодер по [Ren et al., 2024](https://doi.org/10.1109/TCSI.2024.3368056). Пример запуска на BG2 из папки `matlab`.

```matlab
p = ldpc_default_params();
p.algorithm = 'ga-ms';
p.gaGamma = 3;
p.gaBeta = 0.1;
p.gaWidths = [];
p.maxIter = 15;
p.EbN0dB = 2;
p.maxFrames = 64;
res = ldpc_simulate(p);
```

`gaGamma` задаёт число минимумов, `gaBeta` — поправку β. Для расчёта без квантования задайте `p.gaWidths = []`. Для квантованного GA-MS-3 на BG2 задайте `p.gaWidths = [7 5 1]` (7 бит для VN, 5 для CN, 1 дробный бит).
