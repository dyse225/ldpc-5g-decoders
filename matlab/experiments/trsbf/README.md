# TRSBF

Пример запуска из папки `matlab` для 5G NR BG2:

```matlab
p = ldpc_default_params();
p.algorithm = 'trsbf';
p.trsbfThreshold = 5;
res = ldpc_simulate(p);
```

`trsbfThreshold` — сколько нарушенных проверок нужно биту, чтобы попасть в кандидаты на инверсию. Порог 5 взят для кода (73,45) из статьи. Для BG1 и BG2 его подбирают отдельно.

`run('experiments/trsbf/run_ldpc1_awgn.m')` строит сравнение с рис. 5 и сохраняет [график](ldpc1_awgn.png) и [таблицу](ldpc1_awgn.csv). [Статья](https://doi.org/10.1155/2023/6262929)
