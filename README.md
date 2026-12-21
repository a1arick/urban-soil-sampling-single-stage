# Одноэтапная оптимизация пробоотбора городских почв

Код, данные и результаты к статье:

> Нарова Г., Уваров Р.А., Самарин А.В., Савельев А.Г., Назаренко А.А. Одноэтапная оптимизация пробоотбора городских почв для выявления загрязнения тяжёлыми металлами // Теоретическая и прикладная экология (направлена в редакцию).

Авторы: Г. Нарова, Р.А. Уваров (Университет ИТМО); А.В. Самарин, А.Г. Савельев, А.А. Назаренко (НИУ ВШЭ).

Репозиторий позволяет проверить все числа, таблицу и рисунки статьи по сохранённым результатам за несколько секунд, а также полностью пересчитать эксперимент из исходных открытых данных.

[English version below](#single-stage-optimization-of-urban-soil-sampling)

## Метод

Все точки пробоотбора выбираются до начала полевых работ. Для каждого элемента строится априорная геостатистическая регрессионная модель логарифма концентрации по открытым пространственным данным (источники загрязнения и застройка из OpenStreetMap, рельеф Copernicus DEM, розы ветров ERA5). Параметры модели переносятся с других территорий эмпирическим байесовским оцениванием. Точки выбираются жадно по критерию, объединяющему вероятность превышения порогового уровня загрязнения (вес 1 − λ) и снижение неопределённости прогноза (вес λ), λ = 0,5.

Проверка выполнена на 1960 пробах поверхностного слоя почв пяти городов Ирландии (Дублин, Корк, Лимерик, Голуэй, Уотерфорд; Geological Survey Ireland, Tellus). Каждый город поочерёдно исключался из оценивания параметров, затем 40 раз случайно делился на допустимые точки и контрольную выборку (для RMSE, параметра λ и абляции признаков — 60 раз, для Дублина 41). Метод сравнивался с категориальной (квотной) схемой, методом k-средних, условным латинским гиперкубом, минимизацией дисперсии кригинга, максимизацией взаимной информации и случайным отбором.

## Быстрая проверка чисел статьи

```bash
pip install -r requirements.txt
cd experiment
python3 check_numbers.py
```

Скрипт выводит число проб по городам (раздел «Объекты и методы»), таблицу статьи, приросты по городам, результаты поправки Бенджамини–Хохберга, медианы с бутстреп-интервалами, влияние λ, абляцию признаков, устойчивость к порогу, результаты при n₀ = 0 и проверку прогноза числа превышений.

## Где какие результаты

| Раздел статьи | Скрипт | Файл результата |
|---|---|---|
| Объекты и методы: число проб по городам | `eco_eval.py`, функция `indices` | `samples.csv` |
| Таблица (доля выявленных проб, RMSE) | `evalsel.py` → `eco_eval.py`; RMSE: `evalcity.py` → `stats.py` | `eco_summary.csv`, `summary_plain.csv` |
| Поправка BH (60, 28 и 20 сравнений), бутстреп (2000 повторов) | `stats_bh.py` | `stats_bh_paired.csv`, `stats_bh_median50.csv` |
| Рис. 1 (пример размещения, Корк) | `figs_tpe.py` | `res/sel_cork.pkl` |
| Параметр λ, абляция признаков | `evalcity.py` → `stats.py` | `summary_plain.csv` |
| Устойчивость к выбору порога | `thr_robust.py` | `thr_robust_*.csv` |
| Результаты при n₀ = 0 и других n₀ | `run_n0.sh` → `evalsel_n0.py` → `eco_eval.py n0` | `eco_n0_*.csv` |
| Рис. 2 (прогноз числа превышений и результативность от объёма пробоотбора) | `budget_calib.py`, `figs_tpe.py` | `budget_calib.csv` |
| Доп. рис. S1 (доля выявленных проб от объёма пробоотбора), в статью не вошёл | `eco_eval.py`, `figs_tpe.py` | `eco_summary.csv` |
| Доп. рис. S2 (число предварительных проб n₀), в статью не вошёл | `eco_eval.py n0`, `figs_tpe.py` | `eco_n0_summary.csv` |

## Полный пересчёт

```bash
cd experiment
bash reproduce_all.sh             # около 6 ч на 2 ядрах
bash reproduce_all.sh --from-raw  # также пересобрать пробы и объекты OSM из исходных файлов
```

Для `--from-raw` нужен файл OpenStreetMap [ireland-and-northern-ireland-latest.osm.pbf](https://download.geofabrik.de/europe/ireland-and-northern-ireland-latest.osm.pbf) (более 100 МБ), его следует положить в `data/osm/`. Результат извлечения объектов уже сохранён в `experiment/osm_ie.json`.

## Структура

| Папка | Содержимое |
|---|---|
| `data/gsi/` | исходные таблицы геохимической съёмки GSI Tellus (Дублин G8; Корк, Голуэй, Лимерик, Уотерфорд G12) с метаданными и лицензией |
| `data/dem/` | тайлы Copernicus DEM GLO-30; `fetch_dem.sh` загружает их заново |
| `data/wind/` | часовые данные ветра ERA5 за 2015–2024 гг. и розы ветров; `fetch_wind.py` загружает их заново |
| `experiment/` | код модели и экспериментов, сохранённые результаты (`*.csv`, `eb/` — априорные модели, `res/` — планы отбора и журналы) |
| `figures/` | рисунки 1 и 2 статьи (оттенки серого, 600 dpi); `figures/supplementary/` — дополнительные рисунки S1 и S2 |

Основные модули: `features.py` (признаки), `model.py` (априорная модель), `fit_eb.py` (эмпирический байесовский перенос параметров), `sel.py` (критерий отбора и методы сравнения).

## Окружение

Python 3.14; версии пакетов указаны в `requirements.txt`. Случайные разбиения фиксированы начальными значениями генератора, поэтому повторный запуск даёт те же результаты.

## Лицензии

Код распространяется по лицензии MIT (`LICENSE`). Данные третьих сторон распространяются на условиях их правообладателей:

- геохимия почв (программа Tellus): Contains Irish Public Sector Data (Geological Survey Ireland) licensed under a [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/) licence; файлы лицензии и метаданных лежат рядом с данными в `data/gsi/`;
- OpenStreetMap: © участники OpenStreetMap, [ODbL](https://www.openstreetmap.org/copyright);
- [Copernicus DEM GLO-30](https://copernicus-dem-30m.s3.amazonaws.com/readme.html): © DLR e.V. 2010–2014 и © Airbus Defence and Space GmbH 2014–2018, предоставлено в рамках программы Copernicus;
- ERA5: Copernicus Climate Change Service, получено через [Open-Meteo](https://open-meteo.com/en/docs/historical-weather-api).

## Как цитировать

Статья:

> Нарова Г., Уваров Р.А., Самарин А.В., Савельев А.Г., Назаренко А.А. Одноэтапная оптимизация пробоотбора городских почв для выявления загрязнения тяжёлыми металлами // Теоретическая и прикладная экология (направлена в редакцию).

Репозиторий:

> Нарова Г., Уваров Р.А., Самарин А.В., Савельев А.Г., Назаренко А.А. Одноэтапная оптимизация пробоотбора городских почв: исходный код и данные [Электронный ресурс] https://github.com/a1arick/urban-soil-sampling-single-stage

Машиночитаемое описание для цитирования — в `CITATION.cff` (кнопка «Cite this repository» на GitHub).

---

# Single-stage optimization of urban soil sampling

Code, data and results for the article "Single-Stage Optimization of Urban Soil Sampling for Detecting Heavy Metal Contamination" by G. Narova, R. A. Uvarov, A. V. Samarin, A. G. Savelev, A. A. Nazarenko (ITMO University; HSE University), submitted to *Theoretical and Applied Ecology*.

The whole sampling network is designed before fieldwork. A prior geostatistical regression model of log-concentrations is built from open spatial data (OpenStreetMap pollution sources and land use, Copernicus DEM, ERA5 wind roses), with parameters transferred across cities by empirical Bayes. Points are selected greedily by a criterion that combines the probability of exceeding a contamination threshold (weight 1 − λ) and the reduction of prediction uncertainty (weight λ), λ = 0.5. The method is validated on 1,960 topsoil samples from five Irish cities (GSI Tellus) with a leave-one-city-out design and 40 random splits per city (60 for RMSE, λ and feature ablation; 41 for Dublin), against a categorical (quota) scheme, k-means, conditioned Latin hypercube, kriging variance minimization, mutual information maximization and random sampling.

- Check every number in the article from the committed results: `cd experiment && python3 check_numbers.py`.
- Full recomputation: `bash experiment/reproduce_all.sh` (about 6 h on 2 cores); add `--from-raw` to rebuild samples and OSM features from the raw files.
- Article figures: `figures/fig1.png` (Fig. 1, example designs for Cork) and `figures/fig2.png` (Fig. 2, predicted vs. observed exceedances and effectiveness vs. sampling size). `figures/supplementary/figS1.png` and `figS2.png` are supplementary and not included in the article.
- The section-to-script mapping is given in the table above.

## How to cite

Article: Narova G., Uvarov R. A., Samarin A. V., Savelev A. G., Nazarenko A. A. Single-stage optimization of urban soil sampling for detecting heavy metal contamination // Theoretical and Applied Ecology (submitted).

Repository: Narova G., Uvarov R. A., Samarin A. V., Savelev A. G., Nazarenko A. A. Single-stage optimization of urban soil sampling: source code and data [Internet resource] https://github.com/a1arick/urban-soil-sampling-single-stage

See also `CITATION.cff`.

## Licences

Code: MIT licence (`LICENSE`). Data are distributed under the terms of their owners: Contains Irish Public Sector Data (Geological Survey Ireland) licensed under a Creative Commons Attribution 4.0 International (CC BY 4.0) licence; OpenStreetMap © OpenStreetMap contributors (ODbL); Copernicus DEM GLO-30 © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under the Copernicus programme; ERA5 by the Copernicus Climate Change Service via Open-Meteo.
