<a id="en"></a>

# Single-stage optimization of urban soil sampling

[![Python 3.14](https://img.shields.io/badge/Python-3.14-3776AB?style=flat-square&logo=python&logoColor=white)](requirements.txt)
[![License: MIT](https://img.shields.io/badge/License-MIT-2ea44f?style=flat-square)](LICENSE)
[![Research: Ecology](https://img.shields.io/badge/Research-Ecology-6c757d?style=flat-square)](#research-methodology)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0008--2590--3894-A6CE39?style=flat-square&logo=orcid&logoColor=white)](https://orcid.org/0009-0008-2590-3894)

**English** | [Русский](#ru)

Geostatistical optimization of urban soil sampling networks for heavy metal contamination detection.

**Software author:** Galiya Narova (PhD student, Faculty of Biotechnologies, ITMO University)

## Study overview

| 1,960 | 5 | 6 |
| :---: | :---: | :---: |
| **Soil samples** (GSI Tellus) | **Study areas** (Irish cities) | **Baseline methods** |

<p align="center">
  <img src="figures/fig1.png" alt="Example sampling designs in Cork: developed method vs. categorical scheme and random sampling" width="100%">
  <br>
  <em>Fig. 1. Example sampling network designs in Cork: developed method, categorical scheme, and random sampling.</em>
</p>

## Verification of numerical results

Verify all reported numbers, tables, and statistical tests from the saved results in a few seconds:

```bash
pip install -r requirements.txt
cd experiment
python3 check_numbers.py
```

The script outputs sample counts per city, summary tables, per-city gains, Benjamini–Hochberg adjusted comparisons, bootstrap confidence intervals, sensitivity to λ, feature ablation, threshold robustness, results at n₀ = 0, and exceedance count forecasts.

## Research methodology

All sampling locations are chosen before fieldwork begins:

1. **Prior geostatistical model** — for each element, a prior regression model of log-concentrations is built from open spatial data (OpenStreetMap pollution sources and land use, Copernicus DEM elevation, ERA5 wind roses).
2. **Cross-city transfer** — model parameters are transferred from other cities via empirical Bayes estimation.
3. **Sampling optimization criterion** — sampling points are selected greedily by balancing the probability of exceeding a contamination threshold (weight 1 − λ) and prediction uncertainty reduction (weight λ), with λ = 0.5.

Validation is performed on **1,960 topsoil samples** across five Irish cities (Dublin, Cork, Limerick, Galway, Waterford; Geological Survey Ireland, Tellus) using a leave-one-city-out design with 40 random splits per city (60 for RMSE, λ, and feature ablation; 41 for Dublin). The approach is benchmarked against six baselines: categorical (quota) scheme, k-means, conditioned Latin hypercube (cLHS), kriging variance minimization, mutual information maximization, and random sampling.

## Computational experiment results

<p align="center">
  <img src="figures/fig2.png" alt="Predicted vs. observed exceedances and sampling effectiveness" width="100%">
  <br>
  <em>Fig. 2. Predicted vs. observed exceedances per element and sampling effectiveness as a function of sample size.</em>
</p>

<details>
<summary><strong>Where to find each result (scripts &amp; output files)</strong></summary>

| Analysis / Figure | Script | Result file |
|---|---|---|
| Sample counts per city | `eco_eval.py` (`indices`) | `samples.csv` |
| Main table (capture rate, RMSE) | `evalsel.py` → `eco_eval.py`; RMSE: `evalcity.py` → `stats.py` | `eco_summary.csv`, `summary_plain.csv` |
| Benjamini–Hochberg (60, 28, 20 tests) & bootstrap (2,000 resamples) | `stats_bh.py` | `stats_bh_paired.csv`, `stats_bh_median50.csv` |
| Fig. 1 (example designs, Cork) | `figs_tpe.py` | `res/sel_cork.pkl` |
| Parameter λ & feature ablation | `evalcity.py` → `stats.py` | `summary_plain.csv` |
| Threshold robustness | `thr_robust.py` | `thr_robust_*.csv` |
| Results at n₀ = 0 and other n₀ | `run_n0.sh` → `evalsel_n0.py` → `eco_eval.py n0` | `eco_n0_*.csv` |
| Fig. 2 (exceedance forecast & effectiveness vs. budget) | `budget_calib.py`, `figs_tpe.py` | `budget_calib.csv` |
| Supplementary Fig. S1 (capture rate vs. budget) | `eco_eval.py`, `figs_tpe.py` | `eco_summary.csv` |
| Supplementary Fig. S2 (preliminary sample count n₀) | `eco_eval.py n0`, `figs_tpe.py` | `eco_n0_summary.csv` |

</details>

## Reproduction of computational experiments

```bash
cd experiment
bash reproduce_all.sh             # ~6 h on 2 CPU cores
bash reproduce_all.sh --from-raw  # also rebuild samples and OSM features from raw files
```

For `--from-raw`, download [ireland-and-northern-ireland-latest.osm.pbf](https://download.geofabrik.de/europe/ireland-and-northern-ireland-latest.osm.pbf) (>100 MB) and place it in `data/osm/`. Pre-extracted OSM features are already included in `experiment/osm_ie.json`.

## Repository structure

| Directory | Contents |
|---|---|
| `data/gsi/` | Raw GSI Tellus geochemical survey tables (Dublin G8; Cork, Galway, Limerick, Waterford G12) with metadata and licence |
| `data/dem/` | Copernicus DEM GLO-30 tiles (`fetch_dem.sh` downloads them anew) |
| `data/wind/` | Hourly ERA5 wind data for 2015–2024 and wind roses (`fetch_wind.py` downloads them anew) |
| `experiment/` | Model and experiment scripts, saved results (`*.csv`, `eb/` prior models, `res/` designs and logs) |
| `figures/` | Publication figures `fig1.png`, `fig2.png` (grayscale, 600 dpi) and `figures/supplementary/` (`figS1.png`, `figS2.png`) |

Core modules: `features.py` (spatial features), `model.py` (prior model), `fit_eb.py` (empirical Bayes transfer), `sel.py` (selection criterion and baselines).

## Computational environment

Tested with **Python 3.14**; exact package versions are pinned in [`requirements.txt`](requirements.txt). All random splits use fixed seeds for deterministic reproduction.

## Citation

If you use this code or data, please cite this repository via [`CITATION.cff`](CITATION.cff) (or GitHub's **Cite this repository** button):

> Narova, G. (2026). *Single-stage optimization of urban soil sampling for detecting heavy metal contamination: code and data*. https://github.com/a1arick/urban-soil-sampling-single-stage

## Licensing

- **Code:** [MIT License](LICENSE) — Copyright © 2026 G. Narova.
- **Third-party data:**
  - Soil geochemistry (Tellus): Contains Irish Public Sector Data (Geological Survey Ireland) licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (licence and metadata files are in `data/gsi/`).
  - OpenStreetMap: © OpenStreetMap contributors, [ODbL](https://www.openstreetmap.org/copyright).
  - [Copernicus DEM GLO-30](https://copernicus-dem-30m.s3.amazonaws.com/readme.html): © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under the Copernicus programme.
  - ERA5: Copernicus Climate Change Service, retrieved via [Open-Meteo](https://open-meteo.com/en/docs/historical-weather-api).

---

<a id="ru"></a>

# Одноэтапная оптимизация пробоотбора городских почв

[English](#en) | **Русский**

Геостатистическая оптимизация сетей пробоотбора городских почв для выявления загрязнения тяжёлыми металлами.

**Автор программного обеспечения:** Галия Нарова (аспирант, факультет биотехнологий, Университет ИТМО) · [ORCID](https://orcid.org/0009-0008-2590-3894)

## Общая характеристика исследования

| 1 960 | 5 | 6 |
| :---: | :---: | :---: |
| **Проб почв** (GSI Tellus) | **Городов исследования** (Ирландия) | **Базовых методов сравнения** |

Репозиторий позволяет за несколько секунд проверить все числа, таблицы и рисунки по сохранённым результатам, а также полностью пересчитать эксперимент из исходных открытых данных.

## Проверка численных результатов

```bash
pip install -r requirements.txt
cd experiment
python3 check_numbers.py
```

Скрипт выводит число проб по городам, сводную таблицу, приросты по городам, результаты поправки Бенджамини–Хохберга, медианы с бутстреп-интервалами, влияние параметра λ, абляцию признаков, устойчивость к выбору порога, результаты при n₀ = 0 и проверку прогноза числа превышений.

## Методология исследования

Все точки пробоотбора выбираются до начала полевых работ:

1. **Априорная геостатистическая модель** — для каждого элемента строится регрессионная модель логарифма концентрации по открытым пространственным данным (источники загрязнения и застройка из OpenStreetMap, рельеф Copernicus DEM, розы ветров ERA5).
2. **Перенос параметров** — параметры модели переносятся с других территорий с помощью эмпирического байесовского оценивания.
3. **Критерий оптимизации пробоотбора** — точки выбираются по критерию, объединяющему вероятность превышения порогового уровня загрязнения (вес 1 − λ) и снижение неопределённости прогноза (вес λ), λ = 0,5.

Проверка выполнена на **1 960 пробах поверхностного слоя почв** пяти городов Ирландии (Дублин, Корк, Лимерик, Голуэй, Уотерфорд; Geological Survey Ireland, Tellus). Каждый город поочерёдно исключался из оценивания параметров, затем 40 раз случайно делился на допустимые точки и контрольную выборку (для RMSE, параметра λ и абляции признаков — 60 раз, для Дублина — 41). Метод сравнивался с шестью базовыми схемами: категориальной (квотной), методом k-средних, условным латинским гиперкубом, минимизацией дисперсии кригинга, максимизацией взаимной информации и случайным отбором.

## Результаты вычислительных экспериментов

<details>
<summary><strong>Таблица соответствия разделов, скриптов и файлов результатов</strong></summary>

| Раздел / рисунок | Скрипт | Файл результата |
|---|---|---|
| Число проб по городам | `eco_eval.py`, функция `indices` | `samples.csv` |
| Сводная таблица (доля выявленных проб, RMSE) | `evalsel.py` → `eco_eval.py`; RMSE: `evalcity.py` → `stats.py` | `eco_summary.csv`, `summary_plain.csv` |
| Поправка BH (60, 28 и 20 сравнений), бутстреп (2000 повторов) | `stats_bh.py` | `stats_bh_paired.csv`, `stats_bh_median50.csv` |
| Рис. 1 (пример размещения, Корк) | `figs_tpe.py` | `res/sel_cork.pkl` |
| Параметр λ, абляция признаков | `evalcity.py` → `stats.py` | `summary_plain.csv` |
| Устойчивость к выбору порога | `thr_robust.py` | `thr_robust_*.csv` |
| Результаты при n₀ = 0 и других n₀ | `run_n0.sh` → `evalsel_n0.py` → `eco_eval.py n0` | `eco_n0_*.csv` |
| Рис. 2 (прогноз числа превышений и результативность от объёма пробоотбора) | `budget_calib.py`, `figs_tpe.py` | `budget_calib.csv` |
| Доп. рис. S1 (доля выявленных проб от объёма пробоотбора) | `eco_eval.py`, `figs_tpe.py` | `eco_summary.csv` |
| Доп. рис. S2 (число предварительных проб n₀) | `eco_eval.py n0`, `figs_tpe.py` | `eco_n0_summary.csv` |

</details>

## Воспроизведение вычислительных экспериментов

```bash
cd experiment
bash reproduce_all.sh             # около 6 ч на 2 ядрах
bash reproduce_all.sh --from-raw  # также пересобрать пробы и объекты OSM из исходных файлов
```

Для `--from-raw` нужен файл OpenStreetMap [ireland-and-northern-ireland-latest.osm.pbf](https://download.geofabrik.de/europe/ireland-and-northern-ireland-latest.osm.pbf) (более 100 МБ), его следует положить в `data/osm/`. Результат извлечения объектов уже сохранён в `experiment/osm_ie.json`.

## Структура репозитория

| Папка | Содержимое |
|---|---|
| `data/gsi/` | исходные таблицы геохимической съёмки GSI Tellus (Дублин G8; Корк, Голуэй, Лимерик, Уотерфорд G12) с метаданными и лицензией |
| `data/dem/` | тайлы Copernicus DEM GLO-30; `fetch_dem.sh` загружает их заново |
| `data/wind/` | часовые данные ветра ERA5 за 2015–2024 гг. и розы ветров; `fetch_wind.py` загружает их заново |
| `experiment/` | код модели и экспериментов, сохранённые результаты (`*.csv`, `eb/` — априорные модели, `res/` — планы отбора и журналы) |
| `figures/` | рисунки `fig1.png` и `fig2.png` (оттенки серого, 600 dpi); `figures/supplementary/` — дополнительные рисунки `figS1.png` и `figS2.png` |

Основные модули: `features.py` (признаки), `model.py` (априорная модель), `fit_eb.py` (эмпирический байесовский перенос параметров), `sel.py` (критерий отбора и методы сравнения).

## Вычислительная среда

Python 3.14; версии пакетов указаны в [`requirements.txt`](requirements.txt). Случайные разбиения фиксированы начальными значениями генератора, поэтому повторный запуск даёт те же результаты.

## Цитирование

Машиночитаемое описание для цитирования — в [`CITATION.cff`](CITATION.cff) (кнопка **Cite this repository** на GitHub):

> Нарова Г. (2026). *Одноэтапная оптимизация пробоотбора городских почв: исходный код и данные*. https://github.com/a1arick/urban-soil-sampling-single-stage

## Условия лицензирования

- **Код:** лицензия [MIT](LICENSE) — Copyright © 2026 G. Narova.
- **Данные третьих сторон:**
  - геохимия почв (программа Tellus): Contains Irish Public Sector Data (Geological Survey Ireland) licensed under a [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/) licence; файлы лицензии и метаданных лежат в `data/gsi/`;
  - OpenStreetMap: © участники OpenStreetMap, [ODbL](https://www.openstreetmap.org/copyright);
  - [Copernicus DEM GLO-30](https://copernicus-dem-30m.s3.amazonaws.com/readme.html): © DLR e.V. 2010–2014 и © Airbus Defence and Space GmbH 2014–2018, предоставлено в рамках программы Copernicus;
  - ERA5: Copernicus Climate Change Service, получено через [Open-Meteo](https://open-meteo.com/en/docs/historical-weather-api).
