#!/bin/bash
# Полный пересчёт всех результатов, таблиц и рисунков статьи. Запуск из папки experiment/.
# Full recomputation of all results, tables and figures. Run from experiment/.
# Все промежуточные результаты уже лежат в репозитории, поэтому любой шаг можно запустить отдельно.
# Время на 2 ядрах / time on 2 cores: шаг 1 ~1,5 ч, шаг 2 ~3 ч, шаг 5 ~1 ч, остальное < 30 мин.
set -e
cd "$(dirname "$0")"
C="dublin cork galway limerick waterford"
if [ "$1" == "--from-raw" ]; then
  # 0. Сырые данные -> пробы и объекты OSM. Нужен файл Geofabrik (>100 МБ, в репозиторий не входит):
  #    https://download.geofabrik.de/europe/ireland-and-northern-ireland-latest.osm.pbf -> ../data/osm/
  python3 build_samples.py                                   # -> samples.csv, bbox.json
  python3 extract_osm.py ../data/osm/ireland-and-northern-ireland-latest.osm.pbf bbox.json osm_ie.json
fi
# 1. Эмпирический Байес: априорные модели «город вне обучения» -> eb/<вариант>_<город>.pkl
for c in $C; do python3 fit_eb.py full $c > eb/log_full_$c.txt; done          # также eb/nowind_*, eb/grid_*
for c in $C; do for v in plain nosrc nobg; do python3 fit_eb.py $v $c > eb/log_${v}_$c.txt; done; done
# 2. Основной прогон «город вне обучения»: RMSE, абляция признаков, параметр λ -> res/<город>_0.csv
for c in $C; do python3 evalcity.py $c 60 0 > res/$c.log; done
python3 stats.py                                             # -> summary_plain.csv, stats_paired.csv
# 3. Планы отбора при n0 = 6 (40 разбиений) и устойчивость к порогу
for c in $C; do python3 evalsel.py $c 40 > res/sel_$c.log; done
python3 thr_robust.py                                        # -> thr_robust_*.csv
# 4. Экологические критерии Zc >= 16, RI >= 300, RI >= 150, превышение ОДК (таблица статьи)
python3 eco_eval.py                                          # -> eco_raw.csv, eco_summary.csv, eco_paired.csv
# 5. Число предварительных проб n0 = 0, 1, 3, 6, 11, 20 (доп. рис. S2)
bash run_n0.sh
python3 eco_eval.py n0                                       # -> eco_n0_*.csv
# 6. Поправка Бенджамини–Хохберга и бутстреп-интервалы медиан
python3 stats_bh.py                                          # -> stats_bh_paired.csv, stats_bh_median50.csv
# 7. Прогноз числа превышений (рис. 2)
python3 budget_calib.py                                      # -> budget_calib.csv
# 8. Рисунки 1–2 и дополнительные S1–S2 (оттенки серого, 600 dpi) -> ../figures/
python3 figs_tpe.py
python3 check_numbers.py
