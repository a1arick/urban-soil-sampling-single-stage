#!/bin/bash
# Эксперимент «число стартовых проб» (n0 = 0, 1, 3, 6, 11, 20), 40 повторов, 5 городов, 2 потока
cd "$(dirname "$0")"
run(){ for n0 in $2; do for c in $1; do python3 evalsel_n0.py $c 40 $n0 > res/n0/log_${c}_n${n0}.txt 2>&1; done; done; }
mkdir -p res/n0
run "dublin galway" "0 1 3 6 11 20" &
run "cork limerick waterford" "0 1 3 6 11 20" &
wait
echo DONE > res/n0/DONE
