#!/bin/bash
cd /data/projects/math/hankel_alphabet
export OMP_NUM_THREADS=32
for p in 3 7 11 19 23 5 13 17; do for pi in 0 1; do
  nice -n 10 ./bin/stage1 $p $pi 1 3 out/s1_p${p}_pi${pi}_b3.txt 200000 >> logs/stage1_results.txt 2>> logs/stage1.err
done; done
for p in 7 11; do for pi in 0 1; do
  nice -n 10 ./bin/stage1 $p $pi 4 4 out/s1_p${p}_pi${pi}_b4.txt 200000 >> logs/stage1_results.txt 2>> logs/stage1.err
done; done
echo DONE >> logs/stage1_results.txt
