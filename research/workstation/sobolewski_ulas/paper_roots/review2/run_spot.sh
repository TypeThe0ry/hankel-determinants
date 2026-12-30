#!/bin/bash
cd /data/projects/math/sobolewski_ulas/paper_roots/review2
source /root/ai-env/bin/activate
python r2_direct_mod.py 2,2,1 2 640 > r2_direct_t_m1pi_640.log 2>&1 &
while read f c; do python r2_direct_mod.py $f $c 320 > r2_direct_${c//,/_}.log 2>&1 & done < spot_list.txt
wait
echo done > r2_done.flag
