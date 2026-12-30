#!/bin/bash
cd /data/projects/math/hankel_alphabet
export OMP_NUM_THREADS=${THR:-16}
for p in 3 5 7 11 13 19 23; do
 for v in RS_A4 RS_C2 RS_B4 PD_A4 PD_B4 PD_C2 TM_A4 TM_B4 TM_C2 PF_A4 PF_B4 PF_C2 PF_8blk PF_2blk; do
  for pi in 0 1; do
   f=out/drv/${v}_p${p}_pi${pi}.txt
   grep -q "slots/$v.slots p=$p parity=$pi " logs/drivers_results.txt 2>/dev/null && continue
   nice -n 10 ./bin/gstage1 drivers/$v.slots $p $pi 3 $f 2000 >> logs/drivers_results.txt 2>>logs/drivers.err
   [ -s $f ] || rm -f $f
  done
 done
done
echo DONE >> logs/drivers_results.txt
