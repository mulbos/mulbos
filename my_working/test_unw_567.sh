#!/bin/bash
source /opt/intel/oneapi/setvars.sh >/dev/null 2>&1
for idc in 5 6 7; do
  (
    d="$HOME/mulbos/my_working/WZ/results_10/run_1_${idc}_pol44_seed1_scale1.0_1.0"
    cd "$d" || exit 1
    make clean >/dev/null 2>&1
    make >/dev/null 2>&1
    t0=$(date +%s.%N)
    timeout 20s env MULBOS_UNW_NEVENTS=100 ./mulbos > xs_unw.txt 2>&1
    rc=$?
    t1=$(date +%s.%N)
    dt=$(python3 -c "print(f'{$t1 - $t0:.2f}s')")
    sz=$(ls -lh events_unw.bin 2>/dev/null | awk '{print $5}')
    echo "=== IDc=$idc | rc=$rc | time=$dt | bin=$sz ==="
    grep -E 'Cross_section_value|Cross_section_error' xs.txt | sed 's/^/  [BASES] /'
    grep -E 'Unweight_|MISS|STOP' xs_unw.txt | head -n 12 | sed 's/^/  [UNW]   /'
  ) &
done
wait
