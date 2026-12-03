#!/bin/bash
# Near-ground test for the joint study: Zerihan single-element wing, production mesh (level 1, with the wake-transport
# zone), alpha = 1 deg as in the preprint, ride height = lowest point at 1 deg (preprint convention).
#   h/c = 0.090, 0.112, 0.134, 0.224
#   clean : D = 0,   TI = 0.5 %
#   wake  : D = 0.2, TI = 6 %, sigma = c, centred on the wing (dy = 0), l = 0.05 m  (+ empty-domain probe)
# Each run starts with ITERS iterations; if C_L still moves >= 0.5 % over the last 500, it is continued in steps of
# 2000 up to MAXIT and kept either way (the final change is reported).
# Usage:  bash run_nearground.sh            (NPAR=3 ITERS=4000 MAXIT=8000 by default)
# Output: results_nearground.csv, nearground_out/ (surface data, C_L histories, provenance), nearground_results.tgz
cd "$(dirname "$0")"
NPAR=${NPAR:-3}; ITERS=${ITERS:-4000}; MAXIT=${MAXIT:-8000}; STEP=${STEP:-2000}
export MESH_LEVEL=${MESH_LEVEL:-1} WAKE_REFINE=1 TURB_L=0.05
FOAM="$(cd .. && pwd)/foam.sh"; C=0.2234; OUT=results_nearground.csv; OD=nearground_out; mkdir -p $OD
HEIGHTS=${HEIGHTS:-"0.090 0.112 0.134 0.224"}
[ -f $OUT ] || echo "h_c,case,CL,CD_p,iterations,CL_change_last500_pct,settled,mesh_level,cells,q_ratio,u_ratio,angle_deg,TI_wing,shear,x_sep_c,yplus_max,yplus_mean,run" > $OUT
hist() { python3 forces.py $1 | awk '{split($2,a,"="); split($3,b,"="); printf "%s %.5f %.5f\n", $1, -a[2], b[2]}'; }
run_one() {
  local h=$1 kind=$2 name D TI yc probe line it ch cl cd cells srf
  name=ng_${kind}_h$h
  if grep -q ",$kind,.*,$name\$" $OUT; then echo "  $name already done"; return; fi
  if [ $kind = clean ]; then D=0; TI=0.005; else D=0.2; TI=0.06; fi
  yc=$(awk -v h=$h -v c=$C 'BEGIN{printf "%.5f", (h + 0.071) * c}')
  probe="1.0000,1.0000,,,"
  if [ $kind = wake ]; then                      # what the wing meets: same wake, no wing
    NO_WING=1 END_TIME=1000 ./run_case.sh ${name}_empty $h 1 $D $TI $yc $C > /dev/null 2>&1
    probe=$(python3 probe.py ${name}_empty $h --csv 2>/dev/null | tail -1); [ -z "$probe" ] && probe=",,,,"
    rm -rf ${name}_empty ${name}_empty.msh
  fi
  END_TIME=$ITERS ./run_case.sh $name $h 1 $D $TI $yc $C > /dev/null 2>&1; rm -f $name.msh
  it=$ITERS
  while :; do
    hist $name > $OD/${name}_history.txt
    [ $(wc -l < $OD/${name}_history.txt) -lt 2 ] && { echo "  $name FAILED (see cfd2d/$name/log.simpleFoam)"; echo "$h,$kind,,,$it,,FAILED,$MESH_LEVEL,,$probe,,,,$name" >> $OUT; return; }
    ch=$(tail -2 $OD/${name}_history.txt | awk 'NR==1{a=$2} NR==2{printf "%.3f", 100*($2-a)/$2}')
    awk -v c=$ch 'BEGIN{exit !(c < 0.5 && c > -0.5)}' && break
    [ $it -ge $MAXIT ] && break
    it=$((it + STEP)); echo "  $name: C_L still moving ${ch}% -> continuing to $it"
    "$FOAM" "cd $name && foamDictionary system/controlDict -entry endTime -set $it > /dev/null && foamDictionary system/controlDict -entry startFrom -set latestTime > /dev/null && simpleFoam > log.simpleFoam.$it 2>&1"
  done
  read _ cl cd <<< "$(tail -1 $OD/${name}_history.txt)"
  cells=$(grep -m1 "cells:" $name/log.checkMesh | awk '{print $2}')
  srf=$(python3 surface.py $name 2>/dev/null | tail -1); cp $name/surface_*.txt $OD/${name}_surface.txt 2>/dev/null
  local xs ypm ypa st
  xs=$(echo "$srf" | sed -n 's/.*x_sep_c=\([0-9.]*\).*/\1/p'); ypm=$(echo "$srf" | sed -n 's/.*yplus_max=\([0-9.]*\).*/\1/p'); ypa=$(echo "$srf" | sed -n 's/.*yplus_mean=\([0-9.]*\).*/\1/p')
  st=$(awk -v c=$ch 'BEGIN{print (c < 0.5 && c > -0.5) ? "yes" : "no"}')
  echo "$h,$kind,$cl,$cd,$it,$ch,$st,$MESH_LEVEL,$cells,$probe,$xs,$ypm,$ypa,$name" >> $OUT
  echo "  $name  C_L = $cl  (change over last 500: ${ch}%, $it iterations)  x_sep/c = $xs  q_wing/q_inf = ${probe%%,*}"
}
# provenance for the co-author
{ echo "date: $(date -u +%Y-%m-%dT%H:%MZ)"; "$FOAM" --info 2>&1 | tail -1
  echo "settings: MESH_LEVEL=$MESH_LEVEL WAKE_REFINE=1 TURB_L=0.05 ITERS=$ITERS MAXIT=$MAXIT alpha=1 deg (Table 2 as tabulated)"
  echo "ride height: lowest point of the wing at the 1 deg attitude (preprint convention; Zerihan's 0-deg definition puts the wing 0.0009c lower)"
  echo "script checksums (md5):"; md5sum mesh.py make_case.py run_case.sh forces.py probe.py surface.py run_nearground.sh ../foam.sh; } > $OD/provenance.txt
jobs_list=(); for h in $HEIGHTS; do for k in clean wake; do jobs_list+=("$h $k"); done; done
echo "Running ${#jobs_list[@]} cases ($NPAR at a time, $ITERS iterations, up to $MAXIT if still moving) ..."
start=$(date +%s)
for j in "${jobs_list[@]}"; do
  while [ $(jobs -rp | wc -l) -ge $NPAR ]; do sleep 10; done
  run_one $j &
  sleep 2
done
wait
# retention at each height
python3 - <<'EOF' >> nearground_out/summary.txt
import pandas as pd
d = pd.read_csv("results_nearground.csv"); d = d[d.settled.isin(["yes", "no"])]
c = d[d.case == "clean"].set_index("h_c"); w = d[d.case == "wake"].set_index("h_c")
print("h/c   CL_clean  CL_wake  retention  q_wing/q_inf  R/q    x_sep clean -> wake   settled (clean, wake)")
for h in sorted(set(c.index) & set(w.index)):
    R = w.CL[h] / c.CL[h]
    print(f"{h:.3f}  {c.CL[h]:.4f}   {w.CL[h]:.4f}   {R:.4f}     {w.q_ratio[h]:.4f}      {R / w.q_ratio[h]:.3f}  {c.x_sep_c[h]:.3f} -> {w.x_sep_c[h]:.3f}        {c.settled[h]}, {w.settled[h]}")
EOF
cat nearground_out/summary.txt
tar czf nearground_results.tgz $OUT $OD
echo "Done in $(( ($(date +%s) - start) / 60 )) min. Send nearground_results.tgz (cfd2d folder)."
