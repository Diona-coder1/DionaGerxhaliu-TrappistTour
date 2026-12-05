#!/bin/bash
# A7 - focused beam search on b -> c tours (see section "A7" of the report).
# Exact commands of the runs behind the final front (8 cores, ~2 hours in total).
cd "$(dirname "$0")/.."
R=results/runs
PY="python3 -W ignore scripts/run_beam.py"
# entry from the plane of the planets (v ~ 0.5), every T0 with DV_init ~ 0, first fly-by at b, then c
ENTRY="--planets b --first-next c --T0-scan 1485 1515 0.05 --de-G 90 --workers 8"

# exploratory runs (ablation of the individual changes, B = 150)
$PY --planets b --width 150 --root-width 300 --nu 48 --nv 14 --seed 1 --de-G 90 --offsets 0 -20 --workers 8 \
    --out $R/beam_b_w150.pkl > $R/beam_b_w150.log 2>&1
$PY --planets b --width 150 --root-width 300 --nu 48 --nv 14 --seed 1 --de-G 90 --offsets 0 -20 --workers 8 \
    --per-key 40 --out $R/beam_b_w150_pk40.pkl > $R/beam_b_w150_pk40.log 2>&1
$PY --planets b --width 150 --root-width 300 --nu 48 --nv 14 --seed 1 --de-G 90 --offsets 0 -20 --workers 8 \
    --per-key 40 --window-step 8 --out $R/beam_b_w150_ws8.pkl > $R/beam_b_w150_ws8.log 2>&1
$PY --planets b --first-next c --first-window 40 160 10 --window-step 10 --window-max 100 --width 150 \
    --root-width 300 --nu 48 --nv 14 --seed 1 --de-G 90 --offsets 0 --workers 8 --per-key 20 --time-bucket 10 \
    --out $R/bc_test.pkl > $R/bc_test.log 2>&1

# main focused runs
$PY $ENTRY --u-range 0.30 0.48 91 --v-values 0.496 0.5 0.504 0.508 0.512 0.516 --first-window 40 160 10 \
    --window-step 10 --window-max 100 --width 300 --root-width 1000 --per-key 20 --time-bucket 10 --seed 1 \
    --out $R/bc_w300.pkl > $R/bc_w300.log 2>&1
$PY $ENTRY --u-range 0.30 0.48 91 --v-values 0.496 0.5 0.504 0.508 0.512 0.516 --first-window 40 170 5 \
    --window-step 10 --window-max 100 --width 1000 --root-width 1100 --per-key 30 --time-bucket 5 --seed 2 \
    --out $R/bc_w1000.pkl > $R/bc_w1000.log 2>&1
$PY $ENTRY --u-range 0.33 0.46 66 --v-values 0.5 0.504 0.508 0.512 0.516 --offsets 0 -5 -10 \
    --first-window 40 170 3 --window-step 7 --window-max 90 --width 1000 --root-width 1500 --per-key 30 \
    --time-bucket 4 --seed 7 --out $R/bc_w1000_s7.pkl > $R/bc_w1000_s7.log 2>&1
$PY $ENTRY --u-range 0.33 0.46 66 --v-values 0.5 0.504 0.508 0.512 0.516 --offsets 0 -5 \
    --first-window 45 125 2 --window-step 7 --window-max 90 --width 1200 --root-width 1500 --per-key 30 \
    --time-bucket 3 --seed 11 --out $R/bc_mid_s11.pkl > $R/bc_mid_s11.log 2>&1
$PY $ENTRY --u-range 0.33 0.46 66 --v-values 0.5 0.504 0.508 0.512 0.516 --offsets 0 -5 \
    --first-window 45 125 2 --window-step 7 --window-max 90 --width 1200 --root-width 1500 --per-key 30 \
    --time-bucket 3 --lams 0 2 4 8 12 16 24 32 48 64 --seed 13 --out $R/bc_lam_s13.pkl > $R/bc_lam_s13.log 2>&1

# fast part of the front: earlier entry (DV is spent on the entry leg)
$PY $ENTRY --u-range 0.30 0.48 46 --v-values 0.5 0.504 0.508 0.512 --offsets -15 -30 -45 -60 \
    --first-window 30 120 5 --window-step 8 --window-max 80 --width 800 --root-width 1100 --per-key 30 \
    --time-bucket 5 --seed 5 --out $R/bc_fast.pkl > $R/bc_fast.log 2>&1
$PY $ENTRY --u-range 0.30 0.48 46 --v-values 0.5 0.504 0.508 0.512 --offsets -20 -35 -50 -70 -90 \
    --first-window 25 90 3 --window-step 6 --window-max 70 --width 1000 --root-width 1500 --per-key 30 \
    --time-bucket 3 --lams 8 16 24 32 48 64 96 128 --seed 17 --out $R/bc_fast2.pkl > $R/bc_fast2.log 2>&1
$PY $ENTRY --u-range 0.30 0.48 46 --v-values 0.5 0.504 0.508 0.512 --offsets -10 -25 -40 -60 -80 -110 \
    --first-window 25 100 3 --window-step 6 --window-max 70 --width 1000 --root-width 1500 --per-key 30 \
    --time-bucket 3 --lams 12 16 24 32 48 64 96 128 --seed 19 --out $R/bc_fast3.pkl > $R/bc_fast3.log 2>&1

# final front: previous final front + all focused runs -> CMA-ES -> best 100 (A5 + A6)
python3 -W ignore scripts/make_final.py results/final_v2/final.pkl $R/bc_w300.pkl $R/bc_w1000.pkl $R/bc_fast.pkl \
    $R/bc_w1000_s7.pkl $R/bc_mid_s11.pkl $R/bc_lam_s13.pkl $R/bc_fast2.pkl $R/bc_fast3.pkl \
    --polish 200 --evals 4000 --workers 8 --out results/final
echo FOCUSED DONE
