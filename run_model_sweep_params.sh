#!/usr/bin/env bash
# =============================================
#  Automated parameter sweep for tumour model
#  (MODIFIED: copy only the input files needed)
# =============================================

# ==== CONFIGURATION ====

BASE_PATH=$(pwd)
input_dir="Input_Data"
base_output="DATA"
csv_file="param_sweep_nbp.csv"

# ==== FILES ACTUALLY USED BY THE EXECUTABLES ====
POP_FILE="pop200"
DAM_FILE="damaged200"
OXY_FILE="oxy200"
P1="population1_parameters.ini"
P2="population2_parameters.ini"
PARAMS="parameters.ini"
LAST_ARG="a"

## Para dos poblaciones cambiar el parametro en el fichero de parameters!!!!!

# ==== ASK USER ====
echo "Select simulation mode:"
echo "1) Deterministic only"
echo "2) Stochastic only"
echo "3) Both deterministic and stochastic"
read -p "Choice (1-3): " mode

if [[ "$mode" == "2" || "$mode" == "3" ]]; then
    read -p "Number of stochastic simulations per parameter: " n_stoch
else
    n_stoch=0
fi

# ==== PREPARE GLOBAL OUTPUT ====
timestamp=$(date +"%d%m%y_%H%M%S")
results_dir="${base_output}/${timestamp}"
mkdir -p "$results_dir"

det_dir="$results_dir/Coarse_Grained"
stoch_dir="$results_dir/Stochastic"
mkdir -p "$det_dir" "$stoch_dir"

# ==== COMPILE ====
echo "Compiling codes..."
gcc Coarse_Grained/Main.c Coarse_Grained/Read.c Coarse_Grained/Solver.c Coarse_Grained/Utilities.c -lgsl -lgslcblas -lm -o EXE_Coarse_Grained
# gcc Stochastic/Main.c Stochastic/Read.c Stochastic/Solver.c Stochastic/Utilities.c Stochastic/Gillespie.c -lgsl -lgslcblas -lm -o EXE_Stochastic

# ==== FUNCTION TO COPY ONLY NEEDED INPUT FILES ====
stage_inputs () {
    local sim_dir="$1"; shift
    local dest="$sim_dir/Inputs"
    mkdir -p "$dest"

    for f in "$@"; do
        if [[ ! -f "$input_dir/$f" ]]; then
            echo "❌ ERROR: Required input file '$input_dir/$f' not found."
            exit 1
        fi
        cp "$input_dir/$f" "$dest/"
    done
}

# ==== READ CSV AND RUN SIMULATIONS ====
echo "Reading parameter combinations from $csv_file ..."
tail -n +2 "$csv_file" | while IFS=',' read -r k_decay diffusion_ratio; do
    
    combo_name="k_decay${k_decay}_diffusion_ratio${diffusion_ratio}"
    echo "→ Running combination: k_decay=$k_decay, diffusion_ratio=$diffusion_ratio"

    sim_dir_det="$det_dir/$combo_name"
    sim_dir_stoch="$stoch_dir/$combo_name"
    mkdir -p "$sim_dir_det" "$sim_dir_stoch"

    # === Copy only needed files ===
    stage_inputs "$sim_dir_det"   "$POP_FILE" "$OXY_FILE" "$P1" "$P2" "$PARAMS" "$DAM_FILE"
    stage_inputs "$sim_dir_stoch" "$POP_FILE" "$OXY_FILE" "$P1" "$P2" "$PARAMS" "$DAM_FILE"

    # Modify parameters.ini for this combo
    sed -i "s/^\(k_decay\s*=\s*\).*/\1${k_decay}/"          "$sim_dir_det/Inputs/$PARAMS"
    sed -i "s/^\(diffusion_ratio\s*=\s*\).*/\1${diffusion_ratio}/" "$sim_dir_det/Inputs/$PARAMS"
    cp "$sim_dir_det/Inputs/$PARAMS" "$sim_dir_stoch/Inputs/$PARAMS"

    # ---- Run Deterministic ----
    if [[ "$mode" == "1" || "$mode" == "3" ]]; then
        (
            cd "$sim_dir_det"
            nohup "${BASE_PATH}/EXE_Coarse_Grained" \
                "Inputs/$POP_FILE" "Inputs/$OXY_FILE" \
                "Inputs/$P1" "Inputs/$P2" "Inputs/$PARAMS" \
                "Inputs/$DAM_FILE" "$LAST_ARG" \
                > log_det.txt 2>&1 &
        )
    fi

    # ---- Run Stochastic ----
    if [[ "$mode" == "2" || "$mode" == "3" ]]; then
        for ((i=1; i<=n_stoch; i++)); do
            sim_subdir="${sim_dir_stoch}/sim_${i}"
            mkdir -p "$sim_subdir"

            cp EXE_Stochastic "$sim_subdir/"
            cp -r "$sim_dir_stoch/Inputs" "$sim_subdir/"

            (
                cd "$sim_subdir"
                nohup "${BASE_PATH}/EXE_Stochastic" \
                    "Inputs/$POP_FILE" "Inputs/$OXY_FILE" \
                    "Inputs/$P1" "Inputs/$P2" "Inputs/$PARAMS" \
                    "Inputs/$DAM_FILE" "$LAST_ARG" \
                    > "log_stoch_${i}.txt" 2>&1 &
            )
            sleep 1
        done
    fi

done

# ==== LOG ====
echo "Run timestamp: $timestamp" > "$results_dir/run_info.txt"
echo "Mode selected: $mode" >> "$results_dir/run_info.txt"
echo "Stochastic simulations per parameter: $n_stoch" >> "$results_dir/run_info.txt"
echo "Inputs copied per simulation:" >> "$results_dir/run_info.txt"
echo "  $POP_FILE  $OXY_FILE  $P1  $P2  $PARAMS  $DAM_FILE" >> "$results_dir/run_info.txt"

echo "All simulations launched. Results in: $results_dir"
