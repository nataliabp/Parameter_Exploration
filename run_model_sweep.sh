#!/usr/bin/env bash
# =============================================
#  Automated parameter sweep for tumour model
# =============================================

# ==== CONFIGURATION ====

BASE_PATH=$(pwd)
input_dir="Input_Data"
base_output="DATA"
csv_file="param_sweep.csv"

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
mkdir -p "$results_dir/Input_Data"

cp "$input_dir"/* "$results_dir/Input_Data"

det_dir="$results_dir/Coarse_Grained"
stoch_dir="$results_dir/Stochastic"
mkdir -p "$det_dir" "$stoch_dir"

# ==== COMPILE ====
echo "Compiling codes..."
gcc Coarse_Grained/Main.c Coarse_Grained/Read.c Coarse_Grained/Solver.c Coarse_Grained/Utilities.c -lgsl -lgslcblas -lm -o EXE_Coarse_Grained
gcc Stochastic/Main.c Stochastic/Read.c Stochastic/Solver.c Stochastic/Utilities.c Stochastic/Gillespie.c -lgsl -lgslcblas -lm -o EXE_Stochastic

# ==== READ CSV AND LAUNCH JOBS ====
echo "Reading parameter combinations from $csv_file ..."
tail -n +2 "$csv_file" | while IFS=',' read -r k_decay diffusion_ratio; do
    combo_name="k_decay${k_decay}_diffusion_ratio${diffusion_ratio}"
    echo "→ Running combination: k_decay=$k_decay, diffusion_ratio=$diffusion_ratio"

    # Update parameters file for this combo
    sim_dir_det="$det_dir/$combo_name"
    sim_dir_stoch="$stoch_dir/$combo_name"
    mkdir -p "$sim_dir_det" "$sim_dir_stoch"

    # Copy inputs
    cp "$results_dir/Input_Data"/* "$sim_dir_det/"
    cp "$results_dir/Input_Data"/* "$sim_dir_stoch/"

    # Modify parameters.ini for both
    sed -i "s/^\(k_decay\s*=\s*\).*/\1${k_decay}/" "$sim_dir_det/parameters.ini"
    sed -i "s/^\(diffusion_ratio\s*=\s*\).*/\1${diffusion_ratio}/" "$sim_dir_det/parameters.ini"
    cp "$sim_dir_det/parameters.ini" "$sim_dir_stoch/parameters.ini"

    # ---- Run Deterministic ----
    if [[ "$mode" == "1" || "$mode" == "3" ]]; then
        cd "$sim_dir_det"
        nohup "${BASE_PATH}/EXE_Coarse_Grained" pop100 oxy100 population1_parameters.ini population2_parameters.ini parameters.ini damaged100 a > log_det.txt 2>&1 &
        cd - >/dev/null
    fi

    # ---- Run Stochastic ----
    if [[ "$mode" == "2" || "$mode" == "3" ]]; then
        for ((i=1; i<=n_stoch; i++)); do
            sim_subdir="${sim_dir_stoch}/sim_${i}"
            mkdir -p "$sim_subdir"
            cp "$sim_dir_stoch"/* "$sim_subdir/"
            cd "$sim_subdir"
            nohup "${BASE_PATH}/EXE_Stochastic" pop100 oxy50 population1_parameters.ini population2_parameters.ini parameters.ini damaged80 a > log_stoch.txt 2>&1 &
            cd - >/dev/null
            sleep 1
        done
    fi

done

# ==== LOG ====
echo "Run timestamp: $timestamp" > "$results_dir/run_info.txt"
echo "Mode selected: $mode" >> "$results_dir/run_info.txt"
echo "Stochastic simulations per parameter: $n_stoch" >> "$results_dir/run_info.txt"
echo "All parameter combinations launched from $csv_file" >> "$results_dir/run_info.txt"

echo "All simulations started. Results in: $results_dir"
