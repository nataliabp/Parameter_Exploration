# #!/usr/bin/env bash
# # ===============================
# #  Run tumour simulations
# # ===============================

# # ==== CONFIGURATION ====
# input_dir="Input_Data"      # carpeta con los ficheros de entrada
# base_output="DATA"          # raíz donde guardar resultados

# # ==== USER CHOICES ====
# echo "Select simulation mode:"
# echo "1) Deterministic only"
# echo "2) Stochastic only"
# echo "3) Both deterministic and stochastic"
# read -p "Choice (1-3): " mode

# if [[ "$mode" == "2" || "$mode" == "3" ]]; then
#     read -p "Number of stochastic simulations to run: " n_stoch
# else
#     n_stoch=0
# fi

# read -p "Do you want to vary a parameter across runs? (y/n): " vary_param
# if [[ "${vary_param,,}" == "y" || "${vary_param,,}" == "yes" ]]; then
#     read -p "Parameter name (as appears in parameters.ini): " param_name
#     read -p "Values (space-separated): " -a param_values
# fi

# # ==== PREPARE OUTPUT FOLDERS ====
# timestamp=$(date +"%d%m%y_%H%M%S")
# results_dir="${base_output}/${timestamp}"
# mkdir -p "$results_dir"

# det_dir="$results_dir/Coarse_Grained"
# stoch_dir="$results_dir/Stochastic"
# input_copy_dir="$results_dir/Input_Data"
# mkdir -p "$det_dir" "$stoch_dir" "$input_copy_dir"

# # ==== COPY INPUT FILES ====
# cp "$input_dir"/* "$input_copy_dir"

# # ==== COMPILE CODES ====
# echo "Compiling executables..."
# gcc Coarse_Grained/Main.c Coarse_Grained/Read.c Coarse_Grained/Solver.c Coarse_Grained/Utilities.c -lgsl -lgslcblas -lm -o EXE_Coarse_Grained
# gcc Stochastic/Main.c Stochastic/Read.c Stochastic/Solver.c Stochastic/Utilities.c Stochastic/Gillespie.c -lgsl -lgslcblas -lm -o EXE_Stochastic

# # ==== helper sed (cambia SOLO el número del parámetro) ====
# # uso: set_param <ruta/parameters.ini> <nombre_param> <valor>
# set_param () {
#     local file="$1"; local name="$2"; local val="$3"
#     sed -i -E "s|^(${name}[[:space:]]*=[[:space:]]*)[0-9.eE+-]+|\1${val}|" "$file"
# }

# # ==== DETERMINISTIC ====
# if [[ "$mode" == "1" || "$mode" == "3" ]]; then
#     echo "Running Coarse Grained simulation(s)..."

#     if [[ "${vary_param,,}" == "y" || "${vary_param,,}" == "yes" ]]; then
#         # una simulación por cada valor
#         for ((i=0; i<${#param_values[@]}; i++)); do
#             value=${param_values[$i]}
#             sim_dir="${det_dir}/param_${param_name}_${value}"
#             mkdir -p "$sim_dir"
#             cp EXE_Coarse_Grained "$sim_dir/"
#             cp "$input_copy_dir"/* "$sim_dir/"

#             set_param "$sim_dir/population_parameters.ini" "$param_name" "$value"

#             ( cd "$sim_dir"
#               nohup ./EXE_Coarse_Grained pop80 oxy100 population1_parameters.ini population2_parameters.ini parameters.ini damaged80 a \
#                 > "log_det_${param_name}_${value}.txt" 2>&1 & )
#             sleep 1
#         done
#     else
#         # una simulación única
#         sim_dir="$det_dir"
#         mkdir -p "$sim_dir"
#         cp EXE_Coarse_Grained "$sim_dir/"
#         cp "$input_copy_dir"/* "$sim_dir/"
#         ( cd "$sim_dir"
#           nohup ./EXE_Coarse_Grained pop80 oxy100 population1_parameters.ini population2_parameters.ini parameters.ini damaged80 a \
#             > log_det.txt 2>&1 & )
#     fi
# fi

# # ==== STOCHASTIC ====
# if [[ "$mode" == "2" || "$mode" == "3" ]]; then
#     echo "Running stochastic simulation(s)..."

#     if [[ "${vary_param,,}" == "y" || "${vary_param,,}" == "yes" ]]; then
#         # para cada valor -> lanzar n_stoch simulaciones (sim_1..sim_n)
#         for value in "${param_values[@]}"; do
#             base_param_dir="${stoch_dir}/param_${param_name}_${value}"
#             mkdir -p "$base_param_dir"
#             for ((k=1; k<=n_stoch; k++)); do
#                 sim_dir="${base_param_dir}/sim_${k}"
#                 mkdir -p "$sim_dir"
#                 cp EXE_Stochastic "$sim_dir/"
#                 cp "$input_copy_dir"/* "$sim_dir/"

#                 set_param "$sim_dir/parameters.ini" "$param_name" "$value"

#                 ( cd "$sim_dir"
#                   nohup ./EXE_Stochastic pop100 oxy100 population1_parameters.ini population2_parameters.ini parameters.ini damaged100 a \
#                     > "log_stoch_${param_name}_${value}_run${k}.txt" 2>&1 & )
#                 sleep 1
#             done
#         done
#     else
#         # sin barrido de parámetro -> lanzar n_stoch simulaciones
#         for ((k=1; k<=n_stoch; k++)); do
#             sim_dir="${stoch_dir}/sim_${k}"
#             mkdir -p "$sim_dir"
#             cp EXE_Stochastic "$sim_dir/"
#             cp "$input_copy_dir"/* "$sim_dir/"
#             ( cd "$sim_dir"
#               nohup ./EXE_Stochastic pop100 oxy100 population1_parameters.ini population2_parameters.ini parameters.ini damaged100 a \
#                 > "log_stoch_run${k}.txt" 2>&1 & )
#             sleep 1
#         done
#     fi
# fi

# # ==== SAVE RUN INFO ====
# echo "Saving run information"
# {
#     echo "Run timestamp: $timestamp"
#     echo "Mode selected: $mode (1=det, 2=stoch, 3=both)"
#     echo "Stochastic simulations requested: $n_stoch"
#     echo "Deterministic run: $([[ $mode == 1 || $mode == 3 ]] && echo yes || echo no)"
#     if [[ "${vary_param,,}" == "y" || "${vary_param,,}" == "yes" ]]; then
#         echo "Parameter varied: $param_name"
#         echo "Values: ${param_values[*]}"
#     else
#         echo "Parameter varied: none"
#     fi
# } > "$results_dir/run_info.txt"

# echo "All simulations started. Results in: $results_dir"

# #### No funciona ejecutar los plots justo despues porque no espera a que hayan acabado todas las simulaciones y enotonces
# #### los plots salen vacíos. 
# # wait
# # echo "All simulations finished"
# # echo "Running post-simulation analysis and creating plots"
# # python3 -c "
# # from plot_functions import load_results, plot_fronts_colormap, plot_deterministic_vs_stochastic, plot_fronts_comparison_deterministic_vs_stochastic
# # base = 'DATA/${timestamp}'
# # cg, stoch = load_results(base)
# # plot_fronts_colormap(base, cg, 'CG_wave_fronts', cmap_name='viridis')
# # plot_fronts_colormap(base, stoch, 'Stoch_mean_wave_fronts', cmap_name='viridis')
# # plot_fronts_comparison_deterministic_vs_stochastic(base, 2000)
# # plot_deterministic_vs_stochastic(base, step=5)
# # "

#!/usr/bin/env bash
# ===============================
# Run tumour simulations
# ===============================

# ==== CONFIGURATION ====
input_dir="Input_Data"        # carpeta con los ficheros de entrada
base_output="DATA"            # raíz donde guardar resultados

# ==== NOMBRES DE FICHEROS USADOS POR CADA MODO (ajústalos si cambian) ====
# Determinista:
DET_POP="pop80"
DET_DAM="damaged80"
# Estocástico:
STO_POP="pop100"
STO_DAM="damaged100"
# Comunes:
OXY="oxy100"
P1="population1_parameters.ini"
P2="population2_parameters.ini"
PARAMS="parameters.ini"
LAST_ARG="a"

# ==== USER CHOICES ====
echo "Select simulation mode:"
echo "1) Deterministic only"
echo "2) Stochastic only"
echo "3) Both deterministic and stochastic"
read -p "Choice (1-3): " mode

if [[ "$mode" == "2" || "$mode" == "3" ]]; then
  read -p "Number of stochastic simulations to run: " n_stoch
else
  n_stoch=0
fi

read -p "Do you want to vary a parameter across runs? (y/n): " vary_param
if [[ "${vary_param,,}" == "y" || "${vary_param,,}" == "yes" ]]; then
  read -p "Parameter name (as appears in parameters_pop1.ini): " param_name
  read -p "Values (space-separated): " -a param_values
fi

# ==== PREPARE OUTPUT FOLDERS ====
timestamp=$(date +"%d%m%y_%H%M%S")
results_dir="${base_output}/${timestamp}"
mkdir -p "$results_dir"
det_dir="$results_dir/Coarse_Grained"
stoch_dir="$results_dir/Stochastic"
mkdir -p "$det_dir" "$stoch_dir"

# ==== COMPILE CODES ====
echo "Compiling executables..."
gcc -O2 Coarse_Grained/Main.c Coarse_Grained/Read.c Coarse_Grained/Solver.c Coarse_Grained/Utilities.c -lgsl -lgslcblas -lm -o EXE_Coarse_Grained
# gcc -O2 Stochastic/Main.c Stochastic/Read.c Stochastic/Solver.c Stochastic/Utilities.c Stochastic/Gillespie.c -lgsl -lgslcblas -lm -o EXE_Stochastic

# ==== helper sed (cambia SOLO el número del parámetro) ====
# uso: set_param <ruta/parameters.ini> <nombre_param> <valor>
set_param () {
  local file="$1"; local name="$2"; local val="$3"
  sed -i -E "s|^(${name}[[:space:]]*=[[:space:]]*)[0-9.eE+-]+|\1${val}|" "$file"
}

# ==== copiar solo inputs necesarios a Inputs/ (con verificación) ====
# uso: stage_inputs <sim_dir> <lista_de_ficheros_relativos>
stage_inputs () {
  local sim_dir="$1"; shift
  local in_dir="$input_dir"
  local dest="$sim_dir/Inputs"
  mkdir -p "$dest"
  for f in "$@"; do
    if [[ ! -f "$in_dir/$f" ]]; then
      echo "ERROR: No existe '$in_dir/$f' requerido por la simulación." >&2
      exit 1
    fi
    cp "$in_dir/$f" "$dest/"
  done
}

# ==== DETERMINISTIC ====
if [[ "$mode" == "1" || "$mode" == "3" ]]; then
  echo "Running Coarse Grained simulation(s)..."

  if [[ "${vary_param,,}" == "y" || "${vary_param,,}" == "yes" ]]; then
    # una simulación por cada valor
    for ((i=0; i<${#param_values[@]}; i++)); do
      value=${param_values[$i]}
      sim_dir="${det_dir}/param_${param_name}_${value}"
      mkdir -p "$sim_dir"
      cp EXE_Coarse_Grained "$sim_dir/"

      # Copiar solo los ficheros necesarios a Inputs/
      stage_inputs "$sim_dir" "$DET_POP" "$OXY" "$P1" "$P2" "$PARAMS" "$DET_DAM"

      # Ajustar parámetro en el parameters.ini de esta simulación
      set_param "$sim_dir/Inputs/$P1" "$param_name" "$value"
#
      # Ejecutar
      (
        cd "$sim_dir"
        nohup ./EXE_Coarse_Grained \
          "Inputs/$DET_POP" "Inputs/$OXY" \
          "Inputs/$P1" "Inputs/$P2" "Inputs/$PARAMS" \
          "Inputs/$DET_DAM" "$LAST_ARG" \
          > "log_det_${param_name}_${value}.txt" 2>&1 &
      )
      sleep 1
    done
  else
    # una simulación única
    sim_dir="$det_dir"
    mkdir -p "$sim_dir"
    cp EXE_Coarse_Grained "$sim_dir/"

    stage_inputs "$sim_dir" "$DET_POP" "$OXY" "$P1" "$P2" "$PARAMS" "$DET_DAM"

    (
      cd "$sim_dir"
      nohup ./EXE_Coarse_Grained \
        "Inputs/$DET_POP" "Inputs/$OXY" \
        "Inputs/$P1" "Inputs/$P2" "Inputs/$PARAMS" \
        "Inputs/$DET_DAM" "$LAST_ARG" \
        > log_det.txt 2>&1 &
    )
  fi
fi

# ==== STOCHASTIC ====
if [[ "$mode" == "2" || "$mode" == "3" ]]; then
  echo "Running stochastic simulation(s)..."

  if [[ "${vary_param,,}" == "y" || "${vary_param,,}" == "yes" ]]; then
    # para cada valor -> lanzar n_stoch simulaciones (sim_1..sim_n)
    for value in "${param_values[@]}"; do
      base_param_dir="${stoch_dir}/param_${param_name}_${value}"
      mkdir -p "$base_param_dir"

      for ((k=1; k<=n_stoch; k++)); do
        sim_dir="${base_param_dir}/sim_${k}"
        mkdir -p "$sim_dir"
        cp EXE_Stochastic "$sim_dir/"

        stage_inputs "$sim_dir" "$STO_POP" "$OXY" "$P1" "$P2" "$PARAMS" "$STO_DAM"

        set_param "$sim_dir/Inputs/$PARAMS" "$param_name" "$value"

        (
          cd "$sim_dir"
          nohup ./EXE_Stochastic \
            "Inputs/$STO_POP" "Inputs/$OXY" \
            "Inputs/$P1" "Inputs/$P2" "Inputs/$PARAMS" \
            "Inputs/$STO_DAM" "$LAST_ARG" \
            > "log_stoch_${param_name}_${value}_run${k}.txt" 2>&1 &
        )
        sleep 1
      done
    done
  else
    # sin barrido de parámetro -> lanzar n_stoch simulaciones
    for ((k=1; k<=n_stoch; k++)); do
      sim_dir="${stoch_dir}/sim_${k}"
      mkdir -p "$sim_dir"
      cp EXE_Stochastic "$sim_dir/"

      stage_inputs "$sim_dir" "$STO_POP" "$OXY" "$P1" "$P2" "$PARAMS" "$STO_DAM"

      (
        cd "$sim_dir"
        nohup ./EXE_Stochastic \
          "Inputs/$STO_POP" "Inputs/$OXY" \
          "Inputs/$P1" "Inputs/$P2" "Inputs/$PARAMS" \
          "Inputs/$STO_DAM" "$LAST_ARG" \
          > "log_stoch_run${k}.txt" 2>&1 &
      )
      sleep 1
    done
  fi
fi

# ==== SAVE RUN INFO ====
echo "Saving run information"
{
  echo "Run timestamp: $timestamp"
  echo "Mode selected: $mode (1=det, 2=stoch, 3=both)"
  echo "Stochastic simulations requested: $n_stoch"
  echo "Deterministic run: $([[ $mode == 1 || $mode == 3 ]] && echo yes || echo no)"
  if [[ "${vary_param,,}" == "y" || "${vary_param,,}" == "yes" ]]; then
    echo "Parameter varied: $param_name"
    echo "Values: ${param_values[*]}"
  else
    echo "Parameter varied: none"
  fi
  echo "Inputs copied per-simulation under each 'Inputs/' directory."
  echo "Deterministic inputs: $DET_POP $OXY $P1 $P2 $PARAMS $DET_DAM"
  echo "Stochastic inputs:   $STO_POP $OXY $P1 $P2 $PARAMS $STO_DAM"
} > "$results_dir/run_info.txt"

echo "All simulations started. Results in: $results_dir"

#### Nota: no se hace 'wait' para permitir ejecución en background.
# wait
# echo "All simulations finished"
# echo "Running post-simulation analysis and creating plots"
# python3 -c " ... "
