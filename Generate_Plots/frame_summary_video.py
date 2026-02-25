import os
import re
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import imageio
import math
import seaborn as sns
from matplotlib.lines import Line2D
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, LinearSegmentedColormap

# =============================================================
#               CONFIGURACIÓN DE ESTILO GLOBAL
# =============================================================
# =============================================================
#               ESTILO GLOBAL CENTRALIZADO
# =============================================================

def set_plot_style():

    sns.set_theme(style="ticks", context="talk")

    plt.rcParams.update({

        # ======= FUENTES =======
        "font.size": 16,
        "axes.labelsize": 16,
        "axes.titlesize": 18,
        "legend.fontsize": 14,
        "xtick.labelsize": 16,
        "ytick.labelsize": 16,

        # ======= EJES =======
        "axes.linewidth": 1.5,
        "axes.edgecolor": "black",

        # ======= TICKS =======
        "xtick.major.size": 6,
        "ytick.major.size": 6,
        "xtick.major.width": 1.5,
        "ytick.major.width": 1.5,
        "xtick.direction": "out",
        "ytick.direction": "out",

        # ======= FIGURA =======
        "figure.facecolor": "white",
        "axes.facecolor": "white",

        # ======= GRID =======
        "axes.grid": False,

        # ======= LEYENDA =======
        "legend.frameon": False,

        # ======= DPI EXPORTACIÓN =======
        "figure.dpi": 300,
    })
# plt.rcParams.update({
#     "font.size": 14,
#     "axes.labelsize": 16,
#     "axes.titlesize": 16,
#     "legend.fontsize": 12,
#     "axes.linewidth": 1.5,
#     "axes.facecolor": "#FFFFFF",     # El fondo gris-azulado de Plotly
#     'grid.color': 'white',            # Rejilla blanca
#     'axes.grid': False,                # Activar rejilla
#     'axes.edgecolor': 'black',         # Sin bordes exteriores
#     'figure.facecolor': 'white',      # Fondo exterior blanco
# })
# =============================================================
#               FUNCIONES AUXILIARES
# =============================================================

def detectar_frente_pendiente(pop):
    """Detecta el frente de onda por la máxima derivada."""
    pop = np.asarray(pop)
    if len(pop) < 3:
        return len(pop)//2
    deriv = np.abs(np.diff(pop))
    return int(np.argmax(deriv))

def leer_parametro(nombre, path):
    """Lee parámetros del archivo .ini."""
    with open(path, "r") as f:
        for line in f:
            if line.strip().startswith(nombre):
                parts = line.replace("=", " ").split()
                try:
                    return float(parts[1])
                except ValueError:
                    pass
    raise ValueError(f"No se encontró el parámetro '{nombre}' en {path}")

def ordenar(lista):
    """Ordena ficheros tipo OutXXX.txt."""
    return sorted(lista, key=lambda x: int(x.split('.')[0][3:]))

# =============================================================
#               PROCESADO DE SIMULACIÓN
# =============================================================

def process_simulation(
    window,
    sim_base_path,
    indices,
    step=1,
    make_video=True,
    frame_folder_name="frames"
):
    set_plot_style()
    
    # 0. Rutas internas
    folder_pop_normal  = os.path.join(sim_base_path, "OutputValuesPopulationa")
    folder_pop_damaged = os.path.join(sim_base_path, "OutputValuesTumoura")
    folder_oxy         = os.path.join(sim_base_path, "OutputValuesOxygena")

      # Detectar ficheros
    files_pop_normal  = ordenar([f for f in os.listdir(folder_pop_normal)  if f.endswith(".txt")])[::step]
    files_pop_damaged = ordenar([f for f in os.listdir(folder_pop_damaged) if f.endswith(".txt")])[::step]
    files_oxy         = ordenar([f for f in os.listdir(folder_oxy)         if f.endswith(".txt")])[::step]

    population_parameters_path = os.path.join(sim_base_path, "Inputs", "population1_parameters.ini")
    parameters_path = os.path.join(sim_base_path, "Inputs", "parameters.ini")

    if not os.path.isfile(parameters_path):
        alt = os.path.join(sim_base_path, "parameters.ini")
        parameters_path = alt if os.path.isfile(alt) else None

    if not parameters_path:
        raise FileNotFoundError(f"No se encontró parameters.ini en {sim_base_path}")

    # Leer parámetros
    S  = leer_parametro("source_oxygen",  parameters_path)
    k1 = leer_parametro("k_consumption",  parameters_path)
    k2 = leer_parametro("k_decay",        parameters_path)
    tau_p = leer_parametro("tau_p",        population_parameters_path)
    Dc = leer_parametro("diff_coef",      parameters_path)
    Nl = leer_parametro("n_lengthscales", parameters_path) ## number of lengthscales being simulated 
    N = len(np.loadtxt(os.path.join(folder_pop_normal, files_pop_normal[0])))
    l = np.sqrt(Dc*tau_p)
 
    ## Delta x para pintar el espacio físico 
    dx = l * Nl/N
    num_frames = min(len(files_pop_normal), len(files_pop_damaged), len(files_oxy))

    # 3. Rango global para ejes estáticos
    min_pop, max_pop = 0.0, -float("inf")
    min_oxy, max_oxy = 0.0, -float("inf")
    
    for i in range(num_frames):
        p_n = np.loadtxt(os.path.join(folder_pop_normal, files_pop_normal[i]))
        p_d = np.loadtxt(os.path.join(folder_pop_damaged, files_pop_damaged[i]))
        o   = np.loadtxt(os.path.join(folder_oxy, files_oxy[i]))
        max_pop = max(max_pop, p_n.max(), p_d.max())
        max_oxy = max(max_oxy, o.max())
    
    max_pop *= 1.1
    max_oxy *= 1.1

    # 4. Carpeta de frames
    FRAME_FOLDER = os.path.join(sim_base_path, frame_folder_name)
    os.makedirs(FRAME_FOLDER, exist_ok=True)
    x = np.arange(N)*dx
    print(len(x))

    real_time =[50*i for i in indices]## each file corresponds to 50 cell cycles (main loop of main.c, see how files are stored)
    
    # 5. Generar Frames
    for i in range(num_frames):
    # for i in indices: 
    # for i in range(0, num_frames, 5):
        pop_n = np.loadtxt(os.path.join(folder_pop_normal,  files_pop_normal[i]))
        pop_d = np.loadtxt(os.path.join(folder_pop_damaged, files_pop_damaged[i]))
        oxy   = np.loadtxt(os.path.join(folder_oxy,         files_oxy[i]))

        # Lógica de Error
        denom = k1 * (pop_n * (k2/k1) + pop_d * (k2/k1)) + k2
        err = np.abs((oxy * (S/k2)) - S / denom)
        
        # Detecta el frente 
        front = math.floor((detectar_frente_pendiente(pop_n) + detectar_frente_pendiente(oxy)) / 2)
       
   
  
        fig, ax = plt.subplots(figsize=(5, 4))

        ## Host population 
        ax.plot(x, pop_n, color="#527787ff", linewidth=3.2,  ls="--", label="Host")
        ## Invader population
        ax.plot(x, pop_d, color="#527787ff", linewidth=3.2, label="Invader")

        ax.set_xlabel("Spatial domain (mm)")
        ax.set_ylabel("Population Density")
        ax.set_ylim(0, 80) # he fijado el 80 porque se que es el maximo para que quede bonito, pero se puede poner max_pop para que cuadre con cualquier dato

        # Oxygen
        ax_oxy = ax.twinx()
        ax_oxy.spines["right"].set_position(("axes", 1.08))
        # ax_oxy.plot(x, oxy, color="#FFA630", linewidth=3.1, label="Oxygen")
        ax_oxy.plot(x, oxy, color="#FFD66F", linewidth=3.1, label="Oxygen")
        ax_oxy.set_ylabel("Oxygen")
        ax_oxy.set_ylim(min_oxy, max_oxy)
        # ax_oxy.spines["right"].set_color("#D3DE70")

        # Error
        ax_err = ax.twinx()
        ax_err.spines["right"].set_position(("axes", 1.33))
        ax_err.set_yscale("log")
        ax_err.set_ylim(1e-14, 1e-1)
        # ax_err.plot(x, err, color="#FF5964", linewidth=3.0, linestyle=":", label="Error")
        ax_err.plot(x, err, color="#FF4D4D", linewidth=3.0, linestyle=":", label="Error")
        ax_err.set_ylabel("Error")
 

        # Pintar la zona del frente para ver si lo estamos cogiendo bien
        # ax.axvspan(front-window, front+window, color="cyan", alpha=0.1, label="Front area")
        
        ## Estilo 
        for a in [ax, ax_oxy, ax_err]:
            a.spines["top"].set_visible(False)
            a.spines["left"].set_linewidth(1.5)
            a.spines["bottom"].set_linewidth(1.5)
        ax.spines["right"].set_visible(False)
        ax.set_ylim(bottom = 0)
        ax.set_xlim(xmin = 0)

        # Leyenda única
        lines, labels = [], []
        for a in (ax, ax_oxy, ax_err):
            l, lab = a.get_legend_handles_labels()
            lines += l
            labels += lab
        ax.legend(lines, labels, loc="upper right", fontsize=10, frameon=False)
        cell_cycle = 50 * i 
       
        plt.title(f"{cell_cycle} Cell cycles", pad=15)
        
        frame_path = os.path.join(FRAME_FOLDER, f"frame_{i:04d}.svg")
        plt.savefig(frame_path ,bbox_inches='tight')
        plt.close()

    # 6. Crear Video
    if make_video:
        video_path = os.path.join(sim_base_path, "simulation_evolution.mp4")
        with imageio.get_writer(video_path, fps=10) as vid:
            for i in range(num_frames):
                frame_path = os.path.join(FRAME_FOLDER, f"frame_{i:04d}.png")
                vid.append_data(imageio.v2.imread(frame_path))

    # FIGURA EVOLUCION TEMPORAL DE VARIOS FRAMES EN UNA MISMA FIGURA (SIN EL ERROR)
    cmap_pop = sns.color_palette("ch:s=-9.,r=.3", as_cmap=True)
    cmap_oxy = sns.color_palette("ch:s=-.5,r=.1", as_cmap=True)
    norm = Normalize(vmin=real_time[0], vmax=real_time[-1])
    norm_oxy = Normalize(vmin=real_time[0], vmax=real_time[-1])
   
  
    fig, ax = plt.subplots(figsize=(5, 4))

   


    ax.set_xlabel("Spatial domain (mm)")
    ax.set_ylabel("Population Density")

    for i in indices:
        # Usamos el colormap de oxígeno para las líneas basado en el tiempo (ciclos)
        color_current = cmap_oxy(norm_oxy(i * 50))

    # (Invading tissue - Línea sólida según tu leyenda)
        pop_d = np.loadtxt(os.path.join(folder_pop_damaged,  files_pop_damaged[i]))
        # y_inv = np.array([float(l) for l in f])[:-1]
        # print(len(y_inv))
        
        ax.plot(x, pop_d, color=color_current, lw=3.0, ls="-")
        # Población (Normal tissue - Línea discontinua según tu leyenda)
        # with open(os.path.join(folder_pop_normal, files_pop_normal[i])) as f:
        pop_n = np.loadtxt(os.path.join(folder_pop_normal,  files_pop_normal[i]))

        # y_pop = np.array([float(l) for l in f])[:-1]
        ax.plot(x, pop_n, color=color_current, lw=3.5, ls="--", alpha=0.8)


    # ===== 5. LEYENDA PERSONALIZADA =====
    legend_resident = Line2D([0], [0], color="#5E89A4", lw=3.0, ls="--", label="Host")
    legend_invading = Line2D([0], [0], color="#5E89A4", lw=3.5, ls="-", label="Invasor")

    ax.legend(
        handles=[ legend_invading, legend_resident],
        loc="upper right",
        frameon=False
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_ylim(0,80) ## so that we can compare the steady stated of 2 different simulations (with different lambdas or other params)
    ax.set_xlim(xmin = 0)
  
    # ===== 6. COLORBAR (TIEMPO) =====
    sm = ScalarMappable(norm=norm, cmap=cmap_oxy)
    sm.set_array([])

    cbar = plt.colorbar(sm, ax=ax, pad=0.03)
    cbar.set_label("Cell cycles")
    cbar.set_ticks(real_time)
    # cbar.ax.tick_params(size=0) # Pone el tamaño de las marcas a cero
    cbar.set_ticklabels([str(t) for t in real_time])
    cbar.outline.set_linewidth(0)  # Limpio, sin borde

    # # 7. Resumen 2x2
    # fig, axes = plt.subplots(2, 2, figsize=(16, 12))
    # axes = axes.flatten()
    # for ax_sub, idx in zip(axes, indices):
    #     path = os.path.join(FRAME_FOLDER, f"frame_{idx:04d}.svg")
    #     if os.path.exists(path):
    #         img = mpimg.imread(path)
    #         ax_sub.imshow(img)
    #         ax_sub.axis("off")
    #         # ax_sub.set_title(f"Step {idx}", fontweight="bold")
    
    #     plt.tight_layout()
    #     plt.savefig(os.path.join(sim_base_path, "frame_summary.svg"),format="svg", transparent=True)
    #     # plt.show()
    #     plt.close()
    frame_path = os.path.join(FRAME_FOLDER, f"evolution_in_time.svg")
    plt.savefig(frame_path, bbox_inches='tight')
    plt.close()
    print(f"[{os.path.basename(sim_base_path)}]Figuras listas!!!!")
# =============================================================
#               EJECUCIÓN
# =============================================================
# =============================================================
#               EJECUCIÓN PRINCIPAL
# =============================================================
if __name__ == "__main__":
    # Configura aquí tus rutas para probar el script directamente
    MIS_INDICES = [ 1,5, 15, 25, 35]
    
    BASE = "/home/nbrinas/Parameter_Exploration/DATA/2025/160126_145944/Coarse_Grained"

    ######### For all combination of parameters: ALL SIMULATIONS 

    # det_root = os.path.join(BASE, "Coarse_Grained")
    # if os.path.isdir(det_root):
    #     for combo in os.listdir(det_root):
    #         sim_path = os.path.join(det_root, combo)
    #         if os.path.isdir(sim_path):
    #             print(sim_path)
    #             process_simulation(3,"sim_path", indices=MIS_INDICES, step=1, make_video=False)


    ######### FOR JUST ONE SIMULATION 

    COMBO_ESPECIFICO = "k_decay1.0_diffusion_ratio0.0005" 
    
    # 3. Construye la ruta completa para que sea solo una carpeta en especifoc 

    sim_path = os.path.join(BASE, COMBO_ESPECIFICO)
    
    # 4. Verificación y ejecución
    if os.path.isdir(sim_path):
        print(f"Procesando solo: {sim_path}")
        
        # OJO: Pasa sim_path sin comillas para que use la variable, no el texto "sim_path"
        process_simulation(
            window=3, 
            sim_base_path=sim_path, 
            indices=MIS_INDICES, 
            step=1, 
            make_video=False # Pon True si quieres el mp4 de esta combo
        )
    else:
        print(f"Error: La ruta {sim_path} no existe.")

   