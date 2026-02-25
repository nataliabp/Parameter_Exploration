import os
import re
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from pathlib import Path

# --- Estilo Global ---
sns.set_theme(style="ticks", context="talk")

def leer_parametro(nombre, path):
    """Lectura eficiente de parámetros usando generadores."""
    with open(path, "r") as f:
        for line in f:
            if line.startswith(nombre):
                return float(line.split('=')[1].strip())
    raise ValueError(f"Parámetro {nombre} no encontrado.")

def detectar_frente_pendiente(pop):
    """Optimizado con np.diff y argmax vectorial."""
    if pop.size < 3: return pop.size // 2
    return np.argmax(np.abs(np.diff(pop)))

def compute_front_error_for_sim(sim_path, k1, k2, S, window, step=1):
    # Convertimos a Path para mayor eficiencia en rutas
    path = Path(sim_path)
    folders = ["OutputValuesPopulationa", "OutputValuesOxygena", "OutputValuesTumoura"]
    
    # Obtener y ordenar archivos (más rápido con lista de comprensión y sort in-place)
    def get_files(folder):
        p = path / folder
        files = [p / f for f in os.listdir(p) if f.endswith(".txt")]
        files.sort(key=lambda x: int(re.findall(r'\d+', x.name)[0]))
        return files[1:20:step]

    try:
        f_pop, f_oxy, f_tum = get_files(folders[0]), get_files(folders[1]), get_files(folders[2])
    except: return None

    num_t = min(len(f_pop), len(f_oxy), len(f_tum))
    if num_t == 0: return None

    # Pre-calcular constantes de transformación
    c_oxy = S / k2
    c_pop = k2 / k1
    
    errores_frente = []
    errores_fuera = []

    for t in range(num_t):
        # Carga rápida de datos
        pop_n = np.loadtxt(f_pop[t])
        pop_d = np.loadtxt(f_tum[t])
        oxy   = np.loadtxt(f_oxy[t])

        # Operaciones vectorizadas
        denom = k1 * (pop_n * c_pop + pop_d * c_pop) + k2
        # Evitar divisiones por cero de forma eficiente
        err = np.abs(oxy * c_oxy - np.divide(S, denom, out=np.zeros_like(denom), where=denom!=0))

        # Detección de frente (usamos foxy como definiste)
        f = detectar_frente_pendiente(oxy)
        
        # Índices de ventana
        idx_l = max(0, f - window)
        idx_r = min(err.size, f + window)
        
        # Slicing eficiente
        errores_frente.append(np.nanmean(err[idx_l:idx_r]))
        
        # Fuera del frente usando máscara booleana (más rápido que concatenate)
        mask = np.ones(err.size, dtype=bool)
        mask[idx_l:idx_r] = False
        errores_fuera.append(np.nanmean(err[mask]))

    return np.nanmean(errores_frente), np.nanmean(errores_fuera)

def compute_front_errors_all(window, base_dir):
    cg_dir = Path(base_dir) / "Coarse_Grained"
    if not cg_dir.is_dir(): raise ValueError("Ruta no válida.")

    results, results_outside = {}, {}
    
    # Compilar regex una sola vez fuera del bucle (Eficiencia++)
    pattern = re.compile(r"k_decay([0-9.eE+-]+)_diffusion_ratio([0-9.eE+-]+)")

    for folder in os.listdir(cg_dir):
        sim_path = cg_dir / folder
        if not sim_path.is_dir(): continue

        match = pattern.search(folder)
        if not match: continue

        params = (float(match.group(1)), float(match.group(2)))
        ini_path = sim_path / "Inputs" / "parameters.ini"
        
        if not ini_path.exists(): continue

        S = leer_parametro("source_oxygen", ini_path)
        k1 = leer_parametro("k_consumption", ini_path)
        k2 = leer_parametro("k_decay", ini_path)

        res = compute_front_error_for_sim(sim_path, k1, k2, S, window)
        if res:
            results[params], results_outside[params] = res
            print(f"✔ {params} procesado.")

    return results, results_outside

def plot_front_error_heatmap(results, results_outside, base_path):
    """Refactorizado para evitar duplicidad de código."""
    base_path = Path(base_path)
     
    plt.rcParams.update({
        "font.size": 20,
        "axes.labelsize": 25,
        "axes.titlesize": 16,
        "legend.fontsize": 12,
        "axes.linewidth": 0.0,
        'xtick.labelsize': 24,   # Tamaño de los números del eje X
    'ytick.labelsize': 24,
               # Rejilla blanca
           # Fondo exterior blanco
    })
    
    for data, title, filename in [
        (results, "Mean front error", "heatmap_error_front"),
        (results_outside, "Mean error outside the front", "heatmap_error_outside_front")
    ]:
        k_vals = sorted(set(k for k, d in data.keys()))
        d_vals = sorted(set(d for k, d in data.keys()))
        
        # Crear matriz con un diccionario de búsqueda rápida
        M = np.array([[data.get((k, d), np.nan) for d in d_vals] for k in k_vals])

        plt.figure(figsize=(10, 8))
        cmap = sns.cubehelix_palette(start=.6, rot=-.2, as_cmap=True) if "front" in filename else \
               sns.color_palette("ch:s=-.3,r=.2", as_cmap=True)

        img = plt.imshow(M, origin="lower", aspect="auto", 
                         norm=LogNorm(vmin=1e-5, vmax=1e-1), cmap=cmap)
        
        plt.xticks(range(len(d_vals)), d_vals)
        plt.yticks(range(len(k_vals)), k_vals)
        plt.colorbar(img, label=title)
        plt.xlabel("Diffusion ratio")
        plt.ylabel("k_decay")
        plt.title(title)
        
        plt.savefig(base_path / f"{filename}.png", dpi=300, bbox_inches='tight')
        plt.show()

# =============================================================
#               EJECUCIÓN
# =============================================================
if __name__ == "__main__":
    # Define aquí tu ruta base
    MI_BASE = "/home/nbrinas/Parameter_Exploration/DATA/190226_230336"
    MI_WINDOW = 15

    # 1. Calcular errores
    res, res_out = compute_front_errors_all(window=MI_WINDOW, base_dir=MI_BASE)

    # 2. Generar heatmaps pasando la base por parámetro
    if res:
        plot_front_error_heatmap(res, res_out, MI_BASE)
    else:
        print("No se han encontrado resultados para hacer la gráfica.")