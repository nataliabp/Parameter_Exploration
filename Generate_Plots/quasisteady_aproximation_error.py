# import numpy as np
# import os
# # Import seaborn
# import seaborn as sns
# import matplotlib.pyplot as plt
# from matplotlib.colors import LogNorm
# import math
# import re


# import matplotlib.colors as mcolors
# INIT_FILE = 1
# LAST_FILE = 30
# def leer_parametro(nombre, path):
#     """Lee un parámetro tipo 'nombre = valor' desde parameters.ini."""
#     with open(path, "r") as f:
#         for line in f:
#             if line.strip().startswith(nombre):
#                 parts = line.replace("=", " ").split()
#                 try:
#                     return float(parts[1])
#                 except ValueError:
#                     pass
#     raise ValueError(f"No se encontró el parámetro '{nombre}' en {path}")


# def detectar_frente(pop, threshold_ratio=0.5):
#     """
#     Detecta el frente de onda como el primer punto donde la población 
#     cae por debajo de threshold_ratio * max(pop). 
#     """
#     if len(pop) == 0:
#         return None
    
#     max_val = np.max(pop)
#     threshold = threshold_ratio * max_val

#     for i in range(len(pop)):
#         if pop[i] < threshold:
#             return i
    
#     # Si nunca baja del threshold → frente está al final
#     return len(pop) - 1
# def detectar_frente_pendiente(pop):
#     """
#     Detecta el frente de onda como el punto donde la derivada |pop[i+1] - pop[i]| 
#     es máxima. Devuelve el índice del frente.
#     """
#     pop = np.asarray(pop)

#     if len(pop) < 3:
#         return len(pop)//2

#     # Derivada discreta
#     deriv = np.abs(np.diff(pop))

#     # Máxima pendiente
#     f = np.argmax(deriv)

#     return int(f)


# def compute_front_error_for_sim(sim_path, k1, k2, S, 
#                                 window, step=1):
#     """
#     Para una simulación:
#       - Lee todos los snapshots
#       - Detecta frente en cada tiempo
#       - Calcula error medio alrededor del frente
#       - Devuelve el error medio temporal
#     """

#     # Rutas
#     pop_path = os.path.join(sim_path, "OutputValuesPopulationa")
#     oxy_path = os.path.join(sim_path, "OutputValuesOxygena")
#     pop2_path = os.path.join(sim_path, "OutputValuesTumoura")

#     if not (os.path.isdir(pop_path) and os.path.isdir(oxy_path)):
#         print(f"❌ No outputs encontrados en {sim_path}")
#         return None

#     # Ordenar snapshots
#     def ordenar(ls):
#         return sorted(ls, key=lambda x: int(x.split('.')[0][3:]))

 
#     pop_files = ordenar([f for f in os.listdir(pop_path) if f.endswith(".txt")])[INIT_FILE:LAST_FILE:step]
#     oxy_files = ordenar([f for f in os.listdir(oxy_path) if f.endswith(".txt")])[INIT_FILE:LAST_FILE:step]
#     pop2_files = ordenar([f for f in os.listdir(pop2_path) if f.endswith(".txt")])[INIT_FILE:LAST_FILE:step]

#     T = min(len(pop_files), len(oxy_files), len(pop2_files))
#     if T == 0:
#         return None

#     errores = []
#     errores_outside = []
#     for t in range(T):
#         pop_n = np.loadtxt(os.path.join(pop_path, pop_files[t]))
#         pop_d = np.loadtxt(os.path.join(pop2_path, pop2_files[t]))
#         oxy = np.loadtxt(os.path.join(oxy_path, oxy_files[t]))

#         # Transformación que estás usando
#         oxy2 = oxy * (S/k2)
#         pop_n2 = pop_n * (k2/k1)
#         pop_d2 = pop_d * (k2/k1)
#         denom = k1 * (pop_n2 + pop_d2) + k2
#         denom[denom == 0] = np.nan

#         err = np.abs(oxy2 - S/denom)

#         # ---- Detectar frente ----
#         fpop = detectar_frente_pendiente(pop_n)
   
#         foxy = detectar_frente_pendiente(oxy)
        
#         f = math.floor((fpop+foxy)/2.0)
#         f = foxy
#         # Zona del frente ± window
#         left  = max(0, f - window)
#         right = min(len(pop_d), f + window)
        
#         frente_err = np.nanmean(err[left:right])
#         outside_err = np.nanmean(
#         np.concatenate((err[:left], err[right:])))   
#         errores.append(frente_err)
#         errores_outside.append(outside_err)
#     return np.nanmean(errores), np.mean(errores_outside)
# def compute_front_errors_all(window, base_dir):
#     """
#     Busca TODAS las simulaciones dentro de base_dir / Coarse_Grained
#     y devuelve los resultados.
#     """
#     cg_dir = os.path.join(base_dir, "Coarse_Grained")
#     if not os.path.isdir(cg_dir):
#         raise ValueError("❌ No se encontró Coarse_Grained en " + base_dir)

#     results = {}
#     results_outside = {}
#     for folder in os.listdir(cg_dir):
#         sim_path = os.path.join(cg_dir, folder)

#         if not os.path.isdir(sim_path):
#             continue

#         m = re.search(r"k_decay([0-9.eE+-]+)_diffusion_ratio([0-9.eE+-]+)", folder)
#         if not m:
#             print("⚠️ Nombre no reconocido:", folder)
#             continue

#         k_decay = float(m.group(1))
#         diff    = float(m.group(2))

#         parameters_path = os.path.join(sim_path, "Inputs", "parameters.ini")
#         try:
#             S  = leer_parametro("source_oxygen", parameters_path)
#             k1 = leer_parametro("k_consumption", parameters_path)
#             k2 = leer_parametro("k_decay", parameters_path)

#             error_mean, error_mean_outside = compute_front_error_for_sim(sim_path, k1, k2, S, window)
            
#             results[(k_decay, diff)] = error_mean
#             results_outside[(k_decay, diff)] = error_mean_outside
#             print(f"✔ ({k_decay}, {diff}) → error = {error_mean}")
#         except Exception as e:
#             print(f"❌ Error procesando {folder}: {e}")

#     return results, results_outside

# def plot_front_error_heatmap(results, results_outside, base_path):
#     """
#     Genera y guarda los heatmaps usando base_path para las rutas de guardado.
#     """
   
#     # --- HEATMAP 1: FRONT ERROR ---
#     k_vals = sorted(set(k for (k, d) in results.keys()))
#     d_vals = sorted(set(d for (k, d) in results.keys()))

#     M = np.zeros((len(k_vals), len(d_vals)))
#     for i, k in enumerate(k_vals):
#         for j, d in enumerate(d_vals):
#             M[i, j] = results.get((k, d), np.nan)

#     sns.set_theme(style="ticks", context="talk")

#     cmap1 = sns.cubehelix_palette(start=.6, rot=-.2, as_cmap=True)
#     cmap1 = sns.color_palette("light:#ff4d4d", as_cmap=True)
#     cmap1 = sns.color_palette("blend:#f9d6d6,#fc5858", as_cmap=True)
#     plt.rcParams.update({
#         "font.size": 20,
#         "axes.labelsize": 23,
#         "axes.titlesize": 16,
#         "legend.fontsize": 12,
#         "axes.linewidth": 0.0,
#         'xtick.labelsize': 24,   # Tamaño de los números del eje X
#     'ytick.labelsize': 24,
#     'xtick.bottom': True,            # Asegura que se dibujen abajo
#         'ytick.left': True,              # Asegura que se dibujen a la izquierda
#         'xtick.direction': 'out',        # Que apunten hacia afuera para que no los tape el color
#         'ytick.direction': 'out'
#                # Rejilla blanca
#            # Fondo exterior blanco
#     })
#     plt.figure(figsize=(10, 6.5))

#     img = plt.imshow(M, origin="lower", aspect="auto", norm=LogNorm(vmin=1e-5, vmax=1e-1), cmap=cmap1)
    
#     plt.xticks(range(len(d_vals)), d_vals, rotation=45)

#     plt.yticks(range(len(k_vals)), k_vals)
#     plt.colorbar(img, label="Absolute Error |V_sim - V_theory|")

#     plt.xlabel("Diffusion ratio")
#     plt.ylabel("Oxygen Decay")
#     plt.title("Error medio en el frente de onda", fontsize=25)
    
#     # Uso de base_path para guardar
#     save_path1 = os.path.join(base_path, "heatmap_error_front_natalia")
#     plt.savefig(save_path1 + ".svg")
#     plt.savefig(save_path1 + ".pdf", dpi=300, transparent=True)
#     plt.tight_layout()
#     plt.show()

#     # --- HEATMAP 2: OUTSIDE ERROR ---
#     k_vals_out = sorted(set(k for (k, d) in results_outside.keys()))
#     d_vals_out = sorted(set(d for (k, d) in results_outside.keys()))

#     M_outside = np.zeros((len(k_vals_out), len(d_vals_out)))
#     for i, k in enumerate(k_vals_out):
#         for j, d in enumerate(d_vals_out):
#             M_outside[i, j] = results_outside.get((k, d), np.nan)

#     plt.figure(figsize=(10, 6.5))
#     cmap2 = sns.color_palette("ch:s=-.3,r=.2", as_cmap=True)

#     plt.imshow(M_outside, origin="lower", aspect="auto", norm=LogNorm(vmin=1e-5, vmax=1e-1), cmap=cmap2)
#     plt.xticks(range(len(d_vals)), d_vals, rotation=45)

#     plt.yticks(range(len(k_vals_out)), k_vals_out)
#     plt.colorbar(label="Mean error outside the front")
#     plt.xlabel("Diffusion ratio")
#     plt.ylabel("k_decay")
#     plt.title("Mean error outside the front", fontsize = 25)
    
#     # Uso de base_path para guardar
#     save_path2 = os.path.join(base_path, "heatmap_error_outside_front_natalia")
#     plt.savefig(save_path2 + ".svg")
#     plt.savefig(save_path2 + ".pdf", dpi=300, transparent=True)
#     plt.tight_layout()
#     plt.show()

# # =============================================================
# #               EJECUCIÓN
# # =============================================================
# if __name__ == "__main__":
#     # Define aquí tu ruta base
#     MI_BASE = "/home/nbrinas/Parameter_Exploration/DATA/2025/160126_145944"
#     MI_WINDOW = 11

#     # 1. Calcular errores
#     res, res_out = compute_front_errors_all(window=MI_WINDOW, base_dir=MI_BASE)

#     # 2. Generar heatmaps pasando la base por parámetro
#     if res:
#         plot_front_error_heatmap(res, res_out, MI_BASE)
#     else:
#         print("No se han encontrado resultados para hacer la gráfica.")

import os
import re
import numpy as np
import math
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import LogNorm
from pathlib import Path

# =====================================================
# 1. PARÁMETROS Y FUNCIONES DE DETECCIÓN
# =====================================================
INIT_FILE = 1
LAST_FILE = 30

def leer_parametro(nombre, path):
    """Lee un parámetro tipo 'nombre = valor' desde parameters.ini."""
    with open(path, "r") as f:
        for line in f:
            if line.strip().startswith(nombre):
                parts = line.replace("=", " ").split()
                try:
                    return float(parts[1])
                except ValueError:
                    pass
    raise ValueError(f"No se encontró el parámetro '{nombre}' en {path}")

def detectar_frente_pendiente(pop):
    """Detecta el frente de onda por máxima pendiente."""
    pop = np.asarray(pop)
    if len(pop) < 3:
        return len(pop) // 2
    deriv = np.abs(np.diff(pop))
    f = np.argmax(deriv)
    return int(f)

# =====================================================
# 2. PROCESAMIENTO DE SIMULACIÓN (CÁLCULO DE ERROR)
# =====================================================

def compute_front_error_for_sim(sim_path, k1, k2, S, window, step=1):
    """Calcula el error medio en el frente para una simulación específica."""
    pop_path = sim_path / "OutputValuesPopulationa"
    oxy_path = sim_path / "OutputValuesOxygena"
    pop2_path = sim_path / "OutputValuesTumoura"

    if not (pop_path.exists() and oxy_path.exists()):
        return None

    def ordenar(ls):
        return sorted(ls, key=lambda x: int(re.findall(r'\d+', x)[0]))

    pop_files = ordenar([f.name for f in pop_path.glob("*.txt")])[INIT_FILE:LAST_FILE:step]
    oxy_files = ordenar([f.name for f in oxy_path.glob("*.txt")])[INIT_FILE:LAST_FILE:step]
    pop2_files = ordenar([f.name for f in pop2_path.glob("*.txt")])[INIT_FILE:LAST_FILE:step]

    T = min(len(pop_files), len(oxy_files), len(pop2_files))
    if T == 0: return None

    errores_front = []
    errores_outside = []
    
    for t in range(T):
        pop_n = np.loadtxt(pop_path / pop_files[t])
        pop_d = np.loadtxt(pop2_path / pop2_files[t])
        oxy = np.loadtxt(oxy_path / oxy_files[t])

        # Transformación de variables
        oxy2 = oxy * (S/k2)
        pop_n2 = pop_n * (k2/k1)
        pop_d2 = pop_d * (k2/k1)
        denom = k1 * (pop_n2 + pop_d2) + k2
        denom[denom == 0] = np.nan

        err = np.abs(oxy2 - S/denom)

        # Detectar frente (basado en oxígeno o población)
        f = detectar_frente_pendiente(oxy)
        
        left  = max(0, f - window)
        right = min(len(pop_d), f + window)
        
        frente_err = np.nanmean(err[left:right])
        outside_err = np.nanmean(np.concatenate((err[:left], err[right:])))   
        
        errores_front.append(frente_err)
        errores_outside.append(outside_err)

    return np.nanmean(errores_front), np.nanmean(errores_outside)

# =====================================================
# 3. BUCLE DE TODAS LAS SIMULACIONES Y HEATMAPS
# =====================================================

def compute_front_errors_all(window, base_dir):
    cg_dir = Path(base_dir) / "Coarse_Grained"
    results_front = {}
    results_outside = {}
    
    pattern = re.compile(r"k_decay([0-9.eE+-]+)_diffusion_ratio([0-9.eE+-]+)")

    for folder in os.listdir(cg_dir):
        sim_path = cg_dir / folder
        match = pattern.search(folder)
        if not match or not sim_path.is_dir(): continue

        k_decay = float(match.group(1))
        diff_ratio = float(match.group(2))
        
        parameters_path = sim_path / "Inputs" / "parameters.ini"
        if not parameters_path.exists(): continue

        try:
            S  = leer_parametro("source_oxygen", parameters_path)
            k1 = leer_parametro("k_consumption", parameters_path)
            k2 = leer_parametro("k_decay", parameters_path)

            err_f, err_o = compute_front_error_for_sim(sim_path, k1, k2, S, window)
            results_front[(k_decay, diff_ratio)] = err_f
            results_outside[(k_decay, diff_ratio)] = err_o
            print(f"✔ ({k_decay}, {diff_ratio}) | Front Err: {err_f:.4e}")
        except Exception as e:
            print(f"❌ Error en {folder}: {e}")

    return results_front, results_outside

def plot_front_heatmap(results, base_path, title_suffix="Front"):
    """Genera el heatmap con el estilo exacto del segundo script."""
    k_vals = sorted(set(k for k, d in results.keys()))
    d_vals = sorted(set(d for k, d in results.keys()))
    
    M = np.array([[results.get((k, d), np.nan) for d in d_vals] for k in k_vals])

    plt.figure(figsize=(10, 6.5))
    sns.set_theme(style="ticks", context="talk")
    
    plt.rcParams.update({
        "font.size": 25,
        "axes.labelsize": 26,
        "axes.titlesize": 16,
        "axes.linewidth": 0.0,
        'xtick.labelsize': 24,
        'ytick.labelsize': 24,
        'xtick.bottom': True,
        'ytick.left': True,
        'xtick.direction': 'out',
        'ytick.direction': 'out'
    })

    cmap = sns.color_palette("blend:#f9d6d6,#ff3d3d", as_cmap=True)

    img = plt.imshow(M, origin="lower", aspect="auto", 
                     norm=LogNorm(vmin=max(1e-6, np.nanmin(M)), vmax=np.nanmax(M)), 
                     cmap=cmap)
    
    plt.xticks(range(len(d_vals)), d_vals, rotation=45)
    plt.yticks(range(len(k_vals)), k_vals)
    plt.colorbar(img)
    
    plt.ylabel(r"$k_2$")
    plt.xlabel(r"$D_r$")
    plt.title("QSSA Error", fontsize=25)
    
    plt.tight_layout()
    filename = f"front_error_{title_suffix.lower().replace(' ', '_')}.svg"
    plt.savefig(os.path.join(base_path, filename), dpi=300)
    plt.show()

# =====================================================
# 4. EJECUCIÓN
# =====================================================
if __name__ == "__main__":
    BASE = "/home/nbrinas/Parameter_Exploration/DATA/2025/101225_182701"
    MI_WINDOW = 11

    res_front, res_outside = compute_front_errors_all(window=MI_WINDOW, base_dir=BASE)
    
    if res_front:
        plot_front_heatmap(res_front, BASE, title_suffix="Front")
        plot_front_heatmap(res_outside, BASE, title_suffix="Outside Front")