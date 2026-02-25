import os
import re
import numpy as np
import math
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import LogNorm
from pathlib import Path

# =====================================================
# 1. FUNCIONES TEÓRICAS (Basadas en tu notebook)
# =====================================================
INFINITE_TIME = 1e18
TOL = 1e-10
MAX_IT = 50
ccr = 0.01
beta = 0.2
c_min = ccr * 1.0001
c_guess = ccr * 1.5
c_max = 1
def get_eigenvalue(threshold, death_rate, tau_p, survival_rate):

    if threshold >= INFINITE_TIME:
        return -death_rate

    eigenvalue = 0.0
    aux = 0.0

    aux = (
        eigenvalue
        - (eigenvalue + death_rate + 1)
        * (
            threshold * (eigenvalue + death_rate)
            + math.log(1 + eigenvalue + death_rate)
            - math.log(2 * survival_rate)
        )
        / (1 + threshold * (eigenvalue + death_rate + 1))
    )

    i = 0
    while abs(aux - eigenvalue) > TOL and i < MAX_IT:
        eigenvalue = aux
        aux = (
            eigenvalue
            - (eigenvalue + death_rate + 1)
            * (
                threshold * (eigenvalue + death_rate)
                + math.log(1 + eigenvalue + death_rate)
                - math.log(2 * survival_rate)
            )
            / (1 + threshold * (eigenvalue + death_rate + 1))
        )
        i += 1

    return aux
def a_G1S(a_minus, ccr, c, beta):
    if c <= ccr:
        return INFINITE_TIME
    return a_minus * (c / ccr - 1.0) ** (-beta)


def get_oxygen_from_eigenvalue(target_lambda,
                                a_minus, cr, beta,
                                death_rate, tau_p, survival_rate,
                                c_guess,
                                c_min=None, c_max=None):

    """
    Encuentra c tal que get_eigenvalue(a_G1S(c), ...) = target_lambda
    usando Newton externo.
    """

    def F(c):
        threshold = a_G1S(a_minus, cr, c, beta)
        lam = get_eigenvalue(threshold, death_rate, tau_p, survival_rate)
        return lam - target_lambda

    c = c_guess

    for _ in range(1000000000):
        f_val = F(c)

        if abs(f_val) < TOL:
            return c

        # Derivada numérica
        h = 1e-6
        f_prime = (F(c + h) - F(c - h)) / (2 * h)

        if abs(f_prime) < 1e-12:
            break

        c_new = c - f_val / f_prime

        # Opcional: limitar dominio
        if c_min is not None:
            c_new = max(c_new, c_min)
        if c_max is not None:
            c_new = min(c_new, c_max)

        if abs(c_new - c) < TOL:
            return c_new

        c = c_new

    raise RuntimeError("No convergence in get_oxygen_from_eigenvalue")
# =====================================================
# 2. PROCESAMIENTO DE SIMULACIÓN Y VELOCIDAD
# =====================================================

def leer_parametro(nombre, path):
    with open(path, "r") as f:
        for line in f:
            if line.startswith(nombre):
                return float(line.split('=')[1].strip())
    raise ValueError(f"Parámetro {nombre} no encontrado.")

def detectar_frente_pendiente(pop):
    pop = np.asarray(pop)
    if len(pop) < 3:
        return len(pop) // 2
    deriv = np.abs(np.diff(pop))
    f = np.argmax(deriv)
    return int(f)


def calcular_velocidad_simulada(folder_path, step=1, dx=0.056667, dt=1.0):
    files = sorted([os.path.join(folder_path, f) for f in os.listdir(folder_path) if f.endswith(".txt")],
                   key=lambda x: int(re.findall(r'\d+', os.path.basename(x))[0]))
    
    # Tomamos una ventana de tiempo para promediar la velocidad
    # frames = files[0:90:step] 
    # posiciones = [detectar_frente_pendiente(np.loadtxt(f)) * dx for f in frames]
    # pop0 = np.loadtxt(files[0])
   
    # n_files = len(frames)
    # pop_end = np.loadtxt(files[30])
    # # if pop0.all() == 0.00:
    # #     print("pop2 hola")
    # #     print(folder_path)
    # frente_first = detectar_frente_pendiente(pop0)
    # frente_last  = detectar_frente_pendiente(pop_end)
    # if len(posiciones) < 2: return 0.0
    
    # # Velocidad = Δx / Δt (usando regresión lineal para estabilidad)
    # tiempos = np.arange(len(posiciones)) * dt * step
    # vel, _ = np.polyfit(tiempos, posiciones, 1)
    # travelled_space  = abs((frente_last - frente_first)) * dx * 2.19
    # vel = travelled_space/(30*50*4800)
    # if vel<0:
    #     print(frente_last)
    #     print(frente_first)
    frames = files[0:20:step] 
    posiciones = [detectar_frente_pendiente(np.loadtxt(f)) * dx for f in frames]
  
    if len(posiciones) < 2: return 0.0
    
    # Velocidad = Δx / Δt (usando regresión lineal para estabilidad)
    tiempos = np.arange(len(posiciones)) * dt * 50*4800
    vel, _ = np.polyfit(tiempos, posiciones, 1)
    
    # print(vel)
    return vel

    

# =====================================================
# 3. CÁLCULO DE ERRORES Y HEATMAP
# =====================================================

def compute_velocity_errors_all(window, base_dir):
    cg_dir = Path(base_dir) / "Coarse_Grained"
    results_error = {}
    
    pattern = re.compile(r"k_decay([0-9.eE+-]+)_diffusion_ratio([0-9.eE+-]+)")

    for folder in os.listdir(cg_dir):
        sim_path = cg_dir / folder
        match = pattern.search(folder)
        if not match or not sim_path.is_dir(): continue

        k_decay = float(match.group(1))
        diff_ratio = float(match.group(2))
        
        ini_path = sim_path / "Inputs" / "parameters.ini"
        pop_host_path = sim_path / "Inputs" / "population1_parameters.ini"
        pop_inv_path = sim_path / "Inputs" / "population2_parameters.ini"
        if not ini_path.exists(): continue

        # Lectura de parámetros para ambas poblaciones
        # Asumiendo sufijos _h (host) e _i (invasor) o valores genéricos del .ini
        Dc = leer_parametro("diff_coef_oxygen", ini_path)
        tau_p = leer_parametro("tau_p", pop_host_path)
        s_h = leer_parametro("survival_rate", ini_path)
        d_h = leer_parametro("death_rate", pop_host_path)
        a_h = leer_parametro("a_minus", pop_host_path)
        
        s_i = leer_parametro("survival_rate", ini_path)
        d_i = leer_parametro("death_rate", pop_inv_path)
        a_i = leer_parametro("a_minus", pop_inv_path)
        
        # D = leer_parametro("diffusion", pop_host_path)
        Difratio = leer_parametro("diffusion_ratio", ini_path)
        D = Difratio*Dc
        oxygen_lambda_host_is_zero = get_oxygen_from_eigenvalue(0,a_h, ccr, beta, d_h, s_h,c_guess, c_min, c_max)
        division_threshold_invasor = a_G1S(a_i, ccr, oxygen_lambda_host_is_zero, beta)
        lambda_invasor_composed = get_eigenvalue(division_threshold_invasor, d_i, tau_p, s_i)

        v_theoretical = 2 * math.sqrt(D *lambda_invasor_composed )
        # print(v_theoretical)
        # 3. Velocidad Simulada (de la población invasora/tumor)
        path_tumor = sim_path / "OutputValuesPopulationa"
        v_simulated = calcular_velocidad_simulada(path_tumor)
        print(v_simulated)
        print(v_theoretical)
        # 4. Error
        error = abs(v_simulated - v_theoretical)
        results_error[(k_decay, diff_ratio)] = error
        
        # print(f"✔ Folder: {folder} | V_teor: {v_theoretical:.4f} | V_sim: {v_simulated:.4f} | Err: {error:.4e}")

    return results_error

def plot_velocity_heatmap(results, base_path):
    k_vals = sorted(set(k for k, d in results.keys()))
    d_vals = sorted(set(d for k, d in results.keys()))
    
    M = np.array([[results.get((k, d), np.nan) for d in d_vals] for k in k_vals])

    plt.figure(figsize=(10, 6.5))
    sns.set_theme(style="ticks", context="talk")
   
    
    plt.rcParams.update({
        "font.size": 25,
        "axes.labelsize": 25,
        "axes.titlesize": 16,
        "legend.fontsize": 12,
        "axes.linewidth": 0.0,
        'xtick.labelsize': 24,   # Tamaño de los números del eje X
    'ytick.labelsize': 24,
    'xtick.bottom': True,            # Asegura que se dibujen abajo
        'ytick.left': True,              # Asegura que se dibujen a la izquierda
        'xtick.direction': 'out',        # Que apunten hacia afuera para que no los tape el color
        'ytick.direction': 'out'
               # Rejilla blanca
           # Fondo exterior blanco
    })

    cmap = sns.color_palette("ch:s=-.2,r=.1", as_cmap=True)
    # cmap = sns.color_palette("blend:#f9d6d6,#fc5858", as_cmap=True)
    # cmap = sns.color_palette("blend:#fc5858,#f9d6d6", as_cmap=True)

    # Heatmap con escala logarítmica para ver mejor los errores pequeños
    img = plt.imshow(M, origin="lower", aspect="auto", 
                     norm=LogNorm(vmin=max(1e-6, np.nanmin(M)), vmax=np.nanmax(M)), 
                     cmap=cmap)
    
    plt.xticks(range(len(d_vals)), d_vals, rotation=45)
    plt.yticks(range(len(k_vals)), k_vals)
    plt.colorbar(img)
    plt.ylabel(r"$k_2$")
    plt.xlabel(r"$D_r$")
    plt.title("TW approximation velocity error", fontsize=25)
    
    plt.tight_layout()
    plt.savefig(os.path.join(base_path, "velocity_error_heatmap_nuevo.svg"), dpi=300)
    plt.show()

# =====================================================
# 4. EJECUCIÓN
# =====================================================
if __name__ == "__main__":
    BASE = "/home/nbrinas/Parameter_Exploration/DATA/2025/160126_145944"
    
    # Asegúrate de que los nombres de los parámetros en leer_parametro 
    # coincidan exactamente con tu archivo parameters.ini
    errors = compute_velocity_errors_all(window=5, base_dir=BASE)
    
    if errors:
        plot_velocity_heatmap(errors, BASE)