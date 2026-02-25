





import os
import re
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.lines import Line2D
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, LinearSegmentedColormap

## PLOTS THE EVOLUTION IN TIME OF A SIMULATION IN ONE SINGLE PLOT 
# ===== 1. CONFIGURACIÓN DE RUTAS Y DATOS =====
BASE_FOLDER = "/home/nbrinas/Parameter_Exploration/DATA/2025/160126_145944/Coarse_Grained/k_decay1.0_diffusion_ratio0.0005"
print(BASE_FOLDER)
FOLDER_OXY = os.path.join(BASE_FOLDER, "OutputValuesOxygena") # CHOSE OXYGEN FILE IN THE ONE-POPULATION MODEL
FOLDER_POP = os.path.join(BASE_FOLDER, "OutputValuesPopulationa")

# Ordenar archivos numéricamente
# FILES_OXY = sorted(os.listdir(FOLDER_OXY), key=lambda x: int(x[3:-4]))
# FILES_POP = sorted(os.listdir(FOLDER_POP), key=lambda x: int(x[3:-4]))
FILES_OXY = sorted([a for a in os.listdir(FOLDER_OXY) if a.endswith(".txt")], 
                   key=lambda x: int(x.split('.')[0][3:]))
FILES_POP = sorted([a for a in os.listdir(FOLDER_POP) if a.endswith(".txt")], 
                   key=lambda x: int(x.split('.')[0][3:]))

# Selección de Time Steps
N_TIMESTEPS = 5
indices = np.linspace(1, len(FILES_OXY)-20, N_TIMESTEPS, dtype=int)
indices2 = indices * 50  # Ajustar a ciclos celulares
print(indices)
# ===== 2. CONFIGURACIÓN DE ESTILO (LOOK PLOTLY) =====
sns.set_theme(style="white", context="talk")

plt.rcParams.update({
    "font.size": 14,
    "axes.labelsize": 16,
    "axes.titlesize": 16,
    "legend.fontsize": 12,
    "axes.linewidth": 1.5,
    "axes.facecolor": "#FFFFFF",     # El fondo gris-azulado de Plotly
    'grid.color': 'white',            # Rejilla blanca
    'axes.grid': True,                # Activar rejilla
    'axes.edgecolor': 'black',         # Sin bordes exteriores
    'figure.facecolor': 'white',      # Fondo exterior blanco
})

# Colormaps
cmap_pop = sns.color_palette("ch:s=-9.,r=.3", as_cmap=True)
cmap_oxy = sns.color_palette("ch:s=-.5,r=.1", as_cmap=True)
norm = Normalize(vmin=indices2[0], vmax=indices2[-1])
norm_oxy = Normalize(vmin=indices2[0], vmax=indices2[-1])

# ===== 3. CREACIÓN DE LA FIGURA =====
fig, ax = plt.subplots(figsize=(9, 7))

# Etiquetas de los ejes
ax.set_xlabel("Spatial domain (mm)")
ax.set_ylabel("Population Density")

# Definición del dominio espacial
x = np.linspace(0, 300, 100) * 0.1

# ===== 4. BUCLE DE PLOT (Lógica de datos) =====
for i in indices:
    # Usamos el colormap de oxígeno para las líneas basado en el tiempo (ciclos)
    color_current = cmap_oxy(norm_oxy(i * 50))

    # Población (Normal tissue - Línea discontinua según tu leyenda)
    with open(os.path.join(FOLDER_POP, FILES_POP[i])) as f:
        y_pop = np.array([float(l) for l in f])[:100]
        ax.plot(x, y_pop, color=color_current, lw=3.5, ls="--", alpha=0.8)

    # Oxígeno (Invading tissue - Línea sólida según tu leyenda)
    with open(os.path.join(FOLDER_OXY, FILES_OXY[i])) as f:
        y_oxy = np.array([float(l) for l in f])[:100]
        ax.plot(x, y_oxy, color=color_current, lw=3.0, ls="-")

# ===== 5. LEYENDA PERSONALIZADA =====
legend_resident = Line2D([0], [0], color="#5E89A4", lw=3.0, ls="--", label="Invading tissue")
legend_invading = Line2D([0], [0], color="#5E89A4", lw=3.5, ls="-", label="Normal tissue")

ax.legend(
    handles=[legend_resident, legend_invading],
    loc="upper right",
    frameon=False
)

# ===== 6. COLORBAR (TIEMPO) =====
sm = ScalarMappable(norm=norm, cmap=cmap_oxy)
sm.set_array([])

cbar = plt.colorbar(sm, ax=ax, pad=0.03)
cbar.set_label("Cell cycles")
cbar.set_ticks(indices2)
cbar.set_ticklabels([str(t) for t in indices2])
cbar.outline.set_linewidth(0)  # Limpio, sin borde

# ===== 7. ESTÉTICA FINAL Y DESCARGA =====
# Quitar las líneas de los ejes para el look "float" de Plotly
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(True)
ax.spines["bottom"].set_visible(True)
ax.tick_params(axis='both', which='major', direction='out', length=6, width=1.5)
# Asegurar que la rejilla esté detrás de las líneas
ax.set_axisbelow(True)

save_path = os.path.join(BASE_FOLDER, "single_simulation_evolution")
plt.tight_layout()

# Guardar archivos
plt.savefig(save_path + ".svg")
plt.savefig(save_path + ".pdf", dpi=300, transparent=False) # Plotly no suele ser transparente

plt.show()