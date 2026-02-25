import os
import math
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import imageio
import seaborn as sns
from matplotlib.lines import Line2D
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

# =============================================================
#               ESTILO GLOBAL (del primer código)
# =============================================================
sns.set_theme(style="ticks", context="talk")
plt.rcParams.update({
    "font.size": 14,
    "axes.labelsize": 16,
    "axes.titlesize": 16,
    "legend.fontsize": 12,
    "axes.linewidth": 1.5,
    "axes.facecolor": "#FFFFFF",
    "axes.edgecolor": "black",
    "figure.facecolor": "white",
    "axes.grid": False,
    "grid.color": "white",
})

# =============================================================
#               FUNCIONES AUXILIARES
# =============================================================
def detectar_frente_pendiente(pop):
    pop = np.asarray(pop)
    if len(pop) < 3:
        return len(pop)//2
    deriv = np.abs(np.diff(pop))
    return int(np.argmax(deriv))

def leer_parametro(nombre, path):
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
    # OutXXXX.txt
    return sorted(lista, key=lambda x: int(x.split('.')[0][3:]))

def load_profile(folder, filename):
    return np.loadtxt(os.path.join(folder, filename))

# =============================================================
#      FUNCIÓN PRINCIPAL: FRAMES + 2x2 + SINGLE EVOLUTION
# =============================================================
def make_all_plots(
    sim_base_path: str,
    indices,
    window: int = 3,
    step: int = 1,
    make_video: bool = False,
    frame_folder_name: str = "frames",
    xlim=(0, 300),
    n_points_plot=100,
    dx_mm=0.1,               # tu conversión (si es correcta)
    time_per_file_cycles=50, # en tu código lo usas así
    save_svg_frames=False
):
    # --- Paths ---
    folder_pop_normal  = os.path.join(sim_base_path, "OutputValuesPopulationa")
    folder_pop_damaged = os.path.join(sim_base_path, "OutputValuesTumoura")
    folder_oxy         = os.path.join(sim_base_path, "OutputValuesOxygena")

    parameters_path = os.path.join(sim_base_path, "Inputs", "parameters.ini")
    if not os.path.isfile(parameters_path):
        alt = os.path.join(sim_base_path, "parameters.ini")
        parameters_path = alt if os.path.isfile(alt) else None
    if not parameters_path:
        raise FileNotFoundError(f"No se encontró parameters.ini en {sim_base_path}")

    # --- Read params for error term ---
    S  = leer_parametro("source_oxygen",  parameters_path)
    k1 = leer_parametro("k_consumption",  parameters_path)
    k2 = leer_parametro("k_decay",        parameters_path)

    # --- Files ---
    files_pop_normal  = ordenar([f for f in os.listdir(folder_pop_normal)  if f.endswith(".txt")])[::step]
    files_pop_damaged = ordenar([f for f in os.listdir(folder_pop_damaged) if f.endswith(".txt")])[::step]
    files_oxy         = ordenar([f for f in os.listdir(folder_oxy)         if f.endswith(".txt")])[::step]

    num_frames = min(len(files_pop_normal), len(files_pop_damaged), len(files_oxy))
    if num_frames == 0:
        raise RuntimeError("No hay ficheros .txt para procesar.")

    # --- Global y-limits ---
    max_pop = 0.0
    max_oxy = 0.0
    for i in range(num_frames):
        p_n = load_profile(folder_pop_normal,  files_pop_normal[i])
        p_d = load_profile(folder_pop_damaged, files_pop_damaged[i])
        o   = load_profile(folder_oxy,         files_oxy[i])
        max_pop = max(max_pop, float(np.max(p_n)), float(np.max(p_d)))
        max_oxy = max(max_oxy, float(np.max(o)))
    max_pop *= 1.1
    max_oxy *= 1.1

    # --- Frame folder ---
    FRAME_FOLDER = os.path.join(sim_base_path, frame_folder_name)
    os.makedirs(FRAME_FOLDER, exist_ok=True)

    # =============================================================
    # 1) GENERAR FRAMES (PNG) + (opcional) SVG
    # =============================================================
    for i in range(num_frames):
        pop_n = load_profile(folder_pop_normal,  files_pop_normal[i])[:n_points_plot]
        pop_d = load_profile(folder_pop_damaged, files_pop_damaged[i])[:n_points_plot]
        oxy   = load_profile(folder_oxy,         files_oxy[i])[:n_points_plot]

        denom = k1 * (pop_n * (k2/k1) + pop_d * (k2/k1)) + k2
        err = np.abs((oxy * (S/k2)) - S / denom)

        front = math.floor((detectar_frente_pendiente(pop_n) + detectar_frente_pendiente(oxy)) / 2)
        x = np.arange(len(pop_n))

        fig, ax = plt.subplots(figsize=(5, 4))

        ax.plot(x, pop_d, color="#527787ff", linewidth=3.2, label="Invader")
        ax.plot(x, pop_n, color="#527787ff", linewidth=3.2, ls="--", label="Host")
        ax.set_xlabel("Spatial domain (mm)")
        ax.set_ylabel("Population density")
        ax.set_ylim(0.0, max_pop)

        ax_oxy = ax.twinx()
        ax_oxy.spines["right"].set_position(("axes", 1.08))
        ax_oxy.plot(x, oxy, color="#FFD66F", linewidth=3.1, label="Oxygen")
        ax_oxy.set_ylabel("Oxygen")
        ax_oxy.set_ylim(0.0, max_oxy)

        ax_err = ax.twinx()
        ax_err.spines["right"].set_position(("axes", 1.33))
        ax_err.set_yscale("log")
        ax_err.set_ylim(1e-14, 1e-1)
        ax_err.plot(x, err, color="#FF4D4D", linewidth=3.0, linestyle=":", label="Error")
        ax_err.set_ylabel("Error")

        for a in [ax, ax_oxy, ax_err]:
            a.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        # legend merged
        lines, labels = [], []
        for a in (ax, ax_oxy, ax_err):
            l, lab = a.get_legend_handles_labels()
            lines += l
            labels += lab
        ax.legend(lines, labels, loc="upper right", fontsize=10, frameon=False)

        cell_cycles = time_per_file_cycles * i
        ax.set_xlim(*xlim)
        plt.title(f"{cell_cycles} cell cycles", pad=15)

        # Save frame as PNG (for reading later)
        frame_png = os.path.join(FRAME_FOLDER, f"frame_{i:04d}.png")
        plt.savefig(frame_png, dpi=150, bbox_inches="tight")

        # Optional SVG
        if save_svg_frames:
            frame_svg = os.path.join(FRAME_FOLDER, f"frame_{i:04d}.svg")
            plt.savefig(frame_svg, bbox_inches="tight")

        plt.close(fig)

    # =============================================================
    # 2) VIDEO (opcional) desde PNG
    # =============================================================
    if make_video:
        video_path = os.path.join(sim_base_path, "simulation_evolution.mp4")
        with imageio.get_writer(video_path, fps=10) as vid:
            for i in range(num_frames):
                frame_png = os.path.join(FRAME_FOLDER, f"frame_{i:04d}.png")
                vid.append_data(imageio.v2.imread(frame_png))

    # =============================================================
    # 3) RESUMEN 2x2 usando EXACTAMENTE "indices"
    # =============================================================
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    axes = axes.flatten()

    for ax_sub, idx in zip(axes, indices[:4]):  # 2x2 -> 4 paneles
        frame_png = os.path.join(FRAME_FOLDER, f"frame_{idx:04d}.png")
        if os.path.exists(frame_png):
            img = mpimg.imread(frame_png)
            ax_sub.imshow(img)
            ax_sub.axis("off")
            ax_sub.set_title(f"t = {idx*time_per_file_cycles} cycles", fontsize=14)
        else:
            ax_sub.axis("off")
            ax_sub.set_title(f"Missing: {idx}", fontsize=14)

    plt.tight_layout()
    out_summary = os.path.join(sim_base_path, "frame_summary_2x2.png")
    plt.savefig(out_summary, dpi=200, bbox_inches="tight")
    plt.close(fig)

    # =============================================================
    # 4) SINGLE PLOT EVOLUTION usando LOS MISMOS ÍNDICES
    #     (y mismo estilo global)
    # =============================================================
    # Colormap por tiempo
    idx_cycles = [int(i * time_per_file_cycles) for i in indices]
    norm = Normalize(vmin=min(idx_cycles), vmax=max(idx_cycles))
    cmap = sns.color_palette("ch:s=-.5,r=.1", as_cmap=True)

    fig, ax = plt.subplots(figsize=(9, 7))
    ax.set_xlabel("Spatial domain (mm)")
    ax.set_ylabel("Density / Oxygen")

    # dominio espacial (tu conv)
    x = np.arange(n_points_plot) * dx_mm

    # Plot lines
    for idx in indices:
        color = cmap(norm(idx * time_per_file_cycles))

        y_pop = load_profile(folder_pop_normal, files_pop_normal[idx])[:n_points_plot]
        y_oxy = load_profile(folder_oxy,        files_oxy[idx])[:n_points_plot]

        # Host (población normal) -- dashed
        ax.plot(x, y_pop, color=color, lw=3.2, ls="--", alpha=0.9)
        # Oxygen -- solid
        ax.plot(x, y_oxy, color=color, lw=3.0, ls="-", alpha=0.95)

    # Legend (meaning of linestyle)
    legend_host = Line2D([0], [0], color="black", lw=3.0, ls="--", label="Host (population)")
    legend_oxy  = Line2D([0], [0], color="black", lw=3.0, ls="-",  label="Oxygen")
    ax.legend(handles=[legend_host, legend_oxy], loc="upper right", frameon=False)

    # Colorbar
    sm = ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    cbar = plt.colorbar(sm, ax=ax, pad=0.03)
    cbar.set_label("Cell cycles")
    cbar.set_ticks(idx_cycles)
    cbar.set_ticklabels([str(t) for t in idx_cycles])
    cbar.outline.set_linewidth(0)

    ax.set_xlim(xlim[0], xlim[1])
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="both", which="major", direction="out", length=6, width=1.5)
    ax.set_axisbelow(True)

    plt.tight_layout()
    out_single = os.path.join(sim_base_path, "single_simulation_evolution.png")
    plt.savefig(out_single, dpi=200, bbox_inches="tight")
    plt.close(fig)

    print(f"✅ Done. Saved:\n- {out_summary}\n- {out_single}")
    if make_video:
        print(f"- {video_path}")

# =============================================================
#               EJECUCIÓN
# =============================================================
if __name__ == "__main__":
    BASE = "/home/nbrinas/Parameter_Exploration/DATA/2025/160126_145944/Coarse_Grained"
    COMBO = "k_decay1.0_diffusion_ratio0.0005"
    sim_path = os.path.join(BASE, COMBO)

    MIS_INDICES = [1, 18, 36, 53]   # 2x2 uses first 4
    # si quieres 5 para el single plot, pon 5:
    # MIS_INDICES = [1, 18, 36, 53, 71]

    if os.path.isdir(sim_path):
        make_all_plots(
            sim_base_path=sim_path,
            indices=MIS_INDICES,
            window=3,
            step=1,
            make_video=False,
            frame_folder_name="frames",
            xlim=(0, 30),
            n_points_plot=300,
            dx_mm=0.056,
            time_per_file_cycles=50,
            save_svg_frames=True
        )
    else:
        print(f"❌ Error: {sim_path} no existe.")