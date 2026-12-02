"""Plot dry and water-retaining NN1 top poses in a common receptor-frame projection."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from rdkit.Chem import rdMolAlign

from docking import ROOT, load_mol, table


def main():
    plt.rcParams["font.family"] = "DejaVu Sans"
    datasets = {
        "Crystal NN1": ROOT / "inputs/NN1_observed.sdf",
        "Dry pocket": ROOT / "redock_attempts/dry/NN1.sdf",
        "Pocket water retained": ROOT / "poses/NN1.sdf",
    }
    mols = {k: load_mol(path) for k, path in datasets.items()}
    ref = mols["Crystal NN1"].GetConformer().GetPositions()
    origin = ref.mean(axis=0)
    _, _, axes = np.linalg.svd(ref - origin, full_matrices=False)
    # Fix the arbitrary signs of the two principal directions.
    for a in axes:
        if a[np.argmax(abs(a))] < 0:
            a *= -1
    proj = {name: (m.GetConformer().GetPositions() - origin) @ axes[:2].T for name, m in mols.items()}
    rows = []
    for name, m in mols.items():
        coords = m.GetConformer().GetPositions()
        for atom in m.GetAtoms():
            i = atom.GetIdx()
            rows.append(dict(structure=name, atom_index=i, element=atom.GetSymbol(),
                             x_A=coords[i, 0], y_A=coords[i, 1], z_A=coords[i, 2],
                             projection_x_A=proj[name][i, 0], projection_y_A=proj[name][i, 1]))
    table(ROOT / "redock_overlay_points.csv", rows)
    colors = {"Crystal NN1": "#334155", "Dry pocket": "#cd692d", "Pocket water retained": "#087f78"}
    all_xy = np.vstack(list(proj.values()))
    low, high = all_xy.min(axis=0) - 0.6, all_xy.max(axis=0) + 0.6
    fig, panels = plt.subplots(1, 2, figsize=(7.0, 3.1), layout="constrained")
    for panel, name in zip(panels, ["Dry pocket", "Pocket water retained"]):
        for key in ["Crystal NN1", name]:
            m, xy = mols[key], proj[key]
            reference = key == "Crystal NN1"
            for edge in m.GetBonds():
                sel = [edge.GetBeginAtomIdx(), edge.GetEndAtomIdx()]
                panel.plot(xy[sel, 0], xy[sel, 1], color=colors[key], lw=1.4 if reference else 2.0,
                           linestyle="--" if reference else "-", alpha=0.75 if reference else 0.95)
            panel.scatter(*xy.T, s=9 if reference else 13, color=colors[key], zorder=3)
        rmsd = rdMolAlign.CalcRMS(mols[name], mols["Crystal NN1"])
        panel.set_title(f"{name}\nTop-pose RMSD {rmsd:.2f} Å", fontsize=11)
        panel.set(xlim=(low[0], high[0]), ylim=(low[1], high[1]), aspect="equal")
        panel.axis("off")
        panel.legend(handles=[Line2D([0],[0],ls="--",color=colors["Crystal NN1"],label="crystal"),
                              Line2D([0],[0],color=colors[name],label="GNINA")],
                     loc="lower center", bbox_to_anchor=(0.5,-0.16), ncol=2, frameon=False, fontsize=9)
    fig.savefig(ROOT / "redock_overlay.png", dpi=240, facecolor="white", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
