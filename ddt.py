"""
ddt.py — Table de distribution des différences (Partie A) + outil d'affichage.

Usage :  python ddt.py            -> DDT de la S-box de Heys et de PRESENT (texte + PNG)
         python ddt.py E4D12FB83A6C5907   -> DDT d'une S-box quelconque donnée en hexa
"""
import sys
import numpy as np


def ddt(sbox):
    """DDT[a][b] = #{x : S(x) ^ S(x ^ a) = b}."""
    s = np.array(sbox)
    N = len(s)
    T = np.zeros((N, N), dtype=int)
    for a in range(N):
        np.add.at(T[a], s ^ s[np.arange(N) ^ a], 1)
    return T


def stats(sbox):
    T = ddt(sbox)
    nz = T[1:, :]
    vals, cnt = np.unique(nz, return_counts=True)
    return {
        "uniformite": int(nz.max()),                     # δ : plus grande entrée (a != 0)
        "proba_max": nz.max() / len(sbox),               # δ / 2^m
        "spectre": dict(zip(vals.tolist(), cnt.tolist())),
        "nb_max": int((nz == nz.max()).sum()),           # nombre de transitions à δ
        "un_bit_un_bit": int(sum(T[1 << i, 1 << j] for i in range(4) for j in range(4) if len(sbox) == 16)),
    }


def afficher(sbox, nom="S-box"):
    T = ddt(sbox)
    N = len(sbox)
    st = stats(sbox)
    lignes = [f"DDT — {nom}  (S = {''.join(f'{v:X}' for v in sbox)})",
              "Δx\\Δy " + " ".join(f"{b:>2X}" for b in range(N))]
    for a in range(N):
        lignes.append(f"  {a:>2X}  " + " ".join(f"{v:>2}" if v else " ." for v in T[a]))
    lignes.append(f"Uniformité différentielle δ = {st['uniformite']}  (p max = {st['uniformite']}/{N})"
                  f"  — atteinte {st['nb_max']} fois")
    lignes.append(f"Spectre des valeurs (hors ligne 0) : {st['spectre']}")
    return "\n".join(lignes)


def heatmap(sbox, nom, fichier):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    T = ddt(sbox)
    N = len(sbox)
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("bleu", ["#ffffff", "#cce3fd", "#84b9f3", "#257de0", "#0e3d7e"])
    fig, ax = plt.subplots(figsize=(6.2, 5.4))
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    im = ax.imshow(T, cmap=cmap, vmin=0, vmax=N // 2)
    for a in range(N):
        for b in range(N):
            if T[a, b]:
                ax.text(b, a, T[a, b], ha="center", va="center", fontsize=7,
                        color="white" if T[a, b] >= 6 else "#1f2937")
    ax.set_xticks(range(N), [f"{i:X}" for i in range(N)])
    ax.set_yticks(range(N), [f"{i:X}" for i in range(N)])
    ax.set_xlabel("Δ sortie"); ax.set_ylabel("Δ entrée")
    ax.set_title(f"DDT — {nom}" + ("" if "δ" in nom else f" (δ = {stats(sbox)['uniformite']})"))
    cb = fig.colorbar(im, ax=ax, shrink=0.8); cb.outline.set_visible(False)
    fig.tight_layout(); fig.savefig(fichier, dpi=150); plt.close(fig)


if __name__ == "__main__":
    from spn import SBOX_HEYS, SBOX_PRESENT
    if len(sys.argv) > 1:
        sb = [int(c, 16) for c in sys.argv[1]]
        print(afficher(sb, "S-box utilisateur"))
    else:
        for sb, nom in [(SBOX_HEYS, "Heys"), (SBOX_PRESENT, "PRESENT")]:
            print(afficher(sb, nom), "\n")
