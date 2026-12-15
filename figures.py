"""Courbes de réussite dessinées en SVG, en Python pur (aucune bibliothèque externe).

Usage : python figures.py     (lit resultats.json, écrit fig_succes_partiel.svg et fig_succes_complet.svg)
Un panneau par S-box : mesure en trait plein, modèle en pointillés, repère à 90 % de réussite.
"""
import json
import math

W, H = 1120, 630
L, T, B, GAP = 78, 92, 96, 34
COUL = ["#8A94A3", "#1E4E8C", "#2F7D27"]
FOND = ["#E7EAEE", "#DCE6F3", "#DDEEDA"]
TITRES = ["S-box faible", "S-box de Heys", "S-box PRESENT"]


def svg_courbes(resultats, cle, cle_n90, avec_modele, description):
    pw = (W - L - 10 - 2 * GAP) / 3
    ph = H - T - B
    xmin, xmax = math.log2(6), math.log2(8192 * 1.15)

    def ty(v):
        return T + ph * (1 - v)

    o = [f'<svg aria-label="{description}" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
         f'xmlns="http://www.w3.org/2000/svg" font-family="Lato, Carlito, Arial, sans-serif">',
         f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>']
    for v, lab in [(0, "0 %"), (0.5, "50 %"), (1, "100 %")]:
        o.append(f'<text x="{L - 12}" y="{ty(v) + 8:.1f}" font-size="22" fill="#6B7280" text-anchor="end">{lab}</text>')
    o.append(f'<text x="{L - 12}" y="{ty(0.9) + 8:.1f}" font-size="22" font-weight="700" fill="#2F7D27" text-anchor="end">90 %</text>')

    for i, r in enumerate(resultats):
        x0 = L + i * (pw + GAP)

        def tx(n):
            return x0 + pw * (math.log2(n) - xmin) / (xmax - xmin)

        c = COUL[i]
        delta = r["delta"]
        o.append(f'<rect x="{x0:.1f}" y="{T}" width="{pw:.1f}" height="{ph}" fill="#FFFFFF" stroke="#E3E8EE" stroke-width="1.5"/>')
        for v in (0.5, 1.0):
            o.append(f'<line x1="{x0:.1f}" x2="{x0 + pw:.1f}" y1="{ty(v):.1f}" y2="{ty(v):.1f}" stroke="#EEF1F4" stroke-width="1.5"/>')
        o.append(f'<line x1="{x0:.1f}" x2="{x0 + pw:.1f}" y1="{ty(0.9):.1f}" y2="{ty(0.9):.1f}" stroke="#3E9B35" stroke-width="2" stroke-dasharray="3 5"/>')
        o.append(f'<text x="{x0:.1f}" y="{T - 46}" font-size="26" font-weight="900" fill="{c}">{TITRES[i]}</text>')
        o.append(f'<text x="{x0:.1f}" y="{T - 16}" font-size="22" fill="#6B7280">δ = {delta} · chemin : 1 sur {round(1 / r["p_emp"])}</text>')

        N, M = r["N"], r[cle]
        pts = " ".join(f"{tx(n):.1f},{ty(v):.1f}" for n, v in zip(N, M))
        o.append(f'<polygon points="{tx(N[0]):.1f},{ty(0):.1f} {pts} {tx(N[-1]):.1f},{ty(0):.1f}" fill="{FOND[i]}" opacity="0.85"/>')
        if avec_modele:
            pm = " ".join(f"{tx(n):.1f},{ty(v):.1f}" for n, v in zip(N, r["modele"]))
            o.append(f'<polyline points="{pm}" fill="none" stroke="#1F2937" stroke-width="2" stroke-dasharray="2 6" '
                     f'stroke-linecap="round" opacity="0.75"/>')
        o.append(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="4" stroke-linejoin="round"/>')
        for n, v in zip(N, M):
            o.append(f'<circle cx="{tx(n):.1f}" cy="{ty(v):.1f}" r="4.5" fill="{c}" stroke="#FFFFFF" stroke-width="1.5"/>')

        n90 = r[cle_n90]
        xn = tx(n90)
        o.append(f'<line x1="{xn:.1f}" x2="{xn:.1f}" y1="{ty(0.9):.1f}" y2="{ty(0):.1f}" stroke="{c}" stroke-width="2"/>')
        o.append(f'<circle cx="{xn:.1f}" cy="{ty(0.9):.1f}" r="8" fill="#FFFFFF" stroke="{c}" stroke-width="3.5"/>')
        if xn < x0 + pw * 0.62:
            lx, ly = xn + 12, ty(0.42)
        else:
            lx, ly = x0 + 14, ty(0.74)
        o.append(f'<text x="{lx:.1f}" y="{ly:.1f}" font-size="24" font-weight="900" fill="{c}">{round(n90)} paires</text>')
        o.append(f'<text x="{lx:.1f}" y="{ly + 26:.1f}" font-size="20" fill="#6B7280">pour 90 %</text>')
        for n in (8, 64, 512, 4096):
            o.append(f'<text x="{tx(n):.1f}" y="{T + ph + 30}" font-size="21" fill="#6B7280" '
                     f'text-anchor="middle">{n:,}</text>'.replace(",", " "))

    ly = H - 18
    o.append(f'<text x="{L}" y="{ly}" font-size="21" fill="#4A5260">Nombre de paires N (échelle ×2)</text>')
    lx = W - (560 if avec_modele else 330)
    o.append(f'<line x1="{lx}" x2="{lx + 36}" y1="{ly - 7}" y2="{ly - 7}" stroke="#4A5260" stroke-width="4"/>')
    o.append(f'<text x="{lx + 46}" y="{ly}" font-size="21" fill="#4A5260">mesure (500 clés par point)</text>')
    if avec_modele:
        lx2 = lx + 330
        o.append(f'<line x1="{lx2}" x2="{lx2 + 36}" y1="{ly - 7}" y2="{ly - 7}" stroke="#1F2937" stroke-width="2" '
                 f'stroke-dasharray="2 6" stroke-linecap="round"/>')
        o.append(f'<text x="{lx2 + 46}" y="{ly}" font-size="21" fill="#4A5260">modèle théorique</text>')
    o.append("</svg>")
    return "\n".join(o)


def figures(resultats):
    for cle, cle_n90, modele, fichier, desc in [
        ("taux_partiel", "N90_partiel", True, "fig_succes_partiel.svg",
         "Taux de réussite pour la sous-clé de 8 bits, un panneau par S-box"),
        ("taux_complet", "N90_complet", False, "fig_succes_complet.svg",
         "Taux de réussite pour la clé complète K5 de 16 bits, un panneau par S-box"),
    ]:
        with open(fichier, "w", encoding="utf-8") as f:
            f.write(svg_courbes(resultats, cle, cle_n90, modele, desc))
        print("écrit :", fichier)


if __name__ == "__main__":
    with open("resultats.json", encoding="utf-8") as f:
        figures(json.load(f)["resultats"])
