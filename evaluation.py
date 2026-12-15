"""
evaluation.py — Évaluation de l'attaque.

  * probabilité de la caractéristique (trail, théorique) vs différentielle mesurée ;
  * nombre de paires : règle de Heys N ≈ c/p, modèle statistique (Monte-Carlo du compteur),
    et valeur observée (N50, N90) ;
  * taux de réussite en fonction de N (sous-clé partielle et clé K_{R+1} complète) ;
  * effet de la S-box : faible (δ=12), Heys (δ=8), PRESENT (δ=4, DDT la plus uniforme possible).

Usage : python evaluation.py [essais_par_point]   (défaut 200)
"""
import json, math, sys, time
import numpy as np
from spn import SPN, SBOX_HEYS, SBOX_PRESENT
from ddt import stats, heatmap
from caracteristique import rechercher, couverture, meilleure, decrire, actives
from attaque import attaquer, attaque_complete

SBOX_FAIBLE = [int(c, 16) for c in "7E085CA23FB61D94"]   # permutation aléatoire avec δ = 12
SBOXES = [("Faible (δ=12)", SBOX_FAIBLE), ("Heys (δ=8)", SBOX_HEYS), ("PRESENT (δ=4)", SBOX_PRESENT)]
COULEURS = ["#f47230", "#257de0", "#00b894"]
MARQUEURS = ["s", "o", "^"]
GRILLE = np.unique(np.round(2 ** np.arange(3, 17.01, 0.5)).astype(int))


def nouvelles_cles(s, rng):
    s.keys = [int(k) for k in rng.integers(0, 1 << s.n, s.rounds + 1)]


def proba_empirique(s, c, rng, n_cles=30, n_pt=1 << 14):
    hits = 0
    for _ in range(n_cles):
        nouvelles_cles(s, rng)
        P = rng.integers(0, 1 << s.n, n_pt, dtype=np.uint32)
        hits += int(((s.etat_avant_dernier_tour(P) ^ s.etat_avant_dernier_tour(P ^ np.uint32(c["dP"])))
                     == c["dU_R"]).sum())
    return hits / (n_cles * n_pt)


def q_mauvaise_cle(s, a):
    """q(e) = proba qu'une *bonne* paire satisfasse encore ΔU = a après déchiffrement avec K ⊕ e
    (bruit structurel dû à la S-box, ce qui invalide l'hypothèse de « clé fausse aléatoire »)."""
    S, Si, N = s.sbox, s.sbox_inv, 1 << s.m
    u = np.arange(N, dtype=np.uint32)
    return np.array([np.mean((Si[S[u] ^ e] ^ Si[S[u ^ a] ^ e]) == a) for e in range(N)])


def modele_succes(s, c, p, N, rng, tirages=4000):
    """Modèle : R ~ Bin(N, p) bonnes paires ; compteur(e) ~ Bin(R, q(e)) + bruit Poisson(N·2^-n)."""
    A = actives(s, c["dU_R"])
    qs = [q_mauvaise_cle(s, (c["dU_R"] >> s._shift(j)) & s.mask_m) for j in A]
    q = qs[0]
    for qj in qs[1:]:
        q = np.outer(q, qj).ravel()                       # q(e) = Π_j q_j(e_j)
    R = rng.binomial(N, p, tirages)
    bruit = N * 2.0 ** -s.n
    vrai = R + rng.poisson(bruit, tirages)
    faux = rng.binomial(R[:, None], q[None, 1:]) + rng.poisson(bruit, (tirages, len(q) - 1))
    return float(np.mean(vrai > faux.max(axis=1)))


def seuil(Ns, taux, cible):
    """N minimal (interpolation log-linéaire) pour atteindre un taux de réussite donné."""
    for i in range(1, len(Ns)):
        if taux[i] >= cible > taux[i - 1]:
            t = (cible - taux[i - 1]) / (taux[i] - taux[i - 1])
            return float(2 ** (math.log2(Ns[i - 1]) + t * (math.log2(Ns[i]) - math.log2(Ns[i - 1]))))
    return float(Ns[0]) if taux[0] >= cible else None


def evaluer(nom, sbox, essais, rng, journal):
    s = SPN(sbox, rng=rng)
    E = rechercher(s)
    try:
        caracs = couverture(s, E, max_actives_fin=2)
    except IndexError:
        caracs = couverture(s, E, max_actives_fin=3)
    c0 = caracs[0]
    st = stats(sbox)
    p_emp = proba_empirique(s, c0, rng)
    journal(f"\n=== {nom} — S = {''.join(f'{v:X}' for v in sbox)} — spectre DDT {st['spectre']}")
    for c in caracs:
        journal(decrire(c, s))
    journal(f"Caractéristique principale : p_trail = 2^{math.log2(c0['p']):.2f}, "
            f"p_différentielle mesurée = 2^{math.log2(p_emp):.2f}")

    res = {"nom": nom, "sbox": "".join(f"{v:X}" for v in sbox), "delta": st["uniformite"],
           "spectre": st["spectre"], "p_trail": c0["p"], "p_emp": p_emp,
           "caracs": [{"dP": f"{c['dP']:04X}", "dU_R": f"{c['dU_R']:04X}", "p": c["p"],
                       "actives": [f"S{s.rounds}{j+1}" for j in c["actives_fin"]]} for c in caracs],
           "N": [], "taux_partiel": [], "taux_complet": [], "modele": [], "rang_moyen": []}
    consec = 0
    for N in GRILLE:
        N = int(N)
        ok_p = ok_c = 0
        rangs = []
        for _ in range(essais):
            nouvelles_cles(s, rng)
            r = attaquer(s, c0, N, rng)
            ok_p += r["succes"]; rangs.append(r["rang"])
            ok_c += attaque_complete(s, caracs, N, rng)[1]
        res["N"].append(N)
        res["taux_partiel"].append(ok_p / essais)
        res["taux_complet"].append(ok_c / essais)
        res["rang_moyen"].append(float(np.mean(rangs)))
        res["modele"].append(modele_succes(s, c0, p_emp, N, rng))
        journal(f"  N={N:>6}  partiel {ok_p/essais:5.1%}  complet {ok_c/essais:5.1%}  "
                f"modèle {res['modele'][-1]:5.1%}  rang moyen {np.mean(rangs):6.1f}")
        consec = consec + 1 if ok_c / essais >= 0.99 else 0
        if consec >= 3:
            break
    for k, serie in [("partiel", res["taux_partiel"]), ("complet", res["taux_complet"]), ("modele", res["modele"])]:
        res[f"N50_{k}"] = seuil(res["N"], serie, 0.5)
        res[f"N90_{k}"] = seuil(res["N"], serie, 0.9)
    res["heys_1_sur_p"] = 1 / c0["p"]
    res["c_observe"] = res["N90_partiel"] * c0["p"] if res["N90_partiel"] else None
    res["paires_vraies_N90"] = res["N90_partiel"] * p_emp if res["N90_partiel"] else None
    return res


def reference_heys(rng, essais, journal):
    """Caractéristique du tutoriel de Heys (0B00 -> 0606, p = 27/1024), pour comparaison."""
    s = SPN(SBOX_HEYS, rng=rng)
    c = {"dP": 0x0B00, "dU_R": 0x0606, "p": 27 / 1024, "actives_fin": [1, 3]}
    out = {}
    for N in [64, 128, 256, 512]:
        ok = 0
        for _ in range(essais):
            nouvelles_cles(s, rng)
            ok += attaquer(s, c, N, rng)["succes"]
        out[N] = ok / essais
    out["p_emp"] = proba_empirique(s, c, rng)
    journal(f"\nRéférence Heys 0B00→0606 (p=27/1024=2^{math.log2(27/1024):.2f}, mesurée "
            f"2^{math.log2(out['p_emp']):.2f}) : " + ", ".join(f"N={k}: {v:.0%}" for k, v in out.items() if k != 'p_emp'))
    return out


def figures(resultats):
    # Courbes de réussite : dessinées en SVG par figures.py (Python pur, sans bibliothèque de graphes)
    import figures as fig_svg
    fig_svg.figures(resultats)
    # Cartes de la DDT
    for (nom, sb), f in zip(SBOXES, ["ddt_faible.png", "ddt_heys.png", "ddt_present.png"]):
        heatmap(sb, nom, f)


if __name__ == "__main__":
    essais = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    rng = np.random.default_rng(20271)
    lignes = []
    journal = lambda t: (print(t, flush=True), lignes.append(t))
    t0 = time.time()
    resultats = [evaluer(nom, sb, essais, rng, journal) for nom, sb in SBOXES]
    ref = reference_heys(rng, essais, journal)
    journal(f"\nDurée : {time.time()-t0:.0f} s, {essais} essais (clés aléatoires) par point.")
    json.dump({"resultats": resultats, "reference_heys": {str(k): v for k, v in ref.items()}},
              open("resultats.json", "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    open("journal_evaluation.txt", "w", encoding="utf-8").write("\n".join(lignes))
    figures(resultats)
    print("\nRésumé :")
    for r in resultats:
        print(f"{r['nom']:<15} p_trail=2^{math.log2(r['p_trail']):.2f} p_emp=2^{math.log2(r['p_emp']):.2f} "
              f"1/p={r['heys_1_sur_p']:.0f}  N50/N90 partiel={r['N50_partiel']}/{r['N90_partiel']}  "
              f"modèle={r['N50_modele']}/{r['N90_modele']}  complet={r['N50_complet']}/{r['N90_complet']}  "
              f"c={r['c_observe']}")
