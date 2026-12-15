"""
caracteristique.py — Recherche automatique de caractéristiques différentielles (Partie B).

Algorithme : programmation dynamique de type Viterbi sur les R-1 premiers tours.
    état     = ΔU_r (différence en entrée de la couche S du tour r)
    transition ΔU_r -> ΔV_r : produit des probabilités DDT de chaque S-box active
    ΔU_{r+1} = P(ΔV_r)        (les mélanges de clé ne changent pas les différences)
Pour chaque état on garde la meilleure trace (max de probabilité) ; on élague avec un faisceau.
Hypothèse classique : clés de tour indépendantes => probabilité d'un trail = produit (chiffre de Markov).
"""
from itertools import product
from ddt import ddt


def actives(spn, d):
    return [j for j in range(spn.n_sbox) if (d >> spn._shift(j)) & spn.mask_m]


def _sorties(spn, T, dU, p0, seuil):
    """ΔV possibles depuis ΔU dont la probabilité cumulée p0·p reste >= seuil (élagage)."""
    N = 1 << spn.m
    choix = []
    for j in actives(spn, dU):
        a = (dU >> spn._shift(j)) & spn.mask_m
        opts = sorted([(T[a][b] / N, j, a, b) for b in range(1, N) if T[a][b]], reverse=True)
        choix.append(opts)
    # borne : produit des meilleures probas restantes
    best_rest = [1.0] * (len(choix) + 1)
    for i in range(len(choix) - 1, -1, -1):
        best_rest[i] = best_rest[i + 1] * choix[i][0][0]

    def rec(i, dV, p, combo):
        if p * best_rest[i] < seuil:
            return
        if i == len(choix):
            yield dV, p, combo
            return
        for pb, j, a, b in choix[i]:
            if p * pb * best_rest[i + 1] < seuil:
                break                     # options triées : les suivantes sont pires
            yield from rec(i + 1, dV | (b << spn._shift(j)), p * pb, combo + ((j, a, b, pb),))
    yield from rec(0, 0, p0, ())


def rechercher(spn, max_actives_depart=2, faisceau=3000, seuil=2 ** -16):
    """Retourne {ΔU_R : (proba, trail)} — meilleure caractéristique sur R-1 tours vers chaque ΔU_R.
    trail = liste de (tour, ΔU, ΔV, [(sbox, Δin, Δout, p)]).  Élagage : probas < seuil abandonnées."""
    from itertools import combinations
    T = ddt(spn.sbox).tolist()
    N = 1 << spn.m
    ptab = spn._ptab.tolist() if spn._ptab is not None else None
    Pf = (lambda x: ptab[x]) if ptab else spn.P_scalar
    etats = {}
    for k in range(1, max_actives_depart + 1):
        for pos in combinations(range(spn.n_sbox), k):
            for vals in product(range(1, N), repeat=k):
                d = 0
                for j, v in zip(pos, vals):
                    d |= v << spn._shift(j)
                etats[d] = (1.0, None)          # (proba, pointeur arrière)
    historique = []
    for r in range(1, spn.rounds):
        suivants = {}
        for dU, (p0, _) in etats.items():
            for dV, q, combo in _sorties(spn, T, dU, p0, seuil):
                dU2 = Pf(dV)
                if dU2 not in suivants or suivants[dU2][0] < q:
                    suivants[dU2] = (q, (r, dU, dV, list(combo)))
        etats = dict(sorted(suivants.items(), key=lambda kv: -kv[1][0])[:faisceau])
        historique.append(etats)
    # reconstruction des trails par pointeurs arrière
    res = {}
    for d, (p, ptr) in historique[-1].items():
        trail, cur, r = [], ptr, len(historique) - 1
        while True:
            trail.append(cur)
            if r == 0:
                break
            r -= 1
            cur = historique[r][cur[1]][1]
        res[d] = (p, trail[::-1])
    return res


def meilleure(etats, spn, max_actives_fin=2, doit_couvrir=None):
    """Meilleure caractéristique dont ΔU_R active au plus max_actives_fin S-box (moins de sous-clé
    à deviner), et, si demandé, qui active au moins une S-box de `doit_couvrir`."""
    cands = [(p, d, t) for d, (p, t) in etats.items()
             if 0 < len(actives(spn, d)) <= max_actives_fin
             and (doit_couvrir is None or set(actives(spn, d)) & set(doit_couvrir))]
    # tri : proba, puis rapport signal/bruit (moins de S-box actives = meilleur filtrage)
    cands.sort(key=lambda c: (-c[0] * (1 << (spn.m * len(actives(spn, c[1])))), -c[0]))
    p, d, t = cands[0]
    return {"dP": t[0][1], "dU_R": d, "p": p, "trail": t, "actives_fin": actives(spn, d)}


def couverture(spn, etats, max_actives_fin=2):
    """Ensemble de caractéristiques couvrant toutes les S-box du dernier tour (clé complète)."""
    restantes, choix = set(range(spn.n_sbox)), []
    while restantes:
        c = meilleure(etats, spn, max_actives_fin, doit_couvrir=restantes)
        choix.append(c)
        restantes -= set(c["actives_fin"])
    return choix


def decrire(c, spn):
    h = lambda x: f"{x:0{spn.n // 4}X}" if spn.n % 4 == 0 else bin(x)
    nb = lambda x: f"{x:0{spn.m}b}"
    out = [f"ΔP = {h(c['dP'])}  ->  ΔU{spn.rounds} = {h(c['dU_R'])}   "
           f"p = {c['p']:.6f} ≈ 2^{__import__('math').log2(c['p']):.2f}"]
    for r, dU, dV, sb in c["trail"]:
        out.append(f"  tour {r}: " + ", ".join(f"S{r}{j+1}: {a:X}→{b:X} ({p*(1<<spn.m):.0f}/{1<<spn.m})"
                                                for j, a, b, p in sb))
    out.append(f"  S-box actives au dernier tour : {[f'S{spn.rounds}{j+1}' for j in c['actives_fin']]}")
    return "\n".join(out)


if __name__ == "__main__":
    from spn import SPN, SBOX_HEYS
    s = SPN(SBOX_HEYS)
    E = rechercher(s)
    for c in couverture(s, E):
        print(decrire(c, s), "\n")
