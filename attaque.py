"""
attaque.py — Attaque différentielle sur le dernier tour (Partie B).

Pour une caractéristique ΔP -> ΔU_R (S-box actives A au dernier tour) :
  1. on chiffre N paires (P, P ^ ΔP) ;
  2. filtrage : les S-box inactives de ΔU_R donnent forcément ΔC = 0 sur leurs bits ;
  3. pour chaque candidat de sous-clé partielle (bits de K_{R+1} sous A), on déchiffre
     partiellement la dernière couche S et on compte les paires où ΔU_R = cible ;
  4. la bonne sous-clé est celle dont le compteur est le plus élevé.
Le comptage est vectorisé : par S-box active, matrice de correspondance (2^m candidats × paires),
puis produit (« et » logique) sur les S-box actives.
"""
import numpy as np
from caracteristique import actives


def paires(spn, dP, N, rng):
    P = rng.integers(0, 1 << spn.n, N, dtype=np.uint32)
    return spn.encrypt(P), spn.encrypt(P ^ np.uint32(dP))


def compteurs(spn, C1, C2, dU_R):
    A = actives(spn, dU_R)
    inactives = [j for j in range(spn.n_sbox) if j not in A]
    dC = C1 ^ C2
    ok = np.ones(len(C1), dtype=bool)
    for j in inactives:
        ok &= spn.nibble(dC, j) == 0
    C1, C2 = C1[ok], C2[ok]
    K = np.arange(1 << spn.m, dtype=np.uint32)
    acc = np.ones((1, len(C1)), dtype=bool)
    for j in A:
        cible = (dU_R >> spn._shift(j)) & spn.mask_m
        c1, c2 = spn.nibble(C1, j), spn.nibble(C2, j)
        match = (spn.sbox_inv[c1[None, :] ^ K[:, None]] ^ spn.sbox_inv[c2[None, :] ^ K[:, None]]) == cible
        acc = (acc[:, None, :] & match[None, :, :]).reshape(acc.shape[0] * len(K), len(C1))
    cnt = acc.sum(axis=1)
    # index du candidat -> valeur de la sous-clé partielle
    vals = np.zeros(len(cnt), dtype=np.uint32)
    for idx in range(len(cnt)):
        v, r = 0, idx
        for j in reversed(A):
            v |= (r & spn.mask_m) << spn._shift(j)
            r >>= spn.m
        vals[idx] = v
    return vals, cnt, int(ok.sum())


def masque(spn, A):
    return sum(spn.mask_m << spn._shift(j) for j in A)


def attaquer(spn, carac, N, rng):
    """Retourne (sous-clé partielle trouvée, vraie valeur, succès, tableau trié des compteurs)."""
    C1, C2 = paires(spn, carac["dP"], N, rng)
    vals, cnt, n_filtre = compteurs(spn, C1, C2, carac["dU_R"])
    order = np.argsort(-cnt, kind="stable")
    vraie = spn.keys[-1] & masque(spn, carac["actives_fin"])
    best = int(vals[order[0]])
    # succès strict : la bonne clé est seule en tête
    succes = best == vraie and (len(cnt) == 1 or cnt[order[0]] > cnt[order[1]])
    rang = int(np.where(vals[order] == vraie)[0][0]) + 1
    return {"trouvee": best, "vraie": vraie, "succes": bool(succes), "rang": rang,
            "classement": [(int(vals[i]), int(cnt[i])) for i in order[:8]],
            "filtrees": n_filtre, "N": N}


def attaque_complete(spn, caracs, N, rng):
    """Récupère les n bits de K_{R+1} en combinant des caractéristiques qui couvrent toutes les S-box.
    Chaque S-box est prise dans la caractéristique la plus probable qui la couvre."""
    k, couvert, details = 0, set(), []
    for c in caracs:
        r = attaquer(spn, c, N, rng)
        details.append(r)
        for j in c["actives_fin"]:
            if j not in couvert:
                k |= r["trouvee"] & (spn.mask_m << spn._shift(j))
                couvert.add(j)
    return k, k == spn.keys[-1], details


if __name__ == "__main__":
    from spn import SPN, SBOX_HEYS
    from caracteristique import rechercher, couverture, decrire
    rng = np.random.default_rng(2027)
    s = SPN(SBOX_HEYS, rng=rng)
    caracs = couverture(s, rechercher(s))
    print(f"Clé secrète du dernier tour K5 = {s.keys[-1]:04X}\n")
    for c in caracs:
        print(decrire(c, s))
        r = attaquer(s, c, 5000, rng)
        print(f"  N = 5000 paires, {r['filtrees']} après filtrage -> top 5 : "
              + ", ".join(f"{v:04X}:{n}" for v, n in r["classement"][:5])
              + f"   | vraie = {r['vraie']:04X}  {'OK' if r['succes'] else 'ÉCHEC'}\n")
    k, ok, _ = attaque_complete(s, caracs, 5000, rng)
    print(f"K5 reconstruite = {k:04X}  ({'correcte' if ok else 'incorrecte'})")
