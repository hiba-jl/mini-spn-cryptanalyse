# Projet 5 — Mini-SPN : cryptanalyse différentielle

**Objectif.** Retrouver la clé du dernier tour (K5, 16 bits) d'un SPN de 16 bits à 4 tours avec des S-box de 4 bits, par cryptanalyse différentielle à textes clairs choisis (Biham & Shamir, 1991 ; Heys, 2002).

## 1. Organisation du code

| Fichier | Partie | Rôle |
|---|---|---|
| `spn.py` | A | SPN paramétrable : S-box (2^m entrées), nombre de S-box, nombre de tours, permutation, clés de tour indépendantes. Chiffrement et déchiffrement vectorisés (numpy). |
| `ddt.py` | A | Calcul de la DDT, uniformité différentielle δ, spectre, affichage texte et heatmap PNG. `python ddt.py <S-box hexa>` affiche la DDT de n'importe quelle S-box. |
| `caracteristique.py` | B | Recherche **automatique** des meilleures caractéristiques sur R−1 tours (programmation dynamique de type Viterbi, élagage par seuil, faisceau), et choix d'un jeu de caractéristiques qui couvre les 4 S-box du dernier tour. |
| `attaque.py` | B | Attaque statistique : génération des paires, filtrage, comptage vectorisé des 256 candidats, reconstruction de K5 complète. |
| `evaluation.py` | A+B | Probabilités théorique et mesurée, nombre de paires (règle de Heys, modèle, observé), taux de réussite, comparaison des S-box, figures. |

```bash
python spn.py            # test : bijection + déchiffrement
python ddt.py            # DDT de Heys et de PRESENT
python caracteristique.py
python attaque.py        # démo : récupère K5
python evaluation.py 500 # évaluation complète (~40 s)
```

**Structure du chiffre** (Heys) : tours 1 à 3 = ⊕Kr → S → P ; tour 4 = ⊕K4 → S → ⊕K5. La permutation est la transposition de Heys (le bit j de la S-box i va sur le bit i de la S-box j). Les bits sont numérotés de gauche à droite et S_rj désigne la j-ième S-box du tour r.

## 2. Méthode

1. **DDT** : DDT[Δx][Δy] = #{x : S(x) ⊕ S(x ⊕ Δx) = Δy}. Une transition a pour probabilité DDT/16.
2. **Caractéristique** : la différence ne dépend pas des clés (⊕K s'annule), donc ΔU_{r+1} = P(ΔV_r). Avec des clés de tour indépendantes (hypothèse de chiffre de Markov), la probabilité d'une trace est le produit des probabilités des S-box actives. L'algorithme part de toutes les ΔP qui activent 1 ou 2 S-box, propage les différences sur 3 tours en gardant la meilleure trace vers chaque ΔU4, puis choisit celle qui maximise p tout en n'activant que 2 S-box au dernier tour (8 bits de clé à deviner).
3. **Attaque** : pour N paires (P, P ⊕ ΔP), on écarte celles dont ΔC n'est pas nul sur les S-box inactives : une bonne paire a forcément ΔC = 0 à ces positions. Pour chacun des 256 candidats de sous-clé, on déchiffre partiellement la dernière couche S et on incrémente le compteur si ΔU4 vaut la cible. La sous-clé retenue est celle dont le compteur est maximal. Le succès est compté seulement si la bonne clé est **seule** en tête.
4. **Clé complète** : 2 ou 3 caractéristiques couvrent ensemble S41 à S44. Chaque S-box est prise dans la caractéristique la plus probable qui la couvre.

## 3. Caractéristiques trouvées (S-box de Heys)

| ΔP | Trace | ΔU4 | p |
|---|---|---|---|
| B0B0 | S11, S13 : B→2 (8/16) · S23 : A→8 (6/16) · S31 : 2→5 (6/16) | 0808 (S42, S44) | 9/256 ≈ 2^-4,83 |
| 0F00 | S12 : F→4 · S22 : 4→6 · S32, S33 : 4→6 (6/16 chacune) | 0660 (S42, S43) | 2^-5,66 |
| B0B0 | … · S31 : 2→9 (2/16) | 8008 (S41, S44) | 2^-6,42 |

La recherche automatique trouve une caractéristique **meilleure que celle du tutoriel** : ΔP = 0B00 → ΔU4 = 0606 avec p = 27/1024 ≈ 2^-5,25 chez Heys. Elle active 2 S-box au premier tour, mais avec la seule transition à 8/16 de la DDT (B→2). Mesuré sur la même attaque, le taux de réussite à N = 128 est de 69 % pour la caractéristique de Heys et de 75 % pour la nôtre ; à N = 256, il est de 93 % contre 96 %.

Démo (`attaque.py`, clé tirée au hasard, N = 5 000) : la bonne sous-clé obtient 189 voix contre 111 pour la meilleure fausse, et K5 = 48EE est retrouvée en entier.

## 4. Évaluation (500 clés aléatoires par point)

### Nombre de paires et taux de réussite

| S-box | δ | p trace | p différentielle mesurée | 1/p (Heys) | N50 / N90 modèle | **N50 / N90 observé** (8 bits) | N50 / N90 observé, K5 entière |
|---|---|---|---|---|---|---|---|
| Faible (7E085CA23FB61D94) | 12 | 2^-2,83 | 2^-2,81 | 7 | 20 / 44 | **19 / 47** | 32 / 82 |
| Heys (E4D12FB83A6C5907) | 8 | 2^-4,83 | 2^-4,81 | 28 | 89 / 198 | **80 / 190** | 188 / 474 |
| PRESENT (C56B90AD3EF84712) | 4 | 2^-8,00 | 2^-7,23 | 150 | 442 / 982 | **425 / 989** | 660 / 1 387 |

![Taux de réussite, sous-clé partielle](fig_succes_partiel.svg)
![Taux de réussite, clé complète](fig_succes_complet.svg)

**Théorie et observation.**

- **Règle de Heys, N ≈ c/p.** Pour 90 % de réussite, on observe N90 × p_diff ≈ **6,7 bonnes paires**, et ce chiffre est quasi identique pour les trois S-box (6,7, 6,8 et 6,6). Il faut donc c ≈ 7 en prenant pour p la probabilité de la *différentielle*. Avec la probabilité de la trace seule, on trouverait c ≈ 3,9 pour PRESENT, ce qui fausse la comparaison.
- **Modèle statistique (`modele_succes`).** Le nombre de bonnes paires suit R ~ Bin(N, p). Pour une mauvaise clé K ⊕ e, une bonne paire continue de « voter » avec une probabilité q(e) = Π_j #{u : S⁻¹(S(u)⊕e_j) ⊕ S⁻¹(S(u⊕a_j)⊕e_j) = a_j}/16. Le bruit aléatoire est négligeable (2^-16 par paire). Ce modèle reproduit les courbes observées à quelques points près (tirets sur la figure).
- **Pourquoi pas la formule de Selçuk ?** Elle suppose que les mauvaises clés se comportent au hasard. Ce n'est pas le cas ici : avec une seule couche S à inverser, une mauvaise clé proche de la bonne garde une partie des votes des bonnes paires (111 voix contre 189 dans la démo). C'est ce bruit **structurel**, propre à la S-box, qui fixe le nombre de paires nécessaires, et non le bruit aléatoire.

### Effet de la qualité de la S-box

- Quand δ baisse de 12 à 8 puis à 4, la meilleure caractéristique sur 3 tours passe de 2^-2,8 à 2^-4,8 puis à 2^-8. Le coût de l'attaque est multiplié d'environ **×4 puis ×5** (N90 : 47 → 190 → 989), soit **×21** entre la S-box faible et PRESENT.
- La S-box de PRESENT a une DDT « plate » : aucune entrée au-dessus de 4, et 24 transitions à 4/16. Toute S-box active coûte donc au moins 2 bits. Elle n'a pas non plus de transition 1 bit → 1 bit, si bien qu'un tour ne peut pas « concentrer » la différence sur une seule S-box du tour suivant.
- **Effet de différentielle (clustering).** Pour PRESENT, la probabilité mesurée (2^-7,23) dépasse nettement celle de la meilleure trace (2^-8) : plusieurs traces mènent à la même ΔU4. Avec une DDT uniforme, de nombreuses traces ont la même probabilité, et l'estimation par la seule caractéristique devient pessimiste pour l'attaquant. Pour les S-box de Heys et faible, une trace domine et les deux valeurs coïncident.
- Une DDT uniforme ralentit l'attaque mais ne l'empêche pas : avec 4 tours seulement, environ 1 000 paires suffisent encore. Les conceptions réelles compensent par davantage de tours (31 pour PRESENT) et par une couche de diffusion qui maximise le nombre de S-box actives.

### Lien avec El Gaabouri et al. (2025)

Cet article fait le point sur les critères d'évaluation des S-box de taille **impaire** (3, 5, 7 et 9 bits), moins étudiées que les tailles paires (4 et 8 bits). Les critères retenus sont la bijectivité, la non-linéarité (distance de Hamming moyenne), l'uniformité linéaire (valeur maximale de la LAT), l'**uniformité différentielle** (valeur maximale de la DDT), le critère d'avalanche stricte (SAC) et l'immunité algébrique. Ces critères sont appliqués à des S-box existantes : Pyjamask et PRINTcipher (3 bits), Ascon, Fides et Shamash (5 bits), WAGE (7 bits) et DryGASCON256 (9 bits). Les auteurs concluent que les petites S-box ont de bonnes valeurs, mais un espace de recherche réduit. Les grandes S-box impaires (WAGE, DryGASCON256) doivent encore être optimisées, notamment pour la non-linéarité, le SAC et l'immunité algébrique.

**Lien avec ce projet.** L'uniformité différentielle de l'article est exactement le δ de la section 4. Notre expérience montre concrètement ce que ce critère veut dire pour un attaquant : chaque baisse de δ multiplie le nombre de paires nécessaires (×21 entre δ = 12 et δ = 4). C'est la justification expérimentale de l'importance de l'uniformité différentielle pour résister à l'attaque différentielle.

**Extension aux tailles impaires.** Le code accepte n'importe quelle taille de S-box. Test effectué avec la S-box d'Ascon (5 bits, δ = 8), citée dans l'article : SPN de 15 bits (3 S-box), 4 tours. La recherche trouve deux caractéristiques de probabilité 2^-8 qui couvrent les 3 S-box du dernier tour. Avec 2 000 paires, la clé complète K5 est retrouvée dans 64 % des cas sur 50 clés aléatoires :

```python
SPN(SBOX_ASCON, n_sbox=3, rounds=4)
```

**Validation croisée avec le tableau 2 de l'article.** Notre outil `ddt.py` retrouve les mêmes uniformités différentielles que l'article : DU = 8 pour Ascon (5 bits) et DU = 2 pour PRINTcipher (3 bits).

**Ce que l'article apporte à notre comparaison.** Le tableau 2 montre que des S-box impaires atteignent DU = 2, la meilleure valeur possible : Pyjamask3, PRINTcipher, Shamash et Fides5. C'est impossible pour une permutation de 4 bits, où le minimum est DU = 4 (PRESENT, notre meilleure S-box). Les tailles impaires permettent donc une résistance différentielle optimale. Ascon, avec DU = 8, est au même niveau que la S-box de Heys. Elle a sans doute été choisie pour d'autres critères, comme le coût d'implémentation.

## 5. Limites

- Clés de tour indépendantes (pas de cadencement de clé), comme chez Heys. Avec un cadencement réel, l'hypothèse de Markov n'est qu'approximative.
- La recherche de caractéristiques utilise un faisceau (3 000 états, seuil 2^-16). Elle est exacte pour ces paramètres, mais ce n'est pas une preuve d'optimalité dans le cas général.
- Seules les sous-clés du dernier tour sont attaquées. K1 à K4 s'obtiendraient en « pelant » le tour une fois K5 connue, puis en recommençant sur 3 tours.

## Références

- H. M. Heys, « A Tutorial on Linear and Differential Cryptanalysis », *Cryptologia* 26(3), 2002.
- E. Biham, A. Shamir, « Differential Cryptanalysis of DES-like Cryptosystems », *Journal of Cryptology* 4(1), 1991.
- I. El Gaabouri, M. Belkasmi, M. Senhadji, B. E. Bhiri, « An In-Depth Analytical Cryptanalysis for Substitution Boxes: Odd Size Case Study », *Engineering Proceedings* 112(1), 38, 2025. https://doi.org/10.3390/engproc2025112038
- A. Bogdanov et al., « PRESENT: An Ultra-Lightweight Block Cipher », CHES 2007 (S-box PRESENT).
