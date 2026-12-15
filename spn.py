"""
spn.py — Mini-SPN paramétrable (Partie A).

Structure (Heys, 2002) :
    tours 1..R-1 : mélange de clé -> substitution -> permutation
    tour R       : mélange de clé -> substitution -> mélange de clé final
=> R+1 sous-clés indépendantes de n bits.

Convention de bits : bit 0 = bit de poids fort (comme Heys), S-box 1 = la plus à gauche.
Toutes les opérations sont vectorisées sur des tableaux numpy (uint32).
"""
import numpy as np

# S-box de Heys (tutoriel 2002) — 1re ligne de la S-box S1 du DES
SBOX_HEYS = [0xE, 0x4, 0xD, 0x1, 0x2, 0xF, 0xB, 0x8, 0x3, 0xA, 0x6, 0xC, 0x5, 0x9, 0x0, 0x7]
# S-box de PRESENT — optimale en 4 bits (uniformité différentielle 4, DDT « plate »)
SBOX_PRESENT = [0xC, 0x5, 0x6, 0xB, 0x9, 0x0, 0xA, 0xD, 0x3, 0xE, 0xF, 0x8, 0x4, 0x7, 0x1, 0x2]


def permutation_transposee(m, n_sbox):
    """Permutation de Heys généralisée : le bit j de la S-box i va sur le bit i de la S-box j."""
    n = m * n_sbox
    return [(i % m) * n_sbox + i // m for i in range(n)]


class SPN:
    def __init__(self, sbox=SBOX_HEYS, n_sbox=4, rounds=4, perm=None, keys=None, rng=None):
        self.sbox = np.array(sbox, dtype=np.uint32)
        self.m = int(np.log2(len(sbox)))
        assert 2 ** self.m == len(sbox) and sorted(sbox) == list(range(len(sbox))), "S-box non bijective"
        self.n_sbox, self.rounds = n_sbox, rounds
        self.n = self.m * n_sbox
        self.mask_m, self.mask_n = (1 << self.m) - 1, (1 << self.n) - 1
        self.sbox_inv = np.zeros_like(self.sbox)
        self.sbox_inv[self.sbox] = np.arange(len(sbox), dtype=np.uint32)
        self.perm = perm or permutation_transposee(self.m, n_sbox)
        assert sorted(self.perm) == list(range(self.n))
        # table de permutation complète si n <= 20 bits (accès O(1))
        self._ptab = self._perm_bits(np.arange(1 << self.n, dtype=np.uint32)) if self.n <= 20 else None
        rng = rng or np.random.default_rng()
        self.keys = keys if keys is not None else [int(k) for k in rng.integers(0, 1 << self.n, rounds + 1)]
        assert len(self.keys) == rounds + 1

    # --- briques -------------------------------------------------------------
    def _shift(self, j):  # décalage de la S-box j (0 = gauche)
        return self.m * (self.n_sbox - 1 - j)

    def _perm_bits(self, x):
        y = np.zeros_like(x)
        for i, d in enumerate(self.perm):
            y |= ((x >> (self.n - 1 - i)) & 1) << (self.n - 1 - d)
        return y

    def P(self, x):
        x = np.asarray(x, dtype=np.uint32)
        return self._ptab[x] if self._ptab is not None else self._perm_bits(x)

    def P_scalar(self, x):
        return int(self.P(np.array([x], dtype=np.uint32))[0])

    def S(self, x, inv=False):
        t = self.sbox_inv if inv else self.sbox
        x = np.asarray(x, dtype=np.uint32)
        y = np.zeros_like(x)
        for j in range(self.n_sbox):
            sh = self._shift(j)
            y |= t[(x >> sh) & self.mask_m] << sh
        return y

    def nibble(self, x, j):
        return (np.asarray(x, dtype=np.uint32) >> self._shift(j)) & self.mask_m

    # --- chiffrement -----------------------------------------------------------
    def encrypt(self, x):
        x = np.asarray(x, dtype=np.uint32).copy()
        for r in range(self.rounds - 1):
            x = self.P(self.S(x ^ self.keys[r]))
        x = self.S(x ^ self.keys[self.rounds - 1])
        return x ^ self.keys[self.rounds]

    def decrypt(self, y):
        y = np.asarray(y, dtype=np.uint32) ^ self.keys[self.rounds]
        y = self.S(y, inv=True) ^ self.keys[self.rounds - 1]
        Pinv = np.argsort(self.perm).tolist()
        for r in range(self.rounds - 2, -1, -1):
            y = self._perm_with(Pinv, y)
            y = self.S(y, inv=True) ^ self.keys[r]
        return y

    def _perm_with(self, perm, x):
        y = np.zeros_like(x)
        for i, d in enumerate(perm):
            y |= ((x >> (self.n - 1 - i)) & 1) << (self.n - 1 - d)
        return y

    def etat_avant_dernier_tour(self, x):
        """U_R : entrée de la couche S du dernier tour (après mélange de K_R) — sert à mesurer
        la probabilité réelle d'une différentielle."""
        x = np.asarray(x, dtype=np.uint32).copy()
        for r in range(self.rounds - 1):
            x = self.P(self.S(x ^ self.keys[r]))
        return x ^ self.keys[self.rounds - 1]


if __name__ == "__main__":
    c = SPN(rng=np.random.default_rng(1))
    pt = np.arange(1 << 16, dtype=np.uint32)
    ct = c.encrypt(pt)
    assert len(np.unique(ct)) == 1 << 16 and np.array_equal(c.decrypt(ct), pt)
    print("SPN OK — bijectif, déchiffrement correct. Clés :", [hex(k) for k in c.keys])
