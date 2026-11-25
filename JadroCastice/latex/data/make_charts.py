"""Vytvoří datové tabulky pro grafy nuklidových map (údolí stability) v JadroCastice.

Vstup:  ../../data/gs.csv, ../../data/e2e4.csv   (stáhne fetch_data.py z IAEA LiveChart)
Výstup: *.dat v tomto adresáři (čte je pgfplots přes \\addplot table)

Kapkový model: Weizsäckerova formule s koeficienty z textu (P03):
  B = aV A - aS A^(2/3) - aC Z^2/A^(1/3) - aA (N-Z)^2/A + delta,
  aV=15.75, aS=17.8, aC=0.71, aA=23.7 MeV, delta = +-34 A^(-3/4) MeV (s-s +, l-l -)
"""
import csv, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "..", "..", "data")
aV, aS, aC, aA, aP = 15.75, 17.8, 0.71, 23.7, 34.0


def B_ldm(Z, N):
    A = Z + N
    if A < 1 or Z < 0 or N < 0:
        return float("nan")
    d = 0.0
    if Z % 2 == 0 and N % 2 == 0:
        d = aP * A ** -0.75
    elif Z % 2 == 1 and N % 2 == 1:
        d = -aP * A ** -0.75
    return aV * A - aS * A ** (2 / 3) - aC * Z * Z / A ** (1 / 3) - aA * (N - Z) ** 2 / A + d


def load_gs():
    rows = list(csv.DictReader(open(os.path.join(RAW, "gs.csv"), encoding="utf-8")))
    nuc = {}
    for r in rows:
        z, n = int(r["z"]), int(r["n"])
        if z + n < 1:
            continue
        nuc[(z, n)] = r
    return nuc


MODE = {"stable": 0, "B-": 1, "2B-": 1, "B-N": 1, "B-2N": 1, "B-A": 1,
        "EC+B+": 2, "EC": 2, "B+": 2, "2EC": 2, "2B+": 2, "ECP": 2, "B+P": 2, "ECSF": 2,
        "A": 3, "P": 4, "2P": 4, "N": 5, "2N": 5, "SF": 6}


def write(name, header, lines):
    with open(os.path.join(HERE, name), "w", encoding="utf-8") as f:
        f.write(header + "\n")
        for l in lines:
            f.write(l + "\n")
    print(name, len(lines))


def main():
    nuc = load_gs()

    # 1) experimentální mapa: rozpadový mód a log10 T1/2
    lines = []
    for (z, n), r in sorted(nuc.items()):
        if r["half_life"] == "STABLE":
            mode, lt = 0, 21.0
        else:
            mode = MODE.get(r["decay_1"].strip(), 7)
            try:
                t = float(r["half_life_sec"])
                lt = math.log10(t) if t > 0 else -25
            except ValueError:
                lt = float("nan")
        lt_s = "nan" if math.isnan(lt) else f"{max(min(lt, 21.0), -25):.3f}"
        lines.append(f"{n} {z} {mode} {lt_s}")
    write("nuklidy.dat", "N Z mode logT", lines)

    # obrys oblasti známých jader: pro každé Z nejmenší a největší známé N
    lo, hi = [], []
    for z in range(1, 121):
        ns = [n for (zz, n) in nuc if zz == z]
        if ns:
            lo.append(f"{min(ns) - 0.5} {z}")
            hi.append(f"{max(ns) + 0.5} {z}")
    write("znama_obrys.dat", "N Z", lo + list(reversed(hi)) + [lo[0]])

    # 2) kapkový model: B/A na mřížce mezi kapkovými hranicemi stability vůči emisi 2n/2p
    # (počítá se na větší mřížce, do souborů jde jen výřez N <= NMAX, Z <= ZMAX)
    NMAX, ZMAX = 200, 120
    bound = lambda z, n: (z + n >= 4 and B_ldm(z, n) > 0
                          and B_ldm(z, n) - B_ldm(z, n - 2) > 0 and B_ldm(z, n) - B_ldm(z - 2, n) > 0)
    grid, dripn, dripp = [], [], []
    for z in range(1, ZMAX + 1):
        last = None
        for n in range(0, 320):
            if bound(z, n):
                if n <= NMAX:
                    grid.append(f"{n} {z} {B_ldm(z, n) / (z + n):.4f}")
                last = n
        if last is not None and last <= NMAX:
            dripn.append(f"{last} {z}")
    for n in range(1, NMAX + 1):
        last = None
        for z in range(1, 200):
            if bound(z, n):
                last = z
        if last is not None and 2 < last <= ZMAX:
            dripp.append(f"{n} {last}")
    write("ldm_ba.dat", "N Z BA", grid)
    write("ldm_drip_n.dat", "N Z", dripn)
    write("ldm_drip_p.dat", "N Z", dripp)

    # čára beta-stability z kapkového modelu (hladká, bez párovacího členu):
    #   Z0(A) = A / (2 + aC/(2 aA) A^(2/3))   (stejně jako v textu P03)
    stab = []
    for A in range(4, 330, 2):
        z0 = A / (2 + aC / (2 * aA) * A ** (2 / 3))
        if z0 <= ZMAX and A - z0 <= NMAX:
            stab.append(f"{A - z0:.2f} {z0:.2f}")
    write("ldm_stabilni.dat", "N Z", stab)

    # 3) slupkové efekty: B_exp - B_LDM pro změřená jádra (ne systematiky, A >= 30).
    #    Koeficienty kapkového modelu se pro tento graf znovu fitují na změřené hmotnosti,
    #    aby zbytek neobsahoval hladký trend a byly vidět jen slupkové efekty.
    import numpy as np
    meas = [(z, n, float(r["binding"]) * (z + n) / 1000.0) for (z, n), r in nuc.items()
            if z >= 8 and n >= 8 and z + n >= 30 and r["binding"]
            and r.get("me_systematics", "").strip() != "Y"]
    Z = np.array([m[0] for m in meas]); N = np.array([m[1] for m in meas]); A = Z + N
    Bx = np.array([m[2] for m in meas])
    par = np.where((Z % 2 == 0) & (N % 2 == 0), 1, np.where((Z % 2 == 1) & (N % 2 == 1), -1, 0)) * A ** -0.75
    X = np.c_[A, -A ** (2 / 3), -Z ** 2 / A ** (1 / 3), -(N - Z) ** 2 / A, par]
    c, *_ = np.linalg.lstsq(X, Bx, rcond=None)
    print("refit aV aS aC aA aP =", np.round(c, 3))
    with open(os.path.join(HERE, "ldm_fit.txt"), "w", encoding="utf-8") as f:
        f.write(" ".join(f"{v:.3f}" for v in c) + "\n")
    dB = Bx - X @ c
    order = np.lexsort((N, Z))
    write("rezidua.dat", "N Z dB", [f"{N[i]} {Z[i]} {dB[i]:.3f}" for i in order])

    # 4) S_2n pro izotopové řetězce (sudá Z), bloky oddělené prázdným řádkem
    lines = []
    for z in range(20, 92, 2):
        chain = []
        for n in range(2, 160, 2):
            a, b = nuc.get((z, n)), nuc.get((z, n - 2))
            if not a or not b or not a["binding"] or not b["binding"]:
                continue
            if a.get("me_systematics", "").strip() == "Y" or b.get("me_systematics", "").strip() == "Y":
                continue
            s2n = (float(a["binding"]) * (z + n) - float(b["binding"]) * (z + n - 2)) / 1000.0
            chain.append(f"{n} {s2n:.4f} {z}")
        if len(chain) > 3:
            lines += chain + [""]
    write("s2n.dat", "N S2n Z", lines)

    # 5) R_4/2 = E(4+)/E(2+) pro sudo-sudá jádra
    p = os.path.join(RAW, "e2e4.csv")
    if os.path.exists(p):
        r42 = []
        for r in csv.DictReader(open(p, encoding="utf-8")):
            try:
                e2, e4 = float(r["e2"]), float(r["e4"])
            except ValueError:
                continue
            if e2 > 0:
                r42.append(f"{r['n']} {r['z']} {e4 / e2:.3f} {e2:.1f}")
        write("r42.dat", "N Z R42 E2", r42)


if __name__ == "__main__":
    main()
