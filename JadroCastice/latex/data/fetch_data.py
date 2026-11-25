"""Stáhne data o nuklidech z IAEA LiveChart of Nuclides (https://nds.iaea.org/relnsd/).

Výstup (do adresáře ../../data, mimo git):
  gs.csv        základní stavy všech známých nuklidů (poločasy, rozpady, B/A, S_n, S_p, ...)
  e2e4.csv      sudo-sudá jádra: energie prvního 2+ a 4+ stavu (keV)

Spuštění:  python fetch_data.py
"""
import csv, io, os, time, urllib.request

API = "https://nds.iaea.org/relnsd/v1/data?"
OUT = os.path.join(os.path.dirname(__file__), "..", "..", "data")
os.makedirs(OUT, exist_ok=True)
SYMS = None


def get(query):
    req = urllib.request.Request(API + query, headers={"User-Agent": "Mozilla/5.0 (study-notes)"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode("utf-8")


def main():
    gs_path = os.path.join(OUT, "gs.csv")
    if not os.path.exists(gs_path):
        open(gs_path, "w", encoding="utf-8").write(get("fields=ground_states&nuclides=all"))
    rows = list(csv.DictReader(open(gs_path, encoding="utf-8")))

    out_path = os.path.join(OUT, "e2e4.csv")
    done = set()
    if os.path.exists(out_path):
        for r in csv.DictReader(open(out_path, encoding="utf-8")):
            done.add((int(r["z"]), int(r["n"])))
    f = open(out_path, "a", encoding="utf-8", newline="")
    w = csv.writer(f)
    if not done:
        w.writerow(["z", "n", "e2", "e4"])

    targets = []
    for r in rows:
        z, n = int(r["z"]), int(r["n"])
        if z >= 2 and n >= 2 and z % 2 == 0 and n % 2 == 0 and (z, n) not in done:
            targets.append((z, n, r["symbol"]))
    print(len(targets), "even-even nuclides to fetch")

    for i, (z, n, sym) in enumerate(targets):
        try:
            txt = get(f"fields=levels&nuclides={z+n}{sym.lower()}")
        except Exception as e:  # síťová chyba: přeskočit, lze spustit znovu
            print("skip", z, n, e)
            continue
        e2 = e4 = ""
        for lv in csv.DictReader(io.StringIO(txt)):
            jp, en = (lv.get("jp") or "").strip(), (lv.get("energy") or "").strip()
            if not en:
                continue
            if not e2 and jp in ("2+", "(2+)"):
                e2 = en
            if not e4 and jp in ("4+", "(4+)"):
                e4 = en
            if e2 and e4:
                break
        w.writerow([z, n, e2, e4])
        f.flush()
        if i % 50 == 0:
            print(i, z, n, sym, e2, e4, flush=True)
        time.sleep(0.15)
    f.close()


if __name__ == "__main__":
    main()
