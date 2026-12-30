"""eos.py <folder of curves> ... : equation of state of every crystal in it, e.g. eos.py aims/tight gth/PBE0/large x2c [:pbe for the PBE curves]; writes eos.json.
Cubic polynomial in V^(-2/3) (Birch-Murnaghan) through the finished volumes, at least four; a/a0 with a0 the lattice constant at scale 1.0, bulk modulus in GPa, largest distance to the fit in meV per cell"""
import json, os, re, sys
S = [.97, .985, 1., 1.015, 1.03]; NAME = "0.97 0.985 1.0 1.015 1.03".split(); C = json.load(open("crystals.json"))
def solve(A, b):
    n = len(b); M = [r[:] + [x] for r, x in zip(A, b)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(M[r][i])); M[i], M[p] = M[p], M[i]
        for r in range(n):
            if r != i: f = M[r][i] / M[i][i]; M[r] = [x - f * y for x, y in zip(M[r], M[i])]
    return [M[i][n] / M[i][i] for i in range(n)]
def fit(v, e, n=3):
    x = [(1 / w) ** (2 / 3) - 1 for w in v]; A = [[sum(t ** (i + j) for t in x) for j in range(n + 1)] for i in range(n + 1)]; return solve(A, [sum(f * t ** i for f, t in zip(e, x)) for i in range(n + 1)])
def value(c, v): x = (1 / v) ** (2 / 3) - 1; return sum(a * x ** i for i, a in enumerate(c))
OTHER = json.load(open("energies.json")) if os.path.exists("energies.json") else {}      # energies of the other cluster, written by collect.py
def energy(f, name, hybrid):
    e = read_energy(f, name, hybrid); return e if e is not None else OTHER.get(f"{f}|{name}|{int(hybrid)}")
def read_energy(f, name, hybrid):
    try:
        if "aims" in f.split("/")[0]:
            t = open(f"{f}/{name}_pbe{'0' * hybrid}/aims.out", errors="replace").read(); return float(re.findall(r"\| Electronic free energy  *: +\S+ Ha +(\S+) eV", t)[-1]) if "Have a nice day" in t else None
        t = open(f"{f}/{name}{'' if hybrid else '_start'}/run.out", errors="replace").read(); return 27.211386245988 * float(re.findall(r"ENERGY\|.*?(-?\d+\.\d+)\s*$", t, re.M)[-1]) if "PROGRAM ENDED" in t and "NOT converged" not in t else None
    except (FileNotFoundError, IndexError): return None
def curve(f, x, hybrid=1):
    e = [energy(f"{f}/{x}", n, hybrid) for n in NAME]; p = [(s ** 3, y) for s, y in zip(S, e) if y is not None]
    if len(p) < 4: return dict(n=len(p))
    v, y = zip(*p); m = min(y); c = fit(v, [1000 * (t - m) for t in y], 3 if len(p) > 4 else 3); g = [.80 + .0001 * i for i in range(4501)]; q = [value(c, w) for w in g]; i = min(range(len(q)), key=q.__getitem__)
    cell = C[x]["cell"]; V = abs(sum(cell[0][a] * (cell[1][(a + 1) % 3] * cell[2][(a + 2) % 3] - cell[1][(a + 2) % 3] * cell[2][(a + 1) % 3]) for a in range(3)))
    lo, hi = g[max(i - 1, 0)], g[min(i + 1, 4500)]
    for _ in range(60): a, b = lo + (hi - lo) / 3, hi - (hi - lo) / 3; lo, hi = (lo, b) if value(c, a) < value(c, b) else (a, hi)
    w = (lo + hi) / 2; h = 1e-3; B = w * (value(c, w + h) - 2 * value(c, w) + value(c, w - h)) / h ** 2 / V / 1000 * 160.21766
    return dict(n=len(p), a=w ** (1 / 3), B=B, rest=max(abs(value(c, s) - 1000 * (t - m)) for s, t in p), edge=i in (0, 4500), c=c, V=V)
def epsilon(p, q):      # between two curves on the volumes 0.94 ... 1.06 of the minimum of the second one (the reference), each relative to its own minimum
    v0 = q["a"] ** 3; v = [v0 * (.94 + .02 * i) for i in range(7)]; x = [value(p["c"], w) - value(p["c"], p["a"] ** 3) for w in v]; y = [value(q["c"], w) - value(q["c"], v0) for w in v]; mx, my = sum(x) / 7, sum(y) / 7
    return (sum((s - t) ** 2 for s, t in zip(x, y)) / (sum((s - mx) ** 2 for s in x) * sum((t - my) ** 2 for t in y)) ** .5) ** .5
if __name__ == "__main__":
    out = {}; R = [a.split(":") for a in sys.argv[1:]]; X = []
    for f, *h in R: X += [x for x in (sorted(os.listdir(f)) if os.path.isdir(f) else []) if x in C and x not in X]
    for x in X:
        ref = None; line = f"@ {x:8s}"
        for f, *h in R:
            r = curve(f, x, 0 if h else 1); out[f"{x}|{f}|{'PBE' if h else 'PBE0'}"] = r; lab = f + (":PBE" if h else "")
            if "a" not in r: line += f" | {lab} {r['n']} of 5"; continue
            if ref is None: ref = r; line += f" | {lab} a/a0 {r['a']:.5f} B {r['B']:.1f} rest {r['rest']:.2f}{' EDGE' if r['edge'] else ''} n{r['n']}"
            else: line += f" | {lab} da {100 * (r['a'] / ref['a'] - 1):+.3f}% dB {100 * (r['B'] / ref['B'] - 1):+.1f}% eps {epsilon(r, ref):.2f} rest {r['rest']:.2f}"
        print(line)
    json.dump(out, open("eos.json", "w"))
