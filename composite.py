"""composite.py: errors of GTH-PBE0 and GTH-PBE (both with PBE0) against all electrons for every crystal, and the error of every element
 pseudopotentials: E = E_PBE(large) + [E_PBE0 - E_PBE](medium), the difference at the scales 0.97, 1.0, 1.03, quadratic polynomial in V^(-2/3)
 all electrons:    E = E_PBE(tight) + [E_PBE0 - E_PBE](intermediate), FHI-aims
 error of an element: least squares da(crystal) = mean over the atoms of the element errors, weak ridge; only a help for the assignment. Writes composite.json."""
import json, os, sys
from eos import C, S, NAME, energy, fit, value, solve, epsilon
def eos(pts, x):
    import eos as m
    v, y = zip(*pts); lo = min(y); c = fit(v, [1000 * (t - lo) for t in y]); g = [.80 + .0005 * i for i in range(901)]; q = [value(c, w) for w in g]; i = min(range(901), key=q.__getitem__)
    a, b = g[max(i - 1, 0)], g[min(i + 1, 900)]
    for _ in range(50):
        p, r = a + (b - a) / 3, b - (b - a) / 3; a, b = (a, r) if value(c, p) < value(c, r) else (p, b)
    w = (a + b) / 2; cell = C[x]["cell"]; V = abs(sum(cell[0][k] * (cell[1][(k + 1) % 3] * cell[2][(k + 2) % 3] - cell[1][(k + 2) % 3] * cell[2][(k + 1) % 3]) for k in range(3))); h = 1e-3
    return dict(a=w ** (1 / 3), B=w * (value(c, w + h) - 2 * value(c, w) + value(c, w - h)) / h ** 2 / V / 1000 * 160.21766, c=c, rest=max(abs(value(c, s) - 1000 * (t - lo)) for s, t in pts), edge=i in (0, 900))
def curve(big, small, x):
    e = [energy(f"{big}/{x}", n, 0) for n in NAME]; d = []
    for s, n in zip(S, NAME):
        p, q = energy(f"{small}/{x}", n, 1), energy(f"{small}/{x}", n, 0)
        if p is not None and q is not None: d.append((s ** 3, 1000 * (p - q)))
    if None in e or len(d) < 3: return f"PBE {sum(t is not None for t in e)}/5, PBE0 {len(d)}/3"
    m = min(t for _, t in d); c = fit([v for v, _ in d], [t - m for _, t in d], min(2, len(d) - 1) if len(d) < 5 else 3); return eos([(s ** 3, t + value(c, s ** 3) / 1000) for s, t in zip(S, e)], x)
if __name__ == "__main__":
    out = {}; small = sys.argv[1] if len(sys.argv) > 1 else "medium"
    for x in C:
        r = {"ae": curve("aims/tight", "aims/intermediate", x), "PBE0": curve("gth/PBE0/large", f"gth/PBE0/{small}", x), "PBE": curve("gth/PBE/large", f"gth/PBE/{small}", x)}; out[x] = r; a = r["ae"]
        if isinstance(a, str) and "PBE 0/5" in a and all(isinstance(v, str) for v in r.values()): continue
        line = f"@ {x:8s} all electrons " + (a if isinstance(a, str) else f"a/a0 {a['a']:.5f} B {a['B']:.1f} rest {a['rest']:.2f}{' EDGE' if a['edge'] else ''}")
        for p in ("PBE0", "PBE"):
            b = r[p]; line += f" | GTH-{p} " + (b if isinstance(b, str) else f"a/a0 {b['a']:.5f}" if isinstance(a, str) else f"da {100 * (b['a'] / a['a'] - 1):+.3f}% dB {100 * (b['B'] / a['B'] - 1):+.1f}% eps {epsilon(b, a):.2f} rest {b['rest']:.2f}")
        print(line)
    for p in ("PBE0", "PBE"):
        X = [x for x in C if not any(isinstance(out[x][k], str) for k in ("ae", p))]; E = sorted({a[0] for x in X for a in C[x]["atoms"]}); n = len(E)
        if not X: continue
        row = [[sum(a[0] == e for a in C[x]["atoms"]) / len(C[x]["atoms"]) for e in E] for x in X]; y = [100 * (out[x][p]["a"] / out[x]["ae"]["a"] - 1) for x in X]
        A = [[sum(r[i] * r[j] for r in row) + (.02 if i == j else 0) for j in range(n)] for i in range(n)]; z = solve(A, [sum(r[i] * t for r, t in zip(row, y)) for i in range(n)])
        print(f"@ elements GTH-{p}:", ", ".join(f"{e} {v:+.2f}" for e, v in sorted(zip(E, z), key=lambda t: -abs(t[1])))); out["elements " + p] = dict(zip(E, z))
    json.dump(out, open("composite.json", "w"))
