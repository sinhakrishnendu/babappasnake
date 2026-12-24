"""Second, independent ground-truth simulator for the confirmatory benchmark.

It shares no code with babappasnake.  Substitutions and indels are drawn event by
event (Gillespie), with a Muse-Gaut type model in which a new codon is weighted by
the frequency of the new nucleotide, whereas the tests assume a Goldman-Yang type
model.  Every gene has its own tree, number of taxa, depth, length, constraint,
composition and indel process.  Options add processes that the tests do not model:
multinucleotide mutations and synonymous rate variation between sites.
"""
import numpy as np

NT = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
COD = [a + b + c for a in NT for b in NT for c in NT]
SENSE = [k for k in range(64) if AA[k] != "*"]
IDX = {k: i for i, k in enumerate(SENSE)}
PUR = {"A", "G"}


def random_tree(rng, n, depth, spread=0.6):
    """Random unrooted topology by stepwise addition; lognormal branch lengths (substitutions per codon)."""
    nodes = {0: [], 1: [], 2: [], 3: []}  # node 0 is the internal centre of a three-taxon star
    parent = {1: 0, 2: 0, 3: 0}
    nodes[0] = [1, 2, 3]
    tips = [1, 2, 3]
    new = 4
    while len(tips) < n:
        edge = list(parent)[int(rng.integers(len(parent)))]
        up, mid, tip = parent[edge], new, new + 1
        new += 2
        nodes[up][nodes[up].index(edge)] = mid
        nodes[mid], nodes[tip] = [edge, tip], []
        parent[edge], parent[mid], parent[tip] = mid, up, mid
        tips.append(tip)
    length = {v: float(np.clip(depth * rng.lognormal(-spread**2 / 2, spread), 0.005, 1.5)) for v in parent}
    names = {t: f"T{i + 1:02d}" for i, t in enumerate(tips)}
    return nodes, parent, length, names


def newick(nodes, length, names, v=0):
    if not nodes[v]:
        return f"{names[v]}:{length[v]:.5f}"
    s = "(" + ",".join(newick(nodes, length, names, c) for c in nodes[v]) + ")"
    return s + (";" if v == 0 else f":{length[v]:.5f}")


def below(nodes, names, v):
    return [names[v]] if not nodes[v] else [t for c in nodes[v] for t in below(nodes, names, c)]


def exchange(kappa, freq, mnm):
    """Synonymous and nonsynonymous rate matrices between sense codons (before omega and site rates)."""
    n = len(SENSE)
    syn, non = np.zeros((n, n)), np.zeros((n, n))
    for i, a in enumerate(SENSE):
        for j, b in enumerate(SENSE):
            d = [p for p in range(3) if COD[a][p] != COD[b][p]]
            if not d or (len(d) > 1 and (not mnm or d[-1] - d[0] != len(d) - 1)):
                continue  # multinucleotide changes are of adjacent positions
            r = 1.0
            for p in d:
                x, y = COD[a][p], COD[b][p]
                r *= freq[p][NT.index(y)] * (kappa if (x in PUR) == (y in PUR) else 1.0)
            if len(d) > 1:
                r *= mnm
            (syn if AA[a] == AA[b] else non)[i, j] = r
    return syn, non


def simulate_gene(seed, selected=False, taxa=None, codons=None, depth=None, indel_rate=None, mnm=0.0, srv=0.0,
                  omega2=None, share2=None, internal=True, indel_range=(0.003, 0.1)):
    rng = np.random.default_rng([seed, 77])
    n = int(rng.integers(6, 17)) if taxa is None else taxa
    L = int(rng.integers(100, 401)) if codons is None else codons
    depth = float(np.exp(rng.uniform(np.log(0.04), np.log(0.35)))) if depth is None else depth
    rate = float(np.exp(rng.uniform(*np.log(indel_range)))) if indel_rate is None else indel_rate
    zipf = float(rng.uniform(1.4, 2.0))
    nodes, parent, length, names = random_tree(rng, n, depth)
    kappa = float(rng.uniform(1.5, 5.0))
    freq = rng.dirichlet(np.ones(4) * 12, size=3)
    shape = float(rng.uniform(0.25, 0.8))
    mean_w = float(rng.uniform(0.08, 0.4))
    pool = [v for v in parent if not nodes[v]] if not internal else list(parent)
    fg = int(pool[int(rng.integers(len(pool)))])
    w2 = float(rng.uniform(4, 10)) if omega2 is None else omega2
    p2 = float(rng.uniform(0.06, 0.2)) if share2 is None else share2
    # the mnm option is the share of all mutations that change two or three adjacent nucleotides
    syn, non = exchange(kappa, freq, 0.0)
    if mnm:
        s1, n1 = exchange(kappa, freq, 1.0)
        extra_s, extra_n = s1 - syn, n1 - non
        k = mnm / (1 - mnm) * (syn + non).sum() / (extra_s + extra_n).sum()
        syn, non = syn + k * extra_s, non + k * extra_n
    pc = np.array([np.prod([freq[p][NT.index(COD[c][p])] for p in range(3)]) for c in SENSE])
    pc /= pc.sum()
    cs, cn = np.cumsum(syn, 1), np.cumsum(non, 1)
    rs, rn = cs[:, -1], cn[:, -1]
    scale = 1.0 / float((pc * (rs + mean_w * rn)).sum())  # one expected substitution per codon and unit length

    def fresh(m):
        w = np.minimum(rng.beta(shape, shape * (1 - mean_w) / mean_w, m), 1.0)
        a = rng.gamma(1 / srv, srv, m) if srv else np.ones(m)
        return [[next_id(), int(rng.choice(len(SENSE), p=pc)), float(w[i]), float(a[i]), bool(rng.random() < p2)] for i in range(m)]

    counter = [0]

    def next_id():
        counter[0] += 1
        return counter[0]

    lens = np.arange(1, 61)
    pl = lens ** -zipf / (lens ** -zipf).sum()
    root = fresh(L)
    order = [x[0] for x in root]
    tips, truth, hit = {}, {}, set()

    def evolve(seq, v):
        seq = [list(x) for x in seq]
        t, T = 0.0, length[v]
        sel = selected and v == fg

        def om(x):
            return w2 if sel and x[4] else x[2]

        r = np.array([scale * (x[3] * rs[x[1]] + om(x) * rn[x[1]]) for x in seq])
        while True:
            total = r.sum()
            ind = rate * len(seq)
            t += rng.exponential(1 / (total + ind))
            if t > T:
                return seq
            if rng.random() * (total + ind) < total:
                i = min(int(np.searchsorted(np.cumsum(r), rng.random() * total)), len(seq) - 1)
                x = seq[i]
                a, b = x[3] * rs[x[1]], om(x) * rn[x[1]]
                table = cs if rng.random() * (a + b) < a else cn
                x[1] = min(int(np.searchsorted(table[x[1]], rng.random() * table[x[1], -1], side="right")), len(SENSE) - 1)
                r[i] = scale * (x[3] * rs[x[1]] + om(x) * rn[x[1]])
                if sel and x[4]:
                    hit.add(x[0])
                continue
            m = int(rng.choice(lens, p=pl))
            i = int(rng.integers(len(seq)))
            if rng.random() < 0.6:  # deletions are more common than insertions
                if len(seq) - m >= 30:
                    del seq[i : i + m]
                    r = np.delete(r, slice(i, i + m))
            else:
                new = fresh(m)
                at = order.index(seq[i][0]) + 1
                order[at:at] = [x[0] for x in new]
                seq[i + 1 : i + 1] = new
                r = np.insert(r, i + 1, [scale * (x[3] * rs[x[1]] + om(x) * rn[x[1]]) for x in new])

    def walk(v, seq):
        if v:
            seq = evolve(seq, v)
        if not nodes[v]:
            tips[names[v]] = "".join(COD[SENSE[x[1]]] for x in seq)
            truth[names[v]] = {x[0]: COD[SENSE[x[1]]] for x in seq}
        for c in nodes[v]:
            walk(c, seq)

    walk(0, root)
    cols = [k for k in order if any(k in d for d in truth.values())]
    aln = {t: "".join(d.get(k, "---") for k in cols) for t, d in truth.items()}
    side = below(nodes, names, fg)
    if len(side) * 2 > n or (len(side) * 2 == n and "T01" in side):
        side = [t for t in names.values() if t not in side]
    meta = dict(taxa=n, codons=L, depth=depth, indel_rate=rate, zipf=zipf, kappa=kappa, mean_omega=mean_w,
                omega2=w2 if selected else 0.0, share2=p2 if selected else 0.0, mnm=mnm, srv=srv, sites_hit=len(hit),
                fg_length=length[fg], fg_is_tip=len(side) == 1)
    return dict(newick=newick(nodes, length, names), fg_side=sorted(side), cds=tips, true_aln=aln, meta=meta)


def shake(nwk, rng):
    """The same taxa on a tree with one random nearest-neighbour interchange (a wrong topology)."""
    import re

    toks = re.findall(r"[(),;]|[^(),;]+", re.sub(r":[0-9.eE+-]+", "", nwk))
    stack, cur = [], []
    for t in toks:
        if t == "(":
            stack.append(cur)
            cur = []
        elif t == ")":
            done, cur = cur, stack.pop()
            cur.append(done)
        elif t not in ",;":
            cur.append(t)
    tree = cur[0]
    edges = []

    def find(node):
        for i, c in enumerate(node):
            if isinstance(c, list):
                edges.append((node, i))
                find(c)

    find(tree)
    node, i = edges[int(rng.integers(len(edges)))]
    child = node[i]
    j = [k for k in range(len(node)) if k != i][int(rng.integers(len(node) - 1))]
    k = int(rng.integers(len(child)))
    node[j], child[k] = child[k], node[j]

    def write(x):
        return x if isinstance(x, str) else "(" + ",".join(map(write, x)) + ")"

    return write(tree) + ";"
