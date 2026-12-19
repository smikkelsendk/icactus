#!/usr/bin/env python3
"""Evolve a root sequence down a tree, with a known answer.

    tools/simulate_genomes.py OUTDIR [--root FASTA] [--length N] [--tree NEWICK]
        [--seed S] [--rearrangements R] [--indel-rate F] [--gains G]

Along each branch of length d: substitutions (each base with probability d,
transitions twice as likely as transversions), small indels (rate
indel_rate * d per base, geometric lengths, mean 3), and about
R * d * length / 1e6 rearrangements: inversions, translocations (half of
them inverted), duplications and deletions of 1-50 kb (log-uniform), and
about G * d * length / 1e6 gains: insertions of 10-50 kb (uniform, as in
the progressiveMauve paper's simulations) of foreign sequence with the
root's base composition (default G 0; datasets made without it are
unchanged).

Every base remembers the root position it descends from (-1: inserted), so
two bases are homologous when they come from the same root position.
truth-ins.npz is the same, except that inserted bases (gains and small
insertions) get their own ids, from the root's length up, so that the
copies the genomes below a branch inherit of an insertion on it are
homologous too; its key _root holds the root's length.
OUTDIR gets one FASTA per leaf (sequence GENOME.chr), seqfile.txt (the tree,
with the genomes), truth.npz and truth-ins.npz (per leaf: the origin of every base) and
events.tsv (the rearrangements).
"""
import argparse, os, re
import numpy as np

COMP = np.zeros(256, dtype=np.uint8)
for a, b in zip(b'ACGTN', b'TGCAN'):
    COMP[a] = b

def parse_newick(s):
    """(name, length, children) tuples"""
    s = s.strip().rstrip(';')
    pos = 0
    def node():
        nonlocal pos
        children = []
        if s[pos] == '(':
            pos += 1
            while True:
                children.append(node())
                if s[pos] == ',':
                    pos += 1
                    continue
                pos += 1  # ')'
                break
        m = re.match(r'[^,():;]*', s[pos:])
        name = m.group(0); pos += len(name)
        length = 0.0
        if pos < len(s) and s[pos] == ':':
            m = re.match(r':([0-9.eE+-]+)', s[pos:])
            length = float(m.group(1)); pos += len(m.group(0))
        return [name, length, children]
    return node()

def read_fasta(path):
    seq = []
    for line in open(path):
        if not line.startswith('>'):
            seq.append(line.strip().upper())
    return ''.join(seq)

NEXT_ID = [0]  # the next id for inserted bases; ids at the root's length and up

def new_ids(n):
    ids = np.arange(NEXT_ID[0], NEXT_ID[0] + n, dtype=np.int64)
    NEXT_ID[0] += n
    return ids

def substitute(rng, seq, d):
    n = len(seq)
    hit = np.nonzero(rng.random(n) < d)[0]
    if len(hit) == 0:
        return seq
    seq = seq.copy()
    old = seq[hit]
    transition = {ord('A'): ord('G'), ord('G'): ord('A'), ord('C'): ord('T'), ord('T'): ord('C')}
    transversions = {ord('A'): b'CT', ord('G'): b'CT', ord('C'): b'AG', ord('T'): b'AG'}
    r = rng.random(len(hit))
    pick = rng.integers(0, 2, len(hit))
    new = old.copy()
    for i, (o, x, p) in enumerate(zip(old, r, pick)):
        if o not in transition:
            continue
        new[i] = transition[o] if x < 2 / 3 else transversions[o][p]
    seq[hit] = new
    return seq

def indels(rng, seq, origin, rate):
    n = len(seq)
    k = rng.poisson(rate * n)
    if k == 0:
        return seq, origin
    pos = np.sort(rng.integers(0, n, k))
    lens = rng.geometric(1 / 3, k)
    ins = rng.random(k) < 0.5
    pieces_s, pieces_o, last = [], [], 0
    for p, l, is_ins in zip(pos, lens, ins):
        if p < last:
            continue
        pieces_s.append(seq[last:p]); pieces_o.append(origin[last:p])
        if is_ins:
            pieces_s.append(rng.choice(np.frombuffer(b'ACGT', dtype=np.uint8), l))
            pieces_o.append(new_ids(l))
            last = p
        else:
            last = min(n, p + l)
    pieces_s.append(seq[last:]); pieces_o.append(origin[last:])
    return np.concatenate(pieces_s), np.concatenate(pieces_o)

def revcomp(seq):
    return COMP[seq[::-1]]

def rearrange(rng, seq, origin, count, events, branch):
    for _ in range(count):
        n = len(seq)
        l = int(np.exp(rng.uniform(np.log(1000), np.log(50000))))
        if l >= n // 4:
            continue
        a = int(rng.integers(0, n - l))
        kind = rng.choice(['inversion', 'translocation', 'duplication', 'deletion'], p=[0.4, 0.3, 0.15, 0.15])
        s, o = seq[a:a + l], origin[a:a + l]
        if kind == 'inversion':
            seq = np.concatenate([seq[:a], revcomp(s), seq[a + l:]])
            origin = np.concatenate([origin[:a], o[::-1], origin[a + l:]])
        elif kind == 'deletion':
            seq = np.concatenate([seq[:a], seq[a + l:]])
            origin = np.concatenate([origin[:a], origin[a + l:]])
        else:
            if kind == 'translocation':
                seq = np.concatenate([seq[:a], seq[a + l:]])
                origin = np.concatenate([origin[:a], origin[a + l:]])
            b = int(rng.integers(0, len(seq)))
            if rng.random() < 0.5:
                s, o = revcomp(s), o[::-1]
            seq = np.concatenate([seq[:b], s, seq[b:]])
            origin = np.concatenate([origin[:b], o, origin[b:]])
        events.append((branch, kind, a, l))
    return seq, origin

def gain(rng, seq, origin, count, events, branch, freqs):
    for _ in range(count):
        l = int(rng.integers(10000, 50001))
        b = int(rng.integers(0, len(seq) + 1))
        s = rng.choice(np.frombuffer(b'ACGT', dtype=np.uint8), l, p=freqs)
        seq = np.concatenate([seq[:b], s, seq[b:]])
        origin = np.concatenate([origin[:b], new_ids(l), origin[b:]])
        events.append((branch, 'gain', b, l))
    return seq, origin

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('outdir')
    ap.add_argument('--root', help='root sequence FASTA (default: random)')
    ap.add_argument('--length', type=int, default=1000000)
    ap.add_argument('--tree', default='((A:0.02,B:0.02):0.01,(C:0.03,D:0.03):0.01);')
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--rearrangements', type=float, default=1000.0,
                    help='rearrangements per unit of branch length per Mb')
    ap.add_argument('--indel-rate', type=float, default=0.1)
    ap.add_argument('--gains', type=float, default=0.0,
                    help='gains of foreign sequence per unit of branch length per Mb')
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    if a.root:
        root = np.frombuffer(read_fasta(a.root)[:a.length].encode(), dtype=np.uint8).copy()
        root[~np.isin(root, np.frombuffer(b'ACGT', dtype=np.uint8))] = ord('A')
    else:
        root = rng.choice(np.frombuffer(b'ACGT', dtype=np.uint8), a.length)
    os.makedirs(a.outdir, exist_ok=True)
    tree = parse_newick(a.tree)
    freqs = np.array([np.count_nonzero(root == c) for c in b'ACGT'], dtype=float)
    freqs /= freqs.sum()
    leaves, events = {}, []
    def evolve(node, seq, origin):
        name, d, children = node
        if d > 0:
            seq = substitute(rng, seq, d)
            seq, origin = indels(rng, seq, origin, a.indel_rate * d)
            seq, origin = rearrange(rng, seq, origin, rng.poisson(a.rearrangements * d * len(seq) / 1e6),
                                    events, name or '?')
            if a.gains > 0:
                seq, origin = gain(rng, seq, origin, rng.poisson(a.gains * d * len(seq) / 1e6), events,
                                   name or '?', freqs)
        if not children:
            leaves[name] = (seq, origin)
        for c in children:
            evolve(c, seq, origin)
    NEXT_ID[0] = len(root)
    evolve(tree, root, np.arange(len(root), dtype=np.int64))
    for name, (seq, origin) in leaves.items():
        with open(os.path.join(a.outdir, name + '.fa'), 'w') as f:
            f.write(f'>{name}.chr\n')
            s = seq.tobytes().decode()
            for i in range(0, len(s), 80):
                f.write(s[i:i + 80] + '\n')
    np.savez_compressed(os.path.join(a.outdir, 'truth.npz'),
                        **{n: np.where(o < len(root), o, -1) for n, (s, o) in leaves.items()})
    np.savez_compressed(os.path.join(a.outdir, 'truth-ins.npz'), _root=np.array([len(root)]),
                        **{n: o for n, (s, o) in leaves.items()})
    with open(os.path.join(a.outdir, 'seqfile.txt'), 'w') as f:
        f.write(a.tree.strip() + '\n')
        for n in leaves:
            f.write(f'{n} {os.path.abspath(os.path.join(a.outdir, n + ".fa"))}\n')
    with open(os.path.join(a.outdir, 'events.tsv'), 'w') as f:
        for e in events:
            f.write('\t'.join(map(str, e)) + '\n')
    kinds = {}
    for e in events:
        kinds[e[1]] = kinds.get(e[1], 0) + 1
    print(f'{a.outdir}: {len(leaves)} genomes of {min(len(s) for s, o in leaves.values())}-'
          f'{max(len(s) for s, o in leaves.values())} bp; rearrangements {kinds}')

main()
