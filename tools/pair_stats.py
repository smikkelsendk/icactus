#!/usr/bin/env python3
"""Score alignments against a simulation's truth, counting every aligned pair,
so paralogs count too.

    tools/pair_stats.py [--root FASTA] SEQFILE TRUTH.npz NAME=FILE ...

TRUTH is truth-ins.npz (inserted sequence counts, as homologous where
inherited) or truth.npz (only root positions count).

aln_stats.py gives each base one partner per genome; here a column with two
copies of a genome aligns both of them to every other genome's base in it.
In the truth (the simulator's origins) two bases are homologous when they
descend from the same root position, so the copies a duplication made are
homologous to each other's partners.

Per alignment, over the pairs of different genomes:
  pairs      aligned pairs (millions)
  recall     of the true pairs, those aligned
  single     recall of the true pairs whose root position has one copy in
             both genomes (orthologs)
  multi      recall of the rest (a duplication made more copies)
  precision  of the aligned pairs, those true
  dupRows    of the aligned pairs, the share that involve a row whose
             genome is in the block twice or more (MAF only), and their
             precision (dupPrec)
False pairs include homology the root sequence already had (its own
repeats), which the truth does not know about. With --root (the root FASTA
the simulation started from, as given to simulate_genomes.py) the false
pairs are split by cause, as shares of all aligned pairs:
  shift      both bases from root positions at most 50 apart (a gap placed
             differently)
  rootRep    in a run of such pairs along one diagonal (gaps under 20),
             whose root positions are at least 50% identical over the run
             (unrelated sequence: about 25%), on either strand: the root's
             own repeats, so most likely true homology
  inserted   a base with no root position (gained sequence, or an indel);
             with truth-ins.npz, only a gained base aligned to one it is not
             (with truth.npz, also an insertion's inherited copies aligned
             to each other, which are homologous)
  other      the rest
  precRep    precision counting rootRep as true
"""
import argparse, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from aln_stats import read_seqfile, fasta_len, rows


def load(path, genomes, lengths):
    """per genome: positions, global columns and a dup-row flag of its bases"""
    pos = {g: [] for g in genomes}
    col = {g: [] for g in genomes}
    dup = {g: [] for g in genomes}
    offset = 0
    for block in rows(path, genomes, lengths):
        width = max(r[3] for r in block)
        count = {}
        for r in block:
            count[r[0]] = count.get(r[0], 0) + 1
        for g, p, c, _ in block:
            pos[g].append(p)
            col[g].append(offset + c)
            dup[g].append(np.full(len(p), count[g] > 1))
        offset += width
    cat = lambda d, t: {g: np.concatenate(v) if v else np.zeros(0, dtype=t) for g, v in d.items()}
    return cat(pos, np.int64), cat(col, np.int64), cat(dup, bool)


def pairs(c1, c2):
    """indices (i, j) with c1[i] == c2[j]"""
    o2 = np.argsort(c2, kind='stable')
    s2 = c2[o2]
    lo = np.searchsorted(s2, c1, 'left')
    hi = np.searchsorted(s2, c1, 'right')
    n = hi - lo
    i = np.repeat(np.arange(len(c1)), n)
    start = np.repeat(lo - np.cumsum(n) + n, n)
    j = o2[start + np.arange(n.sum())]
    return i, j


def root_repeat(root, comp, a1, q1, q2):
    """per false pair (position a1 in the first genome, root positions q1
    and q2): whether its run is between similar root sequence"""
    out = np.zeros(len(a1), dtype=bool)
    if len(a1) == 0:
        return out
    o = np.argsort(a1, kind='stable')
    a, b, d = a1[o], q1[o], q2[o]
    cut = np.nonzero((np.diff(a) > 20) | (np.abs(np.diff(d)) > 20))[0] + 1
    run = np.zeros(len(a), dtype=np.int64)
    run[cut] = 1
    run = np.cumsum(run)
    same = np.bincount(run, root[b] == root[d]) / np.bincount(run)
    anti = np.bincount(run, root[b] == comp[root[d]]) / np.bincount(run)
    out[o] = np.maximum(same, anti)[run] >= 0.5
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('seqfile')
    ap.add_argument('truth')
    ap.add_argument('alignments', nargs='+', metavar='NAME=FILE')
    ap.add_argument('--root', help='the simulation\'s root FASTA: split the false pairs by cause')
    a = ap.parse_args()
    genomes = read_seqfile(a.seqfile)
    names = sorted(genomes)
    lengths = {g: fasta_len(genomes[g]) for g in names}
    truth = dict(np.load(a.truth))
    root_n = int(truth.pop('_root')[0]) if '_root' in truth else None  # truth-ins.npz
    root_len = max(int(o.max()) for o in truth.values()) + 1  # ids, inserted ones too
    if root_n is None:
        root_n = root_len
    copies = {g: np.bincount(truth[g][truth[g] >= 0], minlength=root_len) for g in names}
    gp = [(g1, g2) for i, g1 in enumerate(names) for g2 in names[i + 1:]]
    tot_s = tot_m = 0
    for g1, g2 in gp:
        both = copies[g1] * copies[g2]
        single = (copies[g1] == 1) & (copies[g2] == 1)
        tot_s += int(single.sum())
        tot_m += int(both[~single].sum())
    root = None
    if a.root:
        seq = ''.join(l.strip() for l in open(a.root) if not l.startswith('>'))[:root_len].upper()
        seq = seq[:root_n]
        root = np.frombuffer(seq.encode(), dtype=np.uint8).copy()
        root[~np.isin(root, np.frombuffer(b'ACGT', dtype=np.uint8))] = ord('A')
        comp = np.zeros(256, dtype=np.uint8)
        for x, y in zip(b'ACGT', b'TGCA'):
            comp[x] = y
    head = ['aligner', 'pairsM', 'recall', 'single', 'multi', 'precision', 'dupRows', 'dupPrec']
    if root is not None:
        head += ['shift', 'rootRep', 'inserted', 'other', 'precRep']
    out = [['truth', f'{(tot_s + tot_m) / 1e6:.1f}', '-', f'{tot_s / 1e6:.1f}M', f'{tot_m / 1e6:.2f}M',
            '-', '-', '-'] + (['-'] * 5 if root is not None else [])]
    for arg in a.alignments:
        label, path = arg.split('=', 1)
        pos, col, dup = load(path, genomes, lengths)
        n = tp = hs = hm = nd = tpd = 0
        why = np.zeros(4, dtype=np.int64)
        for g1, g2 in gp:
            i, j = pairs(col[g1], col[g2])
            p1, p2 = pos[g1][i], pos[g2][j]
            key = np.unique(p1 * lengths[g2] + p2, return_index=True)[1]
            i, j, p1, p2 = i[key], j[key], p1[key], p2[key]
            o1, o2 = truth[g1][p1], truth[g2][p2]
            right = (o1 >= 0) & (o1 == o2)
            r = o1[right]
            single = (copies[g1][r] == 1) & (copies[g2][r] == 1)
            d = dup[g1][i] | dup[g2][j]
            n += len(p1)
            tp += int(right.sum())
            hs += int(single.sum())
            hm += int((~single).sum())
            nd += int(d.sum())
            tpd += int((d & right).sum())
            if root is not None:
                bad = ~right
                ins = bad & ((o1 < 0) | (o2 < 0) | (o1 >= root_n) | (o2 >= root_n))
                rest = bad & ~ins
                q1, q2, a1 = o1[rest], o2[rest], p1[rest]
                shift = np.abs(q1 - q2) <= 50
                q1, q2, a1 = q1[~shift], q2[~shift], a1[~shift]
                rep = root_repeat(root, comp, a1, q1, q2)
                why += [int(shift.sum()), int(rep.sum()), int(ins.sum()), int((~rep).sum())]
        out.append([label, f'{n / 1e6:.1f}', f'{tp / (tot_s + tot_m):.4f}', f'{hs / tot_s:.4f}',
                    f'{hm / tot_m:.4f}' if tot_m else '-', f'{tp / n:.4f}' if n else '-',
                    f'{nd / n:.3f}' if n else '-', f'{tpd / nd:.4f}' if nd else '-']
                   + (([f'{x / n:.4f}' for x in why] + [f'{(tp + why[1]) / n:.4f}'] if n else ['-'] * 5)
                      if root is not None else []))
    w = [max(len(head[k]), *(len(r[k]) for r in out)) for k in range(len(head))]
    print('  '.join(h.ljust(x) for h, x in zip(head, w)))
    for r in out:
        print('  '.join(c.ljust(x) for c, x in zip(r, w)))


if __name__ == '__main__':
    main()
