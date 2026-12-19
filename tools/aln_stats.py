#!/usr/bin/env python3
"""Compare whole-genome alignments of the same genomes, from any aligner.

    tools/aln_stats.py SEQFILE [--truth truth.npz] [--tsv OUT] NAME=FILE ...

FILE is a MAF (rows GENOME.SEQUENCE, as Cactus's hal2maf and icactus write;
other rows, such as ancestors, are ignored) or a Mauve XMFA (genomes by the
#SequenceNFile paths of the seqfile). Each genome must be one sequence.

Per alignment, over all pairs of genomes:
  blocks     MAF blocks, or XMFA blocks with two genomes or more (LCBs)
  cover%     of each genome's bases, those aligned to the other genome
             (mean over ordered pairs)
  colBlocks  pairwise collinear blocks, the same measure for every aligner:
             a pair's aligned bases in order along the first genome, cut
             where the direction in the second changes or either jumps more
             than 100 bp; runs of fewer than 1000 aligned bases dropped; then
             neighbours joined across up to 10 kb that continue each other
             (mean over unordered pairs). With --truth, the same of the true
             homology (truth).
  recall, precision, F1 (--truth): as tools/bench_compare.py, every pair
With two alignments or more, an agreement table: of the pairs aligned by
the row's aligner, the fraction the column's aligner aligns the same way.
"""
import argparse, os, sys
import numpy as np

COMP_GAP = ord('-')

def read_seqfile(path):
    lines = [l.split() for l in open(path) if l.strip() and not l.startswith('#')]
    genomes = {}
    for t in lines[1:]:
        if len(t) == 2:
            genomes[t[0]] = t[1]
    return genomes

def fasta_len(path):
    n, seqs = 0, 0
    for l in open(path):
        if l.startswith('>'):
            seqs += 1
        else:
            n += len(l.strip())
    if seqs != 1:
        sys.exit(f'{path}: {seqs} sequences; one per genome is supported')
    return n

def rows(path, genomes, lengths):
    """(genome, positions of the row's bases in order, column of each) per row,
    and the block width; positions are forward-strand 0-based"""
    first = open(path).readline()
    if first.startswith('#FormatVersion Mauve') or path.endswith('.xmfa'):
        yield from xmfa_rows(path, genomes, lengths)
    else:
        yield from maf_rows(path, genomes)

def maf_rows(path, genomes):
    block = []
    for line in open(path):
        if line.startswith('a'):
            if block:
                yield block
            block = []
        elif line.startswith('s'):
            t = line.split()
            g = t[1].split('.', 1)[0]
            if g not in genomes:
                continue
            start, size, strand, srclen = int(t[2]), int(t[3]), t[4], int(t[5])
            cols = np.nonzero(np.frombuffer(t[6].encode(), dtype=np.uint8) != COMP_GAP)[0]
            pos = start + np.arange(size) if strand == '+' else srclen - 1 - (start + np.arange(size))
            block.append((g, pos, cols, len(t[6])))
    if block:
        yield block

def xmfa_rows(path, genomes, lengths):
    by_path = {os.path.realpath(p): g for g, p in genomes.items()}
    index, block, cur = {}, [], None
    def finish():
        if cur is None:
            return
        g, a, b, strand, parts = cur
        if g is None or a == 0:
            return
        text = ''.join(parts)
        cols = np.nonzero(np.frombuffer(text.encode(), dtype=np.uint8) != COMP_GAP)[0]
        n = b - a + 1
        if len(cols) != n:
            sys.exit(f'{path}: an entry of {g} has {len(cols)} bases for {a}-{b}')
        pos = a - 1 + np.arange(n) if strand == '+' else b - 1 - np.arange(n)
        block.append((g, pos, cols, len(text)))
    for line in open(path):
        line = line.rstrip('\n')
        if line.startswith('#'):
            k = line.split('\t')[0]
            if k.startswith('#Sequence') and k.endswith('File'):
                p = line.split('\t')[1]
                # relative paths: to where Mauve ran (taken as the XMFA's
                # directory); else the file name alone
                g = by_path.get(os.path.realpath(os.path.join(os.path.dirname(path), p)))
                if g is None and p in genomes:  # the genome's name (icactus c2h2maf)
                    g = p
                if g is None:
                    same = [g for g, q in genomes.items() if os.path.basename(q) == os.path.basename(p)]
                    g = same[0] if len(same) == 1 else None
                index[int(k[len('#Sequence'):-len('File')])] = g
            continue
        if line.startswith('>'):
            finish()
            head = line[1:].split()
            i, rng = head[0].split(':')
            a, b = map(int, rng.split('-'))
            cur = (index.get(int(i)), a, b, head[1], [])
        elif line == '=':
            finish()
            cur = None
            if block:
                yield block
            block = []
        elif cur is not None:
            cur[4].append(line.strip())
    finish()
    if block:
        yield block

def load(path, genomes, lengths):
    """per genome and position, the global column of the base (-1: none),
    and the number of blocks with two genomes or more"""
    key = {g: np.full(lengths[g], -1, dtype=np.int64) for g in genomes}
    offset, nblocks = 0, 0
    for block in rows(path, genomes, lengths):
        width = max(r[3] for r in block)
        if len({r[0] for r in block if len(r[1])}) >= 2:
            nblocks += 1
        for g, pos, cols, _ in block:
            if len(pos) and (pos.min() < 0 or pos.max() >= lengths[g]):
                sys.exit(f'{path}: a row of {g} is out of range')
            key[g][pos] = offset + cols
        offset += width
    return key, nblocks

def partners(k1, k2):
    """for each base of genome 1, its partner in genome 2 (-1: none)"""
    have = np.nonzero(k2 >= 0)[0]
    if len(have) == 0:
        return np.full(len(k1), -1, dtype=np.int64)
    order = np.argsort(k2[have], kind='stable')
    sk, sp = k2[have][order], have[order]
    idx = np.searchsorted(sk, k1)
    idx[idx >= len(sk)] = 0
    return np.where((k1 >= 0) & (sk[idx] == k1), sp[idx], -1)

def true_partners(o1, o2, root_len):
    at = np.full(root_len, -1, dtype=np.int64)
    ok = np.nonzero(o2 >= 0)[0]
    at[o2[ok]] = ok
    return np.where(o1 >= 0, at[np.maximum(o1, 0)], -1)

def collinear_blocks(partner, step=100, min_bases=1000, join=10000):
    p = np.nonzero(partner >= 0)[0]
    if len(p) < 2:
        return 0
    q = partner[p]
    dp, dq = np.diff(p), np.diff(q)
    d = np.sign(dq)
    # cut: a jump in either genome, or a change of direction
    cut = (dp > step) | (np.abs(dq) > step) | (d == 0)
    cut[1:] |= d[1:] != d[:-1]
    starts = np.concatenate([[0], np.nonzero(cut)[0] + 1])
    ends = np.concatenate([starts[1:], [len(p)]])
    segs = []
    for s, e in zip(starts, ends):
        if e - s >= min_bases:
            direction = 1 if q[e - 1] >= q[s] else -1
            segs.append([p[s], p[e - 1], q[s], q[e - 1], direction])
    n = 0
    prev = None
    for s in segs:
        if prev is not None and s[4] == prev[4] and s[0] - prev[1] <= join and \
                0 <= (s[2] - prev[3]) * s[4] <= join:
            prev = [prev[0], s[1], prev[2], s[3], s[4]]
            continue
        n += 1
        prev = s
    return n

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('seqfile')
    ap.add_argument('alignments', nargs='+', metavar='NAME=FILE')
    ap.add_argument('--truth')
    ap.add_argument('--tsv', help='also write the table here')
    a = ap.parse_args()
    genomes = read_seqfile(a.seqfile)
    names = sorted(genomes)
    lengths = {g: fasta_len(genomes[g]) for g in names}
    truth = dict(np.load(a.truth)) if a.truth else None
    if truth:
        root_len = max(int(o.max()) for o in truth.values()) + 1
    tools = []
    for arg in a.alignments:
        label, path = arg.split('=', 1)
        if not os.path.exists(path):
            print(f'{label}: no {path}', file=sys.stderr)
            continue
        key, nb = load(path, genomes, lengths)
        tools.append((label, key, nb))
    pairs = [(g1, g2) for g1 in names for g2 in names if g1 != g2]
    out = []
    head = ['aligner', 'blocks', 'cover%', 'colBlocks'] + (['recall', 'precision', 'F1'] if truth else [])
    if truth:
        tb = np.mean([collinear_blocks(true_partners(truth[g1], truth[g2], root_len))
                      for g1, g2 in pairs if g1 < g2])
        out.append(['truth', '-', '-', f'{tb:.1f}'] + ['-'] * 3)
    part = {}
    for label, key, nb in tools:
        cov, cb = [], []
        tp = fp = hit = homol = 0
        for g1, g2 in pairs:
            pt = partners(key[g1], key[g2])
            part[label, g1, g2] = pt
            cov.append((pt >= 0).mean())
            if g1 < g2:
                cb.append(collinear_blocks(pt))
            if truth:
                o1, o2 = truth[g1], truth[g2]
                m = pt >= 0
                right = m & (o1 >= 0)
                right[right] = o2[pt[right]] == o1[right]
                tp += right.sum()
                fp += m.sum() - right.sum()
                has = np.isin(o1, o2[o2 >= 0]) & (o1 >= 0)
                homol += has.sum()
                hit += (right & has).sum()
        row = [label, str(nb), f'{100 * np.mean(cov):.1f}', f'{np.mean(cb):.1f}']
        if truth:
            r = hit / homol if homol else 0
            p = tp / (tp + fp) if tp + fp else 0
            f = 2 * r * p / (r + p) if r + p else 0
            row += [f'{r:.4f}', f'{p:.4f}', f'{f:.4f}']
        out.append(row)
    widths = [max(len(head[i]), *(len(r[i]) for r in out)) for i in range(len(head))]
    lines = ['  '.join(h.ljust(w) for h, w in zip(head, widths))]
    lines += ['  '.join(c.ljust(w) for c, w in zip(r, widths)) for r in out]
    if len(tools) >= 2:
        labels = [t[0] for t in tools]
        lines += ['', 'agreement (of the row\'s aligned pairs, the share the column aligns alike):']
        lw = max(len(l) for l in labels)
        lines.append(' ' * lw + '  ' + '  '.join(l.rjust(max(6, len(l))) for l in labels))
        for la in labels:
            cells = []
            for lb in labels:
                same = total = 0
                for g1, g2 in pairs:
                    pa, pb = part[la, g1, g2], part[lb, g1, g2]
                    m = pa >= 0
                    total += m.sum()
                    same += (m & (pa == pb)).sum()
                cells.append(f'{same / total if total else 0:.3f}'.rjust(max(6, len(lb))))
            lines.append(la.ljust(lw) + '  ' + '  '.join(cells))
    text = '\n'.join(lines)
    print(text)
    if a.tsv:
        with open(a.tsv, 'w') as f:
            f.write('\t'.join(head) + '\n')
            for r in out:
                f.write('\t'.join(r) + '\n')

if __name__ == "__main__":
    main()
