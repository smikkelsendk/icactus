#!/usr/bin/env python3
"""Check a Mauve XMFA against its genomes: tools/xmfa_check.py FILE.xmfa
Each genome is its FASTA's sequences joined, as Mauve does (the files named
in the #SequenceNFile lines; headers id=GENOME|name are fine). Checks every
entry's bases, equal widths within a block, and that no base is in two
blocks; prints the number of blocks (LCBs), their sizes and coverage."""
import sys
from collections import defaultdict

comp = str.maketrans('ACGTacgtNnRYKMSWBDHVrykmswbdhv', 'TGCAtgcaNnYRMKSWVHDByrmkswvhdb')

def genome_seq(path):
    return ''.join(l.strip() for l in open(path) if not l.startswith('>'))

def main():
    files, blocks, cur, entry = {}, [], [], None
    for line in open(sys.argv[1]):
        line = line.rstrip('\n')
        if line.startswith('#Sequence') and 'File' in line.split('\t')[0]:
            k = int(line.split('\t')[0][len('#Sequence'):-len('File')])
            files[k] = line.split('\t')[1]
        elif line.startswith('#'):
            continue
        elif line.startswith('>'):
            idx, rng = line[1:].split()[0].split(':')
            a, b = map(int, rng.split('-'))
            entry = [int(idx), a, b, line.split()[2], []]
            cur.append(entry)
        elif line == '=':
            blocks.append(cur); cur = []
        else:
            entry[4].append(line)
    seqs = {k: genome_seq(f) for k, f in files.items()}
    errors, used = 0, defaultdict(list)
    sizes = []
    for blk in blocks:
        widths = {len(''.join(e[4])) for e in blk}
        if len(widths) != 1: errors += 1
        sizes.append(max(e[2] - e[1] + 1 for e in blk))
        for idx, a, b, strand, lines in blk:
            text = ''.join(lines).replace('-', '')
            ref = seqs[idx][a - 1:b]
            if strand == '-': ref = ref.translate(comp)[::-1]
            if ref.upper() != text.upper():
                errors += 1
                if errors < 5: print('bases differ', idx, a, b, strand)
            used[idx].append((a, b))
    overlaps = 0
    for idx, iv in used.items():
        iv.sort()
        overlaps += sum(1 for (a, b), (c, d) in zip(iv, iv[1:]) if c <= b)
    sizes.sort(reverse=True)
    print(f'{len(blocks)} blocks, {errors} errors, {overlaps} overlaps; largest {sizes[:5]}')
    for idx in sorted(seqs):
        cov = sum(b - a + 1 for a, b in used[idx])
        print(f'  genome {idx} ({files[idx]}): {cov} of {len(seqs[idx])} bases in blocks ({100*cov/len(seqs[idx]):.1f}%)')
    sys.exit(1 if errors or overlaps else 0)

main()
