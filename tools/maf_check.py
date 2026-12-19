#!/usr/bin/env python3
"""Check a icactus MAF against the genomes it was made from:
    tools/maf_check.py OUT.maf GENOME_DIR
GENOME_DIR holds GENOME.fa files with headers id=GENOME|name (as in a icactus
work directory's genomes/). Checks that every row's bases are the genome's at
its coordinates, rows of a block are of the same width, and no base is in two
rows. Rows of genomes without a file (ancestors) are only checked for width."""
import os, sys
from collections import defaultdict

comp = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')

def read_fasta(path, genome):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith('>'):
            if name: seqs[name] = ''.join(buf)
            name = line[1:].split()[0]
            if name.startswith(f'id={genome}|'): name = name[len(f'id={genome}|'):]
            buf = []
        else:
            buf.append(line.strip())
    if name: seqs[name] = ''.join(buf)
    return seqs

def main():
    maf, gdir = sys.argv[1], sys.argv[2]
    genomes = {}
    for f in os.listdir(gdir):
        if f.endswith('.fa'):
            g = f[:-3]
            genomes[g] = read_fasta(os.path.join(gdir, f), g)
    used = defaultdict(list)
    errors = blocks = rows = 0
    block = []
    def check(block):
        nonlocal errors
        widths = {len(r[6]) for r in block}
        if len(widths) != 1:
            errors += 1; print('rows of different widths in a block'); return
    for line in open(maf):
        if line.startswith('a'):
            if block: check(block)
            block = []; blocks += 1
        elif line.startswith('s'):
            t = line.split()
            src, start, size, strand, srclen, text = t[1], int(t[2]), int(t[3]), t[4], int(t[5]), t[6]
            rows += 1
            block.append(t)
            bases = text.replace('-', '')
            if len(bases) != size:
                errors += 1; print('size mismatch', src, start); continue
            genome = next((g for g in genomes if src.startswith(g + '.')), None)
            if genome is None: continue
            seq = genomes[genome].get(src[len(genome) + 1:])
            if seq is None or len(seq) != srclen:
                errors += 1; print('unknown sequence or length', src); continue
            fs = start if strand == '+' else srclen - start - size
            ref = seq[fs:fs + size]
            if strand == '-': ref = ref.translate(comp)[::-1]
            if ref.upper() != bases.upper():
                errors += 1
                if errors < 5: print('bases differ', src, start, strand)
            used[src].append((fs, fs + size))
    if block: check(block)
    overlaps = 0
    for src, iv in used.items():
        iv.sort()
        for (a, b), (c, d) in zip(iv, iv[1:]):
            if c < b: overlaps += 1
    print(f'{blocks} blocks, {rows} rows, {errors} errors, {overlaps} overlapping rows')
    sys.exit(1 if errors or overlaps else 0)

main()
