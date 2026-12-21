icactus is whole-genome alignment with rearrangements in a single program:
a Cactus seqfile in, a MAF out (and, with `--xmfa`, Mauve's XMFA with
locally collinear blocks). Prebuilt for Linux (x86-64, arm64), macOS (Apple
Silicon, Intel) and Windows (x86-64): unpack and run `icactus`.

icactus is derived from Progressive Cactus 4.0.0 (Armstrong et al. 2020,
*Nature* 587:246-251) and runs Cactus's own C code, but its output is **not
byte-identical** to Cactus's: by default it maps close genomes with
minimap2, masks repeats with its own masker and writes MAF directly instead
of HAL. With `--mapper lastz --preprocessed` every tree level is upstream's,
byte for byte. It is an independent project, not an official Cactus release
and not endorsed by Cactus's authors. Please cite Cactus for the method,
and Mauve (Darling et al. 2010, *PLoS ONE* 5:e11147) for LCBs.

## Since v1.0.0

- Distant genomes are mapped with pairalign by default on every platform
  (it was lastz but for Windows), so every build, Windows and the web page
  included, now gives the same output. pairalign is as accurate as lastz
  on the test data, and faster: it runs in threads (entero9, nine
  enterobacteria: 58 s, where lastz took 90 s). `--mapper lastz` (not on
  Windows) or `--set blast.autoFarMapper=lastz` keeps lastz.
- pairalign itself is faster (about 1.7 times in one thread) and takes
  `--threads=N`.

## v1.0.0

The first release.

- `icactus genomes.txt out.maf`: progressive alignment along the seqfile's
  tree, or along a guide tree icactus builds when there is none (Mash
  distances, neighbour joining).
- Mappers: minimap2 for close genomes and lastz for distant ones (`auto`,
  the default), or either, or pairalign, icactus's own lastz-like aligner.
- MAF with every alignment, paralogs included; XMFA and backbone for
  Mauve's viewer.
- Gzipped FASTA and Windows line ends are read as they are.
- The same output on every platform, byte for byte, but for one
  difference: the Windows build has no lastz (it runs as a process of its
  own), so there pairalign maps distant genomes, and `--mapper lastz` is
  not available.

Four 4.7 Mb *Yersinia* genomes align in 13 s on an Intel i9-13900K (Cactus
4.0.0: 487 s; progressiveMauve: 64 s); nine simulated 1.2 Mb genomes in 15 s
(Cactus: 773 s; progressiveMauve: 249 s).

`SHA256SUMS` lists the archives' checksums. The `licenses/` folder in each
archive holds the licences of the code icactus is built from.
