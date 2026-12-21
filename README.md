# icactus

Whole-genome alignment with rearrangements, as one C program. The command is `icactus`.

icactus is derived from [Progressive Cactus](https://github.com/ComparativeGenomicsToolkit/cactus) 4.0.0
(Armstrong et al. 2020) and reads Cactus's seqfiles and config, but it is **not byte-compatible** with
Cactus: by default it maps close genomes with minimap2, masks repeats with its own masker instead of Red,
and writes MAF directly instead of HAL, keeping paralogs and alignments that do not reach the root (see
[How it differs from Cactus](#how-it-differs-from-cactus)). Its core is Cactus's own C code, run in threads
of one process: with `--mapper lastz` on input preprocessed by Cactus (`--preprocessed`), every tree level is
still upstream's, byte for byte. It is an independent project, not an official Cactus release and not
endorsed by Cactus's authors; please cite Cactus for the method.

icactus adds minimap2 and its own aligner (pairalign) as mappers, guide trees, and Mauve-style output: XMFA
with locally collinear blocks (LCBs), for [Mauve](https://darlinglab.org/mauve/)'s viewer. It also builds to
WebAssembly and runs in a web page, where the genomes stay on your computer.

- **One command**: `icactus genomes.txt out.maf`, a Cactus seqfile in, an alignment out.
- **Fast**: 13 s for four 4.7 Mb *Yersinia* genomes, where Cactus takes 8 minutes (see [Benchmarks](#benchmarks)).
- **No Python, Toil, Docker or HAL tools**: one binary, nothing to install; copy it and run.
- **No tree needed**: without one, icactus builds a guide tree from the sequences (Mash distances, neighbour joining).
- **Paralogs kept**: the MAF holds every copy; the XMFA is Mauve's one-copy view of it.
- **In the browser**: [`web/`](web/) is a page around the WebAssembly build, with an LCB viewer and an
  alignment viewer for each LCB.

## Getting it

Prebuilt binaries for Linux (x86-64, arm64), macOS (Apple Silicon, Intel) and Windows (x86-64) are attached
to the [releases](https://github.com/smikkelsendk/icactus/releases): one file each, nothing else to install.
All give the same output, byte for byte, as does the web page. The one difference: `--mapper lastz` is not
available on Windows (lastz needs a process of its own); the default mapper does not use it.

## Building

Needs a C compiler, pthreads and zlib, OpenMP if there is one, and Python 3 for one build step.

```sh
make            # build/icactus
make test       # aligns two small datasets and checks the results
```

- **Linux** (x86-64, arm64): gcc or clang; `make LDFLAGS=-static` for a binary that runs on any Linux.
- **macOS** (Apple Silicon, Intel): Xcode's command line tools, and `brew install libomp` for OpenMP
  (linked in; without it, Cactus's parallel loops run on one thread).
- **Windows**: [MSYS2](https://www.msys2.org/)'s UCRT64 shell, with `pacman -S make python
  mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-zlib mingw-w64-ucrt-x86_64-libgomp`; `make` gives `build/icactus.exe`, which runs
  without MSYS2.

The web page needs [Emscripten](https://emscripten.org/) (tested with 7.0.5):

```sh
make web        # web/icactus.js and web/icactus.wasm
make serve      # serves web/ at http://localhost:8000 with the headers threads need
```

`make wasm` builds `build-wasm/icactus-node.js`, the same program for Node.js (with access to the file system).

## Use

A seqfile names the genomes, one FASTA file each (gzipped or not, Unix or Windows line ends), optionally
after a rooted Newick tree:

```
((human:0.006,chimp:0.006):0.002,gorilla:0.008);
human   data/human.fa
chimp   data/chimp.fa
gorilla data/gorilla.fa
```

```sh
icactus genomes.txt out.maf                     # MAF of every alignment, paralogs included
icactus --xmfa out.xmfa genomes.txt out.maf     # also Mauve's XMFA and out.xmfa.backbone
icactus -t 8 --root-only genomes.txt out.maf    # 8 threads; only what reaches the root
icactus guidetree genomes.txt                   # print the seqfile with a guide tree
```

Main options of `icactus align` (`icactus align --help` lists all):

| Option | |
|---|---|
| `-t N` | threads (default: all CPUs) |
| `--mapper auto\|lastz\|minimap2\|pairalign` | how genome pairs are aligned. `auto` (default): minimap2 for pairs up to 0.10 apart in the tree, pairalign beyond. `lastz` is upstream Cactus's (not on Windows) |
| `--xmfa FILE` | also write XMFA and its backbone, for Mauve |
| `--lcbMinWeight N` | drop LCBs of fewer aligned columns (default 1000), as Mauve's breakpoint elimination |
| `--root-only` | only alignments that reach the root, as `hal2maf --refGenome ROOT` |
| `--ancestors` | include the reconstructed ancestral genomes in the MAF |
| `-c FILE`, `--set E.A=V` | a Cactus config XML, or one attribute of it |
| `-w DIR`, `-k` | where the intermediate files go, and keep them |

The other commands (`icactus --help`) are the upstream tools built in (`cactus_consolidated`, `paffy`,
`faffy`, `minimap2`, `lastz`) and icactus's steps on their own (`mask`, `pairalign`, `guidetree`,
`outgroups`, `c2h2maf`).

## How it differs from Cactus

- **One process.** Cactus runs its steps as separate programs under Toil, passing files. icactus runs the same
  C code in threads and passes the alignments between steps in memory. `--subprocesses` runs every step as its
  own command instead, as a reference.
- **Mappers.** Cactus aligns genome pairs with lastz. icactus maps close genomes with minimap2 and distant ones
  with pairalign, its own implementation of lastz's method (spaced seeds, ungapped then gapped x-drop extension,
  lastz's scoring): as accurate as lastz on our tests, faster, as it runs in threads of icactus's process, and
  the same on every platform, the browser included. `auto` picks one per pair by its distance in the tree;
  lastz itself is still built in (`--mapper lastz`, but for Windows).
- **Repeat masking.** Cactus masks repeats with Red. `icactus mask` does the simple part of what Red does
  (masks stretches of unusually frequent k-mers) plus low-complexity masking with minimap2's sdust; FASTA files
  that are already soft-masked keep their masking.
- **Output.** Cactus writes HAL, which hal2maf turns into MAF. icactus writes MAF directly, and XMFA with LCBs:
  anchors chained into collinear runs, with breakpoints removed as in Mauve.
- **Guide tree.** Cactus needs a tree, or uses a star tree. icactus builds one from the sequences.

## Benchmarks

Wall time on a 24-core i9-13900K, all threads for icactus and Cactus (Mauve runs on one). `sim9` and
`sim9-far` are nine simulated genomes of 1 Mb with a known true alignment, evolved with substitutions,
indels, inversions, translocations and duplications; `sim9-far` at twice the distances. `entero9` is nine
*E. coli*, *Shigella* and *Salmonella* genomes; `yersinia` four *Yersinia* genomes (4.6-4.7 Mb each).

| Dataset | icactus | Cactus 4.0.0 | progressiveMauve |
|---|---|---|---|
| sim9 | 12 s | 773 s | 249 s |
| sim9-far | 33 s | 780 s | 684 s |
| yersinia | 13 s | 487 s | 64 s |
| entero9 | 58 s | 934 s | 882 s |

Accuracy against the true alignment of the simulations, over every aligned pair of bases (recall: true pairs
found; precision: pairs found that are true):

| Dataset | Aligner | Recall | Precision | F1 |
|---|---|---|---|---|
| sim9 | icactus | 0.970 | 0.955 | 0.962 |
| | Cactus | 0.932 | 0.990 | 0.960 |
| | progressiveMauve | 0.911 | 0.959 | 0.935 |
| sim9-far | icactus | 0.937 | 0.907 | 0.921 |
| | Cactus | 0.909 | 0.948 | 0.928 |
| | progressiveMauve | 0.801 | 0.911 | 0.853 |

icactus finds more of the true alignment than Cactus (more of the duplicated copies in particular) at a
somewhat lower precision; many of its false pairs are between repeats the simulation's root genome already
had, which are hard to tell apart for any aligner. With lastz in place of pairalign for distant genomes
(`--set blast.autoFarMapper=lastz`) the F1 is 0.965 and 0.921, in 17 s and 35 s (entero9: 90 s). The WebAssembly build gives the same output as the native
one, 2.5-4 times slower.

## Tests

`make test` runs [`tests/run_tests.sh`](tests/run_tests.sh): it aligns the web page's example genomes (without
a tree) and Cactus's evolverMammals test data, checks every MAF row and XMFA entry against the genomes
(`tools/maf_check.py`, `tools/xmfa_check.py`), compares the output with the expected checksums (the same on
every platform), checks inputs that once went wrong
(gzipped and Windows-line-end FASTA, identical genomes, a genome missing from the tree, a file that is not
FASTA), and, after `make web`, checks that the web build gives the same MAF in Node.js. GitHub Actions runs
them on Linux, macOS and Windows for every push.

## Layout

| | |
|---|---|
| `src/` | icactus's own code: the pipeline (`align.c`, `level.c`), in-memory PAF steps (`pafpipe.c`), MAF and XMFA output (`c2h_maf.c`), pairalign, masking, guide trees |
| `vendor/` | the upstream code it is built from, with versions in `vendor/VERSIONS` and licences in `vendor/licenses/` |
| `web/` | the web page: `index.html`, `app.js`, the worker and runner, the LCB and alignment viewers |
| `tools/` | `vendor.sh` and `patches/` (how `vendor/` was made), checkers, a genome simulator and scorers, `serve.py` |
| `tests/` | the test script, its data and expected checksums |

## Licence and citation

icactus's own code is under the MIT licence ([LICENSE](LICENSE)). The code in `vendor/` keeps its projects'
licences: MIT, and Apache 2.0 for QuickTree ([vendor/licenses/README.md](vendor/licenses/README.md), which
also lists the runtime libraries the release binaries contain).

icactus is an independent project, not an official Cactus release. If you use it, please cite Cactus:

> Armstrong J, Hickey G, Diekhans M, et al. Progressive Cactus is a multiple-genome aligner for the
> thousand-genome era. *Nature* 587, 246-251 (2020).

and for the LCBs and XMFA, Mauve:

> Darling AE, Mau B, Perna NT. progressiveMauve: multiple genome alignment with gene gain, loss and
> rearrangement. *PLoS ONE* 5(6): e11147 (2010).

minimap2: Li H. Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics* 34, 3094-3100 (2018).
