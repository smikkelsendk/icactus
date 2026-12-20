# Bundled code

icactus is built from copies of these projects (versions in `../VERSIONS`;
`tools/vendor.sh` makes the copies, `tools/patches/` holds icactus's changes
to them). Each keeps its own licence:

| Directory | Project | Licence | Text |
|---|---|---|---|
| `cactus/` | [Cactus](https://github.com/ComparativeGenomicsToolkit/cactus) 4.0.0 | MIT | `cactus.txt` |
| `sonLib/` | [sonLib](https://github.com/ComparativeGenomicsToolkit/sonLib) | MIT | `sonLib.txt` |
| `pinchesAndCacti/` | [pinchesAndCacti](https://github.com/ComparativeGenomicsToolkit/pinchesAndCacti) | MIT | `pinchesAndCacti.txt` |
| `matchingAndOrdering/` | [matchingAndOrdering](https://github.com/ComparativeGenomicsToolkit/matchingAndOrdering) | MIT | `matchingAndOrdering.txt` |
| `cPecan/` | [cPecan](https://github.com/benedictpaten/cPecan) | MIT | `cPecan.txt` |
| `paffy/` | [paffy](https://github.com/ComparativeGenomicsToolkit/paffy) | MIT (stated in its source files; the copy in Cactus has no licence file, so `cactus.txt`, the same authors' MIT text, stands for it) | `cactus.txt` |
| `abPOA/` | [abPOA](https://github.com/yangao07/abPOA) | MIT | `abPOA.txt` |
| `lastz/` | [LASTZ](https://github.com/lastz/lastz) | MIT | `lastz.txt` |
| `minimap2/` | [minimap2](https://github.com/lh3/minimap2) 2.30 | MIT | `minimap2.txt` |
| `quicktree/` | QuickTree 1.1, as bundled with sonLib ([upstream](https://github.com/khowe/quicktree)) | Apache 2.0 | `quicktree.txt` |
| `minimap2/sse2neon/` | sse2neon (SSE2 on NEON, for arm64), as bundled with minimap2 | MIT | `minimap2.txt` |

The release binaries also contain their compiler's runtime libraries, linked
in: zlib (zlib licence), OpenMP (GCC's libgomp, GPL with the runtime library
exception; on macOS LLVM's libomp, Apache 2.0 with LLVM exceptions), and on
Windows MinGW-w64's runtime and winpthreads (Zope Public License 2.1,
`winpthreads.txt`).
