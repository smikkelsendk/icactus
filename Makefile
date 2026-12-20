# icactus: Progressive Cactus as one program
#
# Builds upstream C sources copied into vendor/ (tools/vendor.sh) together
# with icactus's own code in src/. Needs a C99 compiler, pthreads and zlib;
# OpenMP if there is one (else cactus_consolidated's loops run serially).
#
# Linux and macOS (x86-64, arm64), and Windows (x86-64, MinGW-w64: MSYS2's
# UCRT64, or a cross compiler, make CC=x86_64-w64-mingw32-gcc). The target
# is the compiler's (cc -dumpmachine).

.DEFAULT_GOAL := all

CC      ?= gcc
CFLAGS  ?= -O2 -g
BUILD   = build
MACHINE := $(shell $(CC) -dumpmachine)
ARCH    := $(if $(filter x86_64% amd64%,$(MACHINE)),x86_64,$(if $(filter aarch64% arm64%,$(MACHINE)),arm64,$(MACHINE)))
TARGET  := $(if $(findstring mingw,$(MACHINE)),windows,$(if $(findstring darwin,$(MACHINE)),macos,linux))
EXE     := $(if $(filter windows,$(TARGET)),.exe,)

V = vendor
CACTUS_LIBS = api setup caf bar reference hal pipeline
INC = -Isrc -I$(V)/sonLib/inc -I$(V)/pinchesAndCacti/inc -I$(V)/matchingAndOrdering/inc \
      -I$(V)/cPecan/inc -I$(V)/abPOA/include -I$(V)/abPOA/src -I$(V)/paffy/inc -I$(V)/quicktree/include \
      $(CACTUS_LIBS:%=-I$(V)/cactus/%/inc)
# OpenMP: -fopenmp (gcc); Apple's clang has none of its own: Homebrew's
# libomp, linked statically when it can be; without it, src/compat/noomp
OPENMP_CFLAGS = -fopenmp
OPENMP_LIBS   = -fopenmp
ifeq ($(TARGET),macos)
LIBOMP ?= $(shell brew --prefix libomp 2>/dev/null)
ifneq ($(wildcard $(LIBOMP)/include/omp.h),)
OPENMP_CFLAGS = -Xpreprocessor -fopenmp -I$(LIBOMP)/include
OPENMP_LIBS   = $(if $(wildcard $(LIBOMP)/lib/libomp.a),$(LIBOMP)/lib/libomp.a,-L$(LIBOMP)/lib -lomp)
else
OPENMP_CFLAGS = -Isrc/compat/noomp
OPENMP_LIBS   =
endif
endif
ifeq ($(NO_OPENMP),1)
OPENMP_CFLAGS = -Isrc/compat/noomp
OPENMP_LIBS   =
endif

# -ffp-contract=off: no fused multiply-adds (arm64 compilers make them by
# default; x86-64 has none at its baseline), so that floating point rounds
# the same everywhere, and so the output is the same
FPFLAGS = -ffp-contract=off
BASEFLAGS = -std=gnu99 $(FPFLAGS) $(OPENMP_CFLAGS) -Wno-unused-result -D_GNU_SOURCE -D_FILE_OFFSET_BITS=64 \
            -include src/compat/threadio.h $(PLATFORM_CFLAGS) $(CFLAGS)
LDLIBS  = $(OPENMP_LIBS) -lz -lm -lpthread $(PLATFORM_LIBS)

# Windows: no processes (as in WebAssembly: every step runs in a thread of
# this program, and pairalign takes lastz's place), POSIX calls from
# src/compat/posix_win.c, binary files, a 64 MB main stack; static, so the
# .exe runs alone
ifeq ($(TARGET),windows)
PLATFORM_CFLAGS = -DICACTUS_NO_PROCESSES -D__USE_MINGW_ANSI_STDIO=1 -Isrc/compat/win
PLATFORM_LIBS   = -static -Wl,--stack,67108864
else ifeq ($(TARGET),macos)
PLATFORM_LIBS   =
else
PLATFORM_LIBS   = -ldl
endif
# arm64: minimap2's and abPOA's SSE2 code, on NEON through sse2neon
ifeq ($(ARCH),arm64)
CHARFLAGS = -fsigned-char # (char is signed on x86-64; unsigned on arm64 Linux)
PLATFORM_CFLAGS += $(CHARFLAGS) -Isrc/compat/arm -D__SSE2__
endif

# ---- sources -------------------------------------------------------------
SRC_OWN    = $(wildcard src/*.c) $(wildcard src/compat/*.c)
SRC_SONLIB = $(wildcard $(V)/sonLib/impl/*.c)
SRC_QTREE  = $(wildcard $(V)/quicktree/src/*.c)
SRC_PINCH  = $(wildcard $(V)/pinchesAndCacti/impl/*.c)
SRC_MATCH  = $(wildcard $(V)/matchingAndOrdering/impl/*.c)
SRC_CPECAN = $(wildcard $(V)/cPecan/impl/*.c)
SRC_PAFFY  = $(wildcard $(V)/paffy/impl/*.c) $(V)/paffy/paffy_main.c $(V)/paffy/faffy_main.c
SRC_CACTUS = $(foreach l,$(CACTUS_LIBS),$(wildcard $(V)/cactus/$(l)/impl/*.c)) \
             $(V)/cactus/pipeline/cactus_consolidated.c $(V)/cactus/preprocessor/cactus_sanitizeFastaHeaders.c
# abPOA: everything but its own main and the SIMD files built per ISA below
SRC_ABPOA  = $(filter-out %/abpoa.c %/simd_check.c %/abpoa_align_simd.c %/abpoa_dispatch_simd.c, \
               $(wildcard $(V)/abPOA/src/*.c))
# minimap2: library, plus main.c as the minimap2 subcommand
SRC_MM2    = $(addprefix $(V)/minimap2/, kthread.c kalloc.c misc.c bseq.c sketch.c sdust.c options.c \
               index.c lchain.c align.c hit.c seed.c jump.c map.c format.c pe.c esterr.c splitidx.c main.c)

SRC_C = $(SRC_OWN) $(SRC_SONLIB) $(SRC_QTREE) $(SRC_PINCH) $(SRC_MATCH) $(SRC_CPECAN) $(SRC_PAFFY) $(SRC_CACTUS) \
        $(SRC_ABPOA) $(SRC_MM2)
OBJ = $(SRC_C:%.c=$(BUILD)/obj/%.o) $(BUILD)/obj/default_config.o

# per-file flags: renamed mains, and private kalloc/khash names for abPOA
$(BUILD)/obj/$(V)/cactus/pipeline/cactus_consolidated.o: XFLAGS = -Dmain=cactus_consolidated_main -Dusage=cactus_consolidated_usage
$(BUILD)/obj/$(V)/paffy/paffy_main.o: XFLAGS = -Dmain=paffy_main -Dusage=paffy_usage
$(BUILD)/obj/$(V)/paffy/faffy_main.o: XFLAGS = -Dmain=faffy_main -Dusage=faffy_usage
$(BUILD)/obj/$(V)/cactus/preprocessor/cactus_sanitizeFastaHeaders.o: XFLAGS = -Dmain=sanitize_fasta_headers_main -Dusage=sanitize_usage
$(BUILD)/obj/$(V)/minimap2/main.o: XFLAGS = -Dmain=minimap2_main
$(SRC_MM2:%.c=$(BUILD)/obj/%.o): XFLAGS += -DHAVE_KALLOC
$(SRC_ABPOA:%.c=$(BUILD)/obj/%.o): XFLAGS += -include src/compat/abpoa_rename.h
$(BUILD)/obj/src/mask.o: XFLAGS = -I$(V)/minimap2
$(BUILD)/obj/src/pairalign.o: XFLAGS = -I$(V)/minimap2 -O3
$(BUILD)/obj/src/compat/threadio.o: XFLAGS = -DCC_THREADIO_IMPL

# lastz: its many generic global names are hidden by linking it into one
# object whose only global symbol is lastz_main
SRC_LASTZ = $(wildcard $(V)/lastz/*.c)
LASTZ_VER = $(shell sed -n 's/^\(VERSION_[A-Z]*\|REVISION_DATE\)=\(.*\)/-D\1=\\"\2\\"/p' $(V)/lastz/version.mak)
LASTZ_OBJ = $(SRC_LASTZ:$(V)/lastz/%.c=$(BUILD)/obj/lastz/%.o)
$(BUILD)/obj/lastz/%.o: $(V)/lastz/%.c Makefile
	@mkdir -p $(dir $@)
	$(CC) -std=gnu99 -O3 -g $(FPFLAGS) $(CHARFLAGS) -D_FILE_OFFSET_BITS=64 -D_LARGEFILE_SOURCE -Dscore_type=I $(LASTZ_VER) \
	    -DSUBVERSION_REV=\"\" -Dmain=lastz_main -w -c -o $@ $<
ifeq ($(TARGET),macos) # (no objcopy: ld makes the others private)
$(BUILD)/obj/lastz_all.o: $(LASTZ_OBJ)
	ld -r -exported_symbol _lastz_main -o $@ $(LASTZ_OBJ)
else
$(BUILD)/obj/lastz_all.o: $(LASTZ_OBJ)
	ld -r -o $@.tmp $(LASTZ_OBJ)
	objcopy --keep-global-symbol=lastz_main $@.tmp $@
	rm -f $@.tmp
endif
ifneq ($(TARGET),windows) # (lastz runs as a process of its own)
OBJ += $(BUILD)/obj/lastz_all.o
endif

# ---- per-ISA objects -----------------------------------------------------
ifeq ($(ARCH),x86_64)
MM2_SIMD = $(foreach f,extz2 extd2 exts2,$(BUILD)/obj/mm2/ksw2_$(f)_sse41.o $(BUILD)/obj/mm2/ksw2_$(f)_sse2.o) \
           $(BUILD)/obj/mm2/ksw2_dispatch.o $(BUILD)/obj/mm2/ksw2_ll_sse.o
ABPOA_ISAS = sse2 sse41 avx2 avx512bw
ABPOA_SIMD = $(foreach i,$(ABPOA_ISAS),$(BUILD)/obj/abpoa/align_simd_$(i).o) $(BUILD)/obj/abpoa/dispatch_simd.o
flag_sse2 = -msse2 -U__SSE4_1__
flag_sse41 = -msse4.1
flag_avx2 = -mavx2
flag_avx512bw = -mavx512bw
else ifeq ($(ARCH),arm64)
# as minimap2's own arm64 build: its SSE2 code through sse2neon (NEON);
# abPOA's SSE2 code likewise; no CPU dispatch
MM2_SIMD = $(addprefix $(BUILD)/obj/$(V)/minimap2/, ksw2_extz2_sse.o ksw2_extd2_sse.o ksw2_exts2_sse.o ksw2_ll_sse.o)
ABPOA_SIMD = $(BUILD)/obj/$(V)/abPOA/src/abpoa_align_simd.o
$(MM2_SIMD): XFLAGS = -DHAVE_KALLOC
$(ABPOA_SIMD): XFLAGS = -include src/compat/abpoa_rename.h
else
$(error $(MACHINE): only x86-64 and arm64 are set up)
endif
OBJ += $(MM2_SIMD) $(ABPOA_SIMD)

# ---- rules ---------------------------------------------------------------
all: $(BUILD)/icactus$(EXE)

$(BUILD)/icactus$(EXE): $(OBJ)
	$(CC) -o $@ $(OBJ) $(LDFLAGS) $(LDLIBS)

$(BUILD)/obj/%.o: %.c Makefile src/compat/threadio.h
	@mkdir -p $(dir $@)
	$(CC) $(BASEFLAGS) $(INC) $(XFLAGS) -c -o $@ $<

$(BUILD)/obj/mm2/ksw2_%_sse41.o: $(V)/minimap2/ksw2_%_sse.c
	@mkdir -p $(dir $@)
	$(CC) $(BASEFLAGS) -DHAVE_KALLOC -msse4.1 -DKSW_CPU_DISPATCH -c -o $@ $<
$(BUILD)/obj/mm2/ksw2_%_sse2.o: $(V)/minimap2/ksw2_%_sse.c
	@mkdir -p $(dir $@)
	$(CC) $(BASEFLAGS) -DHAVE_KALLOC -msse2 -mno-sse4.1 -DKSW_CPU_DISPATCH -DKSW_SSE2_ONLY -c -o $@ $<
$(BUILD)/obj/mm2/ksw2_dispatch.o: $(V)/minimap2/ksw2_dispatch.c
	@mkdir -p $(dir $@)
	$(CC) $(BASEFLAGS) -DHAVE_KALLOC -msse4.1 -DKSW_CPU_DISPATCH -c -o $@ $<
$(BUILD)/obj/mm2/ksw2_ll_sse.o: $(V)/minimap2/ksw2_ll_sse.c
	@mkdir -p $(dir $@)
	$(CC) $(BASEFLAGS) -DHAVE_KALLOC -msse2 -c -o $@ $<

$(BUILD)/obj/abpoa/align_simd_%.o: $(V)/abPOA/src/abpoa_align_simd.c
	@mkdir -p $(dir $@)
	$(CC) $(BASEFLAGS) $(INC) -include src/compat/abpoa_rename.h -DABPOA_SIMD_DISPATCH $(flag_$*) -c -o $@ $<
$(BUILD)/obj/abpoa/dispatch_simd.o: $(V)/abPOA/src/abpoa_dispatch_simd.c
	@mkdir -p $(dir $@)
	$(CC) $(BASEFLAGS) $(INC) -include src/compat/abpoa_rename.h -DABPOA_SIMD_DISPATCH -c -o $@ $<

# the default config, built into the binary
$(BUILD)/default_config.c: $(V)/cactus/cactus_progressive_config.xml tools/embed.py
	@mkdir -p $(dir $@)
	python3 tools/embed.py icactus_default_config $< > $@
$(BUILD)/obj/default_config.o: $(BUILD)/default_config.c
	$(CC) $(BASEFLAGS) -c -o $@ $<

# ---- WebAssembly (make wasm; needs Emscripten: source ~/emsdk/emsdk_env.sh) --
# The same sources but lastz (a program of its own: no processes in
# WebAssembly), built with ICACTUS_NO_PROCESSES: every step runs in a thread
# of this one program, pairalign takes lastz's place for distant pairs, and
# cactus_consolidated runs one at a time (no OpenMP: its loops run serially).
# SIMD: minimap2's and abPOA's SSE4.1 code, which Emscripten maps to
# WebAssembly SIMD (no CPU dispatch).
#   build-wasm/icactus-node.js  icactus for node, on the real file system:
#                               node build-wasm/icactus-node.js align ...
EMCC    ?= emcc
WBUILD  = build-wasm
WFLAGS  = -std=gnu99 -O2 -g1 -D_GNU_SOURCE -DICACTUS_NO_PROCESSES -pthread -msimd128 -sUSE_ZLIB=1 \
          -Wno-unused-result -w -include src/compat/threadio.h
# a 64 MB stack per job thread, as natively; 2 MB for threads made without
# a size (minimap2's); the runtime's own thread does nothing but proxy (main
# runs on a thread of its own, so it may block)
WLDFLAGS = -pthread -sUSE_ZLIB=1 -sPROXY_TO_PTHREAD -sALLOW_MEMORY_GROWTH=1 -sMAXIMUM_MEMORY=4GB \
           -sSTACK_SIZE=8MB -sDEFAULT_PTHREAD_STACK_SIZE=2MB -sPTHREAD_POOL_SIZE=8 \
           -sMALLOC=mimalloc -sEXIT_RUNTIME=1 -lm
WSRC_C = $(filter-out $(V)/minimap2/ksw2_dispatch.c,$(SRC_C)) \
         $(addprefix $(V)/minimap2/, ksw2_extz2_sse.c ksw2_extd2_sse.c ksw2_exts2_sse.c ksw2_ll_sse.c) \
         $(V)/abPOA/src/abpoa_align_simd.c
WOBJ = $(WSRC_C:%.c=$(WBUILD)/obj/%.o) $(WBUILD)/obj/default_config.o

#   web/icactus.{js,wasm}       the web page's build: a module (createIcactus)
#                               on an in-memory file system; also loads in node
#                               (tests/web_run.mjs)
wasm: $(WBUILD)/icactus-node.js
web: web/icactus.js

$(WBUILD)/icactus-node.js: $(WOBJ)
	$(EMCC) -o $@ $(WOBJ) $(WLDFLAGS) -sENVIRONMENT=node -sNODERAWFS=1

# its thread pool, made before main runs: per job thread, room for its step
# and the threads that step starts (minimap2's), and for the levels' threads
web/icactus.js: $(WOBJ)
	$(EMCC) -o $@ $(WOBJ) $(WLDFLAGS) -sMODULARIZE=1 -sEXPORT_NAME=createIcactus -sINVOKE_RUN=0 \
	    -sFORCE_FILESYSTEM=1 -sEXPORTED_RUNTIME_METHODS=callMain,FS -sENVIRONMENT=web,worker,node \
	    -sPTHREAD_POOL_SIZE='(Module.icactusThreads||4)*2+4' -sINITIAL_MEMORY=64MB

serve: web
	python3 -I tools/serve.py web

$(WBUILD)/obj/%.o: %.c Makefile src/compat/threadio.h
	@mkdir -p $(dir $@)
	$(EMCC) $(WFLAGS) $(INC) $(XFLAGS) -c -o $@ $<
$(WBUILD)/obj/default_config.o: $(BUILD)/default_config.c
	@mkdir -p $(dir $@)
	$(EMCC) $(WFLAGS) -c -o $@ $<

# the per-file flags of the native build, for these objects too
$(WBUILD)/obj/$(V)/cactus/pipeline/cactus_consolidated.o: XFLAGS = -Dmain=cactus_consolidated_main -Dusage=cactus_consolidated_usage
$(WBUILD)/obj/$(V)/paffy/paffy_main.o: XFLAGS = -Dmain=paffy_main -Dusage=paffy_usage
$(WBUILD)/obj/$(V)/paffy/faffy_main.o: XFLAGS = -Dmain=faffy_main -Dusage=faffy_usage
$(WBUILD)/obj/$(V)/cactus/preprocessor/cactus_sanitizeFastaHeaders.o: XFLAGS = -Dmain=sanitize_fasta_headers_main -Dusage=sanitize_usage
$(WBUILD)/obj/$(V)/minimap2/main.o: XFLAGS = -Dmain=minimap2_main
$(SRC_MM2:%.c=$(WBUILD)/obj/%.o): XFLAGS += -DHAVE_KALLOC
$(SRC_ABPOA:%.c=$(WBUILD)/obj/%.o): XFLAGS += -include src/compat/abpoa_rename.h -msse4.1
$(WBUILD)/obj/src/mask.o: XFLAGS = -I$(V)/minimap2
$(WBUILD)/obj/src/pairalign.o: XFLAGS = -I$(V)/minimap2 -O3
$(WBUILD)/obj/src/compat/threadio.o: XFLAGS = -DCC_THREADIO_IMPL
$(addprefix $(WBUILD)/obj/$(V)/minimap2/, ksw2_extz2_sse.o ksw2_extd2_sse.o ksw2_exts2_sse.o): XFLAGS = -DHAVE_KALLOC -msse4.1
$(WBUILD)/obj/$(V)/minimap2/ksw2_ll_sse.o: XFLAGS = -DHAVE_KALLOC -msse2
$(WBUILD)/obj/$(V)/abPOA/src/abpoa_align_simd.o: XFLAGS = -include src/compat/abpoa_rename.h -msse4.1

test: all
	sh tests/run_tests.sh

clean:
	rm -rf $(BUILD) $(WBUILD) web/icactus.js web/icactus.wasm tests/out

.PHONY: all clean test wasm web serve
