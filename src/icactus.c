/*
 * icactus: Progressive Cactus as one program.
 *
 * Multi-call entry point. Besides the aligner itself, the upstream programs it
 * is built from are available as subcommands, or under their own names
 * through a link to this binary (busybox style), so that upstream's own
 * pipeline can be run on top of them for testing:
 *
 *   icactus cactus_consolidated ...    (link name: cactus_consolidated)
 *   icactus paffy <command> ...        (link name: paffy)
 *   icactus faffy <command> ...        (link name: faffy)
 *   icactus cactus_sanitizeFastaHeaders ...
 *   icactus minimap2 ...               (link name: minimap2)
 *   icactus lastz ...                  (link name: lastz)
 */
#include <stdio.h>
#include <string.h>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

#define ICACTUS_VERSION "v1.1.0 (based on Progressive Cactus 4.0.0)"

int cactus_consolidated_main(int argc, char *argv[]);
int paffy_main(int argc, char *argv[]);
int minimap2_main(int argc, char *argv[]);
#ifndef ICACTUS_NO_PROCESSES // the WebAssembly build: no lastz (it runs as a process)
int lastz_main(int argc, char *argv[]);
#endif
int icactus_align_main(int argc, char *argv[]);
int c2h2maf_main(int argc, char *argv[]);
int faffy_main(int argc, char *argv[]);
int sanitize_fasta_headers_main(int argc, char *argv[]);
int outgroups_main(int argc, char *argv[]);
int mask_main(int argc, char *argv[]);
int fit_minimap2_main(int argc, char *argv[]);
int pairalign_main(int argc, char *argv[]);
int guidetree_main(int argc, char *argv[]);

typedef struct {
    const char *name;
    int (*fn)(int, char **);
    const char *help;
} Command;

static const Command commands[] = {
    { "align", icactus_align_main, "align genomes (the default command)" },
    { "cactus_consolidated", cactus_consolidated_main, "upstream cactus_consolidated (one tree level)" },
    { "paffy", paffy_main, "upstream paffy (PAF tools)" },
    { "faffy", faffy_main, "upstream faffy (FASTA tools)" },
    { "cactus_sanitizeFastaHeaders", sanitize_fasta_headers_main, "upstream FASTA header rules" },
    { "minimap2", minimap2_main, "minimap2" },
#ifndef ICACTUS_NO_PROCESSES
    { "lastz", lastz_main, "lastz (Cactus's version, with PAF output)" },
#endif
    { "c2h2maf", c2h2maf_main, "compose cactus_consolidated outputs into MAF" },
    { "mask", mask_main, "soft-mask repeats and low-complexity sequence" },
    { "pairalign", pairalign_main, "local alignment as lastz does it, in this process (PAF)" },
    { "fit_minimap2", fit_minimap2_main, "cut minimap2 PAF at long gaps and rescore it as lastz" },
    { "outgroups", outgroups_main, "show the scaled tree and outgroups of a seqfile" },
    { "guidetree", guidetree_main, "a tree for genomes without one (Mash distances, neighbour joining)" },
};
static const int n_commands = sizeof(commands) / sizeof(commands[0]);

static void usage(void) {
    fprintf(stderr, "Usage: icactus [command] [options]\n\nCommands:\n");
    for (int i = 0; i < n_commands; i++) fprintf(stderr, "  %-22s %s\n", commands[i].name, commands[i].help);
    fprintf(stderr, "\nWith no command, 'align' is run. 'icactus <command> --help' for options;\n"
                    "icactus --version for the version.\n");
}

int main(int argc, char *argv[]) {
#ifdef _WIN32
    // files as they are, '\n' not "\r\n": the same output as elsewhere
    _set_fmode(_O_BINARY);
    _setmode(0, _O_BINARY), _setmode(1, _O_BINARY), _setmode(2, _O_BINARY);
#endif
    const char *base = strrchr(argv[0], '/');
#ifdef _WIN32
    if (strrchr(base ? base : argv[0], '\\')) base = strrchr(base ? base : argv[0], '\\');
#endif
    base = base ? base + 1 : argv[0];
    for (int i = 0; i < n_commands; i++) // called through a link named after a command
        if (strcmp(base, commands[i].name) == 0) return commands[i].fn(argc, argv);
    if (argc >= 2) {
        if (strcmp(argv[1], "--version") == 0 || strcmp(argv[1], "version") == 0) {
            printf("icactus %s\n", ICACTUS_VERSION);
            return 0;
        }
        if (strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0 || strcmp(argv[1], "help") == 0) {
            usage();
            return 0;
        }
        for (int i = 0; i < n_commands; i++)
            if (strcmp(argv[1], commands[i].name) == 0) return commands[i].fn(argc - 1, argv + 1);
    }
    return icactus_align_main(argc, argv);
}
