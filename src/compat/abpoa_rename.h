/* Forced into every abPOA file (-include): abPOA and minimap2 both carry
 * klib's kalloc, with the same global names; give abPOA's copy its own. */
#define km_init2  abpoa_km_init2
#define km_init   abpoa_km_init
#define km_destroy abpoa_km_destroy
#define kfree     abpoa_kfree
#define kmalloc   abpoa_kmalloc
#define kcalloc   abpoa_kcalloc
#define krealloc  abpoa_krealloc
#define km_stat   abpoa_km_stat
#define km_stat_print abpoa_km_stat_print
