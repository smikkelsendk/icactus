/*
 * Cactus's reference/hal code still has paths that read records from a
 * sonLib key-value database (stKVDatabase); cactus_consolidated only uses the
 * in-memory "NoDb" versions. icactus does not build the database layer, and
 * these stand-ins abort if one of those paths is ever reached.
 */
#include <stdio.h>
#include <stdlib.h>
#include "sonLib.h"

const char *ST_KV_DATABASE_EXCEPTION_ID = "ST_KV_DATABASE_EXCEPTION";

static void no_db(const char *fn) {
    fprintf(stderr, "icactus: internal error: %s called (no key-value database in this build)\n", fn);
    abort();
}

stList *stKVDatabase_bulkGetRecords(stKVDatabase *db, stList *keys) { (void)db; (void)keys; no_db(__func__); return NULL; }
void stKVDatabase_bulkRemoveRecords(stKVDatabase *db, stList *keys) { (void)db; (void)keys; no_db(__func__); }
void stKVDatabase_bulkSetRecords(stKVDatabase *db, stList *recs) { (void)db; (void)recs; no_db(__func__); }
void *stKVDatabaseBulkResult_getRecord(stKVDatabaseBulkResult *r, int64_t *size) { (void)r; (void)size; no_db(__func__); return NULL; }
void stKVDatabaseBulkResult_destruct(stKVDatabaseBulkResult *r) { (void)r; no_db(__func__); }
stKVDatabaseBulkRequest *stKVDatabaseBulkRequest_constructInsertRequest(int64_t key, const void *value, int64_t sizeOfRecord) {
    (void)key; (void)value; (void)sizeOfRecord; no_db(__func__); return NULL;
}
void stKVDatabaseBulkRequest_destruct(stKVDatabaseBulkRequest *r) { (void)r; no_db(__func__); }
