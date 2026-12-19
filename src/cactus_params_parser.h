/*
 * icactus replacement for Cactus's api/inc/cactus_params_parser.h.
 *
 * Same functions as upstream (which wraps libxml2), over a small built-in XML
 * reader, plus functions to load the config from memory and to change it,
 * which the driver needs in place of the Python code that edits the config
 * before calling cactus_consolidated.
 */
#ifndef ST_CACTUS_PARAMS_PARSER_H_
#define ST_CACTUS_PARAMS_PARSER_H_

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>

typedef struct XmlNode XmlNode;

typedef struct _cactusParams {
    XmlNode *root; // <cactusWorkflowConfig>
    XmlNode *cur;  // node that lookups start from (cactusParams_set_root)
} CactusParams;

void cactusParams_destruct(CactusParams *p);

CactusParams *cactusParams_load(char *file_name);

void cactusParams_set_root(CactusParams *p, int num, ...);

bool cactusParams_has(CactusParams *p, int, ...);

char *cactusParams_get_string(CactusParams *p, int, ...);

int64_t cactusParams_get_int(CactusParams *p, int, ...);

double cactusParams_get_float(CactusParams *p, int, ...);

int64_t *cactusParams_get_ints(CactusParams *p, int64_t *length, int, ...);

/* icactus additions */

/* Parse a config held in memory (text is copied). NULL on a parse error. */
CactusParams *cactusParams_load_string(const char *text, const char *what);

/* The built-in default config (upstream's cactus_progressive_config.xml). */
CactusParams *cactusParams_load_default(void);

/* Deep copy, so a level can change its own copy of the config. */
CactusParams *cactusParams_copy(CactusParams *p);

/* Set an attribute: path of num-1 element names from the root (cur is
 * ignored), then the attribute name, then the value (a char *). Elements on
 * the path are created if missing. */
void cactusParams_set_string(CactusParams *p, int num, ...);

/* Write as XML (comments are not kept). */
void cactusParams_write(CactusParams *p, FILE *fh);

/* Element access for driver code that walks lists of elements. */
XmlNode *cactusParams_node(CactusParams *p, int num, ...); /* element path from cur; NULL if missing */
XmlNode *xmlNode_child(XmlNode *n, const char *name);        /* first child element with this name */
XmlNode *xmlNode_next(XmlNode *n, const char *name);         /* next sibling element with this name */
const char *xmlNode_name(XmlNode *n);
const char *xmlNode_attr(XmlNode *n, const char *name);      /* NULL if missing */
void xmlNode_set_attr(XmlNode *n, const char *name, const char *value);

#endif /* ST_CACTUS_PARAMS_PARSER_H_ */
