/*
 * Cactus config (XML) reader: replaces upstream's libxml2-based
 * api/impl/cactus_params_parser.c. See cactus_params_parser.h.
 *
 * Handles what the Cactus configs use: elements, attributes in single or
 * double quotes, comments, the XML declaration, character references and the
 * five predefined entities. Text content is ignored.
 */
#include <assert.h>
#include <ctype.h>
#include <inttypes.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>

#include "sonLib.h"
#include "cactus_params_parser.h"

extern const char icactus_default_config[]; /* generated: build/default_config.c */

typedef struct {
    char *name, *value;
} XmlAttr;

struct XmlNode {
    char *name;
    XmlAttr *attrs;
    int64_t n_attrs;
    XmlNode *parent, *first_child, *last_child, *next;
};

/* ------------------------------------------------------------------ */
/* nodes                                                               */

static XmlNode *node_new(const char *name, XmlNode *parent) {
    XmlNode *n = st_calloc(1, sizeof(XmlNode));
    n->name = stString_copy(name);
    n->parent = parent;
    if (parent != NULL) {
        if (parent->last_child) parent->last_child->next = n;
        else parent->first_child = n;
        parent->last_child = n;
    }
    return n;
}

static void node_free(XmlNode *n) {
    while (n != NULL) {
        XmlNode *next = n->next;
        node_free(n->first_child);
        for (int64_t i = 0; i < n->n_attrs; i++) {
            free(n->attrs[i].name);
            free(n->attrs[i].value);
        }
        free(n->attrs);
        free(n->name);
        free(n);
        n = next;
    }
}

static XmlNode *node_copy(XmlNode *n, XmlNode *parent) {
    XmlNode *c = node_new(n->name, parent);
    for (int64_t i = 0; i < n->n_attrs; i++) xmlNode_set_attr(c, n->attrs[i].name, n->attrs[i].value);
    for (XmlNode *k = n->first_child; k != NULL; k = k->next) node_copy(k, c);
    return c;
}

const char *xmlNode_name(XmlNode *n) { return n->name; }

const char *xmlNode_attr(XmlNode *n, const char *name) {
    for (int64_t i = 0; i < n->n_attrs; i++)
        if (strcmp(n->attrs[i].name, name) == 0) return n->attrs[i].value;
    return NULL;
}

void xmlNode_set_attr(XmlNode *n, const char *name, const char *value) {
    for (int64_t i = 0; i < n->n_attrs; i++) {
        if (strcmp(n->attrs[i].name, name) == 0) {
            free(n->attrs[i].value);
            n->attrs[i].value = stString_copy(value);
            return;
        }
    }
    n->attrs = st_realloc(n->attrs, (n->n_attrs + 1) * sizeof(XmlAttr));
    n->attrs[n->n_attrs].name = stString_copy(name);
    n->attrs[n->n_attrs].value = stString_copy(value);
    n->n_attrs++;
}

XmlNode *xmlNode_child(XmlNode *n, const char *name) {
    for (XmlNode *c = n->first_child; c != NULL; c = c->next)
        if (strcmp(c->name, name) == 0) return c;
    return NULL;
}

XmlNode *xmlNode_next(XmlNode *n, const char *name) {
    for (XmlNode *c = n->next; c != NULL; c = c->next)
        if (strcmp(c->name, name) == 0) return c;
    return NULL;
}

/* ------------------------------------------------------------------ */
/* parser                                                              */

typedef struct {
    const char *s, *what;
    int64_t line;
} Parser;

static void perr(Parser *p, const char *msg) {
    st_errAbort("ERROR: Cactus XML params %s, line %" PRIi64 ": %s", p->what, p->line, msg);
}

static void advance(Parser *p, int64_t n) {
    for (int64_t i = 0; i < n && *p->s; i++, p->s++)
        if (*p->s == '\n') p->line++;
}

static void skip_ws(Parser *p) {
    while (*p->s && isspace((unsigned char)*p->s)) advance(p, 1);
}

static bool skip_past(Parser *p, const char *end) {
    const char *e = strstr(p->s, end);
    if (e == NULL) return false;
    advance(p, e - p->s + strlen(end));
    return true;
}

static char *parse_name(Parser *p) {
    const char *b = p->s;
    while (*p->s && (isalnum((unsigned char)*p->s) || strchr("_-.:", *p->s))) p->s++;
    if (p->s == b) perr(p, "expected a name");
    return stString_getSubString(b, 0, p->s - b);
}

static void append_utf8(char **o, unsigned long c) {
    char *w = *o;
    if (c < 0x80) *w++ = (char)c;
    else if (c < 0x800) { *w++ = (char)(0xC0 | (c >> 6)); *w++ = (char)(0x80 | (c & 0x3F)); }
    else if (c < 0x10000) { *w++ = (char)(0xE0 | (c >> 12)); *w++ = (char)(0x80 | ((c >> 6) & 0x3F)); *w++ = (char)(0x80 | (c & 0x3F)); }
    else { *w++ = (char)(0xF0 | (c >> 18)); *w++ = (char)(0x80 | ((c >> 12) & 0x3F)); *w++ = (char)(0x80 | ((c >> 6) & 0x3F)); *w++ = (char)(0x80 | (c & 0x3F)); }
    *o = w;
}

/* decode entities in [b, e); the result is never longer than the input */
static char *decode(Parser *p, const char *b, const char *e) {
    char *out = st_malloc(e - b + 1), *w = out;
    while (b < e) {
        if (*b != '&') { *w++ = *b++; continue; }
        const char *semi = memchr(b, ';', e - b);
        if (semi == NULL) perr(p, "unterminated entity");
        int64_t len = semi - b - 1;
        const char *ent = b + 1;
        if (len == 2 && strncmp(ent, "lt", 2) == 0) *w++ = '<';
        else if (len == 2 && strncmp(ent, "gt", 2) == 0) *w++ = '>';
        else if (len == 3 && strncmp(ent, "amp", 3) == 0) *w++ = '&';
        else if (len == 4 && strncmp(ent, "quot", 4) == 0) *w++ = '"';
        else if (len == 4 && strncmp(ent, "apos", 4) == 0) *w++ = '\'';
        else if (len > 1 && ent[0] == '#') {
            unsigned long c = ent[1] == 'x' ? strtoul(ent + 2, NULL, 16) : strtoul(ent + 1, NULL, 10);
            append_utf8(&w, c);
        } else perr(p, "unknown entity");
        b = semi + 1;
    }
    *w = '\0';
    return out;
}

static XmlNode *parse_document(Parser *p) {
    XmlNode *root = NULL, *cur = NULL;
    for (;;) {
        const char *lt = strchr(p->s, '<');
        if (lt == NULL) break;
        advance(p, lt - p->s); // text content is ignored
        if (strncmp(p->s, "<!--", 4) == 0) {
            if (!skip_past(p, "-->")) perr(p, "unterminated comment");
        } else if (strncmp(p->s, "<?", 2) == 0) {
            if (!skip_past(p, "?>")) perr(p, "unterminated processing instruction");
        } else if (strncmp(p->s, "<![CDATA[", 9) == 0) {
            if (!skip_past(p, "]]>")) perr(p, "unterminated CDATA");
        } else if (strncmp(p->s, "<!", 2) == 0) {
            if (!skip_past(p, ">")) perr(p, "unterminated declaration");
        } else if (p->s[1] == '/') {
            advance(p, 2);
            char *name = parse_name(p);
            if (cur == NULL || strcmp(name, cur->name) != 0) perr(p, "mismatched end tag");
            free(name);
            skip_ws(p);
            if (*p->s != '>') perr(p, "expected '>'");
            advance(p, 1);
            cur = cur->parent;
        } else {
            advance(p, 1);
            char *name = parse_name(p);
            if (cur == NULL && root != NULL) perr(p, "more than one root element");
            XmlNode *n = node_new(name, cur);
            free(name);
            if (root == NULL) root = n;
            for (;;) {
                skip_ws(p);
                if (*p->s == '/' && p->s[1] == '>') { advance(p, 2); break; } // empty element
                if (*p->s == '>') { advance(p, 1); cur = n; break; }
                char *aname = parse_name(p);
                skip_ws(p);
                if (*p->s != '=') perr(p, "expected '=' after attribute name");
                advance(p, 1);
                skip_ws(p);
                char q = *p->s;
                if (q != '"' && q != '\'') perr(p, "expected a quoted attribute value");
                advance(p, 1);
                const char *e = strchr(p->s, q);
                if (e == NULL) perr(p, "unterminated attribute value");
                char *v = decode(p, p->s, e);
                xmlNode_set_attr(n, aname, v);
                free(aname);
                free(v);
                advance(p, e - p->s + 1);
            }
        }
    }
    if (root == NULL) perr(p, "no root element");
    if (cur != NULL) perr(p, "unclosed element");
    return root;
}

/* ------------------------------------------------------------------ */
/* the Cactus API                                                      */

CactusParams *cactusParams_load_string(const char *text, const char *what) {
    Parser p = { text, what, 1 };
    XmlNode *root = parse_document(&p);
    if (strcmp(root->name, "cactusWorkflowConfig") != 0) {
        fprintf(stderr, "ERROR: Cactus XML params %s: root node != cactusWorkflowConfig\n", what);
        node_free(root);
        return NULL;
    }
    CactusParams *params = st_calloc(1, sizeof(CactusParams));
    params->root = params->cur = root;
    return params;
}

CactusParams *cactusParams_load(char *file_name) {
    FILE *fh = fopen(file_name, "rb");
    if (fh == NULL) {
        fprintf(stderr, "ERROR: Cactus XML params file: %s not parsed successfully. \n", file_name);
        return NULL;
    }
    fseek(fh, 0, SEEK_END);
    long size = ftell(fh);
    fseek(fh, 0, SEEK_SET);
    char *text = st_malloc(size + 1);
    size_t got = fread(text, 1, size, fh);
    text[got] = '\0';
    fclose(fh);
    CactusParams *params = cactusParams_load_string(text, file_name);
    free(text);
    return params;
}

CactusParams *cactusParams_load_default(void) {
    return cactusParams_load_string(icactus_default_config, "(built-in default)");
}

CactusParams *cactusParams_copy(CactusParams *p) {
    CactusParams *c = st_calloc(1, sizeof(CactusParams));
    c->root = c->cur = node_copy(p->root, NULL);
    return c;
}

void cactusParams_destruct(CactusParams *p) {
    node_free(p->root);
    free(p);
}

static XmlNode *get_descendant_node(XmlNode *cur, int num, va_list *args) {
    va_list args2;
    va_copy(args2, *args);
    for (int64_t i = 0; i < num && cur != NULL; i++) {
        const char *node_name = va_arg(args2, char *);
        cur = xmlNode_child(cur, node_name);
        if (cur == NULL) fprintf(stderr, "ERROR: Cactus XML param node name %s not found\n", node_name);
    }
    va_end(args2);
    return cur;
}

XmlNode *cactusParams_node(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    XmlNode *cur = p->cur;
    for (int64_t i = 0; i < num && cur != NULL; i++) cur = xmlNode_child(cur, va_arg(args, char *));
    va_end(args);
    return cur;
}

void cactusParams_set_root(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    p->cur = get_descendant_node(p->root, num, &args);
    va_end(args);
}

/* the attribute named by the last of num names, on the element named by the others */
static const char *get_attr(CactusParams *p, int num, va_list *args, bool must) {
    va_list args2;
    va_copy(args2, *args);
    XmlNode *c = p->cur;
    const char *name = NULL;
    for (int64_t i = 0; i < num - 1 && c != NULL; i++) {
        name = va_arg(args2, char *);
        c = xmlNode_child(c, name);
    }
    if (c == NULL) {
        va_end(args2);
        if (must) st_errAbort("ERROR: Cactus XML param node name %s not found", name);
        return NULL;
    }
    const char *attribute_name = va_arg(args2, char *);
    va_end(args2);
    const char *v = xmlNode_attr(c, attribute_name);
    if (v == NULL && must) st_errAbort("ERROR: Failed to get attribute: %s from cactus XML", attribute_name);
    return v;
}

bool cactusParams_has(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    const char *v = get_attr(p, num, &args, false);
    va_end(args);
    return v != NULL;
}

char *cactusParams_get_string(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    char *v = stString_copy(get_attr(p, num, &args, true));
    va_end(args);
    return v;
}

int64_t cactusParams_get_int(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    const char *c = get_attr(p, num, &args, true);
    va_end(args);
    int64_t j;
    if (sscanf(c, "%" SCNi64, &j) != 1) st_errAbort("ERROR: Cactus XML param: '%s' is not an integer", c);
    return j;
}

int64_t *cactusParams_get_ints(CactusParams *p, int64_t *length, int num, ...) {
    va_list args;
    va_start(args, num);
    const char *c = get_attr(p, num, &args, true);
    va_end(args);
    stList *l = stString_split(c);
    *length = stList_length(l);
    int64_t *ints = st_malloc(sizeof(int64_t) * (*length > 0 ? *length : 1));
    for (int64_t i = 0; i < *length; i++) {
        if (sscanf(stList_get(l, i), "%" SCNi64, &ints[i]) != 1)
            st_errAbort("ERROR: Cactus XML param: '%s' is not an integer", (char *)stList_get(l, i));
    }
    stList_destruct(l);
    return ints;
}

double cactusParams_get_float(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    const char *c = get_attr(p, num, &args, true);
    va_end(args);
    float j; // upstream reads a float, then widens it
    if (sscanf(c, "%f", &j) != 1) st_errAbort("ERROR: Cactus XML param: '%s' is not a number", c);
    return j;
}

void cactusParams_set_string(CactusParams *p, int num, ...) {
    va_list args;
    va_start(args, num);
    XmlNode *c = p->root;
    for (int64_t i = 0; i < num - 1; i++) {
        const char *name = va_arg(args, char *);
        XmlNode *k = xmlNode_child(c, name);
        c = k != NULL ? k : node_new(name, c);
    }
    const char *attribute_name = va_arg(args, char *);
    const char *value = va_arg(args, char *);
    va_end(args);
    xmlNode_set_attr(c, attribute_name, value);
}

static void write_escaped(FILE *fh, const char *s) {
    for (; *s; s++) {
        switch (*s) {
        case '<': fputs("&lt;", fh); break;
        case '>': fputs("&gt;", fh); break;
        case '&': fputs("&amp;", fh); break;
        case '"': fputs("&quot;", fh); break;
        case '\n': fputs("&#10;", fh); break;
        default: fputc(*s, fh);
        }
    }
}

static void write_node(XmlNode *n, FILE *fh, int depth) {
    fprintf(fh, "%*s<%s", 2 * depth, "", n->name);
    for (int64_t i = 0; i < n->n_attrs; i++) {
        fprintf(fh, " %s=\"", n->attrs[i].name);
        write_escaped(fh, n->attrs[i].value);
        fputc('"', fh);
    }
    if (n->first_child == NULL) {
        fputs("/>\n", fh);
        return;
    }
    fputs(">\n", fh);
    for (XmlNode *c = n->first_child; c != NULL; c = c->next) write_node(c, fh, depth + 1);
    fprintf(fh, "%*s</%s>\n", 2 * depth, "", n->name);
}

void cactusParams_write(CactusParams *p, FILE *fh) {
    fputs("<?xml version=\"1.0\"?>\n", fh);
    write_node(p->root, fh, 0);
}
