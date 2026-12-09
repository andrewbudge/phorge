#ifndef PHORGE_C_H
#define PHORGE_C_H

#include <stddef.h>
#include <stdint.h>
#include <sys/types.h>

typedef struct {
    char *header;
    char *seq;
} Sequence;

typedef struct {
    Sequence *data;
    size_t len;
    size_t cap;
} SequenceList;

typedef struct {
    char **data;
    size_t len;
    size_t cap;
} StringList;

typedef enum {
    TAXON_GROUP_INGROUP = 0,
    TAXON_GROUP_OUTGROUP = 1
} TaxonGroup;

typedef struct {
    char *accession;
    char *taxon_name;
    char *gene_annotation;
    char *source_db;
    uint64_t taxid;
    uint64_t length;
    uint64_t query_taxid;
    int refseq;
    int taxonomic_outlier;
    TaxonGroup taxon_group;
} Accession;

typedef struct {
    Accession *data;
    size_t len;
    size_t cap;
} AccessionList;

/* Human-readable detail for the most recent failure, valid until next call. */
const char *phorge_last_error(void);

/* Transparent text input: plain, gzip and zstd streams are all decompressed
   on the fly. text_input_open() / text_input_stdin() sniff the compression
   from the leading magic bytes (gzip: 1f 8b, zstd: 28 b5 2f fd, plus zstd
   skippable frames); anything else is treated as plain text. */
typedef enum {
    TEXT_INPUT_PLAIN = 0,
    TEXT_INPUT_GZIP,
    TEXT_INPUT_ZSTD
} TextInputKind;

typedef struct {
    void *stream;   /* FILE*, or an opaque gzip/zstd decoder state */
    TextInputKind kind;
    /* Sniffed leading bytes not yet consumed, for the plain path only:
       compressed streams get them fed to their decoder instead. */
    unsigned char pending[4];
    size_t pending_len;
    size_t pending_pos;
    /* Decompressed/raw bytes fetched from the source but not yet handed to
       a caller (a chunk usually spans several lines). Allocated lazily. */
    unsigned char *hold;
    size_t hold_len;
    size_t hold_pos;
    size_t hold_cap;
    int error;      /* set when a read fails; see text_input_error() */
} TextInput;

/* 0 on success, -1 on failure (see phorge_last_error). */
int text_input_open(const char *path, TextInput *in);
/* Sniffs stdin the same way, accepting plain, gzip or zstd data. */
int text_input_stdin(TextInput *in);
/* getline()-compatible: returns line length including '\n', or -1. */
ssize_t text_input_read_line(TextInput *in, char **line, size_t *cap);
int text_input_error(TextInput *in);
void text_input_close(TextInput *in);

/* Returns 0 on success, -1 on failure (see phorge_last_error). */
int parse_fasta(const char *filename, int validate_equal, SequenceList *out, size_t *out_length);
/* Takes ownership of both strings. */
int sequence_list_push(SequenceList *list, char *header, char *seq);
void sequence_list_free(SequenceList *list);

int is_dna(const SequenceList *sequences);
/* Caller frees the returned malloc'd string. */
char *reverse_complement(const char *seq);

int load_taxa_list(const char *filename, StringList *out);
void string_list_free(StringList *list);

int read_query_tsv(const char *path, AccessionList *out);
void accession_list_free(AccessionList *list);
/* Caller frees the returned malloc'd string. */
char *render_query_tsv(const AccessionList *records);

/* CLI helpers. */
int phorge_is_missing_char(unsigned char c);
char *phorge_basename_dup(const char *path);

#endif /* PHORGE_C_H */
