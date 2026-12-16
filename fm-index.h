#ifndef RB3_FM_INDEX_H
#define RB3_FM_INDEX_H

#include <stdint.h>
#include <string.h>
#include "rb3priv.h"
#include "rld0.h"
#include "mrope.h"
#include "io.h"

#ifdef __cplusplus
extern "C" {
#endif

#define RB3_ASIZE 6

typedef enum { RB3_PLAIN, RB3_FMD, RB3_FMR, RB3_TREE, RB3_BRE } rb3_fmt_t;

#define RB3_LOAD_MMAP  0x1
#define RB3_LOAD_SSA   0x2
#define RB3_LOAD_SID   0x4
#define RB3_LOAD_ALL   (RB3_LOAD_SSA|RB3_LOAD_SID)

typedef struct {
	int64_t x[2]; // 0: start of the interval, backward; 1: forward
	int64_t size;
	int64_t info;
} rb3_sai_t;

typedef struct {
	int32_t ms; // for each ssa[i], the lower ms bits keep the sequence ID in [0,m); the higher bits keep the offset of on sequence
	int32_t ss; // sample one SA per 1<<ss entries on average
	int64_t m, n_ssa; // m: number of sequences/sentinels; n_ssa: size of the ssa[] array below
	uint64_t *r2i; // rank -> index, of size m; when you reach a sentinel via backward search, r2i[] tells you the sequence ID in [0,m)
	uint64_t *ssa; // sampled suffix array; of size n_ssa
	// set only when the .ssa is mapped (rb3_ssa_map()), and r2i and ssa are then
	// NULL: both arrays as they are in the file, 4 bytes past an 8-byte boundary
	const uint8_t *r2i_m, *ssa_m;
	void *map;
	size_t map_len;
} rb3_ssa_t;

// r2i[i] and ssa[i], wherever they are; memcpy() reads an unaligned entry of a
// mapped .ssa, and compiles to one load on arm64 and x86-64
static inline uint64_t rb3_ssa_r2i(const rb3_ssa_t *sa, int64_t i)
{
	uint64_t x;
	if (sa->map == 0) return sa->r2i[i];
	memcpy(&x, sa->r2i_m + (i << 3), 8);
	return x;
}

static inline uint64_t rb3_ssa_val(const rb3_ssa_t *sa, int64_t i)
{
	uint64_t x;
	if (sa->map == 0) return sa->ssa[i];
	memcpy(&x, sa->ssa_m + (i << 3), 8);
	return x;
}

typedef struct {
	int64_t sid, pos;
} rb3_pos_t;

typedef struct {
	int32_t is_fmd;
	rld_t *e;
	mrope_t *r;
	rb3_ssa_t *ssa;
	rb3_sid_t *sid;
	int64_t acc[RB3_ASIZE+1];
} rb3_fmi_t;

typedef struct { size_t n, m; rb3_sai_t *a; } rb3_sai_v;

rld_t *rb3_enc_plain2rld(int64_t len, const uint8_t *bwt, int cbits);
rld_t *rb3_enc_fmr2fmd(mrope_t *r, int cbits, int is_free);
mrope_t *rb3_enc_plain2fmr(int64_t len, const uint8_t *bwt, int max_nodes, int block_len, int32_t n_threads);
mrope_t *rb3_enc_fmd2fmr(rld_t *e, int max_nodes, int block_len, int is_free);

void *rb3_r2cache_init(void *km, int32_t max);
void rb3_r2cache_destroy(void *rc_);
void rb3_fmi_rank2a_cached(const rb3_fmi_t *fmi, void *rc_, int64_t k, int64_t l, int64_t ok[6], int64_t ol[6]);
void rb3_fmd_extend_cached(const rb3_fmi_t *f, void *rc, const rb3_sai_t *ik, rb3_sai_t ok[RB3_ASIZE], int is_back);

void rb3_mg_rank(const rb3_fmi_t *fa, const rb3_fmi_t *fb, int64_t *rb, int n_threads);
void rb3_mg_rank_plain(const rb3_fmi_t *fa, int64_t len, const uint8_t *seq, int64_t *rb, int64_t acc[RB3_ASIZE+1], int n_threads);
void rb3_fmi_merge(mrope_t *r, rb3_fmi_t *fb, int n_threads, int free_fb);
void rb3_fmi_merge_plain(mrope_t *r, int64_t len, const uint8_t *seq, int n_threads);

// Options for merging a batch into a rope (build); none changes the output.
#define RB3_MG_LONGEST 0x1 // walk the batch's longest sequences first in the rank step
#define RB3_MG_REBUILD 0x2 // insert by rebuilding each letter's rope on all threads, not one thread per letter
extern int rb3_mg_flags;   // RB3_MG_* bits
extern int rb3_mg_walks;   // rank walks per thread, interleaved to overlap memory reads; 1 as r285
// merge -F interleaves in this many waves, each holding its share of the merged runs at once (8 bytes a run);
// 0 (the default) picks a wave per 2^RB3_MG_WAVE_SHIFT symbols of the output, at most RB3_MG_MAX_WAVES; 1 as before
#ifndef RB3_MG_WAVE_SHIFT
#define RB3_MG_WAVE_SHIFT 32 // a test build may set less, to run small merges in waves by default
#endif
#define RB3_MG_MAX_WAVES  64
extern int rb3_mg_waves;
// lens[i]: the length of sequence i in the batch, the input order of its sentinels
void rb3_mg_rank_plain2(const rb3_fmi_t *fa, int64_t len, const uint8_t *seq, int64_t *rb, int64_t acc[RB3_ASIZE+1], int n_threads,
						const int64_t *lens, int64_t n_lens);
void rb3_fmi_merge_plain2(mrope_t *r, int64_t len, const uint8_t *seq, int n_threads, const int64_t *lens, int64_t n_lens);
// merge an FMD into r as a build merges a batch: the index of rb3_fmi_merge(), with LF read from an array
void rb3_mg_rank_rld(const rb3_fmi_t *fa, const rld_t *eb, int64_t *rb, int64_t acc[RB3_ASIZE+1], int n_threads,
					 const int64_t *lens, int64_t n_lens);
void rb3_fmi_merge_rld(mrope_t *r, rld_t *eb, int n_threads, int free_eb);
// the FMD of ea then eb, with no B+-tree: ranks in ea's FMD, then the runs interleaved on every thread
// lens, if not 0: the length of each of eb's sequences, both strands, for RB3_MG_LONGEST
rld_t *rb3_fmd_merge(rld_t *ea, rld_t *eb, int n_threads, int free_inputs, const int64_t *lens, int64_t n_lens);
rld_t *rb3_fmd_merge2(rld_t *ea, rld_t *eb, int n_threads, int free_inputs, const int64_t *lens, int64_t n_lens, int64_t **rb, int64_t *m_rb);

int64_t rb3_fmi_get_r(const rb3_fmi_t *f);
int64_t rb3_fmi_get_acc(const rb3_fmi_t *fmi, int64_t acc[RB3_ASIZE+1]);
int64_t rb3_fmi_retrieve(const rb3_fmi_t *f, int64_t k, kstring_t *s);
void rb3_fmd_extend(const rb3_fmi_t *f, const rb3_sai_t *ik, rb3_sai_t ok[RB3_ASIZE], int is_back);
int64_t rb3_fmd_smem(void *km, const rb3_fmi_t *f, int64_t len, const uint8_t *q, rb3_sai_v *mem, int64_t min_occ, int64_t min_len);
int64_t rb3_fmd_smem_TG(void *km, const rb3_fmi_t *f, int64_t len, const uint8_t *q, rb3_sai_v *mem, int64_t min_occ, int64_t min_len);
int32_t rb3_fmd_smem_present(const rb3_fmi_t *f, int64_t len, const uint8_t *q, int64_t min_len);

int64_t rb3_ssa(const rb3_fmi_t *f, const rb3_ssa_t *sa, int64_t k, int64_t *si);
int64_t rb3_ssa_multi(void *km, const rb3_fmi_t *f, const rb3_ssa_t *ssa, int64_t lo, int64_t hi, int64_t max_sa, rb3_pos_t *sa);
void rb3_ssa_destroy(rb3_ssa_t *sa);
int rb3_ssa_dump(const rb3_ssa_t *sa, const char *fn);
rb3_ssa_t *rb3_ssa_restore(const char *fn);
rb3_ssa_t *rb3_ssa_map(const char *fn);
rb3_ssa_t *rb3_ssa_gen(const rb3_fmi_t *f, int ssa_shift, int n_threads);
// the part of the .ssa that the walks from sentinels [beg, end) write; parts join with rb3_ssa_or()
rb3_ssa_t *rb3_ssa_gen2(const rb3_fmi_t *f, int ssa_shift, int n_threads, int64_t beg, int64_t end);
int rb3_ssa_or(rb3_ssa_t *sa, const rb3_ssa_t *b);

int rb3_fmi_load_all(rb3_fmi_t *f, const char *fn, int32_t load_flag);

static inline int rb3_comp(int c)
{
	return c >= 1 && c <= 4? 5 - c : c;
}

static inline void rb3_fmd_set_intv(const rb3_fmi_t *f, int c, rb3_sai_t *ik)
{
	ik->x[0] = f->acc[c], ik->size = f->acc[c+1] - f->acc[c], ik->x[1] = f->acc[rb3_comp(c)], ik->info = 0;
}

static inline void rb3_fmi_init(rb3_fmi_t *f, rld_t *e, mrope_t *r)
{
	if (e) f->is_fmd = 1, f->e = e, f->r = 0;
	else f->is_fmd = 0, f->e = 0, f->r = r;
	f->ssa = 0;
	rb3_fmi_get_acc(f, f->acc);
}

static inline void rb3_fmi_rank2a(const rb3_fmi_t *fmi, int64_t k, int64_t l, int64_t *ok, int64_t *ol)
{
	if (fmi->is_fmd) rld_rank2a(fmi->e, k, l, (uint64_t*)ok, (uint64_t*)ol);
	else mr_rank2a(fmi->r, k, l, ok, ol);
}

static inline int rb3_fmi_rank1a(const rb3_fmi_t *fmi, int64_t k, int64_t *ok)
{
	return fmi->is_fmd? rld_rank1a(fmi->e, k, (uint64_t*)ok) : mr_rank1a(fmi->r, k, ok);
}

static inline void rb3_fmi_free(rb3_fmi_t *fmi)
{
	if (fmi->is_fmd) rld_destroy(fmi->e);
	else mr_destroy(fmi->r);
	if (fmi->ssa) rb3_ssa_destroy(fmi->ssa);
	if (fmi->sid) rb3_sid_destroy(fmi->sid);
	fmi->e = 0, fmi->r = 0, fmi->ssa = 0;
}

static inline void rb3_fmi_restore(rb3_fmi_t *fmi, const char *fn, int use_mmap)
{
	fmi->r = 0, fmi->e = 0, fmi->ssa = 0, fmi->sid = 0;
	fmi->e = use_mmap? rld_restore_mmap(fn) : rld_restore(fn);
	if (fmi->e == 0) {
		fmi->r = mr_restore_file(fn);
		fmi->is_fmd = 0;
	} else fmi->is_fmd = 1;
	if (fmi->e == 0 && fmi->r == 0) return;
	rb3_fmi_get_acc(fmi, fmi->acc);
}

static inline int rb3_fmi_is_symmetric(const rb3_fmi_t *f)
{
	return ((f->acc[1]&1) == 0 && f->acc[2] - f->acc[1] == f->acc[5] - f->acc[4] && f->acc[3] - f->acc[2] == f->acc[4] - f->acc[3]);
}

static inline int64_t rb3_fmi_extend1(const rb3_fmi_t *f, int64_t *k, int64_t *l, int c)
{
	int64_t tk[RB3_ASIZE], tl[RB3_ASIZE];
	rb3_fmi_rank2a(f, *k, *l, tk, tl);
	*k = f->acc[c] + tk[c];
	*l = f->acc[c] + tl[c];
	return *l - *k;
}

#ifdef __cplusplus
}
#endif

#endif
