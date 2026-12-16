#include <string.h>
#include <assert.h>
#include "rb3priv.h"
#include "fm-index.h"
#include "rle.h"
#include "kthread.h"
#include "kalloc.h"

/***********************
 * Encoding conversion *
 ***********************/

rld_t *rb3_enc_plain2rld(int64_t len, const uint8_t *bwt, int cbits)
{
	int64_t i, i0;
	rld_t *e;
	rlditr_t ei;
	if (cbits <= 0) cbits = 3;
	e = rld_init(RB3_ASIZE, cbits); // TODO: check alphabet
	rld_itr_init(e, &ei, 0);
	for (i0 = 0, i = 1; i <= len; ++i) {
		if (i == len || bwt[i0] != bwt[i]) {
			rld_enc(e, &ei, i - i0, bwt[i0]);
			i0 = i;
		}
	}
	rld_enc_finish(e, &ei);
	return e;
}

rld_t *rb3_enc_fmr2fmd(mrope_t *r, int cbits, int is_free)
{
	rld_t *e;
	rlditr_t ei;
	mritr_t ri;
	const uint8_t *block;

	if (cbits <= 0) cbits = 3;
	e = rld_init(RB3_ASIZE, cbits);
	mr_itr_first(r, &ri, 1);
	rld_itr_init(e, &ei, 0);
	while ((block = mr_itr_next_block(&ri)) != 0) {
		const uint8_t *q = block + 2, *end = block + 2 + *rle_nptr(block);
		while (q < end) {
			int c = 0;
			int64_t l;
			rle_dec1(q, c, l);
			rld_enc(e, &ei, l, c);
		}
	}
	if (is_free) mr_destroy(r);
	rld_enc_finish(e, &ei);
	return e;
}

mrope_t *rb3_enc_fmd2fmr(rld_t *e, int max_nodes, int block_len, int is_free)
{
	mrope_t *r;
	rlditr_t itr;
	int64_t l, off;
	int c, a;
	rpcache_t cache;

	if (max_nodes <= 0) max_nodes = ROPE_DEF_MAX_NODES;
	if (block_len <= 0) block_len = ROPE_DEF_BLOCK_LEN;
	r = mr_init(max_nodes, block_len, MR_SO_IO);
	memset(&cache, 0, sizeof(rpcache_t));

	rld_itr_init(e, &itr, 0);
	a = 0, off = 0, c = -1;
	while ((l = rld_dec(e, &itr, &c, is_free)) > 0) {
		while (l > 0 && off + l > e->cnt[a+1] && off <= e->cnt[a+1]) {
			int64_t t = e->cnt[a+1] - off;
			if (t > 0) rope_insert_run(r->r[a], off - e->cnt[a], c, t, &cache);
			off += t, l -= t, ++a;
		}
		if (off + l <= e->cnt[a+1]) { // <= is important
			rope_insert_run(r->r[a], off - e->cnt[a], c, l, &cache);
			off += l;
			while (a < RB3_ASIZE && off == e->cnt[a+1]) ++a;
		}
	}
	if (is_free) rld_destroy(e);
	return r;
}

/**********************
 * Parallel plain2fmr *
 **********************/

typedef struct {
	const uint8_t *bwt;
	const int64_t *cnt;
	mrope_t *r;
} p2fmr_aux_t;

static void worker_p2fmr(void *data, long c, int tid)
{
	p2fmr_aux_t *a = (p2fmr_aux_t*)data;
	int64_t i, i0, off;
	rope_t *r = a->r->r[c];
	rpcache_t cache;
	memset(&cache, 0, sizeof(rpcache_t));
	for (i = 0, off = 0; i < c; ++i)
		off += a->cnt[i];
	for (i0 = 0, i = 1; i <= a->cnt[c]; ++i) {
		if (i == a->cnt[c] || a->bwt[off+i0] != a->bwt[off+i]) {
			rope_insert_run(r, i0, a->bwt[off+i0], i - i0, &cache);
			i0 = i;
		}
	}
}

mrope_t *rb3_enc_plain2fmr(int64_t len, const uint8_t *bwt, int max_nodes, int block_len, int32_t n_threads)
{
	p2fmr_aux_t aux;
	int64_t i, cnt[256], c6;
	int32_t c;

	if (max_nodes <= 0) max_nodes = ROPE_DEF_MAX_NODES;
	if (block_len <= 0) block_len = ROPE_DEF_BLOCK_LEN;
	memset(cnt, 0, 256 * sizeof(int64_t));
	for (i = 0; i < len; ++i) ++cnt[bwt[i]];
	for (c = 6, c6 = 0; c < 256; ++c) c6 += cnt[c];
	assert(c6 == 0);

	aux.bwt = bwt, aux.cnt = cnt;
	aux.r = mr_init(max_nodes, block_len, MR_SO_IO);
	if (n_threads > 6) n_threads = 6; // up to 6 threads
	if (n_threads > 1) {
		kt_for(n_threads, worker_p2fmr, &aux, 6);
	} else {
		for (c = 0; c < 6; ++c)
			worker_p2fmr(&aux, c, c);
	}
	return aux.r;
}

/******************************
 * Calculate rank for merging *
 ******************************/

void rb3_mg_rank1(const rb3_fmi_t *fa, const rb3_fmi_t *fb, int64_t *rb, int64_t p)
{
	int64_t ka, kb;
	int c, last_c = 0;
	ka = fa->acc[1], kb = p;
	while (1) {
		int64_t oa[RB3_ASIZE], ob[RB3_ASIZE];
		c = rb3_fmi_rank1a(fb, kb, ob);
		rb[kb] = (ka + kb) << 6 | c << 3 | last_c;
		last_c = c;
		if (c == 0) break;
		kb = fb->acc[c] + ob[c];
		rb3_fmi_rank1a(fa, ka, oa);
		ka = fa->acc[c] + oa[c];
	}
}

void rb3_mg_rank1_plain(const rb3_fmi_t *fa, int64_t *rb, int64_t p)
{
	int64_t ka, kb;
	int c, last_c = 0;
	ka = fa->acc[1], kb = p;
	while (1) {
		int64_t oa[RB3_ASIZE], r = rb[kb] >> 3;
		c = rb[kb] & 7;
		rb[kb] = (ka + kb) << 6 | c << 3 | last_c;
		last_c = c;
		if (c == 0) break;
		kb = r;
		rb3_fmi_rank1a(fa, ka, oa);
		ka = fa->acc[c] + oa[c];
	}
}

typedef struct {
	const rb3_fmi_t *fa, *fb;
	int64_t *rb;
	const int64_t *order; // the walks in this order, or 0 for 0, 1, 2, ...
	int64_t n, n_solo;    // n walks; with w > 1, the first n_solo tasks take one walk each, the rest w each
	int w;                // walks per task
} mgrank_aux_t;

int rb3_mg_flags = 0, rb3_mg_walks = 1;

/* Several walks per task: each round reads every walk's batch entry and
 * finds the rope leaf its rank needs, prefetching both; a second loop then
 * finishes the ranks, so the memory waits of different walks overlap. The
 * walks of a task move in step, so a task takes as long as its longest walk:
 * the first n_threads walks (the longest, with RB3_MG_LONGEST) get a task
 * each, and the rest are grouped only when that leaves at least 4 groups per
 * thread. Few long walks, as in human assemblies, are thus left as they are. */

typedef struct {
	const rpnode_t *v;
	int64_t rest, cx[6], cprev[6];
	int done;
} mgleaf_t;

static inline void mg_leaf_find(const mrope_t *mr, int64_t x, mgleaf_t *s)
{ // the same search as mr_rank2a() with y < x, up to the leaf
	int a, b, o, bl;
	int64_t z = 0, l = 0;
	const char *p;
	memset(s->cprev, 0, 48);
	s->done = 0;
	for (a = 0; a < 6 && z < x; ++a) {
		const int64_t *ca = mr->r[a]->c;
		l = ca[0] + ca[1] + ca[2] + ca[3] + ca[4] + ca[5];
		if (z + l > x) break;
		for (b = 0; b < 6; ++b) s->cprev[b] += ca[b];
		z += l;
	}
	for (; a < 6; ++a) {
		const int64_t *ca = mr->r[a]->c;
		if (ca[0] + ca[1] + ca[2] + ca[3] + ca[4] + ca[5] != 0) break;
	}
	if (a == 6) { // x is at or after the end
		memcpy(s->cx, s->cprev, 48);
		s->done = 1, s->v = 0;
		return;
	}
	s->v = rope_leaf_at(mr->r[a], x - z, s->cx, &s->rest);
	p = (const char*)s->v->p, bl = mr->r[a]->block_len;
	for (o = 0; o < bl; o += 64) __builtin_prefetch(p + o);
}

static inline void mg_leaf_finish(mgleaf_t *s, int64_t *oa)
{
	int b;
	if (s->done) { memcpy(oa, s->cx, 48); return; }
	rle_rank1a((const uint8_t*)s->v->p, s->rest, s->cx, s->v->c);
	for (b = 0; b < 6; ++b) oa[b] = s->cx[b] + s->cprev[b];
}

#define RB3_MG_MAX_WALKS 64

static void mg_rank_walks_plain(const rb3_fmi_t *fa, int64_t *rb, const int64_t *ks, int w)
{
	int64_t ka[RB3_MG_MAX_WALKS], kb[RB3_MG_MAX_WALKS];
	int last[RB3_MG_MAX_WALKS], cc[RB3_MG_MAX_WALKS], act[RB3_MG_MAX_WALKS], j, live = w;
	mgleaf_t st[RB3_MG_MAX_WALKS];
	for (j = 0; j < w; ++j) ka[j] = fa->acc[1], kb[j] = ks[j], last[j] = 0, act[j] = 1;
	while (live > 0) {
		for (j = 0; j < w; ++j) { // as rb3_mg_rank1_plain(), up to the rank
			int64_t r;
			int c;
			if (!act[j]) continue;
			r = rb[kb[j]] >> 3, c = rb[kb[j]] & 7;
			rb[kb[j]] = (ka[j] + kb[j]) << 6 | c << 3 | last[j];
			last[j] = cc[j] = c;
			if (c == 0) { act[j] = 0, --live; continue; }
			kb[j] = r;
			__builtin_prefetch(&rb[r], 1);
			mg_leaf_find(fa->r, ka[j], &st[j]);
		}
		for (j = 0; j < w; ++j) {
			int64_t oa[RB3_ASIZE];
			if (!act[j]) continue;
			mg_leaf_finish(&st[j], oa);
			ka[j] = fa->acc[cc[j]] + oa[cc[j]];
		}
	}
}

static void mg_rank_walks_rld(const rb3_fmi_t *fa, int64_t *rb, const int64_t *ks, int w)
{ // mg_rank_walks_plain() for an FMD: prefetch each walk's index entry, then its blocks, then rank
	const rld_t *e = fa->e;
	int64_t ka[RB3_MG_MAX_WALKS], kb[RB3_MG_MAX_WALKS], tot = e->cnt[e->asize];
	int last[RB3_MG_MAX_WALKS], cc[RB3_MG_MAX_WALKS], act[RB3_MG_MAX_WALKS], j, live = w;
	for (j = 0; j < w; ++j) ka[j] = fa->acc[1], kb[j] = ks[j], last[j] = 0, act[j] = 1;
	while (live > 0) {
		for (j = 0; j < w; ++j) {
			int64_t r;
			int c;
			if (!act[j]) continue;
			r = rb[kb[j]] >> 3, c = rb[kb[j]] & 7;
			rb[kb[j]] = (ka[j] + kb[j]) << 6 | c << 3 | last[j];
			last[j] = cc[j] = c;
			if (c == 0) { act[j] = 0, --live; continue; }
			kb[j] = r;
			__builtin_prefetch(&rb[r], 1);
			if (ka[j] < tot) rld_prefetch_frame(e, ka[j]);
		}
		for (j = 0; j < w; ++j)
			if (act[j] && ka[j] < tot) rld_prefetch_blk(e, ka[j]);
		for (j = 0; j < w; ++j) {
			uint64_t oa[RLD_MAX_ASIZE+1];
			if (!act[j]) continue;
			rld_rank1a(e, ka[j], oa);
			ka[j] = fa->acc[cc[j]] + oa[cc[j]];
		}
	}
}

static void worker_cal_rank(void *data, long k, int tid)
{
	mgrank_aux_t *a = (mgrank_aux_t*)data;
	if (a->fb) {
		rb3_mg_rank1(a->fa, a->fb, a->rb, k);
	} else if (a->w > 1 && k >= a->n_solo) {
		int64_t ks[RB3_MG_MAX_WALKS], i, s = a->n_solo + (k - a->n_solo) * a->w, e = s + a->w < a->n? s + a->w : a->n;
		for (i = s; i < e; ++i) ks[i - s] = a->order? a->order[i] : i;
		if (a->fa->is_fmd) mg_rank_walks_rld(a->fa, a->rb, ks, e - s);
		else mg_rank_walks_plain(a->fa, a->rb, ks, e - s);
	} else {
		rb3_mg_rank1_plain(a->fa, a->rb, a->order? a->order[k] : k);
	}
}

static int mg_cmp_len_desc(const void *x, const void *y)
{ // pairs of (length, index): longer first, then by index
	const int64_t *a = (const int64_t*)x, *b = (const int64_t*)y;
	if (a[0] != b[0]) return a[0] > b[0]? -1 : 1;
	return a[1] < b[1]? -1 : a[1] > b[1];
}

static int64_t *mg_order_longest(const int64_t *lens, int64_t n)
{
	int64_t i, *p, *order;
	p = RB3_MALLOC(int64_t, n * 2);
	for (i = 0; i < n; ++i) p[2*i] = lens[i], p[2*i+1] = i;
	qsort(p, n, 16, mg_cmp_len_desc);
	order = RB3_MALLOC(int64_t, n);
	for (i = 0; i < n; ++i) order[i] = p[2*i+1];
	free(p);
	return order;
}

void rb3_mg_rank(const rb3_fmi_t *fa, const rb3_fmi_t *fb, int64_t *rb, int n_threads)
{
	int64_t k;
	if (n_threads > 1) {
		mgrank_aux_t a;
		memset(&a, 0, sizeof(a));
		a.fa = fa, a.fb = fb, a.rb = rb;
		kt_for(n_threads, worker_cal_rank, &a, fb->acc[1]);
	} else {
		for (k = 0; k < fb->acc[1]; ++k)
			rb3_mg_rank1(fa, fb, rb, k);
	}
}

/* merge -F's walks: each thread keeps up to w walks going and moves them in
 * rounds, prefetching every walk's next reads before it ranks any, so their
 * memory waits overlap, as mg_rank_walks_rld() does for a fixed group. When a
 * walk ends, its slot takes the next walk from a shared counter, so a few long
 * walks, as in human assemblies, share their threads with the short ones
 * instead of leaving the other slots idle. The first round deals the walks
 * out across threads: with RB3_MG_LONGEST, each thread starts with one of the
 * n_threads longest. Each walk writes its own entries of rb, so the result
 * is the same in any order. */
typedef struct {
	const rb3_fmi_t *fa;
	int64_t *rb;
	const int64_t *order;
	int64_t n, next; // n walks; next, the next walk to start, taken atomically
	int n_threads, w;
} mgpool_t;

static void worker_walk_pool(void *data, long t, int tid)
{
	mgpool_t *a = (mgpool_t*)data;
	const rld_t *e = a->fa->e;
	const int64_t *acc = a->fa->acc;
	int64_t ka[RB3_MG_MAX_WALKS], kb[RB3_MG_MAX_WALKS], tot = e->cnt[e->asize];
	int last[RB3_MG_MAX_WALKS], cc[RB3_MG_MAX_WALKS], act[RB3_MG_MAX_WALKS], rk[RB3_MG_MAX_WALKS], j, live = 0;
	for (j = 0; j < a->w; ++j) { // slot j of task t starts walk j * n_threads + t
		int64_t i = (int64_t)j * a->n_threads + t;
		act[j] = i < a->n;
		if (act[j]) {
			ka[j] = acc[1], kb[j] = a->order? a->order[i] : i, last[j] = 0, ++live;
			__builtin_prefetch(&a->rb[kb[j]], 1);
		}
	}
	while (live > 0) {
		for (j = 0; j < a->w; ++j) { // as rb3_mg_rank1_plain(), up to the rank
			int64_t r;
			int c;
			rk[j] = 0;
			if (!act[j]) continue;
			r = a->rb[kb[j]] >> 3, c = a->rb[kb[j]] & 7;
			a->rb[kb[j]] = (ka[j] + kb[j]) << 6 | c << 3 | last[j];
			last[j] = cc[j] = c;
			if (c == 0) { // this walk is done: the slot starts the next one
				int64_t i = __sync_fetch_and_add(&a->next, 1);
				if (i < a->n) {
					ka[j] = acc[1], kb[j] = a->order? a->order[i] : i, last[j] = 0;
					__builtin_prefetch(&a->rb[kb[j]], 1);
				} else act[j] = 0, --live;
				continue;
			}
			kb[j] = r;
			__builtin_prefetch(&a->rb[r], 1);
			if (ka[j] < tot) rld_prefetch_frame(e, ka[j]);
			rk[j] = 1;
		}
		for (j = 0; j < a->w; ++j)
			if (rk[j] && ka[j] < tot) rld_prefetch_blk(e, ka[j]);
		for (j = 0; j < a->w; ++j) {
			uint64_t oa[RLD_MAX_ASIZE+1];
			if (!rk[j]) continue;
			rld_rank1a(e, ka[j], oa);
			ka[j] = acc[cc[j]] + oa[cc[j]];
		}
	}
}

static void mg_walk_pool(const rb3_fmi_t *fa, int64_t *rb, const int64_t *order, int64_t n, int n_threads, int w)
{
	mgpool_t a;
	a.fa = fa, a.rb = rb, a.order = order, a.n = n, a.n_threads = n_threads, a.w = w;
	a.next = (int64_t)w * n_threads; // the first round deals out walks 0 to next-1
	kt_for(n_threads, worker_walk_pool, &a, n_threads);
}

static void mg_walks(const rb3_fmi_t *fa, int64_t *rb, const int64_t acc[RB3_ASIZE+1], int n_threads, const int64_t *lens, int64_t n_lens)
{ // the rank walks of a batch, given rb[i] = LF(i)<<3 | BWT[i] for the batch's BWT
	int64_t k, *order = 0;
	int w;
	if ((rb3_mg_flags & RB3_MG_LONGEST) && lens) {
		if (n_lens == acc[1]) order = mg_order_longest(lens, n_lens);
		else if (rb3_verbose >= 2) fprintf(stderr, "[W::%s] %ld lengths for %ld sequences; keeping the input order\n", __func__, (long)n_lens, (long)acc[1]);
	}
	w = rb3_mg_walks > 1? (rb3_mg_walks < RB3_MG_MAX_WALKS? rb3_mg_walks : RB3_MG_MAX_WALKS) : 1;
	if (fa->is_fmd && w > 1 && n_threads > 1 && acc[1] > n_threads) { // merge -F: a pool of w walks on each thread
		mg_walk_pool(fa, rb, order, acc[1], n_threads, w);
		free(order);
		return;
	}
	if (w > 1) { // group walks only when that leaves at least 4 groups per thread; the first n_threads walks run alone
		int64_t n_rest = acc[1] > n_threads? acc[1] - n_threads : 0, w_max = n_rest / ((int64_t)n_threads * 4);
		if (w > w_max) w = w_max > 1? w_max : 1;
	}
	if (n_threads > 1 || w > 1) {
		mgrank_aux_t a;
		int64_t n_tasks;
		memset(&a, 0, sizeof(a));
		a.fa = fa, a.fb = 0, a.rb = rb, a.order = order, a.n = acc[1], a.w = w;
		a.n_solo = w == 1 || acc[1] < n_threads? acc[1] : n_threads;
		n_tasks = a.n_solo + (acc[1] - a.n_solo + w - 1) / w;
		if (n_threads > 1) kt_for(n_threads, worker_cal_rank, &a, n_tasks);
		else for (k = 0; k < n_tasks; ++k) worker_cal_rank(&a, k, 0);
	} else {
		for (k = 0; k < acc[1]; ++k)
			rb3_mg_rank1_plain(fa, rb, order? order[k] : k);
	}
	free(order);
}

void rb3_mg_rank_plain2(const rb3_fmi_t *fa, int64_t len, const uint8_t *seq, int64_t *rb, int64_t acc[RB3_ASIZE+1], int n_threads,
						const int64_t *lens, int64_t n_lens)
{
	int64_t i, c[RB3_ASIZE];
	int a;
	memset(c, 0, 8 * RB3_ASIZE);
	for (i = 0; i < len; ++i)
		++c[seq[i]];
	for (acc[0] = 0, a = 0; a < RB3_ASIZE; ++a)
		acc[a+1] = acc[a] + c[a];
	memset(c, 0, 8 * RB3_ASIZE);
	for (i = 0; i < len; ++i) {
		int a = seq[i];
		rb[i] = (acc[a] + c[a]) << 3 | a;
		++c[a];
	}
	mg_walks(fa, rb, acc, n_threads, lens, n_lens);
}

typedef struct {
	const rld_t *e;
	int64_t *rb;
	const int64_t *acc;
	int64_t *start;  // part k: symbols [start[k], start[k+1])
	rlditr_t *itr;   // the iterator at start[k]
	uint64_t *cnt;   // cnt[k*RB3_ASIZE+c]: the count of c before start[k]
} rbinit_aux_t;

static void worker_rb_init(void *data, long k, int tid)
{ // rb[i] = LF(i)<<3 | BWT[i] for part k, decoded from its own small block on
	rbinit_aux_t *a = (rbinit_aux_t*)data;
	rlditr_t itr = a->itr[k];
	int64_t i = a->start[k], end = a->start[k+1], l, c[RB3_ASIZE];
	int s, b;
	for (b = 0; b < RB3_ASIZE; ++b) c[b] = a->cnt[k * RB3_ASIZE + b];
	while (i < end && (l = rld_dec(a->e, &itr, &s, 0)) > 0) {
		int64_t j, x = (a->acc[s] + c[s]) << 3 | s;
		if (l > end - i) l = end - i;
		for (j = 0; j < l; ++j, x += 8) a->rb[i++] = x;
		c[s] += l;
	}
	assert(i == end);
}

void rb3_mg_rank_rld(const rb3_fmi_t *fa, const rld_t *eb, int64_t *rb, int64_t acc[RB3_ASIZE+1], int n_threads,
					 const int64_t *lens, int64_t n_lens)
{ // the ranks of rb3_mg_rank() for an index eb, walked as a build walks a batch: LF read from rb, not ranked in eb
	rbinit_aux_t a;
	int64_t k, n_part, tot;
	memcpy(acc, eb->cnt, (RB3_ASIZE+1) * sizeof(int64_t));
	tot = acc[RB3_ASIZE];
	n_part = n_threads > 1? (int64_t)n_threads * 4 : 1;
	if (n_part > tot) n_part = 1;
	a.e = eb, a.rb = rb, a.acc = acc;
	a.start = RB3_CALLOC(int64_t, n_part + 1);
	a.itr = RB3_CALLOC(rlditr_t, n_part);
	a.cnt = RB3_CALLOC(uint64_t, n_part * RB3_ASIZE);
	rld_itr_init(eb, &a.itr[0], 0); // part 0 starts at 0, with no counts
	for (k = 1; k < n_part; ++k) {
		uint64_t cnt[RLD_MAX_ASIZE+1];
		int b;
		a.start[k] = rld_itr_seek(eb, &a.itr[k], tot / n_part * k, cnt);
		for (b = 0; b < RB3_ASIZE; ++b) a.cnt[k * RB3_ASIZE + b] = cnt[b];
		if (a.start[k] < a.start[k-1]) a.start[k] = a.start[k-1]; // never happens: block starts only grow
	}
	a.start[n_part] = tot;
	if (n_threads > 1 && n_part > 1) kt_for(n_threads, worker_rb_init, &a, n_part);
	else for (k = 0; k < n_part; ++k) worker_rb_init(&a, k, 0);
	free(a.start); free(a.itr); free(a.cnt);
	mg_walks(fa, rb, acc, n_threads, lens, n_lens);
}

void rb3_mg_rank_plain(const rb3_fmi_t *fa, int64_t len, const uint8_t *seq, int64_t *rb, int64_t acc[RB3_ASIZE+1], int n_threads)
{
	rb3_mg_rank_plain2(fa, len, seq, rb, acc, n_threads, 0, 0);
}

static void mg_rebuild(mrope_t *r, const int64_t *rb, const int64_t *aca, const int64_t *acb, int n_threads)
{ // merge each letter's new symbols into its rope by rebuilding it on every thread
	int c;
	for (c = 0; c < 6; ++c) {
		rope_t *nr;
		if (acb[c+1] == acb[c]) continue;
		nr = rope_merge_rebuild(r->r[c], rb + acb[c], acb[c+1] - acb[c], aca[c] + acb[c], n_threads, kt_for);
		rope_destroy(r->r[c]);
		r->r[c] = nr;
	}
}

/*********
 * Merge *
 *********/

typedef struct {
	const int64_t *rank;
	const int64_t *aca, *acb;
	mrope_t *r;
} mgins_aux_t;

static void worker_mgins(void *data, long c, int tid)
{
	mgins_aux_t *a = (mgins_aux_t*)data;
	int64_t i;
	rope_t *r = a->r->r[c];
	rpcache_t cache;
	memset(&cache, 0, sizeof(rpcache_t));
	for (i = a->acb[c]; i < a->acb[c+1]; ++i) {
		int64_t x = a->rank[i];
		assert((x&7) == c);
		rope_insert_run(r, (x>>6) - (a->aca[c] + a->acb[c]), x>>3&7, 1, &cache);
	}
}

static void mg_insert(mrope_t *r, const int64_t *rb, const int64_t *aca, const int64_t *acb, int n_threads)
{ // add the batch's symbols, ranked in rb, to r
	int c;
	if (rb3_mg_flags & RB3_MG_REBUILD) {
		mg_rebuild(r, rb, aca, acb, n_threads);
	} else {
		mgins_aux_t aux;
		aux.rank = rb, aux.aca = aca, aux.acb = acb, aux.r = r;
		if (n_threads > 1) {
			kt_for(n_threads < 6? n_threads : 6, worker_mgins, &aux, 6);
		} else {
			for (c = 0; c < 6; ++c)
				worker_mgins(&aux, c, c);
		}
	}
}

void rb3_fmi_merge(mrope_t *r, rb3_fmi_t *fb, int n_threads, int free_fb)
{
	rb3_fmi_t fa;
	int64_t *rb, aca[RB3_ASIZE+1], acb[RB3_ASIZE+1];

	rb3_fmi_init(&fa, 0, r);
	rb3_fmi_get_acc(&fa, aca);
	rb3_fmi_get_acc(fb, acb);
	rb = RB3_MALLOC(int64_t, acb[RB3_ASIZE]);
	rb3_hugepage(rb, acb[RB3_ASIZE] * sizeof(int64_t));
	rb3_mg_rank(&fa, fb, rb, n_threads);
	if (free_fb) rb3_fmi_free(fb);
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] caculated ranks for %ld symbols\n", __func__, rb3_realtime(), rb3_percent_cpu(), (long)acb[RB3_ASIZE]);
	mg_insert(r, rb, aca, acb, n_threads);
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] inserted %ld symbols\n", __func__, rb3_realtime(), rb3_percent_cpu(), (long)acb[RB3_ASIZE]);
	free(rb);
}

void rb3_fmi_merge_rld(mrope_t *r, rld_t *eb, int n_threads, int free_eb)
{ // rb3_fmi_merge() for an FMD: the same index, with about a third of the rank work
	rb3_fmi_t fa;
	int64_t *rb, aca[RB3_ASIZE+1], acb[RB3_ASIZE+1];

	rb3_fmi_init(&fa, 0, r);
	rb3_fmi_get_acc(&fa, aca);
	rb = RB3_MALLOC(int64_t, eb->cnt[RB3_ASIZE]);
	rb3_hugepage(rb, eb->cnt[RB3_ASIZE] * sizeof(int64_t));
	rb3_mg_rank_rld(&fa, eb, rb, acb, n_threads, 0, 0);
	if (free_eb) rld_destroy(eb);
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] caculated ranks for %ld symbols\n", __func__, rb3_realtime(), rb3_percent_cpu(), (long)acb[RB3_ASIZE]);
	mg_insert(r, rb, aca, acb, n_threads);
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] inserted %ld symbols\n", __func__, rb3_realtime(), rb3_percent_cpu(), (long)acb[RB3_ASIZE]);
	free(rb);
}

/* Merge two FMDs into an FMD, with no B+-tree: B's walks rank in A's FMD,
 * and then A's runs and B's symbols are interleaved into runs, in parts on
 * every thread, and encoded once. rb[i] = P<<6 | c<<3 | bucket, where P, the
 * position of B's symbol i in the merged BWT, grows with i; so before A's
 * symbol t come the B symbols with P - i == t.
 *
 * The parts run in waves (-W): a wave's parts on all threads, then their runs
 * encoded in order and freed, so only a wave's runs are held at once, at 8
 * bytes a run, and not every run of the merged index. The runs go to rld_enc()
 * in the same order whatever the waves, so the output is the same. */

int rb3_mg_waves = 0;

typedef struct {
	const rld_t *ea;
	const int64_t *rb;
	int64_t *ta, *ib;  // part k: A symbols [ta[k], ta[k+1]) and B symbols [ib[k], ib[k+1])
	int64_t k0;        // the first part of the wave on the threads
	uint64_t **run;    // part k's runs, l<<3 | c
	int64_t *n_run, *m_run;
} fmdmg_aux_t;

typedef struct {
	uint64_t *a;
	int64_t n, m, l; // pending run: l symbols of c
	int c;
} fmdmg_out_t;

static inline void fmdmg_put(fmdmg_out_t *o, int c, int64_t l)
{
	if (l == 0) return;
	if (o->l > 0 && o->c == c) { o->l += l; return; }
	if (o->l > 0) {
		if (o->n == o->m) {
			o->m = o->m? o->m + (o->m>>1) : 1024;
			o->a = RB3_REALLOC(uint64_t, o->a, o->m);
		}
		o->a[o->n++] = (uint64_t)o->l << 3 | o->c;
	}
	o->c = c, o->l = l;
}

static void worker_fmdmg(void *data, long j, int tid)
{
	fmdmg_aux_t *a = (fmdmg_aux_t*)data;
	const int64_t *rb = a->rb;
	int64_t k = a->k0 + j, t = a->ta[k], te = a->ta[k+1], i = a->ib[k], ie = a->ib[k+1], l, skip;
	int c;
	fmdmg_out_t o;
	memset(&o, 0, sizeof(o));
	if (t < te) {
		rlditr_t itr;
		uint64_t cnt[RLD_MAX_ASIZE+1];
		skip = t - (int64_t)rld_itr_seek(a->ea, &itr, t, cnt); // A's symbols before t in this small block
		while (t < te && (l = rld_dec(a->ea, &itr, &c, 0)) > 0) {
			if (skip > 0) {
				if (l <= skip) { skip -= l; continue; }
				l -= skip, skip = 0;
			}
			if (l > te - t) l = te - t;
			while (l > 0) {
				int64_t g;
				while (i < ie && (rb[i]>>6) - i == t) // B symbols before A's symbol t
					fmdmg_put(&o, rb[i]>>3&7, 1), ++i;
				g = i < ie? ((rb[i]>>6) - i) - t : l; // A symbols before the next B symbol
				if (g > l) g = l;
				fmdmg_put(&o, c, g);
				t += g, l -= g;
			}
		}
		assert(t == te);
	}
	for (; i < ie; ++i) fmdmg_put(&o, rb[i]>>3&7, 1); // after A's last symbol
	fmdmg_put(&o, 7, 1); // flush the pending run (7 is never a symbol)
	a->run[k] = o.a, a->n_run[k] = o.n, a->m_run[k] = o.m;
}

static rld_t *mg_interleave(const rld_t *ea, const int64_t *rb, int64_t nb, int n_threads)
{
	fmdmg_aux_t a;
	int64_t k, j, n_per, n_wave, n_part, na = ea->cnt[RB3_ASIZE], n_runs = 0, buf = 0, max_buf = 0;
	double t0, t_parts = 0.0, t_enc = 0.0;
	rld_t *e;
	rlditr_t ei;
	n_per = n_threads > 1? (int64_t)n_threads * 4 : 1; // parts in a wave: r285's one wave had as many
	n_wave = rb3_mg_waves > 0? rb3_mg_waves : (na + nb) >> RB3_MG_WAVE_SHIFT; // 0: a wave per 2^32 symbols
	if (rb3_mg_waves <= 0 && n_wave > RB3_MG_MAX_WAVES) n_wave = RB3_MG_MAX_WAVES;
	if (n_wave < 1 || n_per * n_wave > na) n_wave = 1;
	if (n_per > na) n_per = 1;
	n_part = n_per * n_wave;
	memset(&a, 0, sizeof(a));
	a.ea = ea, a.rb = rb;
	a.ta = RB3_CALLOC(int64_t, n_part + 1);
	a.ib = RB3_CALLOC(int64_t, n_part + 1);
	a.run = RB3_CALLOC(uint64_t*, n_part);
	a.n_run = RB3_CALLOC(int64_t, n_part);
	a.m_run = RB3_CALLOC(int64_t, n_part);
	for (k = 1; k < n_part; ++k) {
		int64_t lo = a.ib[k-1], hi = nb;
		a.ta[k] = na / n_part * k;
		while (lo < hi) { // the first B symbol with at least ta[k] A symbols before it
			int64_t mid = lo + (hi - lo) / 2;
			if ((rb[mid]>>6) - mid < a.ta[k]) lo = mid + 1; else hi = mid;
		}
		a.ib[k] = lo;
	}
	a.ta[n_part] = na, a.ib[n_part] = nb;
	e = rld_init(RB3_ASIZE, 3);
	rld_itr_init(e, &ei, 0);
	for (a.k0 = 0; a.k0 < n_part; a.k0 += n_per) { // a wave: its parts on all threads, then their runs encoded in order
		t0 = rb3_realtime();
		if (n_threads > 1 && n_per > 1) kt_for(n_threads, worker_fmdmg, &a, n_per);
		else for (k = 0; k < n_per; ++k) worker_fmdmg(&a, k, 0);
		t_parts += rb3_realtime() - t0, t0 = rb3_realtime();
		for (k = a.k0, buf = 0; k < a.k0 + n_per; ++k) buf += a.m_run[k];
		if (buf > max_buf) max_buf = buf;
		for (k = a.k0; k < a.k0 + n_per; ++k) { // rld_enc() joins the runs that meet at part ends
			for (j = 0; j < a.n_run[k]; ++j)
				rld_enc(e, &ei, a.run[k][j] >> 3, a.run[k][j] & 7);
			n_runs += a.n_run[k];
			free(a.run[k]);
		}
		t_enc += rb3_realtime() - t0;
	}
	t0 = rb3_realtime();
	rld_enc_finish(e, &ei);
	t_enc += rb3_realtime() - t0;
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] %ld waves of %ld parts; %ld runs, at most %.3f GB of them at once; parts %.3f s, encoding %.3f s; peak RSS %.3f GB\n",
				__func__, rb3_realtime(), rb3_percent_cpu(), (long)n_wave, (long)n_per, (long)n_runs, max_buf * 8.0 / 1e9,
				t_parts, t_enc, rb3_peakrss() / 1024.0 / 1024.0 / 1024.0);
	free(a.ta); free(a.ib); free(a.run); free(a.n_run); free(a.m_run);
	return e;
}

rld_t *rb3_fmd_merge2(rld_t *ea, rld_t *eb, int n_threads, int free_inputs, const int64_t *lens, int64_t n_lens, int64_t **rb_, int64_t *m_rb)
{ // rb3_fmd_merge() with the rank array kept in *rb_ (room for *m_rb symbols) for the next call: freeing hundreds of GB of 4 KB pages takes minutes
	rb3_fmi_t fa;
	int64_t *rb, acb[RB3_ASIZE+1], nb = eb->cnt[RB3_ASIZE];
	rld_t *e, *da;
	da = rb3_dense_rank? rld_dense_view(ea) : ea; // RB3_DENSE_RANK=1: B's walks rank in A with a frame per small block, scanning 1-2 blocks, not about 8
	rb3_fmi_init(&fa, da, 0);
	if (nb > *m_rb) { // realloc() of an mmap()ed block remaps it, with no copy and no free
		*rb_ = RB3_REALLOC(int64_t, *rb_, nb);
		rb3_hugepage(*rb_, nb * sizeof(int64_t));
		*m_rb = nb;
	}
	rb = *rb_;
	rb3_mg_rank_rld(&fa, eb, rb, acb, n_threads, lens, n_lens);
	if (da != ea) rld_dense_free(da);
	if (free_inputs) rld_destroy(eb);
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] caculated ranks for %ld symbols\n", __func__, rb3_realtime(), rb3_percent_cpu(), (long)nb);
	e = mg_interleave(ea, rb, nb, n_threads);
	if (free_inputs) rld_destroy(ea);
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] interleaved %ld symbols\n", __func__, rb3_realtime(), rb3_percent_cpu(), (long)nb);
	return e;
}

rld_t *rb3_fmd_merge(rld_t *ea, rld_t *eb, int n_threads, int free_inputs, const int64_t *lens, int64_t n_lens)
{ // the FMD of A then B, as rb3_fmi_merge() gives; ranks in A's FMD, no B+-tree
	int64_t *rb = 0, m_rb = 0;
	rld_t *e;
	e = rb3_fmd_merge2(ea, eb, n_threads, free_inputs, lens, n_lens, &rb, &m_rb);
	free(rb);
	return e;
}

void rb3_fmi_merge_plain2(mrope_t *r, int64_t len, const uint8_t *seq, int n_threads, const int64_t *lens, int64_t n_lens)
{
	rb3_fmi_t fa;
	int64_t *rb, aca[RB3_ASIZE+1], acb[RB3_ASIZE+1];

	rb3_fmi_init(&fa, 0, r);
	rb3_fmi_get_acc(&fa, aca);
	rb = RB3_MALLOC(int64_t, len);
	rb3_hugepage(rb, len * sizeof(int64_t));
	rb3_mg_rank_plain2(&fa, len, seq, rb, acb, n_threads, lens, n_lens);
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] caculated ranks for %ld symbols\n", __func__, rb3_realtime(), rb3_percent_cpu(), (long)acb[RB3_ASIZE]);
	mg_insert(r, rb, aca, acb, n_threads);
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] inserted %ld symbols\n", __func__, rb3_realtime(), rb3_percent_cpu(), (long)acb[RB3_ASIZE]);
	free(rb);
}

void rb3_fmi_merge_plain(mrope_t *r, int64_t len, const uint8_t *seq, int n_threads)
{
	rb3_fmi_merge_plain2(r, len, seq, n_threads, 0, 0);
}

/***************
 * Cached rank *
 ***************/

#define kh_packed
#include "khashl-km.h"

typedef struct {
	int64_t occ[6];
} rc_occ6_t;

KHASHL_MAP_INIT(KH_LOCAL, rc_hash_t, rc_hash, uint64_t, rc_occ6_t, kh_hash_uint64, kh_eq_generic)

#define RB3_DEFAULT_CACHE 1024

typedef struct {
	int32_t max;
	void *km;
	rc_hash_t *h;
} rank_cache_t;

void *rb3_r2cache_init(void *km, int32_t max)
{
	rank_cache_t *rc;
	if (max <= 2) max = RB3_DEFAULT_CACHE;
	rc = Kcalloc(km, rank_cache_t, 1);
	rc->max = max, rc->km = km;
	rc->h = rc_hash_init2(km);
	rc_hash_resize(rc->h, rc->max * 2);
	return rc;
}

void rb3_r2cache_destroy(void *rc_)
{
	rank_cache_t *rc = (rank_cache_t*)rc_;
	if (rc == 0) return;
	rc_hash_destroy(rc->h);
	kfree(rc->km, rc);
}

void rb3_fmi_rank2a_cached(const rb3_fmi_t *fmi, void *rc_, int64_t k, int64_t l, int64_t ok[6], int64_t ol[6])
{
	if (rc_ == 0) {
		rb3_fmi_rank2a(fmi, k, l, ok, ol);
		return;
	} else {
		rank_cache_t *rc = (rank_cache_t*)rc_;
		int abs_k, abs_l;
		khint_t itr_k, itr_l;
		rc_occ6_t *pk, *pl;
		if (kh_size(rc->h) >= rc->max)
			rc_hash_clear(rc->h);
		itr_k = rc_hash_put(rc->h, k, &abs_k);
		itr_l = rc_hash_put(rc->h, l, &abs_l);
		pk = &kh_val(rc->h, itr_k);
		pl = &kh_val(rc->h, itr_l);
		if (abs_k && abs_l) {
			rb3_fmi_rank2a(fmi, k, l, ok, ol);
			memcpy(pk->occ, ok, 48);
			memcpy(pl->occ, ol, 48);
		} else if (abs_k) {
			rb3_fmi_rank1a(fmi, k, ok);
			memcpy(pk->occ, ok, 48);
			memcpy(ol, pl->occ, 48);
		} else if (abs_l) {
			rb3_fmi_rank1a(fmi, l, ol);
			memcpy(pl->occ, ol, 48);
			memcpy(ok, pk->occ, 48);
		} else {
			memcpy(ok, pk->occ, 48);
			memcpy(ol, pl->occ, 48);
		}
	}
}

/***************
 * Exact match *
 ***************/

void rb3_fmd_extend_cached(const rb3_fmi_t *f, void *rc, const rb3_sai_t *ik, rb3_sai_t ok[RB3_ASIZE], int is_back)
{
	int64_t tk[RB3_ASIZE], tl[RB3_ASIZE];
	int c;
	is_back = !!is_back; // 0 or 1
	rb3_fmi_rank2a_cached(f, rc, ik->x[!is_back], ik->x[!is_back] + ik->size, tk, tl);
	for (c = 0; c < RB3_ASIZE; ++c) {
		ok[c].x[!is_back] = f->acc[c] + tk[c];
		ok[c].size = (tl[c] -= tk[c]);
	}
	ok[0].x[is_back] = ik->x[is_back];
	ok[4].x[is_back] = ok[0].x[is_back] + tl[0];
	ok[3].x[is_back] = ok[4].x[is_back] + tl[4];
	ok[2].x[is_back] = ok[3].x[is_back] + tl[3];
	ok[1].x[is_back] = ok[2].x[is_back] + tl[2];
	ok[5].x[is_back] = ok[1].x[is_back] + tl[1];
}

void rb3_fmd_extend(const rb3_fmi_t *f, const rb3_sai_t *ik, rb3_sai_t ok[RB3_ASIZE], int is_back)
{
	rb3_fmd_extend_cached(f, 0, ik, ok, is_back);
}

static void rb3_sai_reverse(rb3_sai_t *a, int64_t l)
{
	int64_t i;
	rb3_sai_t t;
	for (i = 0; i < l>>1; ++i)
		t = a[i], a[i] = a[l - 1 - i], a[l - 1 - i] = t;
}

int64_t rb3_fmd_smem1(void *km, const rb3_fmi_t *f, int64_t min_occ, int64_t min_len, int64_t len, const uint8_t *q, int64_t x, rb3_sai_v *mem, rb3_sai_v *curr, rb3_sai_v *prev)
{
	int64_t i, j, ret;
	rb3_sai_t ik, ok[6];
	rb3_sai_v *swap;
	size_t oldn = mem->n;

	assert(len <= INT32_MAX); // this can be relaxed if we define a new struct for mem
	rb3_fmd_set_intv(f, q[x], &ik);
	ik.info = x + 1;
	if (ik.size == 0) return x + 1;
	for (i = x + 1, curr->n = 0; i < len; ++i) { // forward extension
		int c = rb3_comp(q[i]);
		rb3_fmd_extend(f, &ik, ok, 0);
		if (ok[c].size != ik.size) {
			Kgrow(km, rb3_sai_t, curr->a, curr->n, curr->m);
			curr->a[curr->n++] = ik;
			if (ok[c].size < min_occ) break;
		}
		ik = ok[c]; ik.info = i + 1;
	}
	if (i == len) {
		Kgrow(km, rb3_sai_t, curr->a, curr->n, curr->m);
		curr->a[curr->n++] = ik;
	}
	rb3_sai_reverse(curr->a, curr->n);
	ret = curr->a[0].info;
	swap = curr; curr = prev; prev = swap;

	for (i = x - 1; i >= -1; --i) { // backward extension
		int c = i < 0? 0 : q[i];
		for (j = 0, curr->n = 0; j < prev->n; ++j) {
			rb3_sai_t *p = &prev->a[j];
			rb3_fmd_extend(f, p, ok, 1);
			if (c == 0 || ok[c].size < min_occ) {
				if (curr->n == 0 && (int32_t)p->info - i - 1 >= min_len && (mem->n == oldn || i + 1 < mem->a[mem->n-1].info>>32)) {
					rb3_sai_t *q;
					Kgrow(km, rb3_sai_t, mem->a, mem->n, mem->m);
					q = &mem->a[mem->n++];
					*q = *p; q->info |= (int64_t)(i + 1)<<32;
				}
			} else if (curr->n == 0 || ok[c].size != curr->a[curr->n-1].size) {
				ok[c].info = p->info;
				Kgrow(km, rb3_sai_t, curr->a, curr->n, curr->m);
				curr->a[curr->n++] = ok[c];
			}
		}
		if (curr->n == 0) break;
		swap = curr; curr = prev; prev = swap;
	}

	rb3_sai_reverse(&mem->a[oldn], mem->n - oldn);
	return ret;
}

int64_t rb3_fmd_smem(void *km, const rb3_fmi_t *f, int64_t len, const uint8_t *q, rb3_sai_v *mem, int64_t min_occ, int64_t min_len)
{
	int64_t x = 0;
	rb3_sai_v curr = {0,0,0}, prev = {0,0,0};
	mem->n = 0;
	do {
		x = rb3_fmd_smem1(km, f, min_occ, min_len, len, q, x, mem, &curr, &prev);
	} while (x < len);
	kfree(km, curr.a);
	kfree(km, prev.a);
	return mem->n;
}

int64_t rb3_fmd_smem1_TG(void *km, const rb3_fmi_t *f, int64_t min_occ, int64_t min_len, int64_t len, const uint8_t *q, int64_t x, rb3_sai_v *mem, int32_t check_long)
{
	int64_t i, j;
	rb3_sai_t ik, ok[6];

	assert(len <= INT32_MAX); // this can be relaxed if we define a new struct for mem
	if (len - x < min_len) return len;
	rb3_fmd_set_intv(f, q[x + min_len - 1], &ik);
	for (i = x + min_len - 2; i >= x; --i) { // backward extension
		int c = q[i];
		rb3_fmd_extend(f, &ik, ok, 1);
		if (ok[c].size < min_occ) break;
		ik = ok[c];
	}
	if (i >= x) return i + 1; // no MEM found
	if (check_long) return -1;
	for (j = x + min_len; j < len; ++j) { // forward extension
		int c = rb3_comp(q[j]);
		rb3_fmd_extend(f, &ik, ok, 0);
		if (ok[c].size < min_occ) break;
		ik = ok[c];
	}
	Kgrow(km, rb3_sai_t, mem->a, mem->n, mem->m);
	rb3_sai_t *p = &mem->a[mem->n++];
	*p = ik;
	p->info = (uint64_t)x<<32 | j;
	if (j == len) return len;
	rb3_fmd_set_intv(f, q[j], &ik);
	for (i = j - 1; i > x; --i) { // backward extension again
		int c = q[i];
		rb3_fmd_extend(f, &ik, ok, 1);
		if (ok[c].size < min_occ) break;
		ik = ok[c];
	}
	return i + 1;
}

int64_t rb3_fmd_smem_TG(void *km, const rb3_fmi_t *f, int64_t len, const uint8_t *q, rb3_sai_v *mem, int64_t min_occ, int64_t min_len)
{
	int64_t x = 0;
	mem->n = 0;
	do {
		x = rb3_fmd_smem1_TG(km, f, min_occ, min_len, len, q, x, mem, 0);
	} while (x < len);
	return mem->n;
}

int32_t rb3_fmd_smem_present(const rb3_fmi_t *f, int64_t len, const uint8_t *q, int64_t min_len)
{
	int64_t x = 0;
	do {
		x = rb3_fmd_smem1_TG(0, f, 1, min_len, len, q, x, 0, 1);
		if (x < 0) return 1;
	} while (x < len);
	return 0;
}

/*******************
 * Other utilities *
 *******************/

int64_t rb3_fmi_get_acc(const rb3_fmi_t *fmi, int64_t acc[RB3_ASIZE+1])
{
	if (fmi->is_fmd) {
		memcpy(acc, fmi->e->cnt, (RB3_ASIZE+1) * sizeof(int64_t));
		return fmi->e->cnt[RB3_ASIZE];
	} else return mr_get_ac(fmi->r, acc);
}

int64_t rb3_fmi_retrieve(const rb3_fmi_t *f, int64_t k, kstring_t *s)
{
	int64_t i, ok[RB3_ASIZE];
	int c;
	s->l = 0;
	if (k < 0 || k >= f->acc[RB3_ASIZE]) return -1;
	while ((c = rb3_fmi_rank1a(f, k, ok)) > 0) {
		RB3_GROW(char, s->s, s->l + 1, s->m);
		s->s[s->l++] = "$ACGTN"[c];
		k = f->acc[c] + ok[c];
	}
	s->s[s->l] = 0;
	for (i = 0; i < s->l>>1; ++i) // reverse
		c = s->s[i], s->s[i] = s->s[s->l - 1 - i], s->s[s->l - 1 - i] = c;
	return k;
}

int64_t rb3_fmi_get_r(const rb3_fmi_t *f)
{
	int64_t l, r = 0;
	int c, last_c = -1;
	if (f->e) {
		rlditr_t itr;
		rld_itr_init(f->e, &itr, 0);
		while ((l = rld_dec(f->e, &itr, &c, 0)) > 0)
			++r;
	} else if (f->r) {
		mritr_t ri;
		const uint8_t *block;
		mr_itr_first(f->r, &ri, 0);
		while ((block = mr_itr_next_block(&ri)) != 0) {
			const uint8_t *q = block + 2, *end = block + 2 + *rle_nptr(block);
			while (q < end) {
				rle_dec1(q, c, l);
				if (c != last_c)
					++r, last_c = c;
			}
		}
	}
	return r;
}

int rb3_fmi_load_all(rb3_fmi_t *f, const char *fn, int32_t load_flag)
{
	FILE *fp;
	char *buf;
	rb3_fmi_restore(f, fn, load_flag&RB3_LOAD_MMAP);
	if (f->e == 0 && f->r == 0) {
		if (rb3_verbose >= 1)
			fprintf(stderr, "ERROR: failed to load BWT from file \"%s\"\n", fn);
		return -1;
	}
	if (rb3_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] loaded the BWT\n", __func__, rb3_realtime(), rb3_percent_cpu());
	buf = RB3_CALLOC(char, strlen(fn) + 8);
	if (load_flag & RB3_LOAD_SSA) {
		strcat(strcpy(buf, fn), ".ssa");
		if ((fp = fopen(buf, "r")) != 0) {
			fclose(fp);
			f->ssa = load_flag & RB3_LOAD_MMAP? rb3_ssa_map(buf) : rb3_ssa_restore(buf); // mapped, so nothing is read or copied
			if (f->ssa == 0) {
				if (rb3_verbose >= 1)
					fprintf(stderr, "ERROR: failed to load sampled suffix array from file \"%s\"\n", buf);
			} else if (f->ssa->m != f->acc[1]) {
				if (rb3_verbose >= 1)
					fprintf(stderr, "ERROR: number of sequences do not match between BWT and sampled suffix array\n");
				rb3_ssa_destroy(f->ssa);
				f->ssa = 0;
			}
			if (rb3_verbose >= 3)
				fprintf(stderr, "[M::%s::%.3f*%.2f] loaded the sampled suffix array%s\n", __func__, rb3_realtime(), rb3_percent_cpu(), f->ssa && f->ssa->map? " (mapped)" : "");
		}
	}
	if ((load_flag & RB3_LOAD_SSA) && (load_flag & RB3_LOAD_SID) && (load_flag & RB3_LOAD_MMAP)) {
		strcat(strcpy(buf, fn), ".sid"); // written by "ropebwt3 sid"; mapped, so nothing is parsed or copied
		if ((fp = fopen(buf, "r")) != 0) {
			fclose(fp);
			f->sid = rb3_sid_map(buf);
			if (f->sid == 0) {
				if (rb3_verbose >= 1)
					fprintf(stderr, "WARNING: failed to map sequence names and lengths from file \"%s\"; reading the .len.gz instead\n", buf);
			} else if (f->sid->n_seq * 2 != f->acc[1]) {
				if (rb3_verbose >= 1)
					fprintf(stderr, "WARNING: number of sequences do not match between BWT and \"%s\"; reading the .len.gz instead\n", buf);
				rb3_sid_destroy(f->sid);
				f->sid = 0;
			} else if (rb3_verbose >= 3)
				fprintf(stderr, "[M::%s::%.3f*%.2f] loaded the sequence names and lengths (mapped)\n", __func__, rb3_realtime(), rb3_percent_cpu());
		}
	}
	if ((load_flag & RB3_LOAD_SSA) && (load_flag & RB3_LOAD_SID) && f->sid == 0) {
		strcat(strcpy(buf, fn), ".len.gz");
		if ((fp = fopen(buf, "r")) != 0) {
			fclose(fp);
			f->sid = rb3_sid_read(buf);
			if (f->sid == 0) {
				if (rb3_verbose >= 1)
					fprintf(stderr, "ERROR: failed to load sequence names and lengths from file \"%s\"\n", buf);
			} else if (f->sid->n_seq * 2 != f->acc[1]) {
				if (rb3_verbose >= 1)
					fprintf(stderr, "ERROR: number of sequences do not match between BWT and the sequence list\n");
				rb3_sid_destroy(f->sid);
				f->sid = 0;
			}
			if (rb3_verbose >= 3)
				fprintf(stderr, "[M::%s::%.3f*%.2f] loaded the sequence names and lengths\n", __func__, rb3_realtime(), rb3_percent_cpu());
		}
	}
	free(buf);
	return 0;
}
