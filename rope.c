#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdio.h>
#include <zlib.h>
#include "rle.h"
#include "rope.h"

/*******************
 *** Memory Pool ***
 *******************/

#define MP_CHUNK_SIZE 0x100000 // 1MB per chunk

typedef struct { // memory pool for fast and compact memory allocation (no free)
	int size, i, n_elems;
	int64_t top, max;
	uint8_t **mem;
} mempool_t;

static mempool_t *mp_init(int size)
{
	mempool_t *mp;
	mp = (mempool_t*)calloc(1, sizeof(mempool_t));
	mp->size = size;
	mp->i = mp->n_elems = MP_CHUNK_SIZE / size;
	mp->top = -1;
	return mp;
}

static void mp_destroy(mempool_t *mp)
{
	int64_t i;
	for (i = 0; i <= mp->top; ++i) free(mp->mem[i]);
	free(mp->mem); free(mp);
}

static inline void *mp_alloc(mempool_t *mp)
{
	if (mp->i == mp->n_elems) {
		if (++mp->top == mp->max) {
			mp->max = mp->max? mp->max<<1 : 1;
			mp->mem = (uint8_t**)realloc(mp->mem, sizeof(void*) * mp->max);
		}
		mp->mem[mp->top] = (uint8_t*)calloc(mp->n_elems, mp->size);
		mp->i = 0;
	}
	return mp->mem[mp->top] + (mp->i++) * mp->size;
}

/***************
 *** B+ rope ***
 ***************/

rope_t *rope_init(int max_nodes, int block_len)
{
	rope_t *rope;
	rope = (rope_t*)calloc(1, sizeof(rope_t));
	if (block_len < 32) block_len = 32;
	rope->max_nodes = (max_nodes+ 1)>>1<<1;
	rope->block_len = (block_len + 7) >> 3 << 3;
	rope->node = mp_init(sizeof(rpnode_t) * rope->max_nodes);
	rope->leaf = mp_init(rope->block_len);
	rope->root = (rpnode_t*)mp_alloc((mempool_t*)rope->node);
	rope->root->n = 1;
	rope->root->is_bottom = 1;
	rope->root->p = (rpnode_t*)mp_alloc((mempool_t*)rope->leaf);
	return rope;
}

void rope_destroy(rope_t *rope)
{
	mp_destroy((mempool_t*)rope->node);
	mp_destroy((mempool_t*)rope->leaf);
	free(rope);
}

static inline rpnode_t *split_node(rope_t *rope, rpnode_t *u, rpnode_t *v)
{ // split $v's child. $u is the first node in the bucket. $v and $u are in the same bucket. IMPORTANT: there is always enough room in $u
	int j, i = v - u;
	rpnode_t *w; // $w is the sibling of $v
	if (u == 0) { // only happens at the root; add a new root
		u = v = (rpnode_t*)mp_alloc((mempool_t*)rope->node);
		v->n = 1; v->p = rope->root; // the new root has the old root as the only child
		memcpy(v->c, rope->c, 48);
		for (j = 0; j < 6; ++j) v->l += v->c[j];
		rope->root = v;
	}
	if (i != u->n - 1) // then make room for a new node
		memmove(v + 2, v + 1, sizeof(rpnode_t) * (u->n - i - 1));
	++u->n; w = v + 1;
	memset(w, 0, sizeof(rpnode_t));
	w->p = (rpnode_t*)mp_alloc((mempool_t*)(u->is_bottom? rope->leaf : rope->node));
	if (u->is_bottom) { // we are at the bottom level; $v->p is a string instead of a node
		uint8_t *p = (uint8_t*)v->p, *q = (uint8_t*)w->p;
		rle_split(p, q);
		rle_count(q, w->c);
	} else { // $v->p is a node, not a string
		rpnode_t *p = v->p, *q = w->p; // $v and $w are siblings and thus $p and $q are cousins
		p->n -= rope->max_nodes>>1;
		memcpy(q, p + p->n, sizeof(rpnode_t) * (rope->max_nodes>>1));
		q->n = rope->max_nodes>>1; // NB: this line must below memcpy() as $q->n and $q->is_bottom are modified by memcpy()
		q->is_bottom = p->is_bottom;
		for (i = 0; i < q->n; ++i)
			for (j = 0; j < 6; ++j)
				w->c[j] += q[i].c[j];
	}
	for (j = 0; j < 6; ++j) // compute $w->l and update $v->c
		w->l += w->c[j], v->c[j] -= w->c[j];
	v->l -= w->l; // update $v->c
	return v;
}

int64_t rope_insert_run(rope_t *rope, int64_t x, int a, int64_t rl, rpcache_t *cache)
{ // insert $a after $x symbols in $rope and the returns rank(a, x)
	rpnode_t *u = 0, *v = 0, *p = rope->root; // $v is the parent of $p; $u and $v are at the same level and $u is the first node in the bucket
	int64_t y = 0, z = 0, cnt[6];
	int n_runs;
	do { // top-down update. Searching and node splitting are done together in one pass.
		if (p->n == rope->max_nodes) { // node is full; split
			v = split_node(rope, u, v); // $v points to the parent of $p; when a new root is added, $v points to the root
			if (y + v->l < x) // if $v is not long enough after the split, we need to move both $p and its parent $v
				y += v->l, z += v->c[a], ++v, p = v->p;
		}
		u = p;
		if (v && x - y > v->l>>1) { // then search backwardly for the right node to descend
			p += p->n - 1; y += v->l; z += v->c[a];
			for (; y >= x; --p) y -= p->l, z -= p->c[a];
			++p;
		} else for (; y + p->l < x; ++p) y += p->l, z += p->c[a]; // then search forwardly
		assert(p - u < u->n);
		if (v) v->c[a] += rl, v->l += rl; // we should not change p->c[a] because this may cause troubles when p's child is split
		v = p; p = p->p; // descend
	} while (!u->is_bottom);
	rope->c[a] += rl; // $rope->c should be updated after the loop as adding a new root needs the old $rope->c counts
	if (cache) {
		if (cache->p != (uint8_t*)p) memset(cache, 0, sizeof(rpcache_t));
		n_runs = rle_insert_cached((uint8_t*)p, x - y, a, rl, cnt, v->c, &cache->beg, cache->bc);
		cache->p = (uint8_t*)p;
	} else n_runs = rle_insert((uint8_t*)p, x - y, a, rl, cnt, v->c);
	z += cnt[a];
	v->c[a] += rl; v->l += rl; // this should be after rle_insert(); otherwise rle_insert() won't work
	if (n_runs + RLE_MIN_SPACE > rope->block_len) {
		split_node(rope, u, v);
		if (cache) memset(cache, 0, sizeof(rpcache_t));
	}
	return z;
}

static rpnode_t *rope_count_to_leaf(const rope_t *rope, int64_t x, int64_t cx[6], int64_t *rest)
{
	rpnode_t *u, *v = 0, *p = rope->root;
	int64_t y = 0;
	int a;

	memset(cx, 0, 48);
	do {
		u = p;
		if (v && x - y > v->l>>1) { // search from the end
			p += p->n - 1; y += v->l;
			for (a = 0; a != 6; ++a) cx[a] += v->c[a];
			for (; y > x; --p) {
				y -= p->l;
				for (a = 0; a != 6; ++a) cx[a] -= p->c[a];
			}
			++p;
		} else { // search from the beginning
			for (; y + p->l <= x; ++p) {
				y += p->l;
				for (a = 0; a != 6; ++a) cx[a] += p->c[a];
			}
		}
		v = p; p = p->p;
	} while (!u->is_bottom);
	*rest = x - y;
	return v;
}

const rpnode_t *rope_leaf_at(const rope_t *rope, int64_t x, int64_t cx[6], int64_t *rest)
{ // the bottom entry holding symbol x < total, the counts before its leaf, and x's offset in the leaf
	return rope_count_to_leaf(rope, x, cx, rest);
}

int rope_rank2a(const rope_t *rope, int64_t x, int64_t y, int64_t *cx, int64_t *cy)
{
	rpnode_t *v;
	int64_t rest, tot = rope->c[0] + rope->c[1] + rope->c[2] + rope->c[3] + rope->c[4] + rope->c[5];
	int c = -1;
	if (x >= tot) {
		memcpy(cx, rope->c, 48);
		if (cy) memcpy(cy, cx, 48);
		return -1;
	}
	v = rope_count_to_leaf(rope, x, cx, &rest);
	if (y < x || cy == 0) {
		c = rle_rank1a((const uint8_t*)v->p, rest, cx, v->c);
	} else if (rest + (y - x) <= v->l) { // x and y are in the same block
		memcpy(cy, cx, 48);
		c = rle_rank2a((const uint8_t*)v->p, rest, rest + (y - x), cx, cy, v->c);
	} else { // in two different blocks
		c = rle_rank1a((const uint8_t*)v->p, rest, cx, v->c);
		if (y >= tot) {
			memcpy(cy, rope->c, 48);
		} else {
			v = rope_count_to_leaf(rope, y, cy, &rest);
			rle_rank1a((const uint8_t*)v->p, rest, cy, v->c);
		}
	}
	assert(c >= 0);
	return c;
}

/*****************************
 *** Rebuild with inserts ***
 *****************************/

// A rope rebuilt with new symbols merged in, instead of inserted one by one.
// Every insert position is known before the merge, so the old leaves are cut
// into pieces and each piece is merged and re-encoded by its own thread; only
// allocation and the tree above the leaves are built on one thread.

typedef struct {
	int64_t l, c[6];
	int n_bytes;
	uint8_t *buf; // encoded runs, without the 2-byte header
} rbblk_t;

typedef struct {
	int64_t n, m;
	rbblk_t *a;
	uint8_t *cur;
	int cur_bytes, cur_sym;
	int64_t cur_len, cur_l, cur_c[6];
} rbout_t;

typedef struct {
	const rope_t *r;
	const rpnode_t **leaf;  // the old bottom entries, in order
	int64_t *start;         // old position of each leaf's first symbol
	const int64_t *rank;    // new symbol i: pos = (rank[i]>>6) - off, symbol rank[i]>>3&7
	int64_t n_new, off;
	int64_t *lb, *nb;       // part k: leaves [lb[k],lb[k+1]), new symbols [nb[k],nb[k+1])
	rbout_t *out;
	int cap;                // bytes of runs per new leaf
} rbaux_t;

static inline int64_t rb_q(const rbaux_t *a, int64_t i) { return ((a->rank[i]>>6) - a->off) - i; } // old symbols before new symbol i

static void rbo_flush_block(rbout_t *o)
{
	rbblk_t *b;
	if (o->cur_bytes == 0) return;
	if (o->n == o->m) {
		o->m = o->m? o->m<<1 : 16;
		o->a = (rbblk_t*)realloc(o->a, o->m * sizeof(rbblk_t));
	}
	b = &o->a[o->n++];
	b->l = o->cur_l, b->n_bytes = o->cur_bytes, b->buf = o->cur;
	memcpy(b->c, o->cur_c, 48);
	o->cur = 0, o->cur_bytes = 0, o->cur_l = 0;
	memset(o->cur_c, 0, 48);
}

static inline void rbo_put_run(rbout_t *o, int c, int64_t l, int cap)
{ // append an encoded run; start a new leaf when this one is full
	if (o->cur == 0) o->cur = (uint8_t*)malloc(cap + 8);
	o->cur_bytes += rle_enc1(o->cur + o->cur_bytes, c, l);
	o->cur_l += l, o->cur_c[c] += l;
	if (o->cur_bytes + 8 > cap) rbo_flush_block(o);
}

static inline void rbo_add(rbout_t *o, int c, int64_t l, int cap)
{ // add symbols, joining a run with the one before
	if (l == 0) return;
	if (o->cur_len > 0 && o->cur_sym == c) { o->cur_len += l; return; }
	if (o->cur_len > 0) rbo_put_run(o, o->cur_sym, o->cur_len, cap);
	o->cur_sym = c, o->cur_len = l;
}

static void rb_worker(void *data, long k, int tid)
{
	rbaux_t *a = (rbaux_t*)data;
	rbout_t *o = &a->out[k];
	int64_t j, i = a->nb[k], ie = a->nb[k+1], pos;
	memset(o, 0, sizeof(rbout_t));
	pos = a->start[a->lb[k]];
	for (j = a->lb[k]; j < a->lb[k+1]; ++j) {
		const uint8_t *q = (const uint8_t*)a->leaf[j]->p, *end = q + 2 + *rle_nptr(q);
		for (q += 2; q < end;) {
			int c;
			int64_t l, t;
			rle_dec1(q, c, l);
			while (l > 0) {
				while (i < ie && rb_q(a, i) == pos) // new symbols before the next old symbol
					rbo_add(o, a->rank[i]>>3&7, 1, a->cap), ++i;
				t = i < ie? rb_q(a, i) - pos : l; // old symbols before the next new one
				if (t > l) t = l;
				rbo_add(o, c, t, a->cap);
				l -= t, pos += t;
			}
		}
	}
	for (; i < ie; ++i) // new symbols after the last old one in this piece
		rbo_add(o, a->rank[i]>>3&7, 1, a->cap);
	if (o->cur_len > 0) rbo_put_run(o, o->cur_sym, o->cur_len, a->cap);
	rbo_flush_block(o);
}

static void rb_count_leaves(const rpnode_t *u, int64_t *n)
{
	int i;
	if (u->is_bottom) { *n += u->n; return; }
	for (i = 0; i < u->n; ++i) rb_count_leaves(u[i].p, n);
}

static void rb_collect_leaves(const rpnode_t *u, const rpnode_t **a, int64_t *k)
{
	int i;
	for (i = 0; i < u->n; ++i)
		if (u->is_bottom) a[(*k)++] = &u[i];
		else rb_collect_leaves(u[i].p, a, k);
}

typedef struct {
	rbaux_t *a;
	uint8_t **dst;
	int64_t *first; // first new leaf of each part
} rbcopy_t;

static void rb_copy_worker(void *data, long k, int tid)
{
	rbcopy_t *c = (rbcopy_t*)data;
	rbout_t *o = &c->a->out[k];
	int64_t j;
	for (j = 0; j < o->n; ++j) {
		uint8_t *d = c->dst[c->first[k] + j];
		*rle_nptr(d) = o->a[j].n_bytes;
		memcpy(d + 2, o->a[j].buf, o->a[j].n_bytes);
		free(o->a[j].buf);
	}
}

rope_t *rope_merge_rebuild(const rope_t *r, const int64_t *rank, int64_t n_new, int64_t off, int n_threads,
						   void (*par_for)(int, void (*)(void*,long,int), void*, long))
{
	rbaux_t a;
	rbcopy_t cp;
	rope_t *nr;
	int64_t n_leaf = 0, k, j, n_part, tot_old = 0, n_blk = 0, per, fill;
	rpnode_t *lev, *next;
	int64_t n_lev;
	if (n_new == 0) return 0;
	memset(&a, 0, sizeof(a));
	a.r = r, a.rank = rank, a.n_new = n_new, a.off = off;
	a.cap = (r->block_len - 2 - RLE_MIN_SPACE) * 3 / 4; // leave room, so a later insert rarely splits at once
	rb_count_leaves(r->root, &n_leaf);
	a.leaf = (const rpnode_t**)malloc(n_leaf * sizeof(void*));
	a.start = (int64_t*)malloc((n_leaf + 1) * sizeof(int64_t));
	k = 0, rb_collect_leaves(r->root, a.leaf, &k);
	for (j = 0; j < n_leaf; ++j) a.start[j] = tot_old, tot_old += a.leaf[j]->l;
	a.start[n_leaf] = tot_old;

	// cut the old leaves into pieces of about the same length, and give each
	// piece the new symbols that go after its first old symbol's predecessors
	n_part = (int64_t)n_threads * 16;
	if (n_part > n_leaf) n_part = n_leaf > 0? n_leaf : 1;
	a.lb = (int64_t*)calloc(n_part + 1, sizeof(int64_t));
	a.nb = (int64_t*)calloc(n_part + 1, sizeof(int64_t));
	for (k = 1, j = 0; k < n_part; ++k) {
		int64_t want = tot_old / n_part * k;
		while (j < n_leaf && a.start[j] < want) ++j;
		a.lb[k] = j;
	}
	a.lb[n_part] = n_leaf;
	for (k = 1; k < n_part; ++k) {
		int64_t lo = a.nb[k-1], hi = n_new, s = a.start[a.lb[k]];
		while (lo < hi) { // the first new symbol with at least s old symbols before it
			int64_t mid = lo + (hi - lo) / 2;
			if (rb_q(&a, mid) < s) lo = mid + 1; else hi = mid;
		}
		a.nb[k] = lo;
	}
	a.nb[n_part] = n_new;
	a.out = (rbout_t*)calloc(n_part, sizeof(rbout_t));
	if (n_threads > 1 && par_for) par_for(n_threads, rb_worker, &a, n_part);
	else for (k = 0; k < n_part; ++k) rb_worker(&a, k, 0);

	// allocate the new leaves in order, then copy them on every thread
	nr = (rope_t*)calloc(1, sizeof(rope_t));
	nr->max_nodes = r->max_nodes, nr->block_len = r->block_len;
	nr->node = mp_init(sizeof(rpnode_t) * nr->max_nodes);
	nr->leaf = mp_init(nr->block_len);
	cp.a = &a;
	cp.first = (int64_t*)malloc((n_part + 1) * sizeof(int64_t));
	for (k = 0; k < n_part; ++k) cp.first[k] = n_blk, n_blk += a.out[k].n;
	cp.first[n_part] = n_blk;
	cp.dst = (uint8_t**)malloc(n_blk * sizeof(uint8_t*));
	for (j = 0; j < n_blk; ++j) cp.dst[j] = (uint8_t*)mp_alloc((mempool_t*)nr->leaf);
	if (n_threads > 1 && par_for) par_for(n_threads, rb_copy_worker, &cp, n_part);
	else for (k = 0; k < n_part; ++k) rb_copy_worker(&cp, k, 0);

	// the bottom entries, then each level above, three quarters full
	lev = (rpnode_t*)calloc(n_blk, sizeof(rpnode_t));
	for (k = 0, j = 0; k < n_part; ++k) {
		int64_t t;
		for (t = 0; t < a.out[k].n; ++t, ++j) {
			int b;
			lev[j].p = (rpnode_t*)cp.dst[j], lev[j].l = a.out[k].a[t].l;
			memcpy(lev[j].c, a.out[k].a[t].c, 48);
			for (b = 0; b < 6; ++b) nr->c[b] += lev[j].c[b];
		}
		free(a.out[k].a);
	}
	n_lev = n_blk;
	fill = nr->max_nodes * 3 / 4;
	for (per = 1;; ++per) { // per: the level, from the bottom
		int64_t n_next = (n_lev + fill - 1) / fill, t;
		next = (rpnode_t*)calloc(n_next, sizeof(rpnode_t));
		for (t = 0; t < n_next; ++t) {
			int64_t s = t * fill, e = s + fill < n_lev? s + fill : n_lev, x;
			rpnode_t *u = (rpnode_t*)mp_alloc((mempool_t*)nr->node);
			memcpy(u, lev + s, (e - s) * sizeof(rpnode_t));
			u->n = e - s, u->is_bottom = (per == 1);
			next[t].p = u;
			for (x = s; x < e; ++x) {
				int b;
				next[t].l += lev[x].l;
				for (b = 0; b < 6; ++b) next[t].c[b] += lev[x].c[b];
			}
		}
		free(lev);
		lev = next, n_lev = n_next;
		if (n_lev == 1) break;
	}
	nr->root = lev[0].p;
	free(lev);
	free(cp.dst); free(cp.first);
	free(a.out); free(a.lb); free(a.nb); free(a.leaf); free(a.start);
	return nr;
}

/*********************
 *** Rope iterator ***
 *********************/

void rope_itr_first(const rope_t *rope, rpitr_t *i)
{
	memset(i, 0, sizeof(rpitr_t));
	i->rope = rope;
	for (i->pa[i->d] = rope->root; !i->pa[i->d]->is_bottom;) // descend to the leftmost leaf
		++i->d, i->pa[i->d] = i->pa[i->d - 1]->p;
}

const uint8_t *rope_itr_next_block(rpitr_t *i)
{
	const uint8_t *ret;
	assert(i->d < ROPE_MAX_DEPTH); // a B+ tree should not be that tall
	if (i->d < 0) return 0;
	ret = (uint8_t*)i->pa[i->d][i->ia[i->d]].p;
	while (i->d >= 0 && ++i->ia[i->d] == i->pa[i->d]->n) i->ia[i->d--] = 0; // backtracking
	if (i->d >= 0)
		while (!i->pa[i->d]->is_bottom) // descend to the leftmost leaf
			++i->d, i->pa[i->d] = i->pa[i->d - 1][i->ia[i->d - 1]].p;
	return ret;
}

/***********
 *** I/O ***
 ***********/

void rope_print_node(const rpnode_t *p, FILE *fp)
{
	if (p->is_bottom) {
		int i;
		fputc('(', fp);
		for (i = 0; i < p->n; ++i) {
			uint8_t *block = (uint8_t*)p[i].p;
			const uint8_t *q = block + 2, *end = block + 2 + *rle_nptr(block);
			if (i) putchar(',');
			while (q < end) {
				int c = 0;
				int64_t j, l;
				rle_dec1(q, c, l);
				for (j = 0; j < l; ++j) fputc("$ACGTN"[c], fp);
			}
		}
		fputc(')', fp);
	} else {
		int i;
		fputc('(', fp);
		for (i = 0; i < p->n; ++i) {
			if (i) fputc(',', fp);
			rope_print_node(p[i].p, fp);
		}
		fputc(')', fp);
	}
}

void rope_dump_node(const rpnode_t *p, FILE *fp)
{
	int16_t i, n = p->n;
	uint8_t is_bottom = p->is_bottom;
	fwrite(&is_bottom, 1, 1, fp);
	fwrite(&n, 2, 1, fp);
	if (is_bottom) {
		for (i = 0; i < n; ++i) {
			fwrite(p[i].c, 8, 6, fp);
			fwrite(p[i].p, 1, *rle_nptr(p[i].p) + 2, fp);
		}
	} else {
		for (i = 0; i < p->n; ++i)
			rope_dump_node(p[i].p, fp);
	}
}

void rope_dump(const rope_t *r, FILE *fp)
{
	fwrite(&r->max_nodes, 4, 1, fp);
	fwrite(&r->block_len, 4, 1, fp);
	rope_dump_node(r->root, fp);
}

rpnode_t *rope_restore_node(const rope_t *r, FILE *fp, int64_t c[6])
{
	uint8_t is_bottom, a;
	int16_t i, n;
	rpnode_t *p;
	fread(&is_bottom, 1, 1, fp);
	fread(&n, 2, 1, fp);
	p = (rpnode_t*)mp_alloc((mempool_t*)r->node);
	p->is_bottom = is_bottom, p->n = n;
	if (is_bottom) {
		for (i = 0; i < n; ++i) {
			uint16_t *q;
			p[i].p = (rpnode_t*)mp_alloc((mempool_t*)r->leaf);
			q = rle_nptr(p[i].p);
			fread(p[i].c, 8, 6, fp);
			fread(q, 2, 1, fp);
			fread(q + 1, 1, *q, fp);
		}
	} else {
		for (i = 0; i < n; ++i)
			p[i].p = rope_restore_node(r, fp, p[i].c);
	}
	memset(c, 0, 48);
	for (i = 0; i < n; ++i) {
		p[i].l = 0;
		for (a = 0; a < 6; ++a)
			c[a] += p[i].c[a], p[i].l += p[i].c[a];
	}
	return p;
}

rope_t *rope_restore(FILE *fp)
{
	rope_t *r;
	r = (rope_t*)calloc(1, sizeof(rope_t));
	fread(&r->max_nodes, 4, 1, fp);
	fread(&r->block_len, 4, 1, fp);
	r->node = mp_init(sizeof(rpnode_t) * r->max_nodes);
	r->leaf = mp_init(r->block_len);
	r->root = rope_restore_node(r, fp, r->c);
	return r;
}
