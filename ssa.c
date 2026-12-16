#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include "rb3priv.h"
#include "fm-index.h"
#include "kalloc.h"
#include "kthread.h"
#include "ketopt.h"
#include "ksort.h"

/********************
 * ssa construction *
 ********************/

typedef struct { size_t n, m; uint64_t *a; } uint64_v;

static void ssa_gen1(void *km, const rb3_fmi_t *f, rb3_ssa_t *sa, int64_t k, uint64_v *buf)
{
	int32_t c, mask = (1<<sa->ss) - 1;
	int64_t ok[RB3_ASIZE], k0 = k, l = 0;
	size_t i;
	buf->n = 0;
	do {
		++l;
		c = rb3_fmi_rank1a(f, k, ok);
		k = f->acc[c] + ok[c];
		if (c) {
			if (((k - f->acc[1]) & mask) == 0) {
				int64_t x = (k - f->acc[1]) >> sa->ss;
				assert(x < sa->n_ssa);
				sa->ssa[x] = l;
				Kgrow(km, uint64_t, buf->a, buf->n, buf->m);
				buf->a[buf->n++] = x;
			}
		} else sa->r2i[k] = k0;
	} while (c);
	for (i = 0; i < buf->n; ++i)
		sa->ssa[buf->a[i]] = (l - 1 - sa->ssa[buf->a[i]]) << sa->ms | k0;
}

typedef struct {
	void **km;
	const rb3_fmi_t *f;
	rb3_ssa_t *sa;
	uint64_v *buf;
	int64_t beg; // the first sentinel walked
} worker_t;

static void worker(void *data, long i, int tid)
{
	worker_t *w = (worker_t*)data;
	ssa_gen1(w->km[tid], w->f, w->sa, w->beg + i, &w->buf[tid]);
}

/* With rb3_ssa_walks > 1 (ssa -w) on an FMD, each thread keeps that many
 * walks going and moves them in rounds: it prefetches every walk's blocks,
 * then ranks each, prefetching the next frame, so the memory waits of
 * different walks overlap. A slot whose walk ends takes the next sentinel
 * from a shared counter. Each walk writes its own entries, so the .ssa is
 * the same as ssa_gen1() gives. */
#define RB3_SSA_MAX_WALKS 64
int rb3_ssa_walks = 1;

typedef struct {
	void **km;
	const rb3_fmi_t *f;
	rb3_ssa_t *sa;
	int64_t beg, end, next; // sentinels [beg, end); next, the next one to start, taken atomically
	int n_threads, w;
} ssapool_t;

static void worker_ssa_pool(void *data, long t, int tid)
{
	ssapool_t *p = (ssapool_t*)data;
	const rb3_fmi_t *f = p->f;
	const rld_t *e = f->e;
	rb3_ssa_t *sa = p->sa;
	void *km = p->km[tid];
	int64_t k[RB3_SSA_MAX_WALKS], k0[RB3_SSA_MAX_WALKS], l[RB3_SSA_MAX_WALKS], mask = (1LL<<sa->ss) - 1;
	uint64_v buf[RB3_SSA_MAX_WALKS];
	int act[RB3_SSA_MAX_WALKS], j, live = 0;
	memset(buf, 0, sizeof(buf));
	for (j = 0; j < p->w; ++j) { // slot j of task t starts sentinel beg + j * n_threads + t
		int64_t i = p->beg + (int64_t)j * p->n_threads + t;
		act[j] = i < p->end;
		if (act[j]) k[j] = k0[j] = i, l[j] = 0, ++live, rld_prefetch_frame(e, i);
	}
	while (live > 0) {
		for (j = 0; j < p->w; ++j)
			if (act[j]) rld_prefetch_blk(e, k[j]);
		for (j = 0; j < p->w; ++j) { // as ssa_gen1(), one step
			uint64_t ok[RLD_MAX_ASIZE+1];
			int c;
			size_t i;
			if (!act[j]) continue;
			++l[j];
			c = rld_rank1a(e, k[j], ok);
			k[j] = f->acc[c] + ok[c];
			if (c) {
				if (((k[j] - f->acc[1]) & mask) == 0) {
					int64_t x = (k[j] - f->acc[1]) >> sa->ss;
					assert(x < sa->n_ssa);
					sa->ssa[x] = l[j];
					Kgrow(km, uint64_t, buf[j].a, buf[j].n, buf[j].m);
					buf[j].a[buf[j].n++] = x;
				}
				rld_prefetch_frame(e, k[j]);
				continue;
			}
			sa->r2i[k[j]] = k0[j]; // the walk is done
			for (i = 0; i < buf[j].n; ++i)
				sa->ssa[buf[j].a[i]] = (l[j] - 1 - sa->ssa[buf[j].a[i]]) << sa->ms | k0[j];
			buf[j].n = 0;
			k[j] = __sync_fetch_and_add(&p->next, 1);
			if (k[j] < p->end) k0[j] = k[j], l[j] = 0, rld_prefetch_frame(e, k[j]);
			else act[j] = 0, --live;
		}
	}
	for (j = 0; j < p->w; ++j) kfree(km, buf[j].a);
}

rb3_ssa_t *rb3_ssa_gen2(const rb3_fmi_t *f, int ssa_shift, int n_threads, int64_t beg, int64_t end)
{ // walk only the sequences of sentinels [beg, end); the rest of the arrays stay 0, for rb3_ssa_or()
	rb3_ssa_t *sa;
	worker_t *w;
	int i;

	sa = RB3_CALLOC(rb3_ssa_t, 1);
	sa->ss = ssa_shift;
	sa->m = f->acc[1];
	for (sa->ms = 1; 1LL<<sa->ms < sa->m; ++sa->ms) {}
	sa->n_ssa = (f->acc[RB3_ASIZE] - f->acc[1] + (1LL<<sa->ss) - 1LL) >> sa->ss;
	sa->r2i = RB3_CALLOC(uint64_t, sa->m);
	sa->ssa = RB3_CALLOC(uint64_t, sa->n_ssa);
	if (beg < 0) beg = 0;
	if (end < 0 || end > sa->m) end = sa->m;

	w = RB3_CALLOC(worker_t, 1);
	w->km = RB3_CALLOC(void*, n_threads);
	for (i = 0; i < n_threads; ++i)
		w->km[i] = km_init();
	w->buf = RB3_CALLOC(uint64_v, n_threads);
	w->sa = sa, w->f = f, w->beg = beg;

	if (end > beg && f->is_fmd && rb3_ssa_walks > 1) { // a pool of walks on each thread
		ssapool_t p;
		p.km = w->km, p.f = f, p.sa = sa, p.beg = beg, p.end = end, p.n_threads = n_threads;
		p.w = rb3_ssa_walks < RB3_SSA_MAX_WALKS? rb3_ssa_walks : RB3_SSA_MAX_WALKS;
		p.next = beg + (int64_t)p.w * n_threads; // the first round deals out the sentinels before next
		kt_for(n_threads, worker_ssa_pool, &p, n_threads);
	} else if (end > beg) kt_for(n_threads, worker, w, end - beg);

	for (i = 0; i < n_threads; ++i)
		km_destroy(w->km[i]);
	free(w->km); free(w->buf); free(w);
	return sa;
}

rb3_ssa_t *rb3_ssa_gen(const rb3_fmi_t *f, int ssa_shift, int n_threads)
{
	return rb3_ssa_gen2(f, ssa_shift, n_threads, 0, -1);
}

int rb3_ssa_or(rb3_ssa_t *sa, const rb3_ssa_t *b)
{ // add part b to sa: each entry is written by one walk, and 0 in every other part
	int64_t i;
	if (sa->ss != b->ss || sa->ms != b->ms || sa->m != b->m || sa->n_ssa != b->n_ssa) return -1;
	for (i = 0; i < sa->m; ++i) sa->r2i[i] |= b->r2i[i];
	for (i = 0; i < sa->n_ssa; ++i) sa->ssa[i] |= b->ssa[i];
	return 0;
}

void rb3_ssa_destroy(rb3_ssa_t *sa)
{
	if (sa == 0) return;
	if (sa->map) munmap(sa->map, sa->map_len);
	else free(sa->r2i), free(sa->ssa);
	free(sa);
}

/**************
 * Compute SA *
 **************/

int64_t rb3_ssa(const rb3_fmi_t *f, const rb3_ssa_t *sa, int64_t k, int64_t *si)
{
	int32_t c, mask = (1<<sa->ss) - 1;
	int64_t x = 0;
	int64_t ok[RB3_ASIZE];
	uint64_t v;
	*si = -1;
	if (k >= f->acc[6]) return -1;
	while (k < f->acc[1] || ((k - f->acc[1]) & mask)) {
		++x;
		c = rb3_fmi_rank1a(f, k, ok);
		k = f->acc[c] + ok[c];
		if (c == 0) {
			*si = rb3_ssa_r2i(sa, k);
			return x - 1;
		}
	}
	k = (k - f->acc[1]) >> sa->ss;
	v = rb3_ssa_val(sa, k);
	*si = v & ((1ULL<<sa->ms) - 1);
	return x + (v >> sa->ms);
}

typedef struct {
	int64_t off;
	int64_t lo, hi;
} ssa_intv_t;

#define intv_lt(x, y) ((x).hi - (x).lo < (y).hi - (y).lo)
KSORT_INIT(ssa_intv, ssa_intv_t, intv_lt)

typedef struct {
	int64_t n_sa, max_sa, n0;
	int32_t n_a, m_a;
	ssa_intv_t *a;
	rb3_pos_t *sa;
	void *km;
} ssa_aux_t;

static inline void ssa_add_intv1(ssa_aux_t *aux, int64_t lo, int64_t hi, int64_t off)
{
	Kgrow(aux->km, ssa_intv_t, aux->a, aux->n_a, aux->m_a);
	aux->a[aux->n_a].off = off, aux->a[aux->n_a].lo = lo, aux->a[aux->n_a].hi = hi;
	aux->n_a++;
	ks_heapup_ssa_intv(aux->n_a, aux->a);
}

static int32_t ssa_add_intv(const rb3_ssa_t *ssa, ssa_aux_t *aux, int64_t lo, int64_t hi, int64_t off)
{
	int64_t m = aux->n0;
	int64_t k = ((lo - m) >> ssa->ss << ssa->ss) + m;
	if (aux->n_sa == aux->max_sa) return -1;
	for (; k < hi; k += 1LL << ssa->ss) {
		int64_t l = (k - m) >> ssa->ss;
		uint64_t v;
		if (k < lo) continue;
		assert(l < ssa->n_ssa && aux->n_sa < aux->max_sa);
		v = rb3_ssa_val(ssa, l);
		aux->sa[aux->n_sa].sid = v & ((1LL << ssa->ms) - 1);
		aux->sa[aux->n_sa].pos = off + (v >> ssa->ms);
		aux->n_sa++;
		if (aux->n_sa == aux->max_sa) return -1;
		if (lo < k) ssa_add_intv1(aux, lo, k, off);
		lo = k + 1;
	}
	ssa_add_intv1(aux, lo, hi, off);
	return 0;
}

int64_t rb3_ssa_multi(void *km, const rb3_fmi_t *f, const rb3_ssa_t *ssa, int64_t lo, int64_t hi, int64_t max_sa, rb3_pos_t *sa)
{
	ssa_aux_t aux;
	int64_t ok[RB3_ASIZE], ol[RB3_ASIZE];
	if (max_sa == 0 || lo >= hi) return 0;
	memset(&aux, 0, sizeof(aux));
	aux.max_sa = max_sa < hi - lo? max_sa : hi - lo;
	aux.m_a = 256, aux.n_a = 0;
	aux.a = Kmalloc(km, ssa_intv_t, aux.m_a);
	aux.km = km, aux.sa = sa, aux.n0 = f->acc[1];
	ssa_add_intv(ssa, &aux, lo, hi, 0);
	while (aux.n_a > 0 && aux.n_sa < aux.max_sa) {
		int64_t l;
		int32_t c;
		ssa_intv_t x = aux.a[0];
		--aux.n_a;
		if (aux.n_a > 0) { // maintain heap
			aux.a[0] = aux.a[aux.n_a];
			ks_heapdown_ssa_intv(0, aux.n_a, aux.a);
		}
		rb3_fmi_rank2a(f, x.lo, x.hi, ok, ol);
		for (l = ok[0]; l < ol[0]; ++l) { // reaching sentinels
			aux.sa[aux.n_sa].sid = rb3_ssa_r2i(ssa, l);
			aux.sa[aux.n_sa].pos = x.off;
			aux.n_sa++;
			if (aux.n_sa == aux.max_sa) goto end_ssa_multi;
		}
		for (c = 1; c < 6; ++c)
			if (ok[c] < ol[c])
				ssa_add_intv(ssa, &aux, f->acc[c] + ok[c], f->acc[c] + ol[c], x.off + 1);
	}
end_ssa_multi:
	kfree(km, aux.a);
	return aux.n_sa;
}

/***********
 * ssa I/O *
 ***********/

int rb3_ssa_dump(const rb3_ssa_t *sa, const char *fn)
{
	uint32_t y;
	FILE *fp;
	fp = fn && strcmp(fn, "-")? fopen(fn, "wb") : fdopen(1, "wb");
	if (fp == 0) return -1;
	fwrite("SSA\1", 1, 4, fp);
	y = sa->ss; fwrite(&y, 4, 1, fp);
	y = sa->ms; fwrite(&y, 4, 1, fp);
	fwrite(&sa->m, 8, 1, fp);
	fwrite(&sa->n_ssa, 8, 1, fp);
	if (sa->map) { // the arrays as they are in the mapped file
		fwrite(sa->r2i_m, 8, sa->m, fp);
		fwrite(sa->ssa_m, 8, sa->n_ssa, fp);
	} else {
		fwrite(sa->r2i, 8, sa->m, fp);
		fwrite(sa->ssa, 8, sa->n_ssa, fp);
	}
	fclose(fp);
	return 0;
}

rb3_ssa_t *rb3_ssa_restore(const char *fn)
{
	FILE *fp;
	uint32_t y;
	char magic[4];
	rb3_ssa_t *sa;

	fp = fn && strcmp(fn, "-")? fopen(fn, "rb") : fdopen(0, "rb");
	if (fp == 0) return 0;
	fread(magic, 1, 4, fp);
	if (strncmp(magic, "SSA\1", 4) != 0) return 0; // wrong magic
	sa = RB3_CALLOC(rb3_ssa_t, 1);
	fread(&y, 4, 1, fp); sa->ss = y;
	fread(&y, 4, 1, fp); sa->ms = y;
	fread(&sa->m, 8, 1, fp);
	fread(&sa->n_ssa, 8, 1, fp);
	sa->r2i = RB3_CALLOC(uint64_t, sa->m);
	sa->ssa = RB3_CALLOC(uint64_t, sa->n_ssa);
	if (sa->ssa == 0 || sa->r2i == 0) {
		free(sa->r2i); free(sa->ssa); free(sa);
		return 0;
	}
	fread(sa->r2i, 8, sa->m, fp);
	fread(sa->ssa, 8, sa->n_ssa, fp);
	fclose(fp);
	return sa;
}

/* rb3_ssa_map() maps a .ssa file read-only, as rb3_ssa_dump() wrote it, instead
 * of reading it into memory. On a RAM disk the pages are the RAM disk's own, so
 * every process shares one copy and nothing is read at load. It returns NULL
 * when the file is missing, or its size isn't 28 + 8 * (m + n_ssa) bytes, as a
 * truncated copy's would not be. */
rb3_ssa_t *rb3_ssa_map(const char *fn)
{
	int fd;
	struct stat st;
	uint8_t *a;
	uint32_t ss, ms;
	int64_t m, n_ssa;
	uint64_t n;
	rb3_ssa_t *sa;

	if ((fd = open(fn, O_RDONLY)) < 0) return 0;
	if (fstat(fd, &st) < 0 || st.st_size < 28) {
		close(fd);
		return 0;
	}
	a = (uint8_t*)mmap(0, st.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
	close(fd);
	if (a == (uint8_t*)MAP_FAILED) return 0;
	memcpy(&ss, a + 4, 4);
	memcpy(&ms, a + 8, 4);
	memcpy(&m, a + 12, 8);
	memcpy(&n_ssa, a + 20, 8);
	n = (st.st_size - 28) / 8; // the number of 64-bit entries the file holds
	// rb3_ssa() masks with (1<<ss) - 1 in an int, and ssa_add_intv() with
	// (1LL<<ms) - 1, so larger shifts would overflow
	if (memcmp(a, "SSA\1", 4) != 0 || ss > 30 || ms < 1 || ms > 62 || (st.st_size - 28) % 8 != 0
		|| m < 0 || n_ssa < 0 || (uint64_t)m > n || (uint64_t)n_ssa != n - m) {
		munmap(a, st.st_size);
		return 0;
	}
	sa = RB3_CALLOC(rb3_ssa_t, 1);
	sa->ss = ss, sa->ms = ms, sa->m = m, sa->n_ssa = n_ssa;
	sa->r2i_m = a + 28;
	sa->ssa_m = a + 28 + 8 * m;
	sa->map = a, sa->map_len = st.st_size;
	return sa;
}

/*******************
 * main() function *
 *******************/

int main_ssa(int argc, char *argv[])
{
	int c, n_threads = 4, ssa_shift = 8, join = 0;
	int64_t beg = 0, end = -1;
	rb3_ssa_t *sa;
	rb3_fmi_t f;
	char *fn = 0;
	ketopt_t o = KETOPT_INIT;

	while ((c = ketopt(&o, argc, argv, 1, "t:s:o:r:mw:", 0)) >= 0) {
		if (c == 't') n_threads = atoi(o.arg);
		else if (c == 's') ssa_shift = atoi(o.arg);
		else if (c == 'o') fn = o.arg;
		else if (c == 'm') join = 1;
		else if (c == 'w') rb3_ssa_walks = atoi(o.arg) > 1? atoi(o.arg) : 1;
		else if (c == 'r') {
			char *p;
			beg = strtoll(o.arg, &p, 10);
			if (*p != ',' || (end = strtoll(p + 1, &p, 10)) < beg || *p != 0) {
				fprintf(stderr, "[E::%s] -r takes FIRST,END, the sentinels whose sequences to walk\n", __func__);
				return 1;
			}
		}
	}
	if (argc == o.ind) {
		fprintf(stderr, "Usage: ropebwt3 ssa [options] <in.fmd>\n");
		fprintf(stderr, "       ropebwt3 ssa -m [-o out.ssa] <part1.ssa> [...]\n");
		fprintf(stderr, "Options:\n");
		fprintf(stderr, "  -t INT     number of threads [%d]\n", n_threads);
		fprintf(stderr, "  -s INT     sample rate one SA per 2**INT bases [%d]\n", ssa_shift);
		fprintf(stderr, "  -r INT,INT walk only the sequences of sentinels FIRST to END-1, for a part to join with -m []\n");
		fprintf(stderr, "  -m         join parts made with -r into one .ssa\n");
		fprintf(stderr, "  -w INT     walks per thread, interleaved to overlap memory reads (FMD) [%d]\n", rb3_ssa_walks);
		fprintf(stderr, "  -o FILE    output to file [stdout]\n");
		return 1;
	}
	if (join) { // OR the parts: every entry is written by the one part that walks it
		int i;
		int64_t k, z_r2i = 0, z_ssa = 0;
		sa = rb3_ssa_restore(argv[o.ind]);
		if (sa == 0) {
			fprintf(stderr, "[E::%s] failed to read '%s'\n", __func__, argv[o.ind]);
			return 1;
		}
		for (i = o.ind + 1; i < argc; ++i) {
			rb3_ssa_t *b;
			b = rb3_ssa_restore(argv[i]);
			if (b == 0 || rb3_ssa_or(sa, b) < 0) {
				fprintf(stderr, "[E::%s] failed to read '%s', or it belongs to another index\n", __func__, argv[i]);
				rb3_ssa_destroy(b); rb3_ssa_destroy(sa);
				return 1;
			}
			rb3_ssa_destroy(b);
		}
		for (k = 0; k < sa->m; ++k) z_r2i += (sa->r2i[k] == 0);
		for (k = 0; k < sa->n_ssa; ++k) z_ssa += (sa->ssa[k] == 0);
		// a whole .ssa has one 0 in r2i, for sequence 0, and at most one in ssa
		fprintf(stderr, "[M::%s] joined %d parts; zero entries: r2i %ld, ssa %ld\n", __func__, argc - o.ind, (long)z_r2i, (long)z_ssa);
		rb3_ssa_dump(sa, fn);
		rb3_ssa_destroy(sa);
		return 0;
	}
	rb3_fmi_restore(&f, argv[o.ind], 0);
	if (f.e == 0 && f.r == 0) {
		fprintf(stderr, "[E::%s] failed to load the FM-index\n", __func__);
		return 1;
	}
	if (rb3_dense_rank && f.e) { // RB3_DENSE_RANK=1: the walks rank in a view of the index with a frame per small block; the .ssa is the same
		rld_t *e = f.e;
		f.e = rld_dense_view(e);
		sa = rb3_ssa_gen2(&f, ssa_shift, n_threads, beg, end);
		rld_dense_free(f.e);
		f.e = e;
	} else sa = rb3_ssa_gen2(&f, ssa_shift, n_threads, beg, end);

	rb3_ssa_dump(sa, fn);
	rb3_fmi_free(&f);
	rb3_ssa_destroy(sa);
	return 0;
}
