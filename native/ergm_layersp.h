/* ===================================================================
   Layer-aware shared-partner and two-star terms of R's ergm.multi
   (twostarL, espL, dspL, nspL and their gw variants).

   A constituent whose code is one of
       LSP_CODE_D    9100   d-form: statistic = number of dyads of the base set with exactly d shared partners
       LSP_CODE_GW   9101   geometrically weighted form with fixed decay
       LSP_CODE_TS   9102   twostarL
   reads up to three logical layers at once, each one a kind-5 context of ergm_mcmc.c (a derived network on the actors):
       base  (con attr)   esp: the dyads with a tie, nsp: the dyads without a tie, dsp: none (all dyads)
       path1 (con cov)    the layer of one tie of a two-path / shared partnership
       path2 (p1 / 64)    the layer of the other tie
   p1 packs  nb1 * 65536 + path2 * 64 + type * 8 + inorder * 4 + sk, p2 holds d or the decay.
   type: 0 OTP, 1 ITP, 2 OSP, 3 ISP, 4 UTP (undirected), 5 B1 and 6 B2 (two-mode layers, undirected: b1dspL and b2dspL count the pairs of
   nodes of the first or of the second mode, nb1 = size of the first mode; the layers hold ties between the modes only);
   for twostarL 0 any, 1 out, 2 in, 3 path (inorder = distinct).
   sk: 0 esp, 1 nsp, 2 dsp.
   Unless inorder is set, a shared partner k counts when either of the two tie orders holds (R: any order): the number of
   k with (path1 tie, path2 tie) or (path2 tie, path1 tie).
   The change of the statistic for a toggle of a dyad of the network is computed as the statistic over the affected
   dyads (or centres) after minus before the derived networks are toggled; the derived networks are restored.
   =================================================================== */
#define LSP_CODE_D 9100
#define LSP_CODE_GW 9101
#define LSP_CODE_TS 9102

static unsigned *lsp_stamp = NULL;
static long lsp_stamp_cap = 0;
static unsigned lsp_gen = 0;
static long *lsp_ci = NULL, *lsp_cj = NULL;
static long lsp_ccap = 0, lsp_nc = 0;

static void lsp_free(void) {
	free(lsp_stamp); lsp_stamp = NULL; lsp_stamp_cap = 0; lsp_gen = 0;
	free(lsp_ci); free(lsp_cj); lsp_ci = NULL; lsp_cj = NULL; lsp_ccap = 0; lsp_nc = 0;
}

static adjlist_t *lsp_nb(graph_t *X, int inward, long v) {
	if (!X->directed) return &X->adj[v];
	return inward ? &X->inadj[v] : &X->outadj[v];
}

/* the two ties of the two-path with the partner k: first tie in X, second in Y */
static int lsp_l1(graph_t *X, int type, long i, long j, long k) {
	switch (type) {
		case 1: return has_edge(X, j, k);
		case 3: return has_edge(X, k, i);
		default: return has_edge(X, i, k);
	}
}
static int lsp_l2(graph_t *Y, int type, long i, long j, long k) {
	switch (type) {
		case 1: return has_edge(Y, k, i);
		case 2: return has_edge(Y, j, k);
		case 3: return has_edge(Y, k, j);
		default: return has_edge(Y, k, j);
	}
}
/* the partners k that the first tie in X allows */
static adjlist_t *lsp_first(graph_t *X, int type, long i, long j) {
	switch (type) {
		case 1: return lsp_nb(X, 0, j);
		case 3: return lsp_nb(X, 1, i);
		default: return lsp_nb(X, 0, i);
	}
}

/* number of shared partners of (i,j) */
static long lsp_sp(graph_t *g1, graph_t *g2, int type, int inord, long i, long j) {
	long cnt = 0, q;
	adjlist_t *a = lsp_first(g1, type, i, j);
	for (q = 0; q < a->len; q++) if (lsp_l2(g2, type, i, j, a->nb[q])) cnt++;
	if (!inord && g1 != g2) {
		a = lsp_first(g2, type, i, j);
		for (q = 0; q < a->len; q++) {
			long k = a->nb[q];
			if (lsp_l2(g1, type, i, j, k) && !(lsp_l1(g1, type, i, j, k) && lsp_l2(g2, type, i, j, k))) cnt++;
		}
	}
	return cnt;
}

static double lsp_wt(int gw, double par, long sp) {
	if (gw) return (sp <= 0) ? 0.0 : exp(par) * (1.0 - pow(1.0 - exp(-par), (double)sp));
	return (sp == (long)par) ? 1.0 : 0.0;
}

static void lsp_cand(graph_t *like, long i, long j) {
	long key;
	if (i == j) return;
	if (!like->directed && i > j) { long t = i; i = j; j = t; }
	key = i * (like->n + 1) + j;
	if (lsp_stamp[key] == lsp_gen) return;
	lsp_stamp[key] = lsp_gen;
	if (lsp_nc >= lsp_ccap) {
		lsp_ccap = lsp_ccap ? 2 * lsp_ccap : 256;
		lsp_ci = (long *)realloc(lsp_ci, (size_t)lsp_ccap * sizeof(long));
		lsp_cj = (long *)realloc(lsp_cj, (size_t)lsp_ccap * sizeof(long));
	}
	lsp_ci[lsp_nc] = i; lsp_cj[lsp_nc] = j; lsp_nc++;
}

/* the dyads whose number of shared partners can change when the dyad (u,v) of a path layer toggles */
static void lsp_paths(graph_t *like, int type, long u, long v) {
	long x, n = like->n;
	int o, no = like->directed ? 1 : 2;
	for (o = 0; o < no; o++) {
		long a = o ? v : u, b = o ? u : v;
		for (x = 1; x <= n; x++) {
			switch (type) {
				case 1: lsp_cand(like, x, a); lsp_cand(like, b, x); break;
				case 2: lsp_cand(like, a, x); lsp_cand(like, x, a); break;
				case 3: lsp_cand(like, b, x); lsp_cand(like, x, b); break;
				default: lsp_cand(like, a, x); lsp_cand(like, x, b); break;
			}
		}
	}
}

static void lsp_centre(graph_t *like, long c) {
	long key = c * (like->n + 1) + c;
	if (lsp_stamp[key] == lsp_gen) return;
	lsp_stamp[key] = lsp_gen;
	if (lsp_nc >= lsp_ccap) {
		lsp_ccap = lsp_ccap ? 2 * lsp_ccap : 256;
		lsp_ci = (long *)realloc(lsp_ci, (size_t)lsp_ccap * sizeof(long));
		lsp_cj = (long *)realloc(lsp_cj, (size_t)lsp_ccap * sizeof(long));
	}
	lsp_ci[lsp_nc] = c; lsp_cj[lsp_nc] = c; lsp_nc++;
}

/* twostarL at the centre c: types 0/1 out (undirected: any), 2 in, 3 path (in-tie of layer 1, out-tie of layer 2) */
static double lsp_twostar_c(graph_t *g1, graph_t *g2, int type, int distinct, long c) {
	long q, common = 0;
	adjlist_t *a1, *a2;
	switch (type) {
		case 2: a1 = lsp_nb(g1, 1, c); a2 = lsp_nb(g2, 1, c); break;
		case 3: a1 = lsp_nb(g1, 1, c); a2 = lsp_nb(g2, 0, c); break;
		default: a1 = lsp_nb(g1, 0, c); a2 = lsp_nb(g2, 0, c); break;
	}
	if (distinct) {
		for (q = 0; q < a1->len; q++) {
			long k = a1->nb[q];
			if (type == 2 ? has_edge(g2, k, c) : has_edge(g2, c, k)) common++;
		}
	}
	return (double)a1->len * (double)a2->len - (double)common;
}

static double lsp_change(const con_t *k, graph_t *g, long i, long j) {
	int idb = k->attr, id1 = k->cov;
	long pk = (long)k->p1;
	int id2 = (int)((pk >> 6) & 1023), type = (int)((pk >> 3) & 7), inord = (int)((pk >> 2) & 1), sk = (int)(pk & 3);
	long nb1 = pk >> 16;
	int ids[3], nt = 0, q, r, istwo = (k->code == LSP_CODE_TS), gw = (k->code == LSP_CODE_GW);
	long tu[3], tv[3];
	int tid[3];
	graph_t *gb = NULL, *g1 = NULL, *g2 = NULL, *like;
	double before = 0.0, after = 0.0, par = k->p2;
	ids[0] = idb; ids[1] = id1; ids[2] = id2;
	for (q = 0; q < 3; q++) {
		int dup = 0;
		if (ids[q] <= 0) continue;
		for (r = 0; r < q; r++) if (ids[r] == ids[q]) dup = 1;
		if (dup) continue;
		if (ctx_map(&g_ctx[ids[q] - 1], g, i, j) == 1) {
			tid[nt] = ids[q]; tu[nt] = g_ctx[ids[q] - 1].tbi[0]; tv[nt] = g_ctx[ids[q] - 1].tbj[0]; nt++;
		}
	}
	if (nt == 0) return 0.0;
	if (idb > 0) gb = &g_ctx[idb - 1].g;
	g1 = &g_ctx[id1 - 1].g;
	g2 = &g_ctx[id2 - 1].g;
	like = g1;
	if (lsp_stamp_cap < (like->n + 1) * (like->n + 1)) {
		free(lsp_stamp);
		lsp_stamp_cap = (like->n + 1) * (like->n + 1);
		lsp_stamp = (unsigned *)calloc((size_t)lsp_stamp_cap, sizeof(unsigned));
		lsp_gen = 0;
	}
	lsp_gen++;
	lsp_nc = 0;
	for (q = 0; q < nt; q++) {
		int isb = (tid[q] == idb), isp1 = (tid[q] == id1), isp2 = (tid[q] == id2);
		if (istwo) {
			/* the centres whose two-star count can change */
			if (!like->directed) { lsp_centre(like, tu[q]); lsp_centre(like, tv[q]); }
			else if (type <= 1) lsp_centre(like, tu[q]);
			else if (type == 2) lsp_centre(like, tv[q]);
			else {
				if (isp1) lsp_centre(like, tv[q]);
				if (isp2) lsp_centre(like, tu[q]);
			}
			continue;
		}
		if (isb && sk != 2) lsp_cand(like, tu[q], tv[q]);
		if (isp1 || isp2) lsp_paths(like, type, tu[q], tv[q]);
	}
	for (r = 0; r < 2; r++) {
		long t;
		double tot = 0.0;
		for (t = 0; t < lsp_nc; t++) {
			long a = lsp_ci[t], b = lsp_cj[t];
			if (istwo) { tot += lsp_twostar_c(g1, g2, type, inord, a); continue; }
			if (type == 5 && (a > nb1 || b > nb1)) continue;
			if (type == 6 && (a <= nb1 || b <= nb1)) continue;
			if (sk == 0 && !has_edge(gb, a, b)) continue;
			if (sk == 1 && has_edge(gb, a, b)) continue;
			tot += lsp_wt(gw, par, lsp_sp(g1, g2, type, inord, a, b));
		}
		if (r == 0) {
			before = tot;
			for (q = 0; q < nt; q++) toggle_core(&g_ctx[tid[q] - 1].g, tu[q], tv[q]);
		}
		else after = tot;
	}
	for (q = nt - 1; q >= 0; q--) toggle_core(&g_ctx[tid[q] - 1].g, tu[q], tv[q]);
	return after - before;
}
