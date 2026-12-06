/* ergm_valued.h: evaluator and Metropolis sampler for ERGMs with valued ties (nwergm valued; R ergm with response=, ergm.count).
   Included by ergm_mcmc.c; entry point vd_stata_call() (modes 40 and 41, dispatched at the very top of stata_call()).

   A model is a list of leaf terms (statistics of the valued network), optionally followed by a short register program (operators
   Sum, Exp, Log, Prod of R ergm); the coefficients belong to the output registers. Leaf kinds (same numbering as class ErgmVd in unw_ergm.do):
     1..10   separable: sum over dyads of weight(i,j) * g(y)   g: 1 y^p  2 y!=0  3 y>=t  4 y<=t  5 y>t  6 y<t  7 |y-v|<=tol
                         8 interval  9 log(y!)  10 log(y!)+log((t-y)!)
     101 mutual  102/103/104 nodecovar, nodeicovar, nodeocovar  105/106 transitive/cyclical weights
     201..213 binary terms of the network of nonzero ties (R: B(formula, "nonzero")): 201 mutual 202 triangle 203 ttriple 204 ctriple
              205 twopath 206 istar(k) 207 ostar(k) 208 kstar(k) 209 degree(d) 210 idegree(d) 211 odegree(d) 212 isolates 213 concurrent
   Wire: variables of the current frame (see vd_stata_call), arguments in the string.
   Modes: 40 statistics of the network in y (output o1[0..nout)); 41 sample (o1, row-major draw*nout; final network in y, final statistics in sf). */

#define VD_MAXATTR 64
#define VD_MAXEC 64

typedef struct {
	int kind, wtype, wattr;
	int x;                   /* separable terms: Symmetrize rule (1 weak, 2 strong, 3 upper, 4 lower); transitiveweights: 1 = count ties (transitiveties) */
	double p[4], wp1, wp2;
	double *S, *Q, T;        /* covariance terms: row (or column) sums of z, of z^2 and total of z, of the uncentred values */
	double cur;              /* current value of covariance terms */
	double SS, QQ;           /* covariance terms: sum of S^2 and of Q over the nodes (the value is a closed form of T, SS, QQ) */
	long ncommit;
	double *comb;            /* weights terms: aggregated two-path value of every dyad */
	double *ta, *tb;         /* weights terms: trial values of comb[a][.] and comb[.][b] of the last delta */
	long *cc, *tac, *tbc;    /* weights terms with combine max: number of two-paths that attain the maximum (comb) and its trial values */
	long ta_a, ta_b;
} vd_term_t;

typedef struct {
	long n, dir, refk, L, nops, nout, nattr, nec, nix, nsw;
	long bip;                /* two-mode (bipartite) network: number of first-mode nodes (nodes 0..bip-1), else 0 */
	double r1, r2;
	double *Y;               /* n*n, row-major, full symmetric matrix for undirected networks */
	double *YT;              /* transpose of Y (kept for the weights terms: contiguous reads of columns) */
	double *free;            /* n*n, 1 = dyad is sampled */
	vd_term_t *T;
	double *op;              /* nops x 7: type (1 linear, 2 exp, 3 log), nin, out start, nout, index offset, param, weight offset */
	double *ix, *sw;
	long *osel;
	double *attr[VD_MAXATTR];
	double *ec[VD_MAXEC];
	long *outd, *ind;        /* numbers of nonzero out- and in-ties (undirected: both = degree) */
	int needdeg;
} vd_t;

#define VY(V, i, j) ((V)->Y[(i) * (V)->n + (j)])
/* a dyad of the network: all dyads, or only the dyads between the two modes of a bipartite network */
#define VVALID(V, i, j) (!(V)->bip || (((i) < (V)->bip) != ((j) < (V)->bip)))

/* lgamma(y + 1) of the integer tie values from a table (the same values as lgamma(), which is slow) */
#define VD_LGTAB 1024
static double vd_lgtab[VD_LGTAB];
static int vd_lgtab_on = 0;
static inline double vd_lgf(double y) {
	if (y >= 0.0 && y < (double)VD_LGTAB) {
		long k = (long)y;
		if ((double)k == y) return vd_lgtab[k];
	}
	return lgamma(y + 1.0);
}
static void vd_lgtab_init(void) {
	long k;
	if (vd_lgtab_on) return;
	for (k = 0; k < VD_LGTAB; k++) vd_lgtab[k] = lgamma((double)k + 1.0);
	vd_lgtab_on = 1;
}

static double vd_logh(const vd_t *V, double y) {
	switch ((int)V->refk) {
	case 1: return -vd_lgf(y);
	case 2: return vd_lgf(V->r1) - vd_lgf(y) - vd_lgf(V->r1 - y);
	case 5: return -0.5 * y * y;
	}
	return 0.0;
}

static int vd_insupport(const vd_t *V, double y) {
	if (V->refk == 5) return 1;
	if (V->refk == 6) return y >= V->r1 && y <= V->r2;
	if (y != floor(y)) return 0;
	if (V->refk == 1 || V->refk == 3) return y >= 0;
	if (V->refk == 2) return y >= 0 && y <= V->r1;
	return y >= V->r1 && y <= V->r2;
}

static double vd_sepg(const vd_term_t *t, double y) {
	switch (t->kind) {
	case 1: return t->p[0] == 1.0 ? y : pow(y, t->p[0]);
	case 2: return y != 0.0;
	case 3: return y >= t->p[0];
	case 4: return y <= t->p[0];
	case 5: return y > t->p[0];
	case 6: return y < t->p[0];
	case 7: return fabs(y - t->p[0]) <= t->p[1];
	case 8: return ((t->p[2] != 0.0 ? y > t->p[0] : y >= t->p[0]) && (t->p[3] != 0.0 ? y < t->p[1] : y <= t->p[1])) ? 1.0 : 0.0;
	case 9: return vd_lgf(y);
	}
	return vd_lgf(y) + vd_lgf(t->p[0] - y);
}

static double vd_wval(const vd_t *V, const vd_term_t *t, long i, long j) {
	double xi, xj;
	const double *x;
	if (t->wtype == 0) return 1.0;
	if (t->wtype == 1) return V->ec[t->wattr - 1][i * V->n + j];
	x = V->attr[t->wattr - 1];
	xi = x[i]; xj = x[j];
	switch (t->wtype) {
	case 2: return xi + xj;
	case 3: return xj;
	case 4: return xi;
	case 5: return pow(fabs(xi - xj), t->wp1);
	case 6: return pow(xi - xj, t->wp1);
	case 7: return xi == xj;
	case 8: return xi == t->wp1 && xj == t->wp1;
	case 9: return (double)(xi == t->wp1) + (double)(xj == t->wp1);
	case 10: return (double)(i + 1 == (long)t->wp1);
	case 11: return (double)(j + 1 == (long)t->wp1);
	case 12: return (double)(xi == t->wp1);                          /* b1factor */
	case 13: return (double)(xj == t->wp1);                          /* b2factor */
	case 14: return (double)(xi == t->wp1 && xj == t->wp2);          /* bipartite nodemix */
	case 15: return (double)(i + 1 == (long)t->wp1) + (double)(j + 1 == (long)t->wp1);   /* sociality (undirected) */
	case 16: return (double)(fabs(xi - xj) == t->wp1);                                    /* absdiffcat */
	case 17: return (double)((xi == t->wp1 && xj == t->wp2) || (xi == t->wp2 && xj == t->wp1));   /* nodemix, mm (undirected) */
	}
	return 1.0;
}

static double vd_nz(const vd_t *V, long i, long j) { return VY(V, i, j) != 0.0 ? 1.0 : 0.0; }

/* ---- nodecovar family ---- */
static double vd_zf(const vd_term_t *t, double y) { return t->p[1] != 0.0 ? sqrt(y) : y; }

/* value of a covariance term from the total T, the sum of squared row (column) sums SS and the sum of the squared values QQ (closed form of
   sum_i (S_i - mu (n-1))^2 - (Q_i - 2 mu S_i + mu^2 (n-1)), with sum_i S_i = T) */
static inline double vd_cov_val(const vd_t *V, const vd_term_t *t, double Tt, double SS, double QQ) {
	double nn = (double)V->n, a = nn - 1.0, mu = 0.0;
	if (t->p[0] != 0.0) mu = Tt / (nn * a);
	return (SS - 2.0 * mu * a * Tt + nn * mu * mu * a * a - QQ + 2.0 * mu * Tt - nn * mu * mu * a) / (nn - 2.0) / (V->dir ? 1.0 : 2.0);
}

static void vd_cov_sums(const vd_t *V, vd_term_t *t) {
	long n = V->n, i;
	double ss = 0.0, qq = 0.0;
	for (i = 0; i < n; i++) { ss += t->S[i] * t->S[i]; qq += t->Q[i]; }
	t->SS = ss; t->QQ = qq;
}

static void vd_cov_init(const vd_t *V, vd_term_t *t) {
	long n = V->n, i, j;
	double z;
	t->T = 0.0;
	t->ncommit = 0;
	for (i = 0; i < n; i++) { t->S[i] = 0.0; t->Q[i] = 0.0; }
	for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
		if (i == j) continue;
		z = vd_zf(t, VY(V, i, j));
		t->T += z;
		if (t->kind == 103) { t->S[j] += z; t->Q[j] += z * z; }
		else { t->S[i] += z; t->Q[i] += z * z; }
	}
	vd_cov_sums(V, t);
	t->cur = vd_cov_val(V, t, t->T, t->SS, t->QQ);
}

/* change of the term when y[a][b] goes o -> v (undirected: both orientations) */
static double vd_cov_delta(const vd_t *V, const vd_term_t *t, long a, long b, double o, double v) {
	double zo = vd_zf(t, o), zv = vd_zf(t, v), dz = zv - zo, dq = zv * zv - zo * zo, sa, sb;
	if (!V->dir) {
		sa = t->S[a]; sb = t->S[b];
		return vd_cov_val(V, t, t->T + 2.0 * dz, t->SS - sa * sa - sb * sb + (sa + dz) * (sa + dz) + (sb + dz) * (sb + dz), t->QQ + 2.0 * dq) - t->cur;
	}
	sa = (t->kind == 103) ? t->S[b] : t->S[a];
	return vd_cov_val(V, t, t->T + dz, t->SS - sa * sa + (sa + dz) * (sa + dz), t->QQ + dq) - t->cur;
}

static void vd_cov_commit(const vd_t *V, vd_term_t *t, long a, long b, double o, double v) {
	double zo = vd_zf(t, o), zv = vd_zf(t, v), dz = zv - zo, dq = zv * zv - zo * zo, sa, sb;
	if (!V->dir) {
		sa = t->S[a]; sb = t->S[b];
		t->SS += -sa * sa - sb * sb + (sa + dz) * (sa + dz) + (sb + dz) * (sb + dz); t->QQ += 2.0 * dq;
		t->S[a] += dz; t->Q[a] += dq; t->S[b] += dz; t->Q[b] += dq; t->T += 2.0 * dz;
	}
	else {
		long c = (t->kind == 103) ? b : a;
		sa = t->S[c];
		t->SS += -sa * sa + (sa + dz) * (sa + dz); t->QQ += dq;
		t->S[c] += dz; t->Q[c] += dq; t->T += dz;
	}
	if ((++t->ncommit & 255) == 0) vd_cov_sums(V, t);   /* keeps rounding errors of non-integer values from accumulating */
	t->cur = vd_cov_val(V, t, t->T, t->SS, t->QQ);
}

/* ---- transitive / cyclical weights ---- */
#define VYT(V, i, j) ((V)->YT[(j) * (V)->n + (i)])   /* = y[i][j], read from the transpose */
static inline __attribute__((always_inline)) double vd_pfx(int PF, double a1, double a2) {
	return PF ? (a1 < a2 ? a1 : a2) : sqrt(a1 * a2);
}
static int vd_xon = 0;        /* 1 while the weights term in hand is transitiveties(threshold): the affect is (min(f,c) > threshold) */
static double vd_thr = 0.0;
static inline __attribute__((always_inline)) double vd_affx(int AF, double f, double c) {
	if (vd_xon) return ((f < c ? f : c) > vd_thr) ? 1.0 : 0.0;
	return AF ? (f < c ? f : c) : sqrt(f * c);
}
/* aggregate of the two-paths i -> l -> j, with y[ra][rb] taken as rv */
static inline __attribute__((always_inline)) double vd_comb_ovx(const vd_t *V, int PF, int CM, long i, long j, long ra, long rb, double rv, long *cnt) {
	long l, n = V->n, nc = 0;
	double c = 0.0, a1, a2, p;
	const double *yi = V->Y + i * n, *yj = V->YT + j * n;   /* y[i][.] and y[.][j] */
	for (l = 0; l < n; l++) {
		if (l == i || l == j) continue;
		a1 = (i == ra && l == rb) ? rv : yi[l];
		a2 = (l == ra && j == rb) ? rv : yj[l];
		p = vd_pfx(PF, a1, a2);
		if (CM) { if (p > c) { c = p; nc = 1; } else if (p == c) nc++; } else c += p;
	}
	if (cnt) *cnt = nc;
	return c;
}
static double vd_comb_ov(const vd_t *V, const vd_term_t *t, long i, long j, long ra, long rb, double rv, long *cnt) {
	int PF = t->p[0] == 1.0, CM = t->p[1] == 1.0;
	if (PF) return CM ? vd_comb_ovx(V, 1, 1, i, j, ra, rb, rv, cnt) : vd_comb_ovx(V, 1, 0, i, j, ra, rb, rv, cnt);
	return CM ? vd_comb_ovx(V, 0, 1, i, j, ra, rb, rv, cnt) : vd_comb_ovx(V, 0, 0, i, j, ra, rb, rv, cnt);
}
static void vd_tw_init(const vd_t *V, vd_term_t *t) {
	long i, j, n = V->n;
	int AF = t->p[2] == 1.0;
	vd_xon = (t->x == 1); vd_thr = t->p[3];
	t->cur = 0.0;
	for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
		double f;
		if (i == j) continue;
		t->comb[i * n + j] = vd_comb_ov(V, t, i, j, -1, -1, 0.0, &t->cc[i * n + j]);
		f = (t->kind == 105) ? VY(V, i, j) : VY(V, j, i);
		if (V->dir || i < j) t->cur += vd_affx(AF, f, t->comb[i * n + j]);
	}
}
/* new aggregate (and, for combine max, the number of maxima nc) of dyad (i,j) when one of its two-paths goes from pold to pnew (pold != pnew) */
static inline __attribute__((always_inline)) double vd_comb_updx(const vd_t *V, int PF, int CM, double c, long cn, double pold, double pnew, long i, long j, long a, long b, double v, long *nc) {
	if (!CM) return c + pnew - pold;
	if (pnew > c) { *nc = 1; return pnew; }
	if (pnew == c) { *nc = cn + 1; return c; }       /* pold < c here, as pold != pnew */
	if (pold < c) { *nc = cn; return c; }
	if (cn > 1) { *nc = cn - 1; return c; }          /* another two-path attains the maximum */
	return vd_comb_ovx(V, PF, 1, i, j, a, b, v, nc);
}
static inline __attribute__((always_inline)) double vd_tw_deltax(vd_t *V, vd_term_t *t, int PF, int CM, int AF, int KIND5, long a, long b, double o, double v) {
	long n = V->n, j, i;
	double d = 0.0, pold, pnew, c, w0, w1, f, tj;
	const double *yb = V->Y + b * n, *ya_row = V->Y + a * n, *ycol_a = V->YT + a * n, *ycol_b = V->YT + b * n;
	/* dyads (a,j), j != a,b: first leg y[a][b]; focus y[a][j] (105) or y[j][a] (cyclical) */
	for (j = 0; j < n; j++) {
		if (j == a || j == b) { t->ta[j] = 0.0; continue; }
		pold = vd_pfx(PF, o, yb[j]);
		pnew = vd_pfx(PF, v, yb[j]);
		c = t->comb[a * n + j];
		if (pold == pnew && (CM || pold == 0.0)) { t->ta[j] = c; if (CM) t->tac[j] = t->cc[a * n + j]; continue; }   /* the two-path value is unchanged: the same result, without the arithmetic */
		tj = vd_comb_updx(V, PF, CM, c, CM ? t->cc[a * n + j] : 0, pold, pnew, a, j, a, b, v, &t->tac[j]);
		t->ta[j] = tj;
		f = KIND5 ? ya_row[j] : ycol_a[j];
		d += vd_affx(AF, f, tj) - vd_affx(AF, f, c);
	}
	/* dyads (i,b), i != a,b: second leg y[a][b] */
	for (i = 0; i < n; i++) {
		if (i == a || i == b) { t->tb[i] = 0.0; continue; }
		pold = vd_pfx(PF, ycol_a[i], o);
		pnew = vd_pfx(PF, ycol_a[i], v);
		c = t->comb[i * n + b];
		if (pold == pnew && (CM || pold == 0.0)) { t->tb[i] = c; if (CM) t->tbc[i] = t->cc[i * n + b]; continue; }
		tj = vd_comb_updx(V, PF, CM, c, CM ? t->cc[i * n + b] : 0, pold, pnew, i, b, a, b, v, &t->tbc[i]);
		t->tb[i] = tj;
		f = KIND5 ? ycol_b[i] : yb[i];
		d += vd_affx(AF, f, tj) - vd_affx(AF, f, c);
	}
	/* the dyad whose focus is y[a][b] */
	if (KIND5) c = t->comb[a * n + b]; else c = t->comb[b * n + a];
	w0 = vd_affx(AF, o, c); w1 = vd_affx(AF, v, c);
	d += w1 - w0;
	t->ta_a = a; t->ta_b = b;
	return d;
}
/* undirected network (Y symmetric): the statistic sums over the unordered pairs {i,j}; toggling {a,b} changes the aggregates of the pairs {a,j}
   (two-path a-b-j) and {b,j} (b-a-j) and the focus of {a,b}; same counters as the directed case */
static inline __attribute__((always_inline)) double vd_tw_deltau(vd_t *V, vd_term_t *t, int PF, int CM, int AF, long a, long b, double o, double v) {
	long n = V->n, j;
	double d = 0.0, pold, pnew, c, f, tj;
	const double *ya = V->Y + a * n, *yb = V->Y + b * n;
	for (j = 0; j < n; j++) {
		if (j == a || j == b) { t->ta[j] = 0.0; t->tb[j] = 0.0; continue; }
		pold = vd_pfx(PF, o, yb[j]);
		pnew = vd_pfx(PF, v, yb[j]);
		c = t->comb[a * n + j];
		if (pold == pnew && (CM || pold == 0.0)) { t->ta[j] = c; if (CM) t->tac[j] = t->cc[a * n + j]; }
		else {
			tj = vd_comb_updx(V, PF, CM, c, CM ? t->cc[a * n + j] : 0, pold, pnew, a, j, a, b, v, &t->tac[j]);
			t->ta[j] = tj;
			f = ya[j];
			d += vd_affx(AF, f, tj) - vd_affx(AF, f, c);
		}
		pold = vd_pfx(PF, o, ya[j]);
		pnew = vd_pfx(PF, v, ya[j]);
		c = t->comb[b * n + j];
		if (pold == pnew && (CM || pold == 0.0)) { t->tb[j] = c; if (CM) t->tbc[j] = t->cc[b * n + j]; }
		else {
			tj = vd_comb_updx(V, PF, CM, c, CM ? t->cc[b * n + j] : 0, pold, pnew, b, j, b, a, v, &t->tbc[j]);
			t->tb[j] = tj;
			f = yb[j];
			d += vd_affx(AF, f, tj) - vd_affx(AF, f, c);
		}
	}
	c = t->comb[a * n + b];
	d += vd_affx(AF, v, c) - vd_affx(AF, o, c);
	return d;
}
static double vd_tw_delta(vd_t *V, vd_term_t *t, long a, long b, double o, double v) {
	int k5 = (t->kind == 105);
	vd_xon = (t->x == 1); vd_thr = t->p[3];
	if (!V->dir) {
		int PF = t->p[0] == 1.0, CM = t->p[1] == 1.0, AF = t->p[2] == 1.0;
		if (PF) { if (CM) return AF ? vd_tw_deltau(V, t, 1, 1, 1, a, b, o, v) : vd_tw_deltau(V, t, 1, 1, 0, a, b, o, v); return AF ? vd_tw_deltau(V, t, 1, 0, 1, a, b, o, v) : vd_tw_deltau(V, t, 1, 0, 0, a, b, o, v); }
		if (CM) return AF ? vd_tw_deltau(V, t, 0, 1, 1, a, b, o, v) : vd_tw_deltau(V, t, 0, 1, 0, a, b, o, v);
		return AF ? vd_tw_deltau(V, t, 0, 0, 1, a, b, o, v) : vd_tw_deltau(V, t, 0, 0, 0, a, b, o, v);
	}
#define VD_TW_CASE(PF, CM, AF) return k5 ? vd_tw_deltax(V, t, PF, CM, AF, 1, a, b, o, v) : vd_tw_deltax(V, t, PF, CM, AF, 0, a, b, o, v)
	if (t->p[0] == 1.0) {
		if (t->p[1] == 1.0) { if (t->p[2] == 1.0) { VD_TW_CASE(1, 1, 1); } else { VD_TW_CASE(1, 1, 0); } }
		else { if (t->p[2] == 1.0) { VD_TW_CASE(1, 0, 1); } else { VD_TW_CASE(1, 0, 0); } }
	}
	else {
		if (t->p[1] == 1.0) { if (t->p[2] == 1.0) { VD_TW_CASE(0, 1, 1); } else { VD_TW_CASE(0, 1, 0); } }
		else { if (t->p[2] == 1.0) { VD_TW_CASE(0, 0, 1); } else { VD_TW_CASE(0, 0, 0); } }
	}
#undef VD_TW_CASE
}
static void vd_tw_commit(vd_t *V, vd_term_t *t, long a, long b, double dval) {
	long n = V->n, j, i;
	if (!V->dir) {
		for (j = 0; j < n; j++) if (j != a && j != b) {
			t->comb[a * n + j] = t->comb[j * n + a] = t->ta[j];
			t->cc[a * n + j] = t->cc[j * n + a] = t->tac[j];
			t->comb[b * n + j] = t->comb[j * n + b] = t->tb[j];
			t->cc[b * n + j] = t->cc[j * n + b] = t->tbc[j];
		}
		t->cur += dval;
		return;
	}
	for (j = 0; j < n; j++) if (j != a && j != b) { t->comb[a * n + j] = t->ta[j]; t->cc[a * n + j] = t->tac[j]; }
	for (i = 0; i < n; i++) if (i != a && i != b) { t->comb[i * n + b] = t->tb[i]; t->cc[i * n + b] = t->tbc[i]; }
	t->cur += dval;
}

/* ---- binary terms of the network of nonzero ties ---- */
static double vd_choose(double d, double k) {
	double r = 1.0, i;
	if (d < k) return 0.0;
	for (i = 1; i <= k; i++) r = r * (d - k + i) / i;
	return r;
}

static double vd_bin_full(const vd_t *V, const vd_term_t *t) {
	long n = V->n, i, j, l, k = (long)t->p[0];
	double s = 0.0, c;
	switch (t->kind) {
	case 201: for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) s += vd_nz(V, i, j) * vd_nz(V, j, i); return s;
	case 202:
		for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) if (vd_nz(V, i, j)) for (l = j + 1; l < n; l++) s += vd_nz(V, i, l) * vd_nz(V, j, l);
		return s;
	case 203:
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j && vd_nz(V, i, j)) for (l = 0; l < n; l++) if (l != i && l != j) s += vd_nz(V, j, l) * vd_nz(V, i, l);
		return s;
	case 204:
		for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j && vd_nz(V, i, j)) for (l = 0; l < n; l++) if (l != i && l != j) s += vd_nz(V, j, l) * vd_nz(V, l, i);
		return s / 3.0;
	case 205:
		if (V->dir) { for (j = 0; j < n; j++) for (i = 0; i < n; i++) if (i != j) for (l = 0; l < n; l++) if (l != i && l != j) s += vd_nz(V, i, l) * vd_nz(V, l, j); }
		else for (i = 0; i < n; i++) s += (double)V->outd[i] * ((double)V->outd[i] - 1.0) / 2.0;
		return s;
	case 206: for (i = 0; i < n; i++) s += vd_choose((double)V->ind[i], (double)k); return s;
	case 207: case 208: for (i = 0; i < n; i++) s += vd_choose((double)V->outd[i], (double)k); return s;
	case 209: for (i = 0; i < n; i++) s += ((long)V->outd[i] == k); return s;
	case 210: for (i = 0; i < n; i++) s += ((long)V->ind[i] == k); return s;
	case 211: for (i = 0; i < n; i++) s += ((long)V->outd[i] == k); return s;
	case 212: for (i = 0; i < n; i++) s += (V->outd[i] + (V->dir ? V->ind[i] : 0) == 0); return s;
	case 213: for (i = 0; i < n; i++) s += (V->outd[i] >= 2); return s;
	case 214: for (i = 0; i < V->bip; i++) s += ((long)V->outd[i] == k); return s;            /* b1degree(d) */
	case 215: for (i = V->bip; i < n; i++) s += ((long)V->outd[i] == k); return s;           /* b2degree(d) */
	case 216: for (i = 0; i < V->bip; i++) s += vd_choose((double)V->outd[i], (double)k); return s;   /* b1star(k) */
	case 217: for (i = V->bip; i < n; i++) s += vd_choose((double)V->outd[i], (double)k); return s;   /* b2star(k) */
	}
	c = 0.0;
	return c;
}

/* change of a binary term when the nonzero status of dyad (a,b) goes from os to vs (not equal) */
static double vd_bin_delta(const vd_t *V, const vd_term_t *t, long a, long b, int os) {
	long n = V->n, l, k = (long)t->p[0], dir = V->dir;
	double s = os ? -1.0 : 1.0, c = 0.0, da, db;
	double oa = (double)V->outd[a] - (os ? 1.0 : 0.0);   /* out-degree of a without the dyad */
	double ib = (double)V->ind[b] - (os ? 1.0 : 0.0);    /* in-degree of b without the dyad */
	switch (t->kind) {
	case 201: return s * vd_nz(V, b, a);
	case 202: for (l = 0; l < n; l++) if (l != a && l != b) c += vd_nz(V, a, l) * vd_nz(V, b, l); return s * c;
	case 203:
		for (l = 0; l < n; l++) if (l != a && l != b) c += vd_nz(V, b, l) * vd_nz(V, a, l) + vd_nz(V, l, a) * vd_nz(V, l, b) + vd_nz(V, a, l) * vd_nz(V, l, b);
		return s * c;
	case 204: for (l = 0; l < n; l++) if (l != a && l != b) c += vd_nz(V, b, l) * vd_nz(V, l, a); return s * c;
	case 205:
		if (dir) {
			double mb = vd_nz(V, b, a);
			return s * ((double)V->outd[b] - mb + (double)V->ind[a] - mb);
		}
		return s * (oa + ((double)V->outd[b] - (os ? 1.0 : 0.0)));
	case 206: return s * vd_choose(ib, (double)k - 1.0);
	case 207: return s * vd_choose(oa, (double)k - 1.0);
	case 208: return s * (vd_choose(oa, (double)k - 1.0) + vd_choose((double)V->outd[b] - (os ? 1.0 : 0.0), (double)k - 1.0));
	case 209:
		da = oa; db = (double)V->outd[b] - (os ? 1.0 : 0.0);
		return s * (((da + 1 == k) - (da == k)) + ((db + 1 == k) - (db == k)));
	case 210: return s * ((ib + 1 == k) - (ib == k));
	case 211: return s * ((oa + 1 == k) - (oa == k));
	case 212:
		if (dir) {
			da = oa + (double)V->ind[a]; db = ib + (double)V->outd[b];
		}
		else { da = oa; db = (double)V->outd[b] - (os ? 1.0 : 0.0); }
		return -s * ((da == 0) + (db == 0));
	case 213:
		da = oa; db = (double)V->outd[b] - (os ? 1.0 : 0.0);
		return s * ((da == 1) + (db == 1));
	case 214: return s * ((oa + 1 == k) - (oa == k));
	case 215: db = (double)V->outd[b] - (os ? 1.0 : 0.0); return s * ((db + 1 == k) - (db == k));
	case 216: return s * vd_choose(oa, (double)k - 1.0);
	case 217: return s * vd_choose((double)V->outd[b] - (os ? 1.0 : 0.0), (double)k - 1.0);
	}
	return 0.0;
}

/* ---- leaf statistics ---- */
/* value of the symmetrized network at the pair p < q from y[p][q] = a, y[q][p] = b */
static double vd_symval(int rule, double a, double b) {
	switch (rule) {
	case 1: return a > b ? a : b;
	case 2: return a < b ? a : b;
	case 3: return a;
	}
	return b;
}

static double vd_leaf_full(const vd_t *V, const vd_term_t *t) {
	long n = V->n, i, j;
	double s = 0.0, w;
	if (t->kind <= 10 && t->x) {   /* Symmetrize(): the terms of the symmetrized network, sum over the pairs i < j */
		for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) {
			w = vd_wval(V, t, i, j);
			if (w != 0.0) s += w * vd_sepg(t, vd_symval(t->x, VY(V, i, j), VY(V, j, i)));
		}
		return s;
	}
	if (t->kind <= 10) {
		for (i = 0; i < n; i++) for (j = V->dir ? 0 : i + 1; j < n; j++) {
			if (i == j || !VVALID(V, i, j)) continue;
			w = vd_wval(V, t, i, j);
			if (w != 0.0) s += w * vd_sepg(t, VY(V, i, j));
		}
		return s;
	}
	if (t->kind == 101) {
		for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) {
			double a = VY(V, i, j), b = VY(V, j, i);
			if (t->p[0] == 1.0) s += (a < b ? a : b);
			else if (t->p[0] == 2.0) s -= fabs(a - b);
			else if (t->p[0] == 3.0) s += a * b;
			else s += sqrt(a) * sqrt(b);
		}
		return s;
	}
	if (t->kind <= 104) return t->cur;
	if (t->kind <= 106) return t->cur;
	return vd_bin_full(V, t);
}

static double vd_leaf_delta(vd_t *V, vd_term_t *t, long i, long j, double o, double v) {
	double w, x;
	if (t->kind <= 10 && t->x) {
		long p = i < j ? i : j, q = i < j ? j : i;
		double a0 = VY(V, p, q), b0 = VY(V, q, p), a1 = (i == p) ? v : a0, b1 = (i == p) ? b0 : v;
		w = vd_wval(V, t, p, q);
		return w != 0.0 ? w * (vd_sepg(t, vd_symval(t->x, a1, b1)) - vd_sepg(t, vd_symval(t->x, a0, b0))) : 0.0;
	}
	if (t->kind <= 10) {
		w = vd_wval(V, t, i, j);
		return w != 0.0 ? w * (vd_sepg(t, v) - vd_sepg(t, o)) : 0.0;
	}
	if (t->kind == 101) {
		x = VY(V, j, i);
		if (t->p[0] == 1.0) return (v < x ? v : x) - (o < x ? o : x);
		if (t->p[0] == 2.0) return -fabs(v - x) + fabs(o - x);
		if (t->p[0] == 3.0) return (v - o) * x;
		return (sqrt(v) - sqrt(o)) * sqrt(x);
	}
	if (t->kind <= 104) return vd_cov_delta(V, t, i, j, o, v);
	if (t->kind <= 106) return vd_tw_delta(V, t, i, j, o, v);
	if ((o != 0.0) == (v != 0.0)) return 0.0;
	return vd_bin_delta(V, t, i, j, o != 0.0);
}

/* the terms of the whole network: caches and values */
static void vd_degrees(vd_t *V) {
	long n = V->n, i, j;
	for (i = 0; i < n; i++) { V->outd[i] = 0; V->ind[i] = 0; }
	for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j && VY(V, i, j) != 0.0) { V->outd[i]++; V->ind[j]++; }
}

static void vd_init_caches(vd_t *V, double *sl) {
	long k, ii, jj;
	for (ii = 0; ii < V->n; ii++) for (jj = 0; jj < V->n; jj++) V->YT[jj * V->n + ii] = V->Y[ii * V->n + jj];
	vd_degrees(V);
	for (k = 0; k < V->L; k++) {
		vd_term_t *t = &V->T[k];
		if (t->kind >= 102 && t->kind <= 104) vd_cov_init(V, t);
		else if (t->kind == 105 || t->kind == 106) vd_tw_init(V, t);
	}
	for (k = 0; k < V->L; k++) sl[k] = vd_leaf_full(V, &V->T[k]);
}

static void vd_eval_regs(const vd_t *V, const double *sl, double *R) {
	long q, r, c;
	memcpy(R, sl, (size_t)V->L * sizeof(double));
	for (q = 0; q < V->nops; q++) {
		const double *o = V->op + 7 * q;
		long type = (long)o[0], nin = (long)o[1], os = (long)o[2], no = (long)o[3], io = (long)o[4], wo = (long)o[6];
		if (type == 1) {
			for (r = 0; r < no; r++) {
				double s = 0.0;
				for (c = 0; c < nin; c++) s += V->sw[wo + r * nin + c] * R[(long)V->ix[io + c]];
				R[os + r] = s;
			}
		}
		else if (type == 2) for (r = 0; r < no; r++) R[os + r] = exp(R[(long)V->ix[io + r]]);
		else for (r = 0; r < no; r++) { double x = R[(long)V->ix[io + r]]; R[os + r] = (x == 0.0) ? o[5] : log(x); }
	}
}

static void vd_commit(vd_t *V, long i, long j, double o, double v, const double *dl) {
	long k;
	int os = (o != 0.0), vs = (v != 0.0);
	for (k = 0; k < V->L; k++) {
		vd_term_t *t = &V->T[k];
		if (t->kind >= 102 && t->kind <= 104) vd_cov_commit(V, t, i, j, o, v);
		else if (t->kind == 105 || t->kind == 106) vd_tw_commit(V, t, i, j, dl[k]);
	}
	if (os != vs) {
		long dd = vs ? 1 : -1;
		V->outd[i] += dd; V->ind[j] += dd;
		if (!V->dir) { V->outd[j] += dd; V->ind[i] += dd; }
	}
	VY(V, i, j) = v;
	VYT(V, i, j) = v;
	if (!V->dir) { VY(V, j, i) = v; VYT(V, j, i) = v; }
}

static double vd_normal(rng_t *rng) {
	double u1 = rng_unif(rng), u2 = rng_unif(rng);
	if (u1 < 1e-300) u1 = 1e-300;
	return sqrt(-2.0 * log(u1)) * cos(6.283185307179586 * u2);
}

/* variables (current frame): 1 y, 2 fm, 3 th, 4-13 tt1..tt10, 14-20 oc1..oc7, 21 ix, 22 sw, 23 os, then nattr attribute variables, nec edgecov
   variables, then o1 and sf. Arguments after the mode: n dir refk r1 r2 L nops nout nattr nec nix nsw ns burn interval seed. */
static int vd_stata_call(long mode, char *argbuf) {
	vd_t V;
	long n, i, j, k, q, nobs, ns, burn, interval, it, tot, fin = 0, nd = 0, d, ncol, acc = 0, m;
	unsigned long long seed;
	double *sl = NULL, *R = NULL, *R2 = NULL, *dl = NULL, *dout = NULL, *th = NULL, *S = NULL, *outc = NULL;
	long *Di = NULL, *Dj = NULL;
	double tv, lo = 0, hi = 0, sz, u, o, v, lr, sig = 1.0;
	int small = 0, rc = 0, contin;
	long nregs, ns_all = 0, chain = 0, chainK = 0, shm_d0 = 0, par_parent = 0;
	double totall = 0.0, *shm = NULL;
	size_t shm_nd = 0;
	const double *R2p;
	rng_t rng;
	long base_attr, base_ec, base_o1;

	memset(&V, 0, sizeof(V));
	vd_lgtab_init();
	V.n = n = next_long();
	V.dir = next_long();
	V.refk = next_long();
	V.r1 = next_double();
	V.r2 = next_double();
	V.L = next_long();
	V.nops = next_long();
	V.nout = next_long();
	V.nattr = next_long();
	V.nec = next_long();
	V.nix = next_long();
	V.nsw = next_long();
	ns = next_long();
	burn = next_long();
	interval = next_long();
	seed = (unsigned long long)next_double();
	V.bip = next_long();
	if (n < 3 || V.L < 1 || V.nout < 1 || V.nattr > VD_MAXATTR || V.nec > VD_MAXEC) { SF_error("ergm_mcmc (valued): invalid model dimensions\n"); return 198; }
	contin = (V.refk >= 5);
	nobs = (long)SF_nobs();
	if (nobs < n * n || nobs < V.L || nobs < V.nout || nobs < V.nix || nobs < V.nsw || nobs < V.nops) { SF_error("ergm_mcmc (valued): the data frame is too small\n"); return 198; }
	if (mode == 41 && nobs < ns * V.nout) { SF_error("ergm_mcmc (valued): the data frame is too small for the sample\n"); return 198; }
	base_attr = 24;
	base_ec = base_attr + V.nattr;
	base_o1 = base_ec + V.nec;
	{
		long in1 = (long)SF_in1();
		(void)in1;
	}
	V.Y = (double *)calloc((size_t)(n * n), sizeof(double));
	V.YT = (double *)calloc((size_t)(n * n), sizeof(double));
	V.free = (double *)calloc((size_t)(n * n), sizeof(double));
	V.T = (vd_term_t *)calloc((size_t)V.L, sizeof(vd_term_t));
	V.op = (double *)calloc((size_t)(7 * (V.nops > 0 ? V.nops : 1)), sizeof(double));
	V.ix = (double *)calloc((size_t)(V.nix + 1), sizeof(double));
	V.sw = (double *)calloc((size_t)(V.nsw + 1), sizeof(double));
	V.osel = (long *)calloc((size_t)V.nout, sizeof(long));
	V.outd = (long *)calloc((size_t)n, sizeof(long));
	V.ind = (long *)calloc((size_t)n, sizeof(long));
	th = (double *)calloc((size_t)V.nout, sizeof(double));
	for (k = 0; k < V.nattr; k++) V.attr[k] = (double *)calloc((size_t)n, sizeof(double));
	for (k = 0; k < V.nec; k++) V.ec[k] = (double *)calloc((size_t)(n * n), sizeof(double));
	if (!V.Y || !V.YT || !V.free || !V.T || !V.op || !V.ix || !V.sw || !V.osel || !V.outd || !V.ind || !th) { rc = 920; goto done; }
	for (i = 0; i < n; i++) for (j = 0; j < n; j++) {
		SF_vdata(1, (int)(i * n + j + 1), &tv); V.Y[i * n + j] = tv;
		SF_vdata(2, (int)(i * n + j + 1), &tv); V.free[i * n + j] = tv;
	}
	for (i = 0; i < n; i++) V.Y[i * n + i] = 0.0;
	for (k = 0; k < V.nout; k++) { SF_vdata(3, (int)(k + 1), &tv); th[k] = tv; SF_vdata(23, (int)(k + 1), &tv); V.osel[k] = (long)tv; }
	for (k = 0; k < V.L; k++) {
		vd_term_t *t = &V.T[k];
		double c[10];
		for (q = 0; q < 10; q++) SF_vdata((int)(4 + q), (int)(k + 1), &c[q]);
		t->kind = (int)c[0];
		t->p[0] = c[1]; t->p[1] = c[2]; t->p[2] = c[3]; t->p[3] = c[4];
		t->wtype = (int)c[5]; t->wattr = (int)c[6]; t->wp1 = c[7]; t->wp2 = c[8]; t->x = (int)c[9];
		if ((t->kind >= 102 && t->kind <= 104)) {
			t->S = (double *)calloc((size_t)n, sizeof(double));
			t->Q = (double *)calloc((size_t)n, sizeof(double));
		}
		if (t->kind == 105 || t->kind == 106) {
			t->comb = (double *)calloc((size_t)(n * n), sizeof(double));
			t->ta = (double *)calloc((size_t)n, sizeof(double));
			t->tb = (double *)calloc((size_t)n, sizeof(double));
			t->cc = (long *)calloc((size_t)(n * n), sizeof(long));
			t->tac = (long *)calloc((size_t)n, sizeof(long));
			t->tbc = (long *)calloc((size_t)n, sizeof(long));
		}
		if (((t->kind >= 102 && t->kind <= 104) && (!t->S || !t->Q)) || ((t->kind == 105 || t->kind == 106) && (!t->comb || !t->ta || !t->tb || !t->cc || !t->tac || !t->tbc))) { rc = 920; goto done; }
	}
	for (q = 0; q < V.nops; q++) for (k = 0; k < 7; k++) { SF_vdata((int)(14 + k), (int)(q + 1), &tv); V.op[7 * q + k] = tv; }
	for (k = 0; k < V.nix; k++) { SF_vdata(21, (int)(k + 1), &tv); V.ix[k] = tv; }
	for (k = 0; k < V.nsw; k++) { SF_vdata(22, (int)(k + 1), &tv); V.sw[k] = tv; }
	for (k = 0; k < V.nattr; k++) for (i = 0; i < n; i++) { SF_vdata((int)(base_attr + k), (int)(i + 1), &tv); V.attr[k][i] = tv; }
	for (k = 0; k < V.nec; k++) for (i = 0; i < n * n; i++) { SF_vdata((int)(base_ec + k), (int)(i + 1), &tv); V.ec[k][i] = tv; }

	nregs = V.L;
	for (q = 0; q < V.nops; q++) { long e = (long)(V.op[7 * q + 2] + V.op[7 * q + 3]); if (e > nregs) nregs = e; }
	sl = (double *)calloc((size_t)V.L, sizeof(double));
	dl = (double *)calloc((size_t)V.L, sizeof(double));
	R = (double *)calloc((size_t)nregs, sizeof(double));
	R2 = (double *)calloc((size_t)nregs, sizeof(double));
	dout = (double *)calloc((size_t)V.nout, sizeof(double));
	outc = (double *)calloc((size_t)V.nout, sizeof(double));
	if (!sl || !dl || !R || !R2 || !dout || !outc) { rc = 920; goto done; }
	vd_init_caches(&V, sl);
	vd_eval_regs(&V, sl, R);
	for (k = 0; k < V.nout; k++) outc[k] = R[V.osel[k]];

	if (mode == 40) {
		for (k = 0; k < V.nout; k++) SF_vstore((int)base_o1, (int)(k + 1), outc[k]);
		goto done;
	}

	/* the dyads that are sampled */
	Di = (long *)malloc((size_t)(n * n) * sizeof(long));
	Dj = (long *)malloc((size_t)(n * n) * sizeof(long));
	if (!Di || !Dj) { rc = 920; goto done; }
	for (i = 0; i < n; i++) for (j = V.dir ? 0 : i + 1; j < n; j++) {
		if (i == j) continue;
		if (V.free[i * n + j] != 0.0) { Di[nd] = i; Dj[nd] = j; nd++; }
	}
	if (nd == 0) { SF_error("ergm_mcmc (valued): no free dyads\n"); rc = 198; goto done; }
	if (V.refk == 2) { lo = 0; hi = V.r1; small = (hi - lo <= 11); }
	if (V.refk == 4) { lo = V.r1; hi = V.r2; small = (hi - lo <= 11); }
	if (V.refk == 6) sig = (V.r2 - V.r1) / 4.0;
	S = (double *)calloc((size_t)(ns * V.nout + 1), sizeof(double));
	if (!S) { rc = 920; goto done; }
	rng_seed(&rng, seed);
	ns_all = ns;
#ifndef _WIN32
	/* parallel chains (scalar __ergm_par_chains = K > 1): K forked children, each with its own burn-in and random-number stream, run the
	   draws in K shares; draws, the final network of the last chain and the acceptance counts come back through shared memory */
	{
		ST_double kv;
		if (SF_scal_use("__ergm_par_chains", &kv) == 0 && !SF_is_missing(kv) && kv > 1.0 && ns >= 2) {
			long K = (long)kv, c, d0, d1;
			pid_t pids[256];
			int bad = 0, st;
			for (c = 0; c < 256; c++) pids[c] = -1;
			if (K > ns) K = ns;
			if (K > 256) K = 256;
			shm_nd = (size_t)ns * (size_t)V.nout + (size_t)n * (size_t)n + (size_t)V.nout + (size_t)K;
			shm = (double *)mmap(NULL, shm_nd * sizeof(double), PROT_READ | PROT_WRITE, MAP_ANON | MAP_SHARED, -1, 0);
			if (shm == (double *)MAP_FAILED) { shm = NULL; SF_error("ergm_mcmc (valued): parallel(): shared memory could not be allocated\n"); rc = 909; goto done; }
			for (c = 0; c < K; c++) {
				d0 = ((long)ns * c) / K; d1 = ((long)ns * (c + 1)) / K;
				pids[c] = fork();
				if (pids[c] < 0) { bad = 1; break; }
				if (pids[c] == 0) {
					chain = c + 1; chainK = K; shm_d0 = d0;
					ns = d1 - d0;
					rng_seed(&rng, seed + 1000003ULL * (unsigned long long)(c + 1));
					break;
				}
			}
			if (!chain) {
				for (c = 0; c < K; c++) {
					if (pids[c] <= 0) continue;
					if (waitpid(pids[c], &st, 0) < 0 || !WIFEXITED(st) || WEXITSTATUS(st) != 0) bad = 1;
				}
				if (bad) { SF_error("ergm_mcmc (valued): parallel(): a chain failed\n"); rc = 498; goto done; }
				memcpy(S, shm, (size_t)ns * (size_t)V.nout * sizeof(double));
				memcpy(V.Y, shm + (size_t)ns * V.nout, (size_t)n * (size_t)n * sizeof(double));
				memcpy(outc, shm + (size_t)ns * V.nout + (size_t)n * n, (size_t)V.nout * sizeof(double));
				for (c = 0; c < K; c++) acc += (long)shm[(size_t)ns * V.nout + (size_t)n * n + V.nout + c];
				totall = 0.0;
				for (c = 0; c < K; c++) { d0 = ((long)ns * c) / K; d1 = ((long)ns * (c + 1)) / K; totall += (double)(burn + interval * (d1 - d0)); }
				fin = ns;
				par_parent = 1;
			}
		}
	}
#endif
	tot = par_parent ? 0 : burn + interval * ns;
	if (!par_parent) totall = (double)tot;
	for (it = 1; it <= tot; it++) {
		int moved = 0;
		d = rng_below(&rng, nd);
		i = Di[d]; j = Dj[d];
		o = VY(&V, i, j);
		if (small) {
			sz = hi - lo + 1.0;
			v = lo + floor((sz - 1.0) * rng_unif(&rng));
			if (v >= o) v += 1.0;
		}
		else if (contin) {
			v = o + sig * vd_normal(&rng);
			if (!vd_insupport(&V, v)) goto record;
		}
		else {
			m = 1 + (long)floor(3.0 * rng_unif(&rng));
			v = (rng_unif(&rng) < 0.5) ? o - (double)m : o + (double)m;
			if (!vd_insupport(&V, v)) goto record;
		}
		for (k = 0; k < V.L; k++) dl[k] = vd_leaf_delta(&V, &V.T[k], i, j, o, v);
		for (k = 0; k < V.L; k++) sl[k] += dl[k];
		if (V.nops > 0) { vd_eval_regs(&V, sl, R2); R2p = R2; } else R2p = sl;   /* without operators the registers are the leaf statistics */
		lr = vd_logh(&V, v) - vd_logh(&V, o);
		for (k = 0; k < V.nout; k++) { dout[k] = R2p[V.osel[k]] - R[V.osel[k]]; lr += th[k] * dout[k]; }
		u = rng_unif(&rng);
		if (lr >= 0.0 || log(u) < lr) {
			moved = 1;
			vd_commit(&V, i, j, o, v, dl);
			memcpy(R, R2p, (size_t)nregs * sizeof(double));
			acc++;
		}
		else for (k = 0; k < V.L; k++) sl[k] -= dl[k];
		(void)moved;
record:
		if (it > burn && ((it - burn) % interval) == 0) {
			for (k = 0; k < V.nout; k++) S[fin * V.nout + k] = R[V.osel[k]];
			fin++;
		}
	}
#ifndef _WIN32
	if (chain) {
		/* a forked chain: hand over the draws, the last chain also the final network and statistics, then leave */
		memcpy(shm + (size_t)shm_d0 * V.nout, S, (size_t)ns * (size_t)V.nout * sizeof(double));
		if (chain == chainK) {
			memcpy(shm + (size_t)ns_all * V.nout, V.Y, (size_t)n * (size_t)n * sizeof(double));
			for (k = 0; k < V.nout; k++) shm[(size_t)ns_all * V.nout + (size_t)n * n + k] = R[V.osel[k]];
		}
		shm[(size_t)ns_all * V.nout + (size_t)n * n + V.nout + (chain - 1)] = (double)acc;
		_exit(0);
	}
#endif
	ns = ns_all;
	for (k = 0; k < ns * V.nout; k++) SF_vstore((int)base_o1, (int)(k + 1), S[k]);
	for (k = 0; k < V.nout; k++) SF_vstore((int)(base_o1 + 1), (int)(k + 1), par_parent ? outc[k] : R[V.osel[k]]);
	for (i = 0; i < n; i++) for (j = 0; j < n; j++) SF_vstore(1, (int)(i * n + j + 1), V.Y[i * n + j]);
	SF_scal_save("__vd_acc", totall > 0 ? (double)acc / totall : 0.0);
done:
	ncol = 0; (void)ncol;
	free(V.Y); free(V.YT); free(V.free); free(V.op); free(V.ix); free(V.sw); free(V.osel); free(V.outd); free(V.ind); free(th);
	if (V.T) {
		for (k = 0; k < V.L; k++) { free(V.T[k].S); free(V.T[k].Q); free(V.T[k].comb); free(V.T[k].ta); free(V.T[k].tb); free(V.T[k].cc); free(V.T[k].tac); free(V.T[k].tbc); }
		free(V.T);
	}
	for (k = 0; k < V.nattr; k++) free(V.attr[k]);
	for (k = 0; k < V.nec; k++) free(V.ec[k]);
#ifndef _WIN32
	if (shm) munmap(shm, shm_nd * sizeof(double));
#endif
	free(sl); free(dl); free(R); free(R2); free(dout); free(outc); free(S); free(Di); free(Dj);
	return rc;
}
