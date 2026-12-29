#include <string.h>
#include <stdio.h>
#include <assert.h>
#include "ksw2.h"

#if defined(__AVX512F__) && defined(__AVX512BW__)
#include <immintrin.h>

#define __dp_code_block1_zmm \
	z = _mm512_loadu_si512((const void*)&s8[t]); \
	xt1_raw = _mm512_loadu_si512((const void*)&x8[t]); \
	xt1 = _mm512_alignr_epi8(xt1_raw, _mm512_alignr_epi32(xt1_raw, x1_prev, 12), 15); \
	x1_prev = xt1_raw; \
	vt1_raw = _mm512_loadu_si512((const void*)&v8[t]); \
	vt1 = _mm512_alignr_epi8(vt1_raw, _mm512_alignr_epi32(vt1_raw, v1_prev, 12), 15); \
	v1_prev = vt1_raw; \
	a = _mm512_add_epi8(xt1, vt1); \
	ut = _mm512_loadu_si512((const void*)&u8[t]); \
	b = _mm512_add_epi8(_mm512_loadu_si512((const void*)&y8[t]), ut); \
	x2t1_raw = _mm512_loadu_si512((const void*)&x28[t]); \
	x2t1 = _mm512_alignr_epi8(x2t1_raw, _mm512_alignr_epi32(x2t1_raw, x21_prev, 12), 15); \
	x21_prev = x2t1_raw; \
	a2 = _mm512_add_epi8(x2t1, vt1); \
	b2 = _mm512_add_epi8(_mm512_loadu_si512((const void*)&y28[t]), ut);

#define __dp_code_block2_zmm_full \
	_mm512_storeu_si512((void*)&u8[t], _mm512_sub_epi8(z, vt1)); \
	_mm512_storeu_si512((void*)&v8[t], _mm512_sub_epi8(z, ut)); \
	tmp = _mm512_sub_epi8(z, q_); \
	a = _mm512_sub_epi8(a, tmp); \
	b = _mm512_sub_epi8(b, tmp); \
	tmp = _mm512_sub_epi8(z, q2_); \
	a2 = _mm512_sub_epi8(a2, tmp); \
	b2 = _mm512_sub_epi8(b2, tmp);

#define __dp_code_block2_zmm_tail(tmask) \
	_mm512_mask_storeu_epi8((void*)&u8[t], (tmask), _mm512_sub_epi8(z, vt1)); \
	_mm512_mask_storeu_epi8((void*)&v8[t], (tmask), _mm512_sub_epi8(z, ut)); \
	tmp = _mm512_sub_epi8(z, q_); \
	a = _mm512_sub_epi8(a, tmp); \
	b = _mm512_sub_epi8(b, tmp); \
	tmp = _mm512_sub_epi8(z, q2_); \
	a2 = _mm512_sub_epi8(a2, tmp); \
	b2 = _mm512_sub_epi8(b2, tmp);

#ifdef KSW_CPU_DISPATCH
void ksw_extd2_avx512(void *km, int qlen, const uint8_t *query, int tlen, const uint8_t *target, int8_t m, const int8_t *mat,
                      int8_t q, int8_t e, int8_t q2, int8_t e2, int w, int zdrop, int end_bonus, int flag, ksw_extz_t *ez)
#else
void ksw_extd2_sse(void *km, int qlen, const uint8_t *query, int tlen, const uint8_t *target, int8_t m, const int8_t *mat,
                   int8_t q, int8_t e, int8_t q2, int8_t e2, int w, int zdrop, int end_bonus, int flag, ksw_extz_t *ez)
#endif
{
	int r, t, qe = q + e, n_col_, p_stride, *off = 0, *off_end = 0, tlen_, stride, qlen_, last_st, last_en, wl, wr, max_sc, min_sc, long_thres, long_diff;
	int with_cigar = !(flag & KSW_EZ_SCORE_ONLY), approx_max = !!(flag & KSW_EZ_APPROX_MAX);
	int32_t *H = 0, H0 = 0, last_H0_t = 0;
	uint8_t *qr, *sf, *mem, *mem2 = 0, *p = 0;
	int8_t *u8, *v8, *x8, *y8, *x28, *y28, *s8;
	__m512i q_, q2_, qe_, qe2_, zero_, sc_mch_, sc_mis_, m1_, sc_N_;
	__m512i one_, two_, three_, four_, c08_, c10_, c20_, c40_, iota16_;

	ksw_reset_extz(ez);
	if (m <= 1 || qlen <= 0 || tlen <= 0) return;

	if (q2 + e2 < q + e) t = q, q = q2, q2 = t, t = e, e = e2, e2 = t;

	zero_   = _mm512_set1_epi8(0);
	q_      = _mm512_set1_epi8(q);
	q2_     = _mm512_set1_epi8(q2);
	qe_     = _mm512_set1_epi8((int8_t)(q + e));
	qe2_    = _mm512_set1_epi8((int8_t)(q2 + e2));
	sc_mch_ = _mm512_set1_epi8(mat[0]);
	sc_mis_ = _mm512_set1_epi8(mat[1]);
	sc_N_   = mat[m * m - 1] == 0 ? _mm512_set1_epi8((int8_t)(-e2)) : _mm512_set1_epi8(mat[m * m - 1]);
	m1_     = _mm512_set1_epi8((int8_t)(m - 1));
	one_    = _mm512_set1_epi8(1);
	two_    = _mm512_set1_epi8(2);
	three_  = _mm512_set1_epi8(3);
	four_   = _mm512_set1_epi8(4);
	c08_    = _mm512_set1_epi8(0x08);
	c10_    = _mm512_set1_epi8(0x10);
	c20_    = _mm512_set1_epi8(0x20);
	c40_    = _mm512_set1_epi8(0x40);
	iota16_ = _mm512_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);

	if (w < 0) w = tlen > qlen ? tlen : qlen;
	wl = wr = w;
	tlen_ = (tlen + 15) / 16;
	stride = ((tlen_ * 16 + 63) / 64 + 1) * 64;
	n_col_ = qlen < tlen ? qlen : tlen;
	n_col_ = ((n_col_ < w + 1 ? n_col_ : w + 1) + 15) / 16 + 1;
	p_stride = n_col_ * 16;
	qlen_ = ((qlen + 63) / 64 + 1) * 64;

	for (t = 1, max_sc = mat[0], min_sc = mat[1]; t < m * m; ++t) {
		max_sc = max_sc > mat[t] ? max_sc : mat[t];
		min_sc = min_sc < mat[t] ? min_sc : mat[t];
	}
	if (-min_sc > 2 * (q + e)) return;

	long_thres = e != e2 ? (q2 - q) / (e - e2) - 1 : 0;
	if (q2 + e2 + long_thres * e2 > q + e + long_thres * e)
		++long_thres;
	long_diff = long_thres * (e - e2) - (q2 - q) - e2;

	mem = (uint8_t*)kcalloc(km, (size_t)stride * 8 + (size_t)qlen_ + 64, 1);
	u8  = (int8_t*)(((size_t)mem + 63) & ~(size_t)63);
	v8  = u8  + stride;
	x8  = v8  + stride;
	y8  = x8  + stride;
	x28 = y8  + stride;
	y28 = x28 + stride;
	s8  = y28 + stride;
	sf  = (uint8_t*)(s8 + stride);
	qr  = sf + stride;

	memset(u8,  -q  - e,  (size_t)stride);
	memset(v8,  -q  - e,  (size_t)stride);
	memset(x8,  -q  - e,  (size_t)stride);
	memset(y8,  -q  - e,  (size_t)stride);
	memset(x28, -q2 - e2, (size_t)stride);
	memset(y28, -q2 - e2, (size_t)stride);

	if (!approx_max) {
		H = (int32_t*)kmalloc(km, (size_t)tlen_ * 16 * sizeof(int32_t));
		for (t = 0; t < tlen_ * 16; ++t) H[t] = KSW_NEG_INF;
	}
	if (with_cigar) {
		mem2 = (uint8_t*)kmalloc(km, (size_t)(qlen + tlen - 1) * (size_t)p_stride + 64);
		p = (uint8_t*)(((size_t)mem2 + 63) & ~(size_t)63);
		off = (int*)kmalloc(km, (size_t)(qlen + tlen - 1) * sizeof(int) * 2);
		off_end = off + qlen + tlen - 1;
	}

	for (t = 0; t < qlen; ++t) qr[t] = query[qlen - 1 - t];
	memcpy(sf, target, (size_t)tlen);

	for (r = 0, last_st = last_en = -1; r < qlen + tlen - 1; ++r) {
		int st = 0, en = tlen - 1, st0, en0, en_full;
		int8_t x1, x21, v1;
		uint8_t *qrr = qr + (qlen - 1 - r);
		__m512i x1_prev, x21_prev, v1_prev;

		if (st < r - qlen + 1) st = r - qlen + 1;
		if (en > r) en = r;
		if (st < (r - wr + 1) >> 1) st = (r - wr + 1) >> 1;
		if (en > (r + wl) >> 1) en = (r + wl) >> 1;
		if (st > en) {
			ez->zdropped = 1;
			break;
		}
		st0 = st;
		en0 = en;
		/* Match SSE4.1 16-byte band alignment exactly for 100% bit-identical DP cells */
		st = (st / 16) * 16;
		en = ((en + 16) / 16) * 16 - 1;

		if (st > 0) {
			if (st - 1 >= last_st && st - 1 <= last_en) {
				x1 = x8[st - 1];
				x21 = x28[st - 1];
				v1 = v8[st - 1];
			} else {
				x1 = (int8_t)(-q - e);
				x21 = (int8_t)(-q2 - e2);
				v1 = (int8_t)(-q - e);
			}
		} else {
			x1 = (int8_t)(-q - e);
			x21 = (int8_t)(-q2 - e2);
			v1 = (int8_t)(r == 0 ? -q - e : r < long_thres ? -e : r == long_thres ? long_diff : -e2);
		}
		if (en >= r) {
			y8[r] = (int8_t)(-q - e);
			y28[r] = (int8_t)(-q2 - e2);
			u8[r] = (int8_t)(r == 0 ? -q - e : r < long_thres ? -e : r == long_thres ? long_diff : -e2);
		}

		/* Loop fission: compute substitution scores s8[st0..en0] in 64-wide AVX-512BW */
		if (!(flag & KSW_EZ_GENERIC_SC)) {
			int sc_en_full = en0 - 63;
			for (t = st0; t <= sc_en_full; t += 64) {
				__m512i sq = _mm512_loadu_si512((const void*)&sf[t]);
				__m512i stv = _mm512_loadu_si512((const void*)&qrr[t]);
				__mmask64 m_eq = _mm512_cmpeq_epi8_mask(sq, stv);
				__mmask64 m_n  = _mm512_cmpeq_epi8_mask(sq, m1_) | _mm512_cmpeq_epi8_mask(stv, m1_);
				__m512i scv = _mm512_mask_mov_epi8(sc_mis_, m_eq, sc_mch_);
				scv = _mm512_mask_mov_epi8(scv, m_n, sc_N_);
				_mm512_storeu_si512((void*)&s8[t], scv);
			}
			if (t <= en0) {
				int rem = en0 - t + 1;
				__mmask64 kmask = (rem >= 64) ? ~(__mmask64)0 : ((__mmask64)1 << rem) - 1;
				__m512i sq = _mm512_maskz_loadu_epi8(kmask, (const void*)&sf[t]);
				__m512i stv = _mm512_maskz_loadu_epi8(kmask, (const void*)&qrr[t]);
				__mmask64 m_eq = _mm512_cmpeq_epi8_mask(sq, stv);
				__mmask64 m_n  = _mm512_cmpeq_epi8_mask(sq, m1_) | _mm512_cmpeq_epi8_mask(stv, m1_);
				__m512i scv = _mm512_mask_mov_epi8(sc_mis_, m_eq, sc_mch_);
				scv = _mm512_mask_mov_epi8(scv, m_n, sc_N_);
				_mm512_mask_storeu_epi8((void*)&s8[t], kmask, scv);
			}
		} else {
			for (t = st0; t <= en0; ++t)
				((uint8_t*)s8)[t] = (uint8_t)mat[sf[t] * m + qrr[t]];
		}

		x1_prev  = _mm512_set1_epi8(x1);
		x21_prev = _mm512_set1_epi8(x21);
		v1_prev  = _mm512_set1_epi8(v1);
		en_full = en - 63;
		assert((en - st + 1) <= p_stride);

		if (!with_cigar) {
			for (t = st; t <= en_full; t += 64) {
				__m512i z, a, b, a2, b2, xt1, xt1_raw, x2t1, x2t1_raw, vt1, vt1_raw, ut, tmp;
				__dp_code_block1_zmm;
				z = _mm512_max_epi8(z, a);
				z = _mm512_max_epi8(z, b);
				z = _mm512_max_epi8(z, a2);
				z = _mm512_max_epi8(z, b2);
				z = _mm512_min_epi8(z, sc_mch_);
				__dp_code_block2_zmm_full;
				_mm512_storeu_si512((void*)&x8[t],  _mm512_sub_epi8(_mm512_max_epi8(a,  zero_), qe_));
				_mm512_storeu_si512((void*)&y8[t],  _mm512_sub_epi8(_mm512_max_epi8(b,  zero_), qe_));
				_mm512_storeu_si512((void*)&x28[t], _mm512_sub_epi8(_mm512_max_epi8(a2, zero_), qe2_));
				_mm512_storeu_si512((void*)&y28[t], _mm512_sub_epi8(_mm512_max_epi8(b2, zero_), qe2_));
			}
			if (t <= en) {
				int rem = en - t + 1;
				__mmask64 tmask = ((__mmask64)1 << rem) - 1;
				__m512i z, a, b, a2, b2, xt1, xt1_raw, x2t1, x2t1_raw, vt1, vt1_raw, ut, tmp;
				__dp_code_block1_zmm;
				z = _mm512_max_epi8(z, a);
				z = _mm512_max_epi8(z, b);
				z = _mm512_max_epi8(z, a2);
				z = _mm512_max_epi8(z, b2);
				z = _mm512_min_epi8(z, sc_mch_);
				__dp_code_block2_zmm_tail(tmask);
				_mm512_mask_storeu_epi8((void*)&x8[t],  tmask, _mm512_sub_epi8(_mm512_max_epi8(a,  zero_), qe_));
				_mm512_mask_storeu_epi8((void*)&y8[t],  tmask, _mm512_sub_epi8(_mm512_max_epi8(b,  zero_), qe_));
				_mm512_mask_storeu_epi8((void*)&x28[t], tmask, _mm512_sub_epi8(_mm512_max_epi8(a2, zero_), qe2_));
				_mm512_mask_storeu_epi8((void*)&y28[t], tmask, _mm512_sub_epi8(_mm512_max_epi8(b2, zero_), qe2_));
			}
		} else if (!(flag & KSW_EZ_RIGHT)) { /* gap left-alignment */
			uint8_t *pr = p + (size_t)r * (size_t)p_stride - st;
			off[r] = st;
			off_end[r] = en;
			for (t = st; t <= en_full; t += 64) {
				__m512i d, z, a, b, a2, b2, xt1, xt1_raw, x2t1, x2t1_raw, vt1, vt1_raw, ut, tmp;
				__mmask64 km;
				__dp_code_block1_zmm;
				km = _mm512_cmpgt_epi8_mask(a, z);
				d = _mm512_maskz_mov_epi8(km, one_);
				z = _mm512_max_epi8(z, a);
				km = _mm512_cmpgt_epi8_mask(b, z);
				d = _mm512_mask_mov_epi8(d, km, two_);
				z = _mm512_max_epi8(z, b);
				km = _mm512_cmpgt_epi8_mask(a2, z);
				d = _mm512_mask_mov_epi8(d, km, three_);
				z = _mm512_max_epi8(z, a2);
				km = _mm512_cmpgt_epi8_mask(b2, z);
				d = _mm512_mask_mov_epi8(d, km, four_);
				z = _mm512_max_epi8(z, b2);
				z = _mm512_min_epi8(z, sc_mch_);
				__dp_code_block2_zmm_full;
				km = _mm512_cmpgt_epi8_mask(a, zero_);
				_mm512_storeu_si512((void*)&x8[t], _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, a), qe_));
				d = _mm512_mask_add_epi8(d, km, d, c08_);
				km = _mm512_cmpgt_epi8_mask(b, zero_);
				_mm512_storeu_si512((void*)&y8[t], _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, b), qe_));
				d = _mm512_mask_add_epi8(d, km, d, c10_);
				km = _mm512_cmpgt_epi8_mask(a2, zero_);
				_mm512_storeu_si512((void*)&x28[t], _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, a2), qe2_));
				d = _mm512_mask_add_epi8(d, km, d, c20_);
				km = _mm512_cmpgt_epi8_mask(b2, zero_);
				_mm512_storeu_si512((void*)&y28[t], _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, b2), qe2_));
				d = _mm512_mask_add_epi8(d, km, d, c40_);
				_mm512_storeu_si512((void*)&pr[t], d);
			}
			if (t <= en) {
				int rem = en - t + 1;
				__mmask64 tmask = ((__mmask64)1 << rem) - 1;
				__m512i d, z, a, b, a2, b2, xt1, xt1_raw, x2t1, x2t1_raw, vt1, vt1_raw, ut, tmp;
				__mmask64 km;
				__dp_code_block1_zmm;
				km = _mm512_cmpgt_epi8_mask(a, z);
				d = _mm512_maskz_mov_epi8(km, one_);
				z = _mm512_max_epi8(z, a);
				km = _mm512_cmpgt_epi8_mask(b, z);
				d = _mm512_mask_mov_epi8(d, km, two_);
				z = _mm512_max_epi8(z, b);
				km = _mm512_cmpgt_epi8_mask(a2, z);
				d = _mm512_mask_mov_epi8(d, km, three_);
				z = _mm512_max_epi8(z, a2);
				km = _mm512_cmpgt_epi8_mask(b2, z);
				d = _mm512_mask_mov_epi8(d, km, four_);
				z = _mm512_max_epi8(z, b2);
				z = _mm512_min_epi8(z, sc_mch_);
				__dp_code_block2_zmm_tail(tmask);
				km = _mm512_cmpgt_epi8_mask(a, zero_);
				_mm512_mask_storeu_epi8((void*)&x8[t], tmask, _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, a), qe_));
				d = _mm512_mask_add_epi8(d, km, d, c08_);
				km = _mm512_cmpgt_epi8_mask(b, zero_);
				_mm512_mask_storeu_epi8((void*)&y8[t], tmask, _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, b), qe_));
				d = _mm512_mask_add_epi8(d, km, d, c10_);
				km = _mm512_cmpgt_epi8_mask(a2, zero_);
				_mm512_mask_storeu_epi8((void*)&x28[t], tmask, _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, a2), qe2_));
				d = _mm512_mask_add_epi8(d, km, d, c20_);
				km = _mm512_cmpgt_epi8_mask(b2, zero_);
				_mm512_mask_storeu_epi8((void*)&y28[t], tmask, _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, b2), qe2_));
				d = _mm512_mask_add_epi8(d, km, d, c40_);
				_mm512_mask_storeu_epi8((void*)&pr[t], tmask, d);
			}
		} else { /* gap right-alignment */
			uint8_t *pr = p + (size_t)r * (size_t)p_stride - st;
			off[r] = st;
			off_end[r] = en;
			for (t = st; t <= en_full; t += 64) {
				__m512i d, z, a, b, a2, b2, xt1, xt1_raw, x2t1, x2t1_raw, vt1, vt1_raw, ut, tmp;
				__mmask64 km;
				__dp_code_block1_zmm;
				km = _mm512_cmpge_epi8_mask(a, z);
				d = _mm512_maskz_mov_epi8(km, one_);
				z = _mm512_max_epi8(z, a);
				km = _mm512_cmpge_epi8_mask(b, z);
				d = _mm512_mask_mov_epi8(d, km, two_);
				z = _mm512_max_epi8(z, b);
				km = _mm512_cmpge_epi8_mask(a2, z);
				d = _mm512_mask_mov_epi8(d, km, three_);
				z = _mm512_max_epi8(z, a2);
				km = _mm512_cmpge_epi8_mask(b2, z);
				d = _mm512_mask_mov_epi8(d, km, four_);
				z = _mm512_max_epi8(z, b2);
				z = _mm512_min_epi8(z, sc_mch_);
				__dp_code_block2_zmm_full;
				km = _mm512_cmpge_epi8_mask(a, zero_);
				_mm512_storeu_si512((void*)&x8[t], _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, a), qe_));
				d = _mm512_mask_add_epi8(d, km, d, c08_);
				km = _mm512_cmpge_epi8_mask(b, zero_);
				_mm512_storeu_si512((void*)&y8[t], _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, b), qe_));
				d = _mm512_mask_add_epi8(d, km, d, c10_);
				km = _mm512_cmpge_epi8_mask(a2, zero_);
				_mm512_storeu_si512((void*)&x28[t], _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, a2), qe2_));
				d = _mm512_mask_add_epi8(d, km, d, c20_);
				km = _mm512_cmpge_epi8_mask(b2, zero_);
				_mm512_storeu_si512((void*)&y28[t], _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, b2), qe2_));
				d = _mm512_mask_add_epi8(d, km, d, c40_);
				_mm512_storeu_si512((void*)&pr[t], d);
			}
			if (t <= en) {
				int rem = en - t + 1;
				__mmask64 tmask = ((__mmask64)1 << rem) - 1;
				__m512i d, z, a, b, a2, b2, xt1, xt1_raw, x2t1, x2t1_raw, vt1, vt1_raw, ut, tmp;
				__mmask64 km;
				__dp_code_block1_zmm;
				km = _mm512_cmpge_epi8_mask(a, z);
				d = _mm512_maskz_mov_epi8(km, one_);
				z = _mm512_max_epi8(z, a);
				km = _mm512_cmpge_epi8_mask(b, z);
				d = _mm512_mask_mov_epi8(d, km, two_);
				z = _mm512_max_epi8(z, b);
				km = _mm512_cmpge_epi8_mask(a2, z);
				d = _mm512_mask_mov_epi8(d, km, three_);
				z = _mm512_max_epi8(z, a2);
				km = _mm512_cmpge_epi8_mask(b2, z);
				d = _mm512_mask_mov_epi8(d, km, four_);
				z = _mm512_max_epi8(z, b2);
				z = _mm512_min_epi8(z, sc_mch_);
				__dp_code_block2_zmm_tail(tmask);
				km = _mm512_cmpge_epi8_mask(a, zero_);
				_mm512_mask_storeu_epi8((void*)&x8[t], tmask, _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, a), qe_));
				d = _mm512_mask_add_epi8(d, km, d, c08_);
				km = _mm512_cmpge_epi8_mask(b, zero_);
				_mm512_mask_storeu_epi8((void*)&y8[t], tmask, _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, b), qe_));
				d = _mm512_mask_add_epi8(d, km, d, c10_);
				km = _mm512_cmpge_epi8_mask(a2, zero_);
				_mm512_mask_storeu_epi8((void*)&x28[t], tmask, _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, a2), qe2_));
				d = _mm512_mask_add_epi8(d, km, d, c20_);
				km = _mm512_cmpge_epi8_mask(b2, zero_);
				_mm512_mask_storeu_epi8((void*)&y28[t], tmask, _mm512_sub_epi8(_mm512_maskz_mov_epi8(km, b2), qe2_));
				d = _mm512_mask_add_epi8(d, km, d, c40_);
				_mm512_mask_storeu_epi8((void*)&pr[t], tmask, d);
			}
		}

		if (!approx_max) {
			int32_t max_H, max_t;
			if (r > 0) {
				int32_t HH[16], tt[16], en1 = st0 + ((en0 - st0) / 16) * 16, i;
				__m512i max_H_, max_t_;
				max_H = H[en0] = en0 > 0 ? H[en0 - 1] + u8[en0] : H[en0] + v8[en0];
				max_t = en0;
				max_H_ = _mm512_set1_epi32(max_H);
				max_t_ = _mm512_set1_epi32(max_t);
				for (t = st0; t < en1; t += 16) {
					__m512i H1 = _mm512_loadu_si512((const void*)&H[t]);
					__m512i dv = _mm512_cvtepi8_epi32(_mm_loadu_si128((const __m128i*)&v8[t]));
					__m512i t_vec = _mm512_add_epi32(_mm512_set1_epi32(t), iota16_);
					__mmask16 km;
					H1 = _mm512_add_epi32(H1, dv);
					_mm512_storeu_si512((void*)&H[t], H1);
					km = _mm512_cmpgt_epi32_mask(H1, max_H_);
					max_H_ = _mm512_mask_mov_epi32(max_H_, km, H1);
					max_t_ = _mm512_mask_mov_epi32(max_t_, km, t_vec);
				}
				_mm512_storeu_si512((void*)HH, max_H_);
				_mm512_storeu_si512((void*)tt, max_t_);
				{
					int32_t H4[4], T4[4];
					for (i = 0; i < 4; ++i) {
						int32_t bh = HH[i], bt = tt[i], k;
						for (k = i + 4; k < 16; k += 4) {
							if (HH[k] > bh || (HH[k] == bh && tt[k] < bt)) {
								bh = HH[k];
								bt = tt[k];
							}
						}
						H4[i] = bh;
						T4[i] = bt;
					}
					for (i = 0; i < 4; ++i) {
						if (max_H < H4[i]) {
							max_H = H4[i];
							max_t = T4[i];
						}
					}
				}
				for (; t < en0; ++t) {
					H[t] += (int32_t)v8[t];
					if (H[t] > max_H) {
						max_H = H[t];
						max_t = t;
					}
				}
			} else {
				H[0] = v8[0] - qe;
				max_H = H[0];
				max_t = 0;
			}
			if (en0 == tlen - 1 && H[en0] > ez->mte) {
				ez->mte = H[en0];
				ez->mte_q = r - en0;
			}
			if (r - st0 == qlen - 1 && H[st0] > ez->mqe) {
				ez->mqe = H[st0];
				ez->mqe_t = st0;
			}
			if (ksw_apply_zdrop(ez, 1, max_H, r, max_t, zdrop, e2)) break;
			if (r == qlen + tlen - 2 && en0 == tlen - 1)
				ez->score = H[tlen - 1];
		} else {
			if (r > 0) {
				if (last_H0_t >= st0 && last_H0_t <= en0 && last_H0_t + 1 >= st0 && last_H0_t + 1 <= en0) {
					int32_t d0 = v8[last_H0_t];
					int32_t d1 = u8[last_H0_t + 1];
					if (d0 > d1) H0 += d0;
					else H0 += d1, ++last_H0_t;
				} else if (last_H0_t >= st0 && last_H0_t <= en0) {
					H0 += v8[last_H0_t];
				} else {
					++last_H0_t;
					H0 += u8[last_H0_t];
				}
			} else {
				H0 = v8[0] - qe;
				last_H0_t = 0;
			}
			if ((flag & KSW_EZ_APPROX_DROP) && ksw_apply_zdrop(ez, 1, H0, r, last_H0_t, zdrop, e2)) break;
			if (r == qlen + tlen - 2 && en0 == tlen - 1)
				ez->score = H0;
		}
		last_st = st;
		last_en = en;
	}

	kfree(km, mem);
	if (!approx_max) kfree(km, H);
	if (with_cigar) {
		int rev_cigar = !!(flag & KSW_EZ_REV_CIGAR);
		if (!ez->zdropped && !(flag & KSW_EZ_EXTZ_ONLY)) {
			ksw_backtrack(km, 1, rev_cigar, 0, p, off, off_end, p_stride, tlen - 1, qlen - 1, &ez->m_cigar, &ez->n_cigar, &ez->cigar);
		} else if (!ez->zdropped && (flag & KSW_EZ_EXTZ_ONLY) && ez->mqe + end_bonus > (int)ez->max) {
			ez->reach_end = 1;
			ksw_backtrack(km, 1, rev_cigar, 0, p, off, off_end, p_stride, ez->mqe_t, qlen - 1, &ez->m_cigar, &ez->n_cigar, &ez->cigar);
		} else if (ez->max_t >= 0 && ez->max_q >= 0) {
			ksw_backtrack(km, 1, rev_cigar, 0, p, off, off_end, p_stride, ez->max_t, ez->max_q, &ez->m_cigar, &ez->n_cigar, &ez->cigar);
		}
		kfree(km, mem2);
		kfree(km, off);
	}
}
#endif /* __AVX512F__ && __AVX512BW__ */
