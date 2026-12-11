/*
 * P3DSR physics engine - vector, quaternion and 3x3 matrix helpers.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0 OR LicenseRef-PapaiArt-Commercial (see LICENSE, COMMERCIAL.md)
 * Everything is static inline so the header can be included anywhere without a library.
 * Conventions: right-handed, Y up, column vectors, quaternions (x, y, z, w) with w the scalar part.
 */
#ifndef P3DSR_MATH_H
#define P3DSR_MATH_H

#include <math.h>

#if defined(_MSC_VER) && !defined(__cplusplus)
#define P3_INLINE static __inline
#else
#define P3_INLINE static inline
#endif

typedef struct { float x, y, z; } p3_vec3;
typedef struct { float x, y, z, w; } p3_quat;
typedef struct { p3_vec3 c0, c1, c2; } p3_mat3; /* columns */

/* ---- vectors ---------------------------------------------------------------------------------------------- */

P3_INLINE p3_vec3 p3_v3(float x, float y, float z) { p3_vec3 v; v.x = x; v.y = y; v.z = z; return v; }
P3_INLINE p3_vec3 p3_v3_zero(void) { return p3_v3(0.0f, 0.0f, 0.0f); }
P3_INLINE p3_vec3 p3_add(p3_vec3 a, p3_vec3 b) { return p3_v3(a.x + b.x, a.y + b.y, a.z + b.z); }
P3_INLINE p3_vec3 p3_sub(p3_vec3 a, p3_vec3 b) { return p3_v3(a.x - b.x, a.y - b.y, a.z - b.z); }
P3_INLINE p3_vec3 p3_scale(p3_vec3 a, float s) { return p3_v3(a.x * s, a.y * s, a.z * s); }
P3_INLINE p3_vec3 p3_madd(p3_vec3 a, p3_vec3 b, float s) { return p3_v3(a.x + b.x * s, a.y + b.y * s, a.z + b.z * s); }
P3_INLINE p3_vec3 p3_neg(p3_vec3 a) { return p3_v3(-a.x, -a.y, -a.z); }
P3_INLINE p3_vec3 p3_mul(p3_vec3 a, p3_vec3 b) { return p3_v3(a.x * b.x, a.y * b.y, a.z * b.z); }
P3_INLINE float p3_dot(p3_vec3 a, p3_vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
P3_INLINE p3_vec3 p3_cross(p3_vec3 a, p3_vec3 b)
{
    return p3_v3(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}
P3_INLINE float p3_len2(p3_vec3 a) { return p3_dot(a, a); }
P3_INLINE float p3_len(p3_vec3 a) { return sqrtf(p3_dot(a, a)); }
P3_INLINE p3_vec3 p3_normalize(p3_vec3 a)
{
    float l = p3_len(a);
    return l > 1e-20f ? p3_scale(a, 1.0f / l) : p3_v3(0.0f, 1.0f, 0.0f);
}
P3_INLINE float p3_minf(float a, float b) { return a < b ? a : b; }
P3_INLINE float p3_maxf(float a, float b) { return a > b ? a : b; }
P3_INLINE float p3_clampf(float v, float lo, float hi) { return v < lo ? lo : v > hi ? hi : v; }
P3_INLINE p3_vec3 p3_min(p3_vec3 a, p3_vec3 b) { return p3_v3(p3_minf(a.x, b.x), p3_minf(a.y, b.y), p3_minf(a.z, b.z)); }
P3_INLINE p3_vec3 p3_max(p3_vec3 a, p3_vec3 b) { return p3_v3(p3_maxf(a.x, b.x), p3_maxf(a.y, b.y), p3_maxf(a.z, b.z)); }
P3_INLINE p3_vec3 p3_abs(p3_vec3 a) { return p3_v3(fabsf(a.x), fabsf(a.y), fabsf(a.z)); }
P3_INLINE p3_vec3 p3_lerp(p3_vec3 a, p3_vec3 b, float t) { return p3_madd(a, p3_sub(b, a), t); }
P3_INLINE float p3_comp(p3_vec3 v, int i) { return i == 0 ? v.x : i == 1 ? v.y : v.z; }

/* Two unit vectors that make an orthonormal basis with n (n must be unit length). */
P3_INLINE void p3_basis(p3_vec3 n, p3_vec3 *t1, p3_vec3 *t2)
{
    /* Duff et al. 2017, "Building an Orthonormal Basis, Revisited" */
    float sign = n.z >= 0.0f ? 1.0f : -1.0f;
    float a = -1.0f / (sign + n.z), b = n.x * n.y * a;
    *t1 = p3_v3(1.0f + sign * n.x * n.x * a, sign * b, -sign * n.x);
    *t2 = p3_v3(b, sign + n.y * n.y * a, -n.y);
}

/* ---- sine, cosine and arctangent -------------------------------------------------------------------------- */

/*
 * P3DSR's own, in place of the C library's sinf, cosf and atan2f, whose last bit differs from one C library to
 * another: these use only + - * / (in double precision) and floor, which every IEEE 754 machine rounds alike, so a
 * scene steps to the same bits on every platform (given a compiler that does not fuse a * b + c into one rounding:
 * see CMakeLists.txt). Both are within one unit in the last place of the float they return.
 */
P3_INLINE void p3_sin_cos(float radians, float *s, float *c)
{
    double x = (double)radians;
    if (x - x != 0.0) { /* NaN or an infinity: NaN */
        *s = *c = (float)(x - x);
        return;
    }
    /* r = x less the nearest multiple k of pi / 2 (pi / 2 in two parts, so r keeps its precision), |r| <= pi / 4 */
    double k = floor(x * 0.63661977236758134308 + 0.5);
    double r = (x - k * 1.5707963267948966) - k * 6.123233995736766e-17;
    double r2 = r * r;
    double sr = r * (1.0 + r2 * (-1.0 / 6.0 + r2 * (1.0 / 120.0 + r2 * (-1.0 / 5040.0 + r2 * (1.0 / 362880.0 +
                r2 * (-1.0 / 39916800.0 + r2 * (1.0 / 6227020800.0)))))));
    double cr = 1.0 + r2 * (-0.5 + r2 * (1.0 / 24.0 + r2 * (-1.0 / 720.0 + r2 * (1.0 / 40320.0 +
                r2 * (-1.0 / 3628800.0 + r2 * (1.0 / 479001600.0 + r2 * (-1.0 / 87178291200.0)))))));
    switch ((int)(k - 4.0 * floor(k * 0.25))) { /* the quarter turn */
    case 0: *s = (float)sr; *c = (float)cr; break;
    case 1: *s = (float)cr; *c = (float)-sr; break;
    case 2: *s = (float)-sr; *c = (float)-cr; break;
    default: *s = (float)-cr; *c = (float)sr; break;
    }
}

/* The angle of (x, y) from the x axis, -pi..pi. atan2(0, 0) is 0, and -0 counts as 0. */
P3_INLINE float p3_atan2(float y, float x)
{
    double ay = y < 0.0f ? -(double)y : (double)y, ax = x < 0.0f ? -(double)x : (double)x;
    if (y != y || x != x) return y + x;
    if (ay == 0.0 && ax == 0.0) return 0.0f;
    /* t = the smaller over the larger, 0..1; an angle above 15 degrees moved down by 30 (tan 30 = 1 / sqrt 3) */
    double t = ay > 1e300 && ax > 1e300 ? 1.0 : ay <= ax ? ay / ax : ax / ay, base = 0.0; /* inf / inf: 45 degrees */
    if (t > 0.26794919243112270) {
        t = (t * 1.7320508075688772 - 1.0) / (t + 1.7320508075688772);
        base = 0.52359877559829887;
    }
    double t2 = t * t;
    double a = base + t * (1.0 + t2 * (-1.0 / 3.0 + t2 * (1.0 / 5.0 + t2 * (-1.0 / 7.0 + t2 * (1.0 / 9.0 +
               t2 * (-1.0 / 11.0 + t2 * (1.0 / 13.0 + t2 * (-1.0 / 15.0 + t2 * (1.0 / 17.0 + t2 * (-1.0 / 19.0 +
               t2 * (1.0 / 21.0 + t2 * (-1.0 / 23.0))))))))))));
    if (ay > ax) a = 1.5707963267948966 - a;
    if (x < 0.0f) a = 3.1415926535897932 - a;
    return (float)(y < 0.0f ? -a : a);
}

/* ---- quaternions ------------------------------------------------------------------------------------------ */

P3_INLINE p3_quat p3_q(float x, float y, float z, float w) { p3_quat q; q.x = x; q.y = y; q.z = z; q.w = w; return q; }
P3_INLINE p3_quat p3_q_identity(void) { return p3_q(0.0f, 0.0f, 0.0f, 1.0f); }
P3_INLINE p3_quat p3_q_mul(p3_quat a, p3_quat b)
{
    return p3_q(a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
                a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
                a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
                a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z);
}
P3_INLINE p3_quat p3_q_conj(p3_quat q) { return p3_q(-q.x, -q.y, -q.z, q.w); }
P3_INLINE p3_quat p3_q_normalize(p3_quat q)
{
    float l = sqrtf(q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w);
    if (l < 1e-20f) return p3_q_identity();
    l = 1.0f / l;
    return p3_q(q.x * l, q.y * l, q.z * l, q.w * l);
}
P3_INLINE p3_quat p3_q_axis_angle(p3_vec3 axis, float radians)
{
    p3_vec3 a = p3_normalize(axis);
    float s, c;
    p3_sin_cos(radians * 0.5f, &s, &c);
    return p3_q(a.x * s, a.y * s, a.z * s, c);
}
P3_INLINE p3_vec3 p3_rotate(p3_quat q, p3_vec3 v)
{
    /* v + 2w (u x v) + 2 u x (u x v) */
    p3_vec3 u = p3_v3(q.x, q.y, q.z);
    p3_vec3 t = p3_scale(p3_cross(u, v), 2.0f);
    return p3_add(p3_add(v, p3_scale(t, q.w)), p3_cross(u, t));
}
P3_INLINE p3_vec3 p3_unrotate(p3_quat q, p3_vec3 v) { return p3_rotate(p3_q_conj(q), v); }
/* q advanced by angular velocity w (world space) over h seconds, normalized */
P3_INLINE p3_quat p3_q_integrate(p3_quat q, p3_vec3 w, float h)
{
    p3_quat dq = p3_q_mul(p3_q(w.x, w.y, w.z, 0.0f), q);
    float k = 0.5f * h;
    return p3_q_normalize(p3_q(q.x + dq.x * k, q.y + dq.y * k, q.z + dq.z * k, q.w + dq.w * k));
}

/* ---- 3x3 matrices ----------------------------------------------------------------------------------------- */

P3_INLINE p3_mat3 p3_q_to_mat3(p3_quat q)
{
    float xx = q.x * q.x, yy = q.y * q.y, zz = q.z * q.z;
    float xy = q.x * q.y, xz = q.x * q.z, yz = q.y * q.z, wx = q.w * q.x, wy = q.w * q.y, wz = q.w * q.z;
    p3_mat3 m;
    m.c0 = p3_v3(1.0f - 2.0f * (yy + zz), 2.0f * (xy + wz), 2.0f * (xz - wy));
    m.c1 = p3_v3(2.0f * (xy - wz), 1.0f - 2.0f * (xx + zz), 2.0f * (yz + wx));
    m.c2 = p3_v3(2.0f * (xz + wy), 2.0f * (yz - wx), 1.0f - 2.0f * (xx + yy));
    return m;
}
P3_INLINE p3_vec3 p3_m3_mul(const p3_mat3 *m, p3_vec3 v)
{
    return p3_add(p3_add(p3_scale(m->c0, v.x), p3_scale(m->c1, v.y)), p3_scale(m->c2, v.z));
}
P3_INLINE p3_vec3 p3_m3_tmul(const p3_mat3 *m, p3_vec3 v) /* transpose(m) * v */
{
    return p3_v3(p3_dot(m->c0, v), p3_dot(m->c1, v), p3_dot(m->c2, v));
}
/* R diag(d) R^T: a local diagonal tensor (inertia) in world space */
P3_INLINE p3_mat3 p3_m3_rotate_diagonal(const p3_mat3 *r, p3_vec3 d)
{
    p3_mat3 a, m; /* a = R diag(d) */
    a.c0 = p3_scale(r->c0, d.x);
    a.c1 = p3_scale(r->c1, d.y);
    a.c2 = p3_scale(r->c2, d.z);
    /* m = a R^T; column j of m = a * (row j of R) */
    m.c0 = p3_m3_mul(&a, p3_v3(r->c0.x, r->c1.x, r->c2.x));
    m.c1 = p3_m3_mul(&a, p3_v3(r->c0.y, r->c1.y, r->c2.y));
    m.c2 = p3_m3_mul(&a, p3_v3(r->c0.z, r->c1.z, r->c2.z));
    return m;
}

#endif
