/*
 * P3DSR physics engine - narrow phase: contact manifolds for every pair of shapes.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0 OR LicenseRef-PapaiArt-Commercial (see LICENSE, COMMERCIAL.md)
 *
 * Spheres and capsules are both "round" shapes: a core segment (a single point for a sphere) with a radius. Their
 * contacts come from the closest points between the core and the other shape. Boxes and triangles are convex
 * polyhedra: the separating axis test finds the axis of least penetration, then the incident face is clipped
 * against the reference face (or the two closest edges give one point).
 */
#include "p3dsr_internal.h"

#include <float.h>
#include <stdlib.h>
#include <string.h>

#define MAX_CLIP 16
#define PARALLEL_CAPSULES 0.995f

/* ------------------------------------------------------------------------------------------------------------ */
/* bounds                                                                                                       */
/* ------------------------------------------------------------------------------------------------------------ */

void p3__shape_bounds(const p3_shape *shape, p3_vec3 position, p3_quat orientation, p3_vec3 *min, p3_vec3 *max)
{
    switch (shape->type) {
    case P3_SHAPE_SPHERE: {
        p3_vec3 r = p3_v3(shape->radius, shape->radius, shape->radius);
        *min = p3_sub(position, r);
        *max = p3_add(position, r);
        return;
    }
    case P3_SHAPE_CAPSULE: {
        p3_vec3 axis = p3_rotate(orientation, p3_v3(0.0f, shape->half_height, 0.0f));
        p3_vec3 e = p3_add(p3_abs(axis), p3_v3(shape->radius, shape->radius, shape->radius));
        *min = p3_sub(position, e);
        *max = p3_add(position, e);
        return;
    }
    case P3_SHAPE_BOX: {
        p3_mat3 r = p3_q_to_mat3(orientation);
        p3_vec3 h = shape->half_extents;
        p3_vec3 e = p3_add(p3_add(p3_scale(p3_abs(r.c0), h.x), p3_scale(p3_abs(r.c1), h.y)), p3_scale(p3_abs(r.c2), h.z));
        *min = p3_sub(position, e);
        *max = p3_add(position, e);
        return;
    }
    case P3_SHAPE_MESH: {
        const p3_mesh *m = shape->mesh;
        for (int i = 0; i < 8; i++) {
            p3_vec3 c = p3_v3(i & 1 ? m->bounds_max.x : m->bounds_min.x, i & 2 ? m->bounds_max.y : m->bounds_min.y,
                              i & 4 ? m->bounds_max.z : m->bounds_min.z);
            p3_vec3 w = p3_add(position, p3_rotate(orientation, c));
            if (i == 0) *min = *max = w;
            else { *min = p3_min(*min, w); *max = p3_max(*max, w); }
        }
        return;
    }
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* closest points                                                                                               */
/* ------------------------------------------------------------------------------------------------------------ */

/* Ericson, Real-Time Collision Detection 5.1.9 */
static void closest_segments(p3_vec3 p1, p3_vec3 q1, p3_vec3 p2, p3_vec3 q2, float *s_out, float *t_out, p3_vec3 *c1,
                             p3_vec3 *c2)
{
    const float eps = 1e-12f;
    p3_vec3 d1 = p3_sub(q1, p1), d2 = p3_sub(q2, p2), r = p3_sub(p1, p2);
    float a = p3_dot(d1, d1), e = p3_dot(d2, d2), f = p3_dot(d2, r);
    float s, t;
    if (a <= eps && e <= eps) {
        s = t = 0.0f;
    } else if (a <= eps) {
        s = 0.0f;
        t = p3_clampf(f / e, 0.0f, 1.0f);
    } else {
        float c = p3_dot(d1, r);
        if (e <= eps) {
            t = 0.0f;
            s = p3_clampf(-c / a, 0.0f, 1.0f);
        } else {
            float b = p3_dot(d1, d2), denom = a * e - b * b;
            s = denom > eps * a * e ? p3_clampf((b * f - c * e) / denom, 0.0f, 1.0f) : 0.0f;
            t = (b * s + f) / e;
            if (t < 0.0f) {
                t = 0.0f;
                s = p3_clampf(-c / a, 0.0f, 1.0f);
            } else if (t > 1.0f) {
                t = 1.0f;
                s = p3_clampf((b - c) / a, 0.0f, 1.0f);
            }
        }
    }
    *s_out = s;
    *t_out = t;
    *c1 = p3_madd(p1, d1, s);
    *c2 = p3_madd(p2, d2, t);
}

static p3_vec3 closest_on_segment(p3_vec3 p, p3_vec3 a, p3_vec3 b)
{
    p3_vec3 d = p3_sub(b, a);
    float l2 = p3_dot(d, d);
    if (l2 < 1e-12f) return a;
    return p3_madd(a, d, p3_clampf(p3_dot(p3_sub(p, a), d) / l2, 0.0f, 1.0f));
}

/* Ericson 5.1.5 */
static p3_vec3 closest_on_triangle(p3_vec3 p, p3_vec3 a, p3_vec3 b, p3_vec3 c)
{
    p3_vec3 ab = p3_sub(b, a), ac = p3_sub(c, a), ap = p3_sub(p, a);
    float d1 = p3_dot(ab, ap), d2 = p3_dot(ac, ap);
    if (d1 <= 0.0f && d2 <= 0.0f) return a;
    p3_vec3 bp = p3_sub(p, b);
    float d3 = p3_dot(ab, bp), d4 = p3_dot(ac, bp);
    if (d3 >= 0.0f && d4 <= d3) return b;
    float vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) return p3_madd(a, ab, d1 / (d1 - d3));
    p3_vec3 cp = p3_sub(p, c);
    float d5 = p3_dot(ab, cp), d6 = p3_dot(ac, cp);
    if (d6 >= 0.0f && d5 <= d6) return c;
    float vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) return p3_madd(a, ac, d2 / (d2 - d6));
    float va = d3 * d6 - d5 * d4;
    if (va <= 0.0f && d4 - d3 >= 0.0f && d5 - d6 >= 0.0f)
        return p3_madd(b, p3_sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6)));
    float denom = 1.0f / (va + vb + vc);
    return p3_add(a, p3_add(p3_scale(ab, vb * denom), p3_scale(ac, vc * denom)));
}

typedef struct {
    int kind; /* 0 box (centred at the origin, half extents h), 1 triangle */
    p3_vec3 h, a, b, c;
} convex_target;

static p3_vec3 closest_on_target(const convex_target *x, p3_vec3 p)
{
    if (x->kind == 0)
        return p3_v3(p3_clampf(p.x, -x->h.x, x->h.x), p3_clampf(p.y, -x->h.y, x->h.y), p3_clampf(p.z, -x->h.z, x->h.z));
    return closest_on_triangle(p, x->a, x->b, x->c);
}

/* Closest points between a segment and a convex shape. The distance from p0 + (p1 - p0) t to a convex set is a
   convex function of t, so a golden section search finds its minimum. Returns the squared distance. */
static float segment_closest(p3_vec3 p0, p3_vec3 p1, const convex_target *x, float *t_out, p3_vec3 *on_segment,
                             p3_vec3 *on_shape)
{
    p3_vec3 d = p3_sub(p1, p0);
    float t = 0.0f;
    if (p3_len2(d) > 1e-12f) {
        const float g = 0.6180339887f;
        float lo = 0.0f, hi = 1.0f;
        float m1 = hi - g * (hi - lo), m2 = lo + g * (hi - lo);
        p3_vec3 s1 = p3_madd(p0, d, m1), s2 = p3_madd(p0, d, m2);
        float f1 = p3_len2(p3_sub(s1, closest_on_target(x, s1))), f2 = p3_len2(p3_sub(s2, closest_on_target(x, s2)));
        for (int i = 0; i < 36; i++) {
            if (f1 <= f2) {
                hi = m2; m2 = m1; f2 = f1;
                m1 = hi - g * (hi - lo);
                s1 = p3_madd(p0, d, m1);
                f1 = p3_len2(p3_sub(s1, closest_on_target(x, s1)));
            } else {
                lo = m1; m1 = m2; f1 = f2;
                m2 = lo + g * (hi - lo);
                s2 = p3_madd(p0, d, m2);
                f2 = p3_len2(p3_sub(s2, closest_on_target(x, s2)));
            }
        }
        t = 0.5f * (lo + hi);
        /* the ends themselves, which the search only approaches */
        float fe0 = p3_len2(p3_sub(p0, closest_on_target(x, p0))), fe1 = p3_len2(p3_sub(p1, closest_on_target(x, p1)));
        p3_vec3 st = p3_madd(p0, d, t);
        float ft = p3_len2(p3_sub(st, closest_on_target(x, st)));
        if (fe0 <= ft && fe0 <= fe1) t = 0.0f;
        else if (fe1 < ft) t = 1.0f;
    }
    *t_out = t;
    *on_segment = p3_madd(p0, d, t);
    *on_shape = closest_on_target(x, *on_segment);
    return p3_len2(p3_sub(*on_segment, *on_shape));
}

/* ------------------------------------------------------------------------------------------------------------ */
/* manifolds                                                                                                    */
/* ------------------------------------------------------------------------------------------------------------ */

static p3_manifold *begin_manifold(p3_manifold_list *out, const p3_body *a, const p3_body *b, int sub, p3_vec3 normal)
{
    p3_manifold *m = p3__manifold_push(out);
    if (!m) return NULL;
    memset(m, 0, sizeof *m);
    m->a = (p3_body *)a;
    m->b = (p3_body *)b;
    m->sub = sub;
    m->normal = normal;
    return m;
}

static void add_point(p3_manifold *m, p3_vec3 point, float depth)
{
    if (m->count >= P3_MAX_MANIFOLD_POINTS) return;
    p3_contact *c = &m->points[m->count++];
    memset(c, 0, sizeof *c);
    c->point = point;
    c->depth = depth;
    c->local_a = p3_body_to_local(m->a, point);
    c->local_b = p3_body_to_local(m->b, point);
}

/* Keeps the 4 points that span the largest area, the deepest first (when there are more than 4). */
static int reduce_points(p3_vec3 *p, float *depth, int count, p3_vec3 normal)
{
    if (count <= 4) return count;
    int keep[4];
    keep[0] = 0;
    for (int i = 1; i < count; i++)
        if (depth[i] > depth[keep[0]]) keep[0] = i;
    float best = -1.0f;
    keep[1] = keep[0];
    for (int i = 0; i < count; i++) {
        float d = p3_len2(p3_sub(p[i], p[keep[0]]));
        if (d > best) { best = d; keep[1] = i; }
    }
    best = -1.0f;
    keep[2] = keep[0];
    p3_vec3 e = p3_sub(p[keep[1]], p[keep[0]]);
    float side = 1.0f;
    for (int i = 0; i < count; i++) {
        float a = p3_dot(p3_cross(e, p3_sub(p[i], p[keep[0]])), normal);
        if (fabsf(a) > best) { best = fabsf(a); keep[2] = i; side = a < 0.0f ? -1.0f : 1.0f; }
    }
    /* the fourth: the furthest outside the triangle, on the other side of whichever edge */
    best = 0.0f;
    keep[3] = -1;
    for (int i = 0; i < count; i++) {
        if (i == keep[0] || i == keep[1] || i == keep[2]) continue;
        float worst = FLT_MAX;
        for (int k = 0; k < 3; k++) {
            p3_vec3 a = p[keep[k]], b = p[keep[(k + 1) % 3]];
            float area = side * p3_dot(p3_cross(p3_sub(b, a), p3_sub(p[i], a)), normal);
            if (area < worst) worst = area;
        }
        if (-worst > best) { best = -worst; keep[3] = i; }
    }
    p3_vec3 kp[4];
    float kd[4];
    int n = keep[3] >= 0 ? 4 : 3;
    for (int i = 0; i < n; i++) { kp[i] = p[keep[i]]; kd[i] = depth[keep[i]]; }
    for (int i = 0; i < n; i++) { p[i] = kp[i]; depth[i] = kd[i]; }
    return n;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* round shapes: sphere and capsule                                                                             */
/* ------------------------------------------------------------------------------------------------------------ */

static void round_core(const p3_body *b, p3_vec3 *p0, p3_vec3 *p1, float *radius)
{
    *radius = b->shape.radius;
    if (b->shape.type == P3_SHAPE_CAPSULE) {
        p3_vec3 axis = p3_rotate(b->orientation, p3_v3(0.0f, b->shape.half_height, 0.0f));
        *p0 = p3_sub(b->position, axis);
        *p1 = p3_add(b->position, axis);
    } else {
        *p0 = *p1 = b->position;
    }
}

static p3_vec3 any_perpendicular(p3_vec3 v)
{
    p3_vec3 t1, t2;
    p3_basis(p3_normalize(v), &t1, &t2);
    return t1;
}

static void collide_round_round(const p3_body *a, const p3_body *b, float margin, p3_manifold_list *out)
{
    p3_vec3 a0, a1, b0, b1;
    float ra, rb, s, t;
    round_core(a, &a0, &a1, &ra);
    round_core(b, &b0, &b1, &rb);
    p3_vec3 ca, cb;
    closest_segments(a0, a1, b0, b1, &s, &t, &ca, &cb);
    p3_vec3 d = p3_sub(cb, ca);
    float dist = p3_len(d), reach = ra + rb;
    if (dist > reach + margin) return;
    p3_vec3 n;
    if (dist > 1e-6f) n = p3_scale(d, 1.0f / dist);
    else if (p3_len2(p3_sub(a1, a0)) > 1e-12f) n = any_perpendicular(p3_sub(a1, a0));
    else if (p3_len2(p3_sub(b1, b0)) > 1e-12f) n = any_perpendicular(p3_sub(b1, b0));
    else n = p3_v3(0.0f, 1.0f, 0.0f);
    p3_manifold *m = begin_manifold(out, a, b, 0, n);
    if (!m) return;

    /* two capsules side by side: a point at each end of the overlap, so they can rest on each other */
    p3_vec3 da = p3_sub(a1, a0), db = p3_sub(b1, b0);
    float la2 = p3_len2(da), lb2 = p3_len2(db);
    if (la2 > 1e-12f && lb2 > 1e-12f) {
        float c = p3_dot(da, db);
        if (c * c > PARALLEL_CAPSULES * PARALLEL_CAPSULES * la2 * lb2) {
            float u0 = p3_dot(p3_sub(b0, a0), da) / la2, u1 = p3_dot(p3_sub(b1, a0), da) / la2;
            float lo = p3_maxf(0.0f, p3_minf(u0, u1)), hi = p3_minf(1.0f, p3_maxf(u0, u1));
            if (hi - lo > 1e-3f) {
                for (int k = 0; k < 2; k++) {
                    p3_vec3 pa = p3_madd(a0, da, k ? hi : lo), pb = closest_on_segment(pa, b0, b1);
                    float depth = reach - p3_dot(p3_sub(pb, pa), n);
                    if (depth < -margin) continue;
                    add_point(m, p3_madd(pa, n, ra - 0.5f * depth), depth);
                }
                if (m->count > 0) return;
            }
        }
    }
    float depth = reach - dist;
    add_point(m, p3_madd(ca, n, ra - 0.5f * depth), depth);
}

/*
 * A round shape (a) against a box (b, given as the target in its own frame) or a triangle (world frame). Works in
 * the target's frame; to_world turns its directions and points back. n_out of the manifold: from a to b.
 * one_sided: triangles push only towards their front (face normal tn).
 */
static void collide_round_convex(const p3_body *a, const p3_body *b, int sub, const convex_target *x, p3_vec3 p0,
                                 p3_vec3 p1, float r, p3_vec3 position, p3_quat orientation, p3_vec3 tn, float margin,
                                 p3_manifold_list *out)
{
    float t;
    p3_vec3 ps, px;
    float dist2 = segment_closest(p0, p1, x, &t, &ps, &px);
    float reach = r + margin;
    if (dist2 > reach * reach) return;
    float dist = sqrtf(dist2);
    int capsule = p3_len2(p3_sub(p1, p0)) > 1e-12f;

    p3_vec3 cand[3];
    float cdepth[3];
    int count = 0;
    p3_vec3 nl; /* in the target's frame, from the target towards the round shape */

    if (x->kind == 1 && p3_dot(p3_sub(ps, x->a), tn) < 0.0f && dist > 1e-5f) return; /* behind the triangle */

    if (dist > 1e-5f) {
        nl = p3_scale(p3_sub(ps, px), 1.0f / dist);
        int took_end[2] = { 0, 0 };
        if (capsule) {
            for (int k = 0; k < 2; k++) {
                p3_vec3 e = k ? p1 : p0, q = closest_on_target(x, e), d = p3_sub(e, q);
                float de = p3_len(d);
                if (de < 1e-5f || de > reach || p3_dot(d, nl) < 0.7f * de) continue;
                cand[count] = p3_madd(e, nl, -(r - 0.5f * (r - de)));
                cdepth[count++] = r - de;
                took_end[k] = 1;
            }
        }
        if (!((took_end[0] && t < 0.1f) || (took_end[1] && t > 0.9f) || (took_end[0] && took_end[1]))) {
            cand[count] = p3_madd(ps, nl, -(r - 0.5f * (r - dist)));
            cdepth[count++] = r - dist;
        }
    } else if (x->kind == 1) {
        /* the core cuts the triangle: out along the face normal */
        nl = tn;
        for (int k = 0; k < (capsule ? 2 : 1); k++) {
            p3_vec3 e = k ? p1 : p0;
            float depth = r - p3_dot(p3_sub(e, x->a), tn);
            if (depth < -margin) continue;
            cand[count] = p3_madd(e, nl, -(r - 0.5f * depth));
            cdepth[count++] = depth;
        }
    } else {
        /* the core is inside the box: the axis of least penetration */
        p3_vec3 axes[6];
        int axis_count = 3;
        axes[0] = p3_v3(1.0f, 0.0f, 0.0f);
        axes[1] = p3_v3(0.0f, 1.0f, 0.0f);
        axes[2] = p3_v3(0.0f, 0.0f, 1.0f);
        if (capsule) {
            p3_vec3 dir = p3_sub(p1, p0);
            for (int i = 0; i < 3; i++) {
                p3_vec3 c = p3_cross(dir, axes[i]);
                if (p3_len2(c) > 1e-8f * p3_len2(dir)) axes[axis_count++] = p3_normalize(c);
            }
        }
        float best = FLT_MAX, best_extent = 0.0f;
        nl = axes[1];
        for (int i = 0; i < axis_count; i++) {
            p3_vec3 l = axes[i];
            float extent = fabsf(x->h.x * l.x) + fabsf(x->h.y * l.y) + fabsf(x->h.z * l.z);
            float s0 = p3_dot(p0, l), s1 = p3_dot(p1, l);
            float plus = extent + r - p3_minf(s0, s1), minus = p3_maxf(s0, s1) + extent + r;
            if (plus < best) { best = plus; nl = l; best_extent = extent; }
            if (minus < best) { best = minus; nl = p3_neg(l); best_extent = extent; }
        }
        for (int k = 0; k < (capsule ? 2 : 1); k++) {
            p3_vec3 e = k ? p1 : p0;
            float depth = best_extent + r - p3_dot(e, nl);
            if (depth < -margin) continue;
            cand[count] = p3_madd(e, nl, -(r - 0.5f * depth));
            cdepth[count++] = depth;
        }
    }
    if (count == 0) return;

    p3_vec3 n = p3_neg(x->kind == 0 ? p3_rotate(orientation, nl) : nl);
    p3_manifold *m = begin_manifold(out, a, b, sub, n);
    if (!m) return;
    for (int i = 0; i < count; i++) {
        p3_vec3 w = x->kind == 0 ? p3_add(position, p3_rotate(orientation, cand[i])) : cand[i];
        add_point(m, w, cdepth[i]);
    }
}

static void collide_round_box(const p3_body *a, const p3_body *b, float margin, p3_manifold_list *out)
{
    p3_vec3 p0, p1;
    float r;
    round_core(a, &p0, &p1, &r);
    convex_target x;
    memset(&x, 0, sizeof x);
    x.kind = 0;
    x.h = b->shape.half_extents;
    p0 = p3_unrotate(b->orientation, p3_sub(p0, b->position));
    p1 = p3_unrotate(b->orientation, p3_sub(p1, b->position));
    collide_round_convex(a, b, 0, &x, p0, p1, r, b->position, b->orientation, p3_v3_zero(), margin, out);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* polyhedra: box and triangle                                                                                  */
/* ------------------------------------------------------------------------------------------------------------ */

typedef struct {
    int vertex_count, face_count, edge_count, direction_count;
    p3_vec3 v[8];
    p3_vec3 face_normal[6];
    int face_size[6], face[6][4];
    p3_vec3 direction[3];       /* the distinct edge directions */
    int edge[12][2], edge_direction[12];
} hull;

static void box_hull(hull *h, p3_vec3 position, p3_quat orientation, p3_vec3 half)
{
    static const int faces[6][4] = { { 1, 3, 7, 5 }, { 0, 4, 6, 2 }, { 2, 6, 7, 3 }, { 0, 1, 5, 4 }, { 4, 5, 7, 6 }, { 0, 2, 3, 1 } };
    static const int edges[12][2] = { { 0, 1 }, { 2, 3 }, { 4, 5 }, { 6, 7 }, { 0, 2 }, { 1, 3 },
                                      { 4, 6 }, { 5, 7 }, { 0, 4 }, { 1, 5 }, { 2, 6 }, { 3, 7 } };
    p3_mat3 r = p3_q_to_mat3(orientation);
    p3_vec3 ax = p3_scale(r.c0, half.x), ay = p3_scale(r.c1, half.y), az = p3_scale(r.c2, half.z);
    h->vertex_count = 8;
    for (int i = 0; i < 8; i++) {
        p3_vec3 p = position;
        p = p3_madd(p, ax, i & 1 ? 1.0f : -1.0f);
        p = p3_madd(p, ay, i & 2 ? 1.0f : -1.0f);
        p = p3_madd(p, az, i & 4 ? 1.0f : -1.0f);
        h->v[i] = p;
    }
    h->face_count = 6;
    p3_vec3 axes[3];
    axes[0] = r.c0; axes[1] = r.c1; axes[2] = r.c2;
    for (int f = 0; f < 6; f++) {
        h->face_normal[f] = f & 1 ? p3_neg(axes[f / 2]) : axes[f / 2];
        h->face_size[f] = 4;
        memcpy(h->face[f], faces[f], sizeof faces[f]);
    }
    h->direction_count = 3;
    memcpy(h->direction, axes, sizeof axes);
    h->edge_count = 12;
    for (int e = 0; e < 12; e++) {
        h->edge[e][0] = edges[e][0];
        h->edge[e][1] = edges[e][1];
        h->edge_direction[e] = e / 4;
    }
}

static void triangle_hull(hull *h, p3_vec3 a, p3_vec3 b, p3_vec3 c, p3_vec3 n)
{
    h->vertex_count = 3;
    h->v[0] = a; h->v[1] = b; h->v[2] = c;
    h->face_count = 2;
    h->face_normal[0] = n;
    h->face_normal[1] = p3_neg(n);
    h->face_size[0] = h->face_size[1] = 3;
    h->face[0][0] = 0; h->face[0][1] = 1; h->face[0][2] = 2;
    h->face[1][0] = 0; h->face[1][1] = 2; h->face[1][2] = 1;
    h->direction_count = 3;
    h->edge_count = 3;
    for (int e = 0; e < 3; e++) {
        h->edge[e][0] = e;
        h->edge[e][1] = (e + 1) % 3;
        h->edge_direction[e] = e;
        h->direction[e] = p3_normalize(p3_sub(h->v[(e + 1) % 3], h->v[e]));
    }
}

static void project(const hull *h, p3_vec3 axis, float *lo, float *hi)
{
    float mn = p3_dot(h->v[0], axis), mx = mn;
    for (int i = 1; i < h->vertex_count; i++) {
        float d = p3_dot(h->v[i], axis);
        if (d < mn) mn = d;
        if (d > mx) mx = d;
    }
    *lo = mn;
    *hi = mx;
}

/* depth along axis (or -axis) that pushes b away from a; 0 when they are further apart than the margin */
static int test_axis(const hull *a, const hull *b, p3_vec3 axis, float margin, float *depth, p3_vec3 *normal)
{
    float a0, a1, b0, b1;
    project(a, axis, &a0, &a1);
    project(b, axis, &b0, &b1);
    float plus = a1 - b0, minus = b1 - a0; /* b on the + side of a, or on the - side */
    if (plus < minus) { *depth = plus; *normal = axis; }
    else { *depth = minus; *normal = p3_neg(axis); }
    return *depth >= -margin;
}

typedef struct {
    float depth;
    p3_vec3 normal;
    int index, index_b;
} sat_result;

/* Sutherland-Hodgman: keeps the part of the polygon behind the plane dot(n, p) <= d */
static int clip_polygon(const p3_vec3 *in, int count, p3_vec3 n, float d, p3_vec3 *out)
{
    int k = 0;
    for (int i = 0; i < count; i++) {
        p3_vec3 p = in[i], q = in[(i + 1) % count];
        float dp = p3_dot(n, p) - d, dq = p3_dot(n, q) - d;
        if (dp <= 0.0f && k < MAX_CLIP) out[k++] = p;
        if ((dp < 0.0f && dq > 0.0f) || (dp > 0.0f && dq < 0.0f)) {
            if (k < MAX_CLIP) out[k++] = p3_lerp(p, q, dp / (dp - dq));
        }
    }
    return k;
}

/*
 * Two convex polyhedra. Normal of the manifold: from a to b. one_sided_normal (non-zero for a triangle as b): a
 * contact that would push a through the back of the triangle is dropped.
 */
static void collide_hulls(const p3_body *ba, const p3_body *bb, int sub, const hull *a, const hull *b, float margin,
                          p3_manifold_list *out)
{
    sat_result fa, fb, ee;
    fa.depth = fb.depth = ee.depth = FLT_MAX;
    fa.index = fb.index = ee.index = ee.index_b = -1;
    float depth;
    p3_vec3 n;
    for (int i = 0; i < a->face_count; i++) {
        if (!test_axis(a, b, a->face_normal[i], margin, &depth, &n)) return;
        if (depth < fa.depth) { fa.depth = depth; fa.normal = n; fa.index = i; }
    }
    for (int i = 0; i < b->face_count; i++) {
        if (!test_axis(a, b, b->face_normal[i], margin, &depth, &n)) return;
        if (depth < fb.depth) { fb.depth = depth; fb.normal = n; fb.index = i; }
    }
    for (int i = 0; i < a->direction_count; i++)
        for (int j = 0; j < b->direction_count; j++) {
            p3_vec3 c = p3_cross(a->direction[i], b->direction[j]);
            float l2 = p3_len2(c);
            if (l2 < 1e-6f) continue; /* parallel edges: the face axes cover them */
            if (!test_axis(a, b, p3_scale(c, 1.0f / sqrtf(l2)), margin, &depth, &n)) return;
            if (depth < ee.depth) { ee.depth = depth; ee.normal = n; ee.index = i; ee.index_b = j; }
        }

    /* faces are preferred, so resting contacts do not flicker between features */
    const float relative = 0.95f, absolute = 0.005f;
    int use_b = fb.depth < relative * fa.depth - absolute * 0.2f;
    sat_result face = use_b ? fb : fa;
    int use_edge = ee.index >= 0 && ee.depth < relative * face.depth - absolute;

    p3_vec3 normal = use_edge ? ee.normal : face.normal; /* from a to b */
    p3_vec3 points[MAX_CLIP];
    float depths[MAX_CLIP];
    int count = 0;

    if (use_edge) {
        /* the edge of a furthest along the normal, and that of b furthest against it */
        int best_a = -1, best_b = -1;
        float da = -FLT_MAX, db = FLT_MAX;
        for (int e = 0; e < a->edge_count; e++) {
            if (a->edge_direction[e] != ee.index) continue;
            float d = p3_dot(p3_add(a->v[a->edge[e][0]], a->v[a->edge[e][1]]), normal);
            if (d > da) { da = d; best_a = e; }
        }
        for (int e = 0; e < b->edge_count; e++) {
            if (b->edge_direction[e] != ee.index_b) continue;
            float d = p3_dot(p3_add(b->v[b->edge[e][0]], b->v[b->edge[e][1]]), normal);
            if (d < db) { db = d; best_b = e; }
        }
        if (best_a < 0 || best_b < 0) return;
        float s, t;
        p3_vec3 pa, pb;
        closest_segments(a->v[a->edge[best_a][0]], a->v[a->edge[best_a][1]], b->v[b->edge[best_b][0]],
                         b->v[b->edge[best_b][1]], &s, &t, &pa, &pb);
        points[0] = p3_scale(p3_add(pa, pb), 0.5f);
        depths[0] = ee.depth;
        count = 1;
    } else {
        const hull *ref = use_b ? b : a, *inc = use_b ? a : b;
        p3_vec3 ref_dir = use_b ? p3_neg(normal) : normal; /* out of the reference face, towards the incident */
        int rf = 0, inf = 0;
        float best = -FLT_MAX;
        for (int f = 0; f < ref->face_count; f++) {
            float d = p3_dot(ref->face_normal[f], ref_dir);
            if (d > best) { best = d; rf = f; }
        }
        best = FLT_MAX;
        for (int f = 0; f < inc->face_count; f++) {
            float d = p3_dot(inc->face_normal[f], ref_dir);
            if (d < best) { best = d; inf = f; }
        }
        p3_vec3 poly[MAX_CLIP], tmp[MAX_CLIP];
        int pc = inc->face_size[inf];
        for (int i = 0; i < pc; i++) poly[i] = inc->v[inc->face[inf][i]];
        /* side planes of the reference face */
        p3_vec3 rn = ref->face_normal[rf], centre = p3_v3_zero();
        int rs = ref->face_size[rf];
        for (int i = 0; i < rs; i++) centre = p3_add(centre, ref->v[ref->face[rf][i]]);
        centre = p3_scale(centre, 1.0f / (float)rs);
        for (int i = 0; i < rs && pc > 0; i++) {
            p3_vec3 p = ref->v[ref->face[rf][i]], q = ref->v[ref->face[rf][(i + 1) % rs]];
            p3_vec3 side = p3_normalize(p3_cross(p3_sub(q, p), rn));
            if (p3_dot(side, p3_sub(centre, p)) > 0.0f) side = p3_neg(side);
            pc = clip_polygon(poly, pc, side, p3_dot(side, p), tmp);
            memcpy(poly, tmp, sizeof(p3_vec3) * (size_t)pc);
        }
        float plane = p3_dot(rn, ref->v[ref->face[rf][0]]);
        for (int i = 0; i < pc; i++) {
            float s = p3_dot(rn, poly[i]) - plane;
            if (s > margin) continue;
            points[count] = p3_madd(poly[i], rn, -0.5f * s);
            depths[count++] = -s;
        }
        if (count == 0) return;
        count = reduce_points(points, depths, count, normal);
    }

    p3_manifold *m = begin_manifold(out, ba, bb, sub, normal);
    if (!m) return;
    for (int i = 0; i < count; i++) add_point(m, points[i], depths[i]);
}

static void collide_box_box(const p3_body *a, const p3_body *b, float margin, p3_manifold_list *out)
{
    hull ha, hb;
    box_hull(&ha, a->position, a->orientation, a->shape.half_extents);
    box_hull(&hb, b->position, b->orientation, b->shape.half_extents);
    collide_hulls(a, b, 0, &ha, &hb, margin, out);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* meshes                                                                                                       */
/* ------------------------------------------------------------------------------------------------------------ */

/* drops points of the newest manifold that an earlier one of the same pair already has (shared edges and
   vertices of neighbouring triangles) */
static void drop_duplicates(p3_manifold_list *out, int first)
{
    p3_manifold *m = &out->items[out->count - 1];
    for (int i = 0; i < m->count;) {
        int duplicate = 0;
        for (int k = first; k < out->count - 1 && !duplicate; k++) {
            const p3_manifold *o = &out->items[k];
            if (p3_dot(o->normal, m->normal) < 0.98f) continue;
            for (int j = 0; j < o->count; j++)
                if (p3_len2(p3_sub(o->points[j].point, m->points[i].point)) < 1e-4f) { duplicate = 1; break; }
        }
        if (duplicate) m->points[i] = m->points[--m->count];
        else i++;
    }
    if (m->count == 0) out->count--;
}

static void collide_with_mesh(const p3_body *a, const p3_body *b, float margin, p3_manifold_list *out, int **scratch,
                              int *scratch_capacity)
{
    const p3_mesh *mesh = b->shape.mesh;
    /* a's bounds in the mesh's frame */
    p3_vec3 lo = p3_sub(a->aabb_min, p3_v3(margin, margin, margin)), hi = p3_add(a->aabb_max, p3_v3(margin, margin, margin));
    p3_vec3 qmin = p3_v3_zero(), qmax = p3_v3_zero();
    for (int i = 0; i < 8; i++) {
        p3_vec3 c = p3_v3(i & 1 ? hi.x : lo.x, i & 2 ? hi.y : lo.y, i & 4 ? hi.z : lo.z);
        p3_vec3 l = p3_unrotate(b->orientation, p3_sub(c, b->position));
        if (i == 0) qmin = qmax = l;
        else { qmin = p3_min(qmin, l); qmax = p3_max(qmax, l); }
    }
    int found = p3__mesh_query(mesh, qmin, qmax, *scratch, *scratch_capacity);
    if (found > *scratch_capacity) {
        /* more triangles than ever before: grow the list and ask again; out of memory, use the ones that fit */
        int *grown = (int *)realloc(*scratch, sizeof *grown * (size_t)found);
        if (grown) {
            *scratch = grown;
            *scratch_capacity = found;
            found = p3__mesh_query(mesh, qmin, qmax, *scratch, *scratch_capacity);
        }
        if (found > *scratch_capacity) found = *scratch_capacity;
    }

    hull ha;
    p3_vec3 p0 = a->position, p1 = a->position;
    float r = 0.0f;
    int box = a->shape.type == P3_SHAPE_BOX;
    if (box) box_hull(&ha, a->position, a->orientation, a->shape.half_extents);
    else round_core(a, &p0, &p1, &r);

    int first = out->count;
    for (int k = 0; k < found; k++) {
        int tri = (*scratch)[k], number = mesh->source[tri];
        const int *idx = &mesh->triangles[tri * 3];
        p3_vec3 v0 = p3_add(b->position, p3_rotate(b->orientation, mesh->vertices[idx[0]]));
        p3_vec3 v1 = p3_add(b->position, p3_rotate(b->orientation, mesh->vertices[idx[1]]));
        p3_vec3 v2 = p3_add(b->position, p3_rotate(b->orientation, mesh->vertices[idx[2]]));
        p3_vec3 tn = p3_rotate(b->orientation, mesh->normals[tri]);
        int before = out->count;
        if (box) {
            if (p3_dot(p3_sub(a->position, v0), tn) < 0.0f) continue; /* behind the triangle */
            hull ht;
            triangle_hull(&ht, v0, v1, v2, tn);
            collide_hulls(a, b, number, &ha, &ht, margin, out);
            /* never push the box through the back of the triangle */
            if (out->count > before && p3_dot(out->items[out->count - 1].normal, tn) > 0.0f) out->count--;
        } else {
            convex_target x;
            memset(&x, 0, sizeof x);
            x.kind = 1;
            x.a = v0; x.b = v1; x.c = v2;
            collide_round_convex(a, b, number, &x, p0, p1, r, b->position, b->orientation, tn, margin, out);
        }
        if (out->count > before && before > first) drop_duplicates(out, first);
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* dispatch                                                                                                     */
/* ------------------------------------------------------------------------------------------------------------ */

void p3__collide(const p3_body *a, const p3_body *b, float margin, p3_manifold_list *out, int **scratch,
                 int *scratch_capacity)
{
    p3_shape_type ta = a->shape.type, tb = b->shape.type;
    if (tb == P3_SHAPE_MESH) {
        if (ta != P3_SHAPE_MESH) collide_with_mesh(a, b, margin, out, scratch, scratch_capacity);
        return;
    }
    if (tb == P3_SHAPE_BOX) {
        if (ta == P3_SHAPE_BOX) collide_box_box(a, b, margin, out);
        else collide_round_box(a, b, margin, out);
        return;
    }
    collide_round_round(a, b, margin, out);
}
