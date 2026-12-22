/*
 * P3DSR physics engine - cloth: flags, capes, clothes and rags.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0 OR LicenseRef-PapaiArt-Commercial (see LICENSE, COMMERCIAL.md)
 *
 * A cloth is a particle per vertex, a stretch constraint per edge and a bend constraint (the angle between the two
 * triangles) per inner edge, solved with extended position based dynamics in small steps: every substep of the world
 * is cut into the cloth's own substeps with one Gauss-Seidel pass each (Macklin et al. 2016, "XPBD", and 2019, "Small
 * Steps in Physics Simulation"). The particles collide with the bodies as small spheres, and what they and the
 * attached vertices take from a dynamic body they give back to it as impulses.
 *
 * Positions are kept relative to an origin near the cloth, so that the tiny moves of a substep (gravity's is 0.04 mm)
 * are not lost in the rounding of a position far from the world's origin.
 */
#include "p3dsr_internal.h"

#include <stdlib.h>
#include <string.h>

#define AIR_DENSITY 1.2f
#define MAX_SPEED 500.0f
#define TOUCH_MARGIN 0.005f      /* a body this close to the cloth counts as touching it, for waking and sleeping */
#define MESH_BEHIND 0.05f        /* a particle this far inside a mesh still comes back out of its front */
#define MESH_SKIN 5e-4f          /* a cloth stays at least this far from a mesh, so that it is clear on which side it is */
#define MESH_CROSSED 1e-5f       /* less than this in front of a triangle is through it */
#define MESH_PASSES 4
#define SELF_CALM 0.5f
#define SPRING_LOSS 0.6f         /* the part of its push a cloth keeps as a body bounces back from it */
#define STILL_FRACTION 0.2f      /* a still cloth stays within this part of what sleep_linear covers in time_to_sleep */
#define HOLD_LOSS 0.15f          /* and what it takes, in a substep of the world, of its turning and moving sideways */
#define SELF_SEARCH 1.5f         /* pairs are looked for this many times the self distance apart */

enum { PIN_NONE, PIN_BODY, PIN_TARGET };

typedef struct { int a, b; float rest, scale; } edge;             /* stiffness = scale * stretch_stiffness */
typedef struct { int a, b, c, d; float rest, scale; } bend;       /* triangles abc and abd, folded along ab */

typedef struct {
    int kind;
    p3_body *body;
    p3_vec3 local;               /* on the body, in its frame */
    p3_vec3 target, from;        /* world: where it is to be after this step, and where it was after the last */
    float limit;                 /* PIN_TARGET: how far from the target it may go, 0 = held */
    int collider;                /* the body's, during a step */
} pin;

typedef struct {
    p3_body *body;
    int collides, touched;
    float friction;
    p3__pose from, to;           /* this substep of the world, positions relative to the cloth's origin */
    p3_vec3 p0, p1;              /* this substep of the cloth */
    p3_mat3 r0, r1;
    p3_vec3 min, max;            /* swept bounds, grown by the cloth's thickness */
    int near_base;               /* a mesh: near[near_base + i] .. near[near_base + i + 1] are particle i's triangles */
    p3_vec3 impulse, angular;    /* for the body */
    float load;                  /* the particles' masses it feels over its own at those points */
} collider;

typedef struct { int i, j; } self_pair;

struct p3__cloth_data {
    p3_vec3 origin;
    p3_vec3 *x, *prev, *v, *rest, *dv;
    p3_vec3 *start;              /* where the particles were when this substep began: contacts move prev */
    p3_vec3 *still;              /* where the particles were when still_time began, relative to the origin */
    p3_vec3 *pressed;            /* the normal of a particle's last contact in this substep, 0 for none */
    float *mass, *w;             /* w: 0 for a held particle */
    pin *pins;
    int *triangles;
    float *triangle_mass;
    edge *edges;
    int edge_count;
    float *pull;                 /* per edge, in this substep: times h^2 its force */
    bend *bends;
    int bend_count;
    collider *colliders;
    int collider_count, collider_capacity;
    int *near;
    int near_count, near_capacity;
    self_pair *pairs;
    int pair_count, pair_capacity;
    int *cell_start, *cell_items;
    int cell_mask;
    int fresh;                   /* made or teleported since the last step: do not sweep the bodies to where they are */
    int stepped;                 /* since p3__cloth_finish */
    float still_time;
};

/* ------------------------------------------------------------------------------------------------------------ */
/* making a cloth                                                                                               */
/* ------------------------------------------------------------------------------------------------------------ */

p3_cloth_def p3_cloth_def_default(void)
{
    p3_cloth_def d;
    memset(&d, 0, sizeof d);
    d.index_size = 4;
    d.orientation = p3_q_identity();
    d.density = 0.2f;
    d.stretch_stiffness = 5000.0f;
    d.bend_stiffness = 2e-5f;
    d.damping = 0.1f;
    d.viscosity = 0.05f;
    d.drag = 1.2f;
    d.gravity_scale = 1.0f;
    d.thickness = 0.01f;
    d.friction = 0.5f;
    d.substeps = 4;
    d.push_bodies = 1;
    d.can_sleep = 1;
    d.layer = 1;
    d.mask = P3_ALL_LAYERS;
    return d;
}

void p3_cloth_grid(int columns, int rows, float width, float height, p3_vec3 *positions, uint32_t *indices)
{
    int n = columns + 1;
    for (int r = 0; r <= rows; r++)
        for (int c = 0; c <= columns; c++)
            positions[r * n + c] = p3_v3(((float)c / (float)columns - 0.5f) * width, 0.0f,
                                         ((float)r / (float)rows - 0.5f) * height);
    for (int r = 0; r < rows; r++)
        for (int c = 0; c < columns; c++) {
            uint32_t i0 = (uint32_t)(r * n + c), i1 = i0 + 1, i2 = i0 + (uint32_t)n, i3 = i2 + 1;
            uint32_t *t = &indices[(r * columns + c) * 6];
            if ((r + c) & 1) { /* every other diagonal the other way, so it folds alike in both directions */
                t[0] = i0; t[1] = i2; t[2] = i3;
                t[3] = i0; t[4] = i3; t[5] = i1;
            } else {
                t[0] = i0; t[1] = i2; t[2] = i1;
                t[3] = i1; t[4] = i2; t[5] = i3;
            }
        }
}

typedef struct { p3_vec3 p; int vertex; } weld_entry;

static int by_position(const void *x, const void *y)
{
    const weld_entry *a = (const weld_entry *)x, *b = (const weld_entry *)y;
    if (a->p.x != b->p.x) return a->p.x < b->p.x ? -1 : 1;
    if (a->p.y != b->p.y) return a->p.y < b->p.y ? -1 : 1;
    if (a->p.z != b->p.z) return a->p.z < b->p.z ? -1 : 1;
    return a->vertex - b->vertex;
}

typedef struct { int a, b, opposite, triangle; } half_edge;

static int by_edge(const void *x, const void *y)
{
    const half_edge *a = (const half_edge *)x, *b = (const half_edge *)y;
    if (a->a != b->a) return a->a - b->a;
    if (a->b != b->b) return a->b - b->b;
    return a->triangle - b->triangle;
}

/* p3_atan2 to 1e-5 radians, in a third of its time and with + - * / only, as every fold is measured in every substep */
static float quick_atan2(float y, float x)
{
    float ax = fabsf(x), ay = fabsf(y), hi = p3_maxf(ax, ay);
    if (hi <= 0.0f) return 0.0f;
    float t = p3_minf(ax, ay) / hi, t2 = t * t;
    float a = t * (0.99997726f + t2 * (-0.33262347f + t2 * (0.19354346f + t2 * (-0.11643287f + t2 * (0.05265332f +
              t2 * -0.0117212f)))));
    if (ay > ax) a = 1.57079633f - a;
    if (x < 0.0f) a = 3.14159265f - a;
    return y < 0.0f ? -a : a;
}

/* The angle between the triangles abc and abd about their edge ab: 0 when they lie flat, signed by which way they
   fold, and its gradients (Bridson et al. 2003). Returns 0 when a triangle has no area. */
static int fold_angle(p3_vec3 a, p3_vec3 b, p3_vec3 c, p3_vec3 d, float *angle, p3_vec3 g[4])
{
    p3_vec3 e = p3_sub(b, a), ac = p3_sub(c, a), ad = p3_sub(d, a), n1 = p3_cross(e, ac), n2 = p3_cross(ad, e);
    float l2 = p3_len2(e), s1 = p3_len2(n1), s2 = p3_len2(n2);
    if (l2 < 1e-18f || s1 < 1e-20f || s2 < 1e-20f) return 0;
    float l = sqrtf(l2), each = 1.0f / (l * s1 * s2), k1 = each * s2, k2 = each * s1; /* 1 / (l s1), 1 / (l s2) */
    float c1 = p3_dot(ac, e), c2 = p3_dot(ad, e);
    /* n1 x n2 = -e (n1 . ad) */
    *angle = quick_atan2(-l * p3_dot(n1, ad), p3_dot(n1, n2));
    /* the angle grows as c and d move against their normals */
    g[2] = p3_scale(n1, -l2 * k1);
    g[3] = p3_scale(n2, -l2 * k2);
    g[1] = p3_add(p3_scale(n1, c1 * k1), p3_scale(n2, c2 * k2));
    g[0] = p3_add(p3_scale(n1, (l2 - c1) * k1), p3_scale(n2, (l2 - c2) * k2));
    return 1;
}

void p3__cloth_free(p3_cloth *c)
{
    struct p3__cloth_data *d = c->data;
    free(c->positions);
    free(c->normals);
    free(c->vertex_particle);
    if (d) {
        free(d->x); free(d->prev); free(d->v); free(d->rest); free(d->dv); free(d->pressed); free(d->still); free(d->start);
        free(d->mass); free(d->w); free(d->pins);
        free(d->triangles); free(d->triangle_mass); free(d->edges); free(d->pull); free(d->bends);
        free(d->colliders); free(d->near); free(d->pairs);
        free(d->cell_start); free(d->cell_items);
        free(d);
    }
    memset(c, 0, sizeof *c);
}

static void choose_origin(struct p3__cloth_data *d, p3_vec3 near_to)
{
    d->origin = p3_v3(floorf(near_to.x + 0.5f), floorf(near_to.y + 0.5f), floorf(near_to.z + 0.5f));
}

/* the positions to read, their bounds and the normals, from the particles */
static void publish(p3_cloth *c)
{
    struct p3__cloth_data *d = c->data;
    int n = c->particle_count;
    p3_vec3 lo = d->x[0], hi = d->x[0], r = p3_v3(c->thickness, c->thickness, c->thickness);
    for (int i = 0; i < n; i++) {
        lo = p3_min(lo, d->x[i]);
        hi = p3_max(hi, d->x[i]);
        c->positions[i] = p3_add(d->origin, d->x[i]);
        c->normals[i] = p3_v3_zero();
    }
    c->aabb_min = p3_sub(p3_add(d->origin, lo), r);
    c->aabb_max = p3_add(p3_add(d->origin, hi), r);
    for (int t = 0; t < c->triangle_count; t++) {
        const int *i = &d->triangles[t * 3];
        p3_vec3 a = d->x[i[0]], m = p3_cross(p3_sub(d->x[i[1]], a), p3_sub(d->x[i[2]], a));
        for (int k = 0; k < 3; k++) c->normals[i[k]] = p3_add(c->normals[i[k]], m);
    }
    for (int i = 0; i < n; i++) c->normals[i] = p3_normalize(c->normals[i]);
}

/* one particle for all the vertices at the same place: a renderer's mesh has several along its texture's seams */
static int weld(p3_cloth *c, struct p3__cloth_data *d, const p3_cloth_def *def)
{
    int stride = def->stride ? def->stride : 3 * (int)sizeof(float), count = def->vertex_count, particles = 0;
    weld_entry *e = (weld_entry *)malloc(sizeof *e * (size_t)count);
    int *first = (int *)malloc(sizeof *first * (size_t)count);
    if (!e || !first) {
        free(e);
        free(first);
        return 0;
    }
    for (int i = 0; i < count; i++) {
        const float *p = (const float *)((const char *)def->positions + (size_t)i * (size_t)stride);
        e[i].p = p3_v3(p[0], p[1], p[2]);
        e[i].vertex = i;
        d->rest[i] = e[i].p;
    }
    qsort(e, (size_t)count, sizeof *e, by_position);
    for (int i = 0, group = 0; i < count; i++) {
        if (e[i].p.x != e[group].p.x || e[i].p.y != e[group].p.y || e[i].p.z != e[group].p.z) group = i;
        first[e[i].vertex] = e[group].vertex; /* the lowest numbered one: by_position sorts them so */
    }
    for (int i = 0; i < count; i++) {
        if (first[i] == i) {
            d->rest[particles] = d->rest[i];
            c->vertex_particle[i] = particles++;
        } else {
            c->vertex_particle[i] = c->vertex_particle[first[i]];
        }
    }
    free(e);
    free(first);
    c->particle_count = particles;
    return 1;
}

static int build_constraints(p3_cloth *c, struct p3__cloth_data *d)
{
    int count = c->triangle_count * 3, n = 0;
    half_edge *h = (half_edge *)malloc(sizeof *h * (size_t)count);
    d->edges = (edge *)malloc(sizeof *d->edges * (size_t)count);
    d->bends = (bend *)malloc(sizeof *d->bends * (size_t)count);
    d->pull = (float *)malloc(sizeof *d->pull * (size_t)count);
    if (!h || !d->edges || !d->pull || !d->bends) {
        free(h);
        return 0;
    }
    for (int t = 0; t < c->triangle_count; t++)
        for (int k = 0; k < 3; k++) {
            int a = d->triangles[t * 3 + k], b = d->triangles[t * 3 + (k + 1) % 3];
            h[n].a = a < b ? a : b;
            h[n].b = a < b ? b : a;
            h[n].opposite = d->triangles[t * 3 + (k + 2) % 3];
            h[n++].triangle = t;
        }
    qsort(h, (size_t)n, sizeof *h, by_edge);
    for (int i = 0; i < n;) {
        int end = i;
        float area = 0.0f;
        for (; end < n && h[end].a == h[i].a && h[end].b == h[i].b; end++)
            area += d->triangle_mass[h[end].triangle] / c->density;
        p3_vec3 a = d->rest[h[i].a], b = d->rest[h[i].b];
        float l2 = p3_len2(p3_sub(b, a));
        edge *e = &d->edges[d->edge_count++];
        e->a = h[i].a;
        e->b = h[i].b;
        e->rest = sqrtf(l2);
        e->scale = area / l2; /* van Gelder: a spring network that stretches like a sheet of that stiffness */
        for (int k = i; k + 1 < end; k++) {
            bend *f = &d->bends[d->bend_count];
            p3_vec3 g[4];
            f->a = h[i].a;
            f->b = h[i].b;
            f->c = h[k].opposite;
            f->d = h[k + 1].opposite;
            if (f->c == f->d || !fold_angle(a, b, d->rest[f->c], d->rest[f->d], &f->rest, g)) continue;
            float both = (d->triangle_mass[h[k].triangle] + d->triangle_mass[h[k + 1].triangle]) / c->density;
            f->scale = 3.0f * l2 / both; /* Grinspun et al. 2003, "Discrete Shells" */
            d->bend_count++;
        }
        i = end;
    }
    free(h);
    return 1;
}

int p3__cloth_init(p3_cloth *c, const p3_cloth_def *def)
{
    memset(c, 0, sizeof *c);
    if (!def->positions || !def->indices || def->vertex_count <= 0 || def->triangle_count <= 0 || !(def->density > 0.0f) ||
        (def->index_size != 2 && def->index_size != 4))
        return 0;
    size_t count = (size_t)def->vertex_count, triangles = (size_t)def->triangle_count;
    struct p3__cloth_data *d = c->data = (struct p3__cloth_data *)calloc(1, sizeof *d);
    c->positions = (p3_vec3 *)malloc(sizeof(p3_vec3) * count);
    c->normals = (p3_vec3 *)malloc(sizeof(p3_vec3) * count);
    c->vertex_particle = (int *)malloc(sizeof(int) * count);
    if (!d) goto fail;
    d->x = (p3_vec3 *)malloc(sizeof(p3_vec3) * count);
    d->prev = (p3_vec3 *)malloc(sizeof(p3_vec3) * count);
    d->v = (p3_vec3 *)calloc(count, sizeof(p3_vec3));
    d->rest = (p3_vec3 *)malloc(sizeof(p3_vec3) * count);
    d->dv = (p3_vec3 *)malloc(sizeof(p3_vec3) * count);
    d->pressed = (p3_vec3 *)malloc(sizeof(p3_vec3) * count);
    d->still = (p3_vec3 *)calloc(count, sizeof(p3_vec3));
    d->start = (p3_vec3 *)malloc(sizeof(p3_vec3) * count);
    d->mass = (float *)calloc(count, sizeof(float));
    d->w = (float *)malloc(sizeof(float) * count);
    d->pins = (pin *)calloc(count, sizeof(pin));
    d->triangles = (int *)malloc(sizeof(int) * 3 * triangles);
    d->triangle_mass = (float *)malloc(sizeof(float) * triangles);
    if (!c->positions || !c->normals || !c->vertex_particle || !d->x || !d->prev || !d->v || !d->rest || !d->dv ||
        !d->pressed || !d->still || !d->start || !d->mass || !d->w || !d->pins || !d->triangles || !d->triangle_mass)
        goto fail;

    c->density = def->density;
    c->stretch_stiffness = def->stretch_stiffness;
    c->bend_stiffness = def->bend_stiffness;
    c->damping = def->damping;
    c->viscosity = def->viscosity;
    c->drag = def->drag;
    c->gravity_scale = def->gravity_scale;
    c->thickness = p3_maxf(def->thickness, 0.0f);
    c->friction = def->friction;
    c->self_distance = def->self_distance;
    c->substeps = def->substeps;
    c->push_bodies = def->push_bodies;
    c->can_sleep = def->can_sleep;
    c->wind = def->wind;
    c->layer = def->layer;
    c->mask = def->mask;
    c->user = def->user;
    c->vertex_count = def->vertex_count;
    if (!weld(c, d, def)) goto fail;

    /* triangles with an area; a third of each one's mass on each of its corners */
    float total = 0.0f;
    for (int t = 0; t < def->triangle_count; t++) {
        int *i = &d->triangles[c->triangle_count * 3];
        for (int k = 0; k < 3; k++) {
            uint32_t v = def->index_size == 2 ? ((const uint16_t *)def->indices)[t * 3 + k]
                                              : ((const uint32_t *)def->indices)[t * 3 + k];
            i[k] = c->vertex_particle[v < (uint32_t)def->vertex_count ? v : 0];
        }
        p3_vec3 a = d->rest[i[0]];
        float area = 0.5f * p3_len(p3_cross(p3_sub(d->rest[i[1]], a), p3_sub(d->rest[i[2]], a)));
        if (!(area > 1e-10f)) continue;
        float m = d->triangle_mass[c->triangle_count++] = area * c->density;
        for (int k = 0; k < 3; k++) d->mass[i[k]] += m / 3.0f;
        total += m;
    }
    if (!c->triangle_count) goto fail;
    c->mass = total;
    p3_quat q = p3_q_normalize(def->orientation);
    choose_origin(d, p3_add(def->position, p3_rotate(q, d->rest[0])));
    p3_vec3 at = p3_sub(def->position, d->origin);
    for (int i = 0; i < c->particle_count; i++) {
        if (d->mass[i] <= 0.0f) d->mass[i] = total / (float)c->particle_count; /* in no triangle: it falls by itself */
        d->w[i] = 1.0f / d->mass[i];
        d->x[i] = d->prev[i] = p3_add(at, p3_rotate(q, d->rest[i]));
    }
    if (!build_constraints(c, d)) goto fail;
    int cells = 16;
    while (cells < c->particle_count * 2) cells *= 2;
    d->cell_mask = cells - 1;
    d->cell_start = (int *)malloc(sizeof(int) * (size_t)(cells + 1));
    d->cell_items = (int *)malloc(sizeof(int) * count);
    if (!d->cell_start || !d->cell_items) goto fail;
    d->fresh = 1;
    c->awake = 1;
    c->in_use = 1;
    publish(c);
    return 1;
fail:
    p3__cloth_free(c);
    return 0;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* using it                                                                                                     */
/* ------------------------------------------------------------------------------------------------------------ */

void p3_cloth_wake(p3_cloth *cloth)
{
    cloth->awake = 1;
    cloth->data->still_time = 0.0f;
}

static int particle_of(const p3_cloth *c, int vertex)
{
    return vertex >= 0 && vertex < c->vertex_count ? c->vertex_particle[vertex] : -1;
}

p3_vec3 p3_cloth_position(const p3_cloth *cloth, int vertex)
{
    int i = particle_of(cloth, vertex);
    return i < 0 ? p3_v3_zero() : cloth->positions[i];
}

p3_vec3 p3_cloth_velocity(const p3_cloth *cloth, int vertex)
{
    int i = particle_of(cloth, vertex);
    return i < 0 ? p3_v3_zero() : cloth->data->v[i];
}

void p3_cloth_set_wind(p3_cloth *cloth, p3_vec3 wind)
{
    if (wind.x == cloth->wind.x && wind.y == cloth->wind.y && wind.z == cloth->wind.z) return;
    cloth->wind = wind;
    p3_cloth_wake(cloth);
}

void p3_cloth_attach(p3_cloth *cloth, int vertex, p3_body *body)
{
    int i = particle_of(cloth, vertex);
    if (i < 0) return;
    pin *p = &cloth->data->pins[i];
    p3_vec3 at = p3_add(cloth->data->origin, cloth->data->x[i]);
    memset(p, 0, sizeof *p);
    p->kind = body ? PIN_BODY : PIN_TARGET;
    p->body = body;
    if (body) p->local = p3_body_to_local(body, at);
    p->target = p->from = at;
    cloth->data->w[i] = 0.0f;
    p3_cloth_wake(cloth);
}

void p3_cloth_release(p3_cloth *cloth, int vertex)
{
    int i = particle_of(cloth, vertex);
    if (i < 0 || cloth->data->pins[i].kind == PIN_NONE) return;
    cloth->data->pins[i].kind = PIN_NONE;
    cloth->data->pins[i].body = NULL;
    cloth->data->w[i] = 1.0f / cloth->data->mass[i];
    p3_cloth_wake(cloth);
}

void p3_cloth_set_target(p3_cloth *cloth, int vertex, p3_vec3 point, float max_distance)
{
    int i = particle_of(cloth, vertex);
    if (i < 0) return;
    struct p3__cloth_data *d = cloth->data;
    pin *p = &d->pins[i];
    max_distance = p3_maxf(max_distance, 0.0f);
    int same = p->kind == PIN_TARGET && p->limit == max_distance;
    if (same && p->target.x == point.x && p->target.y == point.y && p->target.z == point.z) return;
    if (p->kind != PIN_TARGET) { /* a held vertex goes there within the next step */
        p->from = max_distance > 0.0f ? point : p3_add(d->origin, d->x[i]);
        p->kind = PIN_TARGET;
        p->body = NULL;
    }
    p->target = point;
    p->limit = max_distance;
    d->w[i] = max_distance > 0.0f ? 1.0f / d->mass[i] : 0.0f;
    p3_cloth_wake(cloth);
}

void p3_cloth_set_targets(p3_cloth *cloth, const float *positions, int stride, const float *max_distances)
{
    if (stride == 0) stride = 3 * (int)sizeof(float);
    for (int i = 0; i < cloth->vertex_count; i++) {
        if (max_distances && max_distances[i] < 0.0f) continue;
        const float *p = (const float *)((const char *)positions + (size_t)i * (size_t)stride);
        p3_cloth_set_target(cloth, i, p3_v3(p[0], p[1], p[2]), max_distances ? max_distances[i] : 0.0f);
    }
}

void p3_cloth_teleport(p3_cloth *cloth, p3_vec3 from, p3_vec3 to, p3_quat rotation)
{
    struct p3__cloth_data *d = cloth->data;
    p3_quat q = p3_q_normalize(rotation);
    p3_vec3 old = d->origin, about = p3_sub(from, old);
    choose_origin(d, p3_add(to, p3_rotate(q, p3_sub(d->x[0], about))));
    p3_vec3 at = p3_sub(to, d->origin);
    for (int i = 0; i < cloth->particle_count; i++) {
        pin *p = &d->pins[i];
        d->x[i] = p3_add(at, p3_rotate(q, p3_sub(d->x[i], about)));
        d->v[i] = p3_rotate(q, d->v[i]);
        if (p->kind != PIN_TARGET) continue;
        p->target = p->from = p3_add(to, p3_rotate(q, p3_sub(p->target, from)));
    }
    d->fresh = 1;
    p3_cloth_wake(cloth);
    publish(cloth);
}

void p3_cloth_write(const p3_cloth *cloth, float *positions, int position_stride, float *normals, int normal_stride)
{
    if (position_stride == 0) position_stride = 3 * (int)sizeof(float);
    if (normal_stride == 0) normal_stride = 3 * (int)sizeof(float);
    for (int i = 0; i < cloth->vertex_count; i++) {
        int k = cloth->vertex_particle[i];
        if (positions) {
            float *p = (float *)((char *)positions + (size_t)i * (size_t)position_stride);
            p[0] = cloth->positions[k].x; p[1] = cloth->positions[k].y; p[2] = cloth->positions[k].z;
        }
        if (normals) {
            float *p = (float *)((char *)normals + (size_t)i * (size_t)normal_stride);
            p[0] = cloth->normals[k].x; p[1] = cloth->normals[k].y; p[2] = cloth->normals[k].z;
        }
    }
}

int p3__cloth_attached(const p3_cloth *c, const p3_body *body)
{
    for (int i = 0; i < c->particle_count; i++)
        if (c->data->pins[i].kind == PIN_BODY && c->data->pins[i].body == body) return 1;
    return 0;
}

void p3__cloth_forget(p3_cloth *c, const p3_body *body)
{
    struct p3__cloth_data *d = c->data;
    for (int i = 0; i < c->particle_count; i++) {
        if (d->pins[i].kind != PIN_BODY || d->pins[i].body != body) continue;
        d->pins[i].kind = PIN_NONE;
        d->pins[i].body = NULL;
        d->w[i] = 1.0f / d->mass[i];
        p3_cloth_wake(c);
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* the bodies around it                                                                                         */
/* ------------------------------------------------------------------------------------------------------------ */

static int collides_with(const p3_cloth *c, const p3_body *b)
{
    return b->in_use && !b->sensor && (c->layer & b->mask) && (b->layer & c->mask);
}

static int bounds_overlap(p3_vec3 amin, p3_vec3 amax, p3_vec3 bmin, p3_vec3 bmax)
{
    return amin.x <= bmax.x && amax.x >= bmin.x && amin.y <= bmax.y && amax.y >= bmin.y && amin.z <= bmax.z &&
           amax.z >= bmin.z;
}

/* something that moves is attached to the cloth, or is where it could touch it */
static int disturbed(const p3_cloth *c, const p3_body *bodies, int body_capacity)
{
    p3_vec3 m = p3_v3(TOUCH_MARGIN, TOUCH_MARGIN, TOUCH_MARGIN), lo = p3_sub(c->aabb_min, m), hi = p3_add(c->aabb_max, m);
    for (int i = 0; i < body_capacity; i++) {
        const p3_body *b = &bodies[i];
        if (b->in_use && p3__moving(b) && collides_with(c, b) && bounds_overlap(lo, hi, b->aabb_min, b->aabb_max)) return 1;
    }
    for (int i = 0; i < c->particle_count; i++)
        if (c->data->pins[i].kind == PIN_BODY && p3__moving(c->data->pins[i].body)) return 1;
    return 0;
}

static collider *add_collider(p3_cloth *c, p3_body *b, const p3__pose *from, const p3__pose *to, float h)
{
    struct p3__cloth_data *d = c->data;
    if (d->collider_count == d->collider_capacity) {
        int capacity = d->collider_capacity ? d->collider_capacity * 2 : 16;
        collider *items = (collider *)realloc(d->colliders, sizeof *items * (size_t)capacity);
        if (!items) return NULL;
        d->colliders = items;
        d->collider_capacity = capacity;
    }
    collider *k = &d->colliders[d->collider_count++];
    memset(k, 0, sizeof *k);
    k->body = b;
    k->friction = sqrtf(p3_maxf(c->friction, 0.0f) * p3_maxf(b->friction, 0.0f));
    if (d->fresh) { /* where its velocity says it came from, not where it was before a jump */
        k->to.p = b->position;
        k->to.q = b->orientation;
        k->from.p = p3_madd(b->position, b->linear_velocity, -h);
        k->from.q = p3_q_integrate(b->orientation, b->angular_velocity, -h);
    } else {
        k->from = from[b->index];
        k->to = to[b->index];
    }
    k->from.p = p3_sub(k->from.p, d->origin);
    k->to.p = p3_sub(k->to.p, d->origin);
    p3_vec3 lo, hi, r = p3_v3(c->thickness + TOUCH_MARGIN, c->thickness + TOUCH_MARGIN, c->thickness + TOUCH_MARGIN);
    p3__shape_bounds(&b->shape, p3_add(k->from.p, p3_rotate(k->from.q, b->shape.center)), k->from.q, &lo, &hi);
    p3__shape_bounds(&b->shape, p3_add(k->to.p, p3_rotate(k->to.q, b->shape.center)), k->to.q, &k->min, &k->max);
    k->min = p3_sub(p3_min(k->min, lo), r);
    k->max = p3_add(p3_max(k->max, hi), r);
    return k;
}

static int reserve_near(struct p3__cloth_data *d, int extra)
{
    if (d->near_count + extra <= d->near_capacity) return 1;
    int capacity = d->near_capacity ? d->near_capacity : 1024;
    while (capacity < d->near_count + extra) capacity *= 2;
    int *items = (int *)realloc(d->near, sizeof *items * (size_t)capacity);
    if (!items) return 0;
    d->near = items;
    d->near_capacity = capacity;
    return 1;
}

/* the triangles each particle can reach in this substep of the world */
static int find_triangles(p3_cloth *c, collider *k, float h, p3_vec3 min, p3_vec3 max)
{
    struct p3__cloth_data *d = c->data;
    int n = c->particle_count;
    p3_vec3 center = k->body->shape.center;
    /* none at all near the whole cloth, a flag above the ground for one? Its box is turned with both poses; what
       it takes to hold it in the mesh's axes only makes it larger. */
    p3_vec3 lo_all = p3_v3_zero(), hi_all = p3_v3_zero();
    for (int i = 0; i < 16; i++) {
        const p3__pose *at = i < 8 ? &k->from : &k->to;
        p3_vec3 corner = p3_v3(i & 1 ? max.x : min.x, i & 2 ? max.y : min.y, i & 4 ? max.z : min.z);
        corner = p3_sub(p3_unrotate(at->q, p3_sub(corner, at->p)), center);
        lo_all = i ? p3_min(lo_all, corner) : corner;
        hi_all = i ? p3_max(hi_all, corner) : corner;
    }
    if (!p3__mesh_query(k->body->shape.mesh, lo_all, hi_all, NULL, 0)) return 0;
    k->near_base = d->near_count;
    if (!reserve_near(d, n + 1)) return 0;
    d->near_count += n + 1;
    for (int i = 0; i < n; i++) {
        d->near[k->near_base + i] = d->near_count;
        if (d->w[i] == 0.0f) continue;
        p3_vec3 a = p3_sub(p3_unrotate(k->from.q, p3_sub(d->x[i], k->from.p)), center);
        p3_vec3 b = p3_sub(p3_unrotate(k->to.q, p3_sub(p3_madd(d->x[i], d->v[i], h), k->to.p)), center);
        float reach = c->thickness + 0.02f + 0.5f * p3_len(p3_sub(b, a));
        p3_vec3 r = p3_v3(reach, reach, reach), lo = p3_sub(p3_min(a, b), r), hi = p3_add(p3_max(a, b), r);
        if (!reserve_near(d, 32)) return 0;
        int room = d->near_capacity - d->near_count;
        int found = p3__mesh_query(k->body->shape.mesh, lo, hi, &d->near[d->near_count], room);
        if (found > room) {
            if (!reserve_near(d, found)) return 0;
            p3__mesh_query(k->body->shape.mesh, lo, hi, &d->near[d->near_count], found);
        }
        d->near_count += found;
    }
    d->near[k->near_base + n] = d->near_count;
    return 1;
}

static void find_colliders(p3_cloth *c, p3_body *bodies, int body_capacity, const p3__pose *from, const p3__pose *to, float h)
{
    struct p3__cloth_data *d = c->data;
    float fastest = 0.0f;
    p3_vec3 lo = d->x[0], hi = d->x[0];
    for (int i = 0; i < c->particle_count; i++) {
        fastest = p3_maxf(fastest, p3_len2(d->v[i]));
        lo = p3_min(lo, d->x[i]);
        hi = p3_max(hi, d->x[i]);
    }
    float reach = sqrtf(fastest) * h + 0.02f;
    p3_vec3 r = p3_v3(reach, reach, reach);
    lo = p3_sub(lo, r);
    hi = p3_add(hi, r);
    p3_vec3 grown = p3_v3(c->thickness + reach, c->thickness + reach, c->thickness + reach);
    d->collider_count = 0;
    d->near_count = 0;
    for (int i = 0; i < body_capacity; i++) {
        p3_body *b = &bodies[i];
        if (!collides_with(c, b)) continue;
        collider *k = add_collider(c, b, from, to, h);
        if (!k) break;
        k->collides = bounds_overlap(lo, hi, k->min, k->max);
        if (k->collides && b->shape.type == P3_SHAPE_MESH) k->collides = find_triangles(c, k, h, p3_sub(lo, grown), p3_add(hi, grown));
        if (!k->collides) d->collider_count--;
    }
    for (int i = 0; i < c->particle_count; i++) {
        pin *p = &d->pins[i];
        if (p->kind != PIN_BODY) continue;
        for (p->collider = 0; p->collider < d->collider_count; p->collider++)
            if (d->colliders[p->collider].body == p->body) break;
        if (p->collider == d->collider_count && !add_collider(c, p->body, from, to, h)) p->collider = -1;
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* contacts                                                                                                     */
/* ------------------------------------------------------------------------------------------------------------ */

/* An impulse on the collider's body at a point, and how much mass pushes it there against its own. */
static void push_body(collider *k, p3_vec3 at, p3_vec3 impulse, float mass)
{
    const p3_body *b = k->body;
    if (b->type != P3_DYNAMIC) return;
    p3_vec3 r = p3_sub(at, k->p1), t = p3_cross(r, impulse);
    float l2 = p3_len2(impulse);
    if (l2 <= 0.0f) return;
    k->impulse = p3_add(k->impulse, impulse);
    k->angular = p3_add(k->angular, t);
    k->load += mass * (b->inv_mass + p3_dot(t, p3_m3_mul(&b->inv_inertia_world, t)) / l2);
}

/* Signed distance from a solid centred at the origin (not a mesh), and the way out. from: where the particle was,
   so one that is inside a box leaves it by the face it came in through. */
static float solid_distance(const p3_shape *s, p3_vec3 p, p3_vec3 from, p3_vec3 *n)
{
    switch (s->type) {
    case P3_SHAPE_SPHERE:
    case P3_SHAPE_CAPSULE: {
        float y = s->type == P3_SHAPE_CAPSULE ? p3_clampf(p.y, -s->half_height, s->half_height) : 0.0f;
        p3_vec3 q = p3_v3(p.x, p.y - y, p.z);
        float l = p3_len(q);
        *n = l > 1e-9f ? p3_scale(q, 1.0f / l) : p3_v3(1.0f, 0.0f, 0.0f);
        return l - s->radius;
    }
    case P3_SHAPE_BOX: {
        p3_vec3 h = s->half_extents, a = p3_sub(p3_abs(p), h);
        if (a.x > 0.0f || a.y > 0.0f || a.z > 0.0f) {
            p3_vec3 q = p3_v3(p3_clampf(p.x, -h.x, h.x), p3_clampf(p.y, -h.y, h.y), p3_clampf(p.z, -h.z, h.z));
            q = p3_sub(p, q);
            float l = p3_len(q);
            *n = p3_scale(q, 1.0f / l);
            return l;
        }
        p3_vec3 f = p3_sub(p3_abs(from), h);
        int came_in = f.x > 0.0f || f.y > 0.0f || f.z > 0.0f;
        p3_vec3 by = came_in ? f : a;
        int axis = by.x >= by.y && by.x >= by.z ? 0 : by.y >= by.z ? 1 : 2;
        float sign = p3_comp(came_in ? from : p, axis) < 0.0f ? -1.0f : 1.0f;
        *n = p3_v3(axis == 0 ? sign : 0.0f, axis == 1 ? sign : 0.0f, axis == 2 ? sign : 0.0f);
        return p3_dot(p, *n) - p3_comp(h, axis);
    }
    case P3_SHAPE_CYLINDER: {
        float l = sqrtf(p.x * p.x + p.z * p.z), side = l - s->radius, end = fabsf(p.y) - s->half_height;
        p3_vec3 out = l > 1e-9f ? p3_v3(p.x / l, 0.0f, p.z / l) : p3_v3(1.0f, 0.0f, 0.0f);
        p3_vec3 up = p3_v3(0.0f, p.y < 0.0f ? -1.0f : 1.0f, 0.0f);
        if (side > 0.0f && end > 0.0f) {
            float dist = sqrtf(side * side + end * end);
            *n = p3_scale(p3_add(p3_scale(out, side), p3_scale(up, end)), 1.0f / dist);
            return dist;
        }
        *n = side > end ? out : up;
        return p3_maxf(side, end);
    }
    case P3_SHAPE_MESH: break;
    }
    *n = p3_v3(0.0f, 1.0f, 0.0f);
    return 1e30f;
}

/*
 * Moves particle i out of the body by depth along n (world), with friction. at: the touching point in the body's
 * frame. What the particle was already inside by when the substep began is taken out without giving it a speed.
 */
static void resolve_contact(p3_cloth *c, collider *k, int i, p3_vec3 n, float depth, p3_vec3 at, float inv_h)
{
    struct p3__cloth_data *d = c->data;
    p3_vec3 surface = p3_sub(p3_add(k->p1, p3_m3_mul(&k->r1, at)), p3_add(k->p0, p3_m3_mul(&k->r0, at)));
    p3_vec3 rel = p3_sub(p3_sub(d->x[i], d->prev[i]), surface);
    float rn = p3_dot(rel, n), push = p3_minf(depth, p3_maxf(-rn, 0.0f)), limit = k->friction * push;
    p3_vec3 slip = p3_madd(rel, n, -rn), move = p3_scale(n, push);
    float l = p3_len(slip);
    if (l > 0.0f) move = p3_madd(move, slip, l <= limit ? -1.0f : -limit / l);
    p3_vec3 extra = p3_scale(n, depth - push);
    d->prev[i] = p3_add(d->prev[i], extra);
    d->x[i] = p3_add(d->x[i], p3_add(extra, move));
    push_body(k, d->x[i], p3_scale(move, -d->mass[i] * inv_h), d->mass[i]);
    /* between two bodies that leave less room than its thickness: it goes with the last one, instead of being thrown
       from one to the other */
    if (p3_dot(d->pressed[i], n) < -0.5f) d->prev[i] = p3_sub(d->x[i], surface);
    d->pressed[i] = n;
}

/* a mesh as one particle meets it, in the mesh's own space */
typedef struct {
    const p3_mesh *mesh;
    const int *near;             /* the triangles it can reach */
    int count;
    p3_vec3 from;                /* where the particle was when the substep began */
} mesh_view;

static p3_vec3 in_mesh(const collider *k, p3_vec3 x)
{
    return p3_sub(p3_m3_tmul(&k->r1, p3_sub(x, k->p1)), k->body->shape.center);
}

static p3_vec3 closest_on(const p3_mesh *m, int t, p3_vec3 p)
{
    const int *v = &m->triangles[t * 3];
    return p3__closest_on_triangle(p, m->vertices[v[0]], m->vertices[v[1]], m->vertices[v[2]]);
}

static float height_over(const p3_mesh *m, int t, p3_vec3 p)
{
    return p3_dot(p3_sub(p, m->vertices[m->triangles[t * 3]]), m->normals[t]);
}

/* The first triangle the way to p goes through from its front to its back, -1 for none. */
static int first_crossed(const mesh_view *s, p3_vec3 p)
{
    int first = -1;
    float soonest = 2.0f;
    for (int e = 0; e < s->count; e++) {
        int t = s->near[e];
        float to = height_over(s->mesh, t, p), from;
        if (to >= MESH_CROSSED || (from = height_over(s->mesh, t, s->from)) <= p3_maxf(to, 0.0f)) continue;
        float when = p3_minf(from / (from - to), 1.0f);
        if (when >= soonest) continue;
        /* a little past its edge too, or it could slip through between two triangles */
        p3_vec3 at = p3_lerp(s->from, p, when);
        if (p3_len2(p3_sub(at, closest_on(s->mesh, t, at))) > 2e-4f * 2e-4f) continue;
        soonest = when;
        first = t;
    }
    return first;
}

/*
 * The triangle to push a particle that was inside the mesh already back out of, -1 for none: the nearest one it is right
 * behind, unless it is as near to the front of another. Then it is not inside but on the other side of something thin,
 * a sheet with triangles both ways or a plate, and belongs there.
 */
static int inside_of(const mesh_view *s, p3_vec3 p)
{
    int inside = -1;
    float nearest = MESH_BEHIND * 2.0f, outside = 1e30f;
    for (int e = 0; e < s->count; e++) {
        int t = s->near[e];
        float height = height_over(s->mesh, t, p);
        if (height < 0.0f && (-height >= nearest || height_over(s->mesh, t, s->from) < -MESH_BEHIND)) continue;
        float dist = p3_len(p3_sub(p, closest_on(s->mesh, t, p)));
        if (height >= 0.0f) {
            outside = p3_minf(outside, dist);
        } else if (dist <= -height * 1.001f + 1e-5f) {
            nearest = -height;
            inside = t;
        }
    }
    return outside <= nearest * 1.001f + 1e-5f ? -1 : inside;
}

/*
 * A particle stays on the side of a mesh it was on when the substep began: first back through what it went through, then
 * away from the fronts of the triangles it is near, and again if that pushed it through something else. Where it
 * finds no room it stays where it was on the mesh, as one that got through a thin mesh would not come back.
 */
static void collide_mesh(p3_cloth *c, collider *k, int i, float inv_h)
{
    struct p3__cloth_data *d = c->data;
    p3_vec3 center = k->body->shape.center;
    float thickness = p3_maxf(c->thickness, MESH_SKIN);
    int first = d->near[k->near_base + i], pushed = 0, t;
    mesh_view s;
    s.mesh = k->body->shape.mesh;
    s.near = &d->near[first];
    s.count = d->near[k->near_base + i + 1] - first;
    if (!s.count) return;
    s.from = p3_sub(p3_m3_tmul(&k->r0, p3_sub(d->start[i], k->p0)), center);
    p3_vec3 p = in_mesh(k, d->x[i]);
    for (int pass = 0; pass < MESH_PASSES; pass++) {
        t = first_crossed(&s, p);
        if (t < 0) {
            if (pushed) return;
            pushed = 1;
            t = inside_of(&s, p);
        }
        if (t >= 0) {
            k->touched = 1;
            resolve_contact(c, k, i, p3_m3_mul(&k->r1, s.mesh->normals[t]), thickness - height_over(s.mesh, t, p),
                            p3_add(closest_on(s.mesh, t, p), center), inv_h);
            p = in_mesh(k, d->x[i]);
        }
        if (!pushed) continue;
        int moved = t >= 0;
        for (int e = 0; e < s.count; e++) {
            t = s.near[e];
            float height = height_over(s.mesh, t, p);
            if (height < 0.0f || height >= thickness + TOUCH_MARGIN) continue;
            p3_vec3 q = closest_on(s.mesh, t, p), out = p3_sub(p, q), normal = s.mesh->normals[t];
            float dist = p3_len(out);
            if (dist >= thickness + TOUCH_MARGIN) continue;
            k->touched = 1;
            if (dist >= thickness) continue;
            if (dist > 1e-6f) normal = p3_scale(out, 1.0f / dist);
            resolve_contact(c, k, i, p3_m3_mul(&k->r1, normal), thickness - dist, p3_add(q, center), inv_h);
            p = in_mesh(k, d->x[i]);
            moved = 1;
        }
        if (!moved) return;
    }
    if (first_crossed(&s, p) < 0) return;
    d->prev[i] = d->start[i];
    d->x[i] = p3_add(k->p1, p3_m3_mul(&k->r1, p3_add(s.from, center)));
}

static void solve_contacts(p3_cloth *c, float inv_h)
{
    struct p3__cloth_data *d = c->data;
    memset(d->pressed, 0, sizeof *d->pressed * (size_t)c->particle_count);
    /* the dynamic bodies first, so that what does not give way has the last word, and the meshes after the other shapes:
       a particle pushed into a box finds its way out again, one pushed through a thin mesh does not */
    for (int pass = 0; pass < 3 * d->collider_count; pass++) {
        collider *k = &d->colliders[pass % d->collider_count];
        const p3_shape *s = &k->body->shape;
        int turn = k->body->type == P3_DYNAMIC ? 0 : s->type == P3_SHAPE_MESH ? 2 : 1;
        if (!k->collides || turn != pass / d->collider_count) continue;
        for (int i = 0; i < c->particle_count; i++) {
            p3_vec3 x = d->x[i];
            if (d->w[i] == 0.0f) continue;
            if (s->type == P3_SHAPE_MESH) { /* all of its way: a mesh can be thinner than a substep's move */
                if (bounds_overlap(p3_min(x, d->start[i]), p3_max(x, d->start[i]), k->min, k->max)) collide_mesh(c, k, i, inv_h);
                continue;
            }
            if (!bounds_overlap(x, x, k->min, k->max)) continue;
            p3_vec3 p = p3_sub(p3_m3_tmul(&k->r1, p3_sub(x, k->p1)), s->center), n;
            p3_vec3 from = p3_sub(p3_m3_tmul(&k->r0, p3_sub(d->prev[i], k->p0)), s->center);
            float dist = solid_distance(s, p, from, &n);
            if (dist >= c->thickness + TOUCH_MARGIN) continue;
            k->touched = 1;
            if (dist >= c->thickness) continue;
            resolve_contact(c, k, i, p3_m3_mul(&k->r1, n), c->thickness - dist, p3_add(p3_madd(p, n, -dist), s->center), inv_h);
        }
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* the cloth against itself                                                                                     */
/* ------------------------------------------------------------------------------------------------------------ */

static int cell_hash(const struct p3__cloth_data *d, int x, int y, int z)
{
    unsigned h = (unsigned)x * 73856093u ^ (unsigned)y * 19349663u ^ (unsigned)z * 83492791u;
    return (int)((h ^ (h >> 15)) & (unsigned)d->cell_mask);
}

static void cell_of(p3_vec3 p, float inv_size, int cell[3])
{
    /* a cloth is never this many cells wide; the clamp keeps the conversion defined */
    cell[0] = (int)floorf(p3_clampf(p.x * inv_size, -1e9f, 1e9f));
    cell[1] = (int)floorf(p3_clampf(p.y * inv_size, -1e9f, 1e9f));
    cell[2] = (int)floorf(p3_clampf(p.z * inv_size, -1e9f, 1e9f));
}

static void find_self_pairs(p3_cloth *c)
{
    struct p3__cloth_data *d = c->data;
    d->pair_count = 0;
    if (!(c->self_distance > 0.0f)) return;
    int n = c->particle_count, cell[3];
    float reach = c->self_distance * SELF_SEARCH, reach2 = reach * reach, inv = 1.0f / reach;
    float rest2 = c->self_distance * c->self_distance;
    /* the particles sorted by their cell's hash, by counting */
    memset(d->cell_start, 0, sizeof(int) * (size_t)(d->cell_mask + 2));
    for (int i = 0; i < n; i++) {
        cell_of(d->x[i], inv, cell);
        d->cell_start[cell_hash(d, cell[0], cell[1], cell[2])]++;
    }
    for (int i = 1; i <= d->cell_mask + 1; i++) d->cell_start[i] += d->cell_start[i - 1];
    for (int i = n - 1; i >= 0; i--) {
        cell_of(d->x[i], inv, cell);
        d->cell_items[--d->cell_start[cell_hash(d, cell[0], cell[1], cell[2])]] = i;
    }
    for (int i = 0; i < n; i++) {
        int seen[27], seen_count = 0;
        cell_of(d->x[i], inv, cell);
        for (int k = 0; k < 27; k++) {
            int h = cell_hash(d, cell[0] + k % 3 - 1, cell[1] + k / 3 % 3 - 1, cell[2] + k / 9 - 1), again = 0;
            for (int s = 0; s < seen_count; s++) again |= seen[s] == h; /* two of the cells with the same hash */
            if (again) continue;
            seen[seen_count++] = h;
            for (int e = d->cell_start[h]; e < d->cell_start[h + 1]; e++) {
                int j = d->cell_items[e];
                if (j <= i || (d->w[i] == 0.0f && d->w[j] == 0.0f)) continue;
                if (p3_len2(p3_sub(d->x[i], d->x[j])) > reach2 || p3_len2(p3_sub(d->rest[i], d->rest[j])) < rest2) continue;
                if (d->pair_count == d->pair_capacity) {
                    int capacity = d->pair_capacity ? d->pair_capacity * 2 : 1024;
                    self_pair *items = (self_pair *)realloc(d->pairs, sizeof *items * (size_t)capacity);
                    if (!items) return;
                    d->pairs = items;
                    d->pair_capacity = capacity;
                }
                d->pairs[d->pair_count].i = i;
                d->pairs[d->pair_count++].j = j;
            }
        }
    }
}

/* Vertices that touch each other neither part nor meet, and rub: what the edges and the contacts put back into that
   after solve_self would keep a heap of cloth trembling. */
static void calm_self(p3_cloth *c)
{
    struct p3__cloth_data *d = c->data;
    float apart = c->self_distance * 1.02f;
    for (int e = 0; e < d->pair_count; e++) {
        int i = d->pairs[e].i, j = d->pairs[e].j;
        p3_vec3 n = p3_sub(d->x[j], d->x[i]);
        float l2 = p3_len2(n), w = d->w[i] + d->w[j];
        if (l2 >= apart * apart || l2 < 1e-16f) continue;
        p3_vec3 rel = p3_sub(d->v[j], d->v[i]), along = p3_scale(n, p3_dot(rel, n) / l2);
        p3_vec3 change = p3_add(p3_scale(along, SELF_CALM), p3_scale(p3_sub(rel, along), 0.1f * SELF_CALM));
        d->v[i] = p3_madd(d->v[i], change, d->w[i] / w);
        d->v[j] = p3_madd(d->v[j], change, -d->w[j] / w);
    }
}

static void solve_self(p3_cloth *c)
{
    struct p3__cloth_data *d = c->data;
    float apart2 = c->self_distance * c->self_distance;
    for (int e = 0; e < d->pair_count; e++) {
        int i = d->pairs[e].i, j = d->pairs[e].j;
        p3_vec3 n = p3_sub(d->x[j], d->x[i]);
        float l2 = p3_len2(n);
        if (l2 >= apart2 || l2 < 1e-16f) continue;
        float l = sqrtf(l2), depth = c->self_distance - l, w = d->w[i] + d->w[j];
        n = p3_scale(n, 1.0f / l);
        /* as against a body: the overlap from before gives no speed, the rest is a contact with friction */
        p3_vec3 rel = p3_sub(p3_sub(d->x[j], d->prev[j]), p3_sub(d->x[i], d->prev[i]));
        float rn = p3_dot(rel, n), push = p3_minf(depth, p3_maxf(-rn, 0.0f)), limit = c->friction * push;
        p3_vec3 slip = p3_madd(rel, n, -rn), move = p3_scale(n, push), extra = p3_scale(n, depth - push);
        float s = p3_len(slip);
        if (s > 0.0f) move = p3_madd(move, slip, s <= limit ? -1.0f : -limit / s);
        float wi = d->w[i] / w, wj = d->w[j] / w;
        d->prev[i] = p3_madd(d->prev[i], extra, -wi);
        d->prev[j] = p3_madd(d->prev[j], extra, wj);
        extra = p3_add(extra, move);
        d->x[i] = p3_madd(d->x[i], extra, -wi);
        d->x[j] = p3_madd(d->x[j], extra, wj);
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* the step                                                                                                     */
/* ------------------------------------------------------------------------------------------------------------ */

/* what a constraint pulls an attached vertex with goes to the body it is attached to */
static void pull_attached(struct p3__cloth_data *d, int i, p3_vec3 impulse, float mass)
{
    const pin *p = &d->pins[i];
    if (p->kind == PIN_BODY && p->collider >= 0) push_body(&d->colliders[p->collider], d->x[i], impulse, mass);
}

/*
 * One pass over the edges, forwards or backwards. A substep makes one of each: forwards and back again is a symmetric
 * step, which can only take energy out of a stretched cloth. Forwards only, or by turns, can feed its fast vibrations
 * until a cloth at rest shakes.
 */
static void solve_edges(p3_cloth *c, float h, int backwards)
{
    struct p3__cloth_data *d = c->data;
    if (!(c->stretch_stiffness > 0.0f)) return;
    float soft = 1.0f / (c->stretch_stiffness * h * h), inv_h = 1.0f / h;
    if (!backwards) memset(d->pull, 0, sizeof *d->pull * (size_t)d->edge_count);
    for (int k = 0; k < d->edge_count; k++) {
        int at = backwards ? d->edge_count - 1 - k : k;
        const edge *e = &d->edges[at];
        float wa = d->w[e->a], wb = d->w[e->b], give = soft / e->scale;
        if (wa + wb == 0.0f) continue;
        p3_vec3 s = p3_sub(d->x[e->a], d->x[e->b]);
        float l = p3_len(s);
        if (l < 1e-9f) continue;
        float pull = (e->rest - l - give * d->pull[at]) / (wa + wb + give);
        d->pull[at] += pull;
        p3_vec3 p = p3_scale(s, pull / l);
        d->x[e->a] = p3_madd(d->x[e->a], p, wa);
        d->x[e->b] = p3_madd(d->x[e->b], p, -wb);
        if (wa == 0.0f) pull_attached(d, e->a, p3_scale(p, inv_h), d->mass[e->b]);
        else if (wb == 0.0f) pull_attached(d, e->b, p3_scale(p, -inv_h), d->mass[e->a]);
    }
}

static void solve_bends(p3_cloth *c, float h)
{
    struct p3__cloth_data *d = c->data;
    if (!(c->bend_stiffness > 0.0f)) return;
    float soft = 1.0f / (c->bend_stiffness * h * h), inv_h = 1.0f / h;
    for (int k = 0; k < d->bend_count; k++) {
        const bend *b = &d->bends[k];
        const int i[4] = { b->a, b->b, b->c, b->d };
        p3_vec3 g[4];
        float angle, sum = 0.0f;
        if (!fold_angle(d->x[b->a], d->x[b->b], d->x[b->c], d->x[b->d], &angle, g)) continue;
        for (int m = 0; m < 4; m++) sum += d->w[i[m]] * p3_len2(g[m]);
        if (sum == 0.0f) continue;
        float off = angle - b->rest;
        if (off > 3.14159265f) off -= 6.28318531f;
        else if (off < -3.14159265f) off += 6.28318531f;
        float lambda = -off / (sum + soft / b->scale);
        for (int m = 0; m < 4; m++) {
            if (d->w[i[m]] > 0.0f) d->x[i[m]] = p3_madd(d->x[i[m]], g[m], d->w[i[m]] * lambda);
            else pull_attached(d, i[m], p3_scale(g[m], lambda * inv_h), 0.0f);
        }
    }
}

/* Gravity and the air. A triangle feels the wind along its normal, in proportion to the sine of the angle it meets it
   at, as a thin plate does: that both slows a falling sheet and lifts a flag. The force is implicit in the
   triangle's own speed, so a light cloth in a strong wind cannot overshoot. */
static void accelerate(p3_cloth *c, p3_vec3 gravity, float h)
{
    struct p3__cloth_data *d = c->data;
    p3_vec3 g = p3_scale(gravity, c->gravity_scale * h);
    for (int i = 0; i < c->particle_count; i++) d->dv[i] = g;
    if (c->drag > 0.0f) {
        float per_speed = 0.5f * AIR_DENSITY * c->drag * h / c->density;
        for (int t = 0; t < c->triangle_count; t++) {
            const int *i = &d->triangles[t * 3];
            p3_vec3 a = d->x[i[0]], n = p3_cross(p3_sub(d->x[i[1]], a), p3_sub(d->x[i[2]], a));
            p3_vec3 v = p3_scale(p3_add(d->v[i[0]], p3_add(d->v[i[1]], d->v[i[2]])), 1.0f / 3.0f);
            p3_vec3 rel = p3_sub(c->wind, v);
            float l2 = p3_len2(n), k = per_speed * p3_len(rel);
            if (l2 < 1e-20f) continue;
            p3_vec3 dv = p3_scale(n, p3_dot(rel, n) / l2 * k / (1.0f + k));
            for (int m = 0; m < 3; m++)
                d->dv[i[m]] = p3_madd(d->dv[i[m]], dv, d->triangle_mass[t] / (3.0f * d->mass[i[m]]));
        }
    }
    float slow = 1.0f / (1.0f + h * p3_maxf(c->damping, 0.0f));
    for (int i = 0; i < c->particle_count; i++) {
        d->prev[i] = d->start[i] = d->x[i];
        if (d->w[i] == 0.0f) continue;
        d->v[i] = p3_scale(p3_add(d->v[i], d->dv[i]), slow);
        d->x[i] = p3_madd(d->x[i], d->v[i], h);
    }
}

/* The threads rub on each other as the cloth changes its shape: every edge evens out its ends' velocities a little, and
   the wide folds of a cloth calm down as they do in a coarser or a finer mesh of it. */
static void rub_threads(p3_cloth *c, float h)
{
    struct p3__cloth_data *d = c->data;
    if (!(c->viscosity > 0.0f)) return;
    float per_edge = c->viscosity * c->density * h;
    for (int k = 0; k < d->edge_count; k++) {
        const edge *e = &d->edges[k];
        float wa = d->w[e->a], wb = d->w[e->b], m = per_edge * e->scale;
        p3_vec3 p = p3_scale(p3_sub(d->v[e->b], d->v[e->a]), m / (1.0f + m * (wa + wb)));
        d->v[e->a] = p3_madd(d->v[e->a], p, wa);
        d->v[e->b] = p3_madd(d->v[e->b], p, -wb);
    }
}

static p3__pose between(const p3__pose *a, const p3__pose *b, float t)
{
    p3__pose r;
    float s = a->q.x * b->q.x + a->q.y * b->q.y + a->q.z * b->q.z + a->q.w * b->q.w < 0.0f ? -t : t, u = 1.0f - t;
    r.p = p3_lerp(a->p, b->p, t);
    r.q = p3_q_normalize(p3_q(a->q.x * u + b->q.x * s, a->q.y * u + b->q.y * s, a->q.z * u + b->q.z * s, a->q.w * u + b->q.w * s));
    return r;
}

/* A change of velocity the cloth gives a body. Stretched cloth is a poor spring: it slows a body down with all its pull,
   and gives less of it back the faster the body then goes. It also makes up for the body feeling the cloth a little
   late, half a substep of the world, which would feed a swinging or turning body with energy. */
static p3_vec3 lossy(p3_vec3 change, p3_vec3 velocity, int substeps)
{
    float size2 = p3_len2(change), along = p3_dot(velocity, change);
    if (along <= 0.0f || size2 <= 0.0f) return change;
    /* the full loss at the speed this push would give in two substeps of the world */
    return p3_scale(change, 1.0f - SPRING_LOSS * p3_minf(along / (size2 * 2.0f * (float)substeps), 1.0f));
}

/* step: how much of the world's step is done after this substep of the cloth, 0..1 */
static void cloth_substep(p3_cloth *c, p3_vec3 gravity, float h, float t0, float t1, float step, int substeps)
{
    struct p3__cloth_data *d = c->data;
    int n = c->particle_count;
    float inv_h = 1.0f / h;
    for (int j = 0; j < d->collider_count; j++) {
        collider *k = &d->colliders[j];
        p3__pose a = between(&k->from, &k->to, t0), b = between(&k->from, &k->to, t1);
        k->p0 = a.p;
        k->p1 = b.p;
        k->r0 = p3_q_to_mat3(a.q);
        k->r1 = p3_q_to_mat3(b.q);
        k->impulse = k->angular = p3_v3_zero();
        k->load = 0.0f;
    }

    accelerate(c, gravity, h);
    for (int i = 0; i < n; i++) { /* the held ones go where they are held */
        const pin *p = &d->pins[i];
        if (d->w[i] != 0.0f) continue;
        if (p->kind == PIN_BODY && p->collider >= 0) {
            const collider *k = &d->colliders[p->collider];
            d->x[i] = p3_add(k->p1, p3_m3_mul(&k->r1, p->local));
        } else if (p->kind == PIN_TARGET) {
            d->x[i] = p3_lerp(p3_sub(p->from, d->origin), p3_sub(p->target, d->origin), step);
        }
    }
    solve_edges(c, h, 0);
    solve_bends(c, h);
    if (d->pair_count) solve_self(c);
    solve_edges(c, h, 1);
    for (int i = 0; i < n; i++) { /* and the others no further from their targets than they may */
        const pin *p = &d->pins[i];
        if (p->kind != PIN_TARGET || d->w[i] == 0.0f) continue;
        p3_vec3 target = p3_lerp(p3_sub(p->from, d->origin), p3_sub(p->target, d->origin), step), s = p3_sub(d->x[i], target);
        float l2 = p3_len2(s);
        if (l2 > p->limit * p->limit) d->x[i] = p3_madd(target, s, p->limit / sqrtf(l2));
    }
    solve_contacts(c, inv_h);

    for (int i = 0; i < n; i++) {
        d->v[i] = p3_scale(p3_sub(d->x[i], d->prev[i]), inv_h);
        float v2 = p3_len2(d->v[i]);
        if (v2 > MAX_SPEED * MAX_SPEED) d->v[i] = p3_scale(d->v[i], MAX_SPEED / sqrtf(v2));
    }
    rub_threads(c, h);
    if (d->pair_count) calm_self(c);
    if (!c->push_bodies) return;
    p3_vec3 mean = p3_v3_zero();
    for (int i = 0; i < n; i++) mean = p3_madd(mean, d->v[i], 1.0f / (float)n);
    for (int j = 0; j < d->collider_count; j++) {
        collider *k = &d->colliders[j];
        p3_body *b = k->body;
        if (b->type != P3_DYNAMIC || !b->awake || k->load <= 0.0f) continue;
        /* The body only moves again in the world's next substep. Until then the cloth pushes against where it was
           going, like a spring of mass / h^2: weaker for a body too light for that, or it would be thrown about. */
        float load = k->load * (float)(substeps * substeps), scale = load > 1.0f ? 1.0f / load : 1.0f;
        p3_vec3 dv = p3_scale(k->impulse, b->inv_mass * scale);
        p3_vec3 dw = p3_scale(p3_m3_mul(&b->inv_inertia_world, k->angular), scale);
        /* across the push, and turning, the late push is made up for by how hard the cloth holds the body */
        float hold = HOLD_LOSS * p3_minf(load, 1.0f) / (float)substeps, push2 = p3_len2(dv);
        p3_vec3 rel = p3_sub(b->linear_velocity, mean);
        dv = lossy(dv, rel, substeps);
        if (push2 > 1e-20f) dv = p3_madd(dv, p3_madd(rel, dv, -p3_dot(rel, dv) / p3_len2(dv)), -hold);
        dw = p3_madd(lossy(dw, b->angular_velocity, substeps), b->angular_velocity, -hold);
        b->linear_velocity = p3_add(b->linear_velocity, dv);
        b->angular_velocity = p3_add(b->angular_velocity, dw);
    }
}

void p3__cloth_step(p3_cloth *c, const p3_world_def *def, p3_body *bodies, int body_capacity, const p3__pose *from,
                    const p3__pose *to, float h, float step_begin, float step_end)
{
    struct p3__cloth_data *d = c->data;
    if (!c->awake) {
        if (!disturbed(c, bodies, body_capacity)) return;
        p3_cloth_wake(c);
    }
    int n = c->particle_count, substeps = c->substeps > 0 ? c->substeps : 1;
    d->stepped = 1;
    if (p3_len2(d->x[0]) > 16.0f * 16.0f) { /* it has gone far from its origin: a new one, whole metres away */
        p3_vec3 old = d->origin;
        choose_origin(d, p3_add(old, d->x[0]));
        p3_vec3 shift = p3_sub(old, d->origin);
        for (int i = 0; i < n; i++) {
            d->x[i] = p3_add(d->x[i], shift);
            d->still[i] = p3_add(d->still[i], shift);
        }
    }
    find_colliders(c, bodies, body_capacity, from, to, h);
    find_self_pairs(c);
    for (int s = 0; s < substeps; s++) {
        float t0 = (float)s / (float)substeps, t1 = (float)(s + 1) / (float)substeps;
        cloth_substep(c, def->gravity, h / (float)substeps, t0, t1, step_begin + (step_end - step_begin) * t1, substeps);
    }

    /* Sleeping. Still is what stays where it is: the speed of a cloth pressed between things may tremble while it does.
       While the cloth moves it keeps the dynamic bodies it touches awake; once it has been still for a while
       it lets them fall asleep and goes on holding them until they have, then it sleeps too. */
    float room = STILL_FRACTION * def->sleep_linear * def->time_to_sleep;
    int still = 1;
    p3_vec3 lo = d->x[0], hi = d->x[0], r = p3_v3(c->thickness, c->thickness, c->thickness);
    for (int i = 0; i < n; i++) {
        still &= p3_len2(p3_sub(d->x[i], d->still[i])) <= room * room;
        lo = p3_min(lo, d->x[i]);
        hi = p3_max(hi, d->x[i]);
    }
    c->aabb_min = p3_sub(p3_add(d->origin, lo), r);
    c->aabb_max = p3_add(p3_add(d->origin, hi), r);
    d->still_time = still ? d->still_time + h : 0.0f;
    if (!still) memcpy(d->still, d->x, sizeof *d->x * (size_t)n);
    int calm = d->still_time >= def->time_to_sleep;
    if (!calm && c->push_bodies) {
        for (int i = 0; i < n; i++)
            if (d->pins[i].kind == PIN_BODY && d->pins[i].collider >= 0) d->colliders[d->pins[i].collider].touched = 1;
        for (int j = 0; j < d->collider_count; j++)
            if (d->colliders[j].touched && d->colliders[j].body->type == P3_DYNAMIC) p3_body_wake(d->colliders[j].body);
    }
    if (calm && c->can_sleep && !disturbed(c, bodies, body_capacity)) {
        c->awake = 0;
        for (int i = 0; i < n; i++) d->v[i] = p3_v3_zero();
    }
}

void p3__cloth_finish(p3_cloth *c)
{
    struct p3__cloth_data *d = c->data;
    if (!d->stepped) return; /* asleep; one that fell asleep in this very step still has moved */
    for (int i = 0; i < c->particle_count; i++) d->pins[i].from = d->pins[i].target;
    d->fresh = d->stepped = 0;
    publish(c);
}
