/*
 * P3DSR physics engine - shared between the engine's own source files, not part of the API.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0 OR LicenseRef-PapaiArt-Commercial (see LICENSE, COMMERCIAL.md)
 */
#ifndef P3DSR_INTERNAL_H
#define P3DSR_INTERNAL_H

#include "p3dsr.h"

typedef struct {
    p3_vec3 min, max;
    int first; /* leaf: first triangle; inner node: left child (the right one follows it) */
    int count; /* triangles in a leaf, 0 for an inner node */
} p3_bvh_node;

struct p3_mesh {
    p3_vec3 *vertices;
    int vertex_count;
    int *triangles;    /* 3 vertex indices per triangle, in BVH leaf order */
    int *source;       /* per triangle in BVH leaf order: its number in the caller's index array */
    p3_vec3 *normals;  /* unit face normal per triangle */
    int triangle_count;
    p3_bvh_node *nodes;
    int node_count;
    p3_vec3 bounds_min, bounds_max;
};

/* triangles whose bounds overlap the box (mesh space); returns how many were found, at most capacity are written */
int p3__mesh_query(const p3_mesh *mesh, p3_vec3 min, p3_vec3 max, int *out, int capacity);
/* nearest hit of a ray in mesh space, either side of the triangles */
int p3__mesh_raycast(const p3_mesh *mesh, p3_vec3 origin, p3_vec3 direction, float max_t, float *t, int *triangle,
                     p3_vec3 *normal);

typedef struct {
    p3_manifold *items;
    int count, capacity;
} p3_manifold_list;

p3_manifold *p3__manifold_push(p3_manifold_list *list);

/* Contacts between two bodies, a->shape.type <= b->shape.type, appended to out: one manifold for two primitives,
   one per touching triangle against a mesh. Normals point from a to b. scratch holds triangle indices. */
void p3__collide(const p3_body *a, const p3_body *b, float margin, p3_manifold_list *out, int **scratch,
                 int *scratch_capacity);

/* world bounds of a shape centred at position */
void p3__shape_bounds(const p3_shape *shape, p3_vec3 position, p3_quat orientation, p3_vec3 *min, p3_vec3 *max);

/* where a body's shape is centred: its position (the centre of mass) unless shape.center moves it */
P3_INLINE p3_vec3 p3__shape_position(const p3_body *b)
{
    p3_vec3 c = b->shape.center;
    if (c.x == 0.0f && c.y == 0.0f && c.z == 0.0f) return b->position;
    return p3_add(b->position, p3_rotate(b->orientation, c));
}

/* the closest hit on a body whose layer is in mask (sensors never), and when layer is not 0, whose own mask has
   layer: what a body on that layer with that mask would collide with */
int p3__world_raycast(p3_world *world, p3_vec3 origin, p3_vec3 direction, float max_distance, const p3_body *ignore,
                      uint32_t mask, uint32_t layer, p3_raycast_hit *hit);

/* closest point of a triangle to p */
p3_vec3 p3__closest_on_triangle(p3_vec3 p, p3_vec3 a, p3_vec3 b, p3_vec3 c);

/* awake, or kinematic with a velocity */
P3_INLINE int p3__moving(const p3_body *b)
{
    if (b->type == P3_DYNAMIC) return b->awake;
    if (b->type == P3_KINEMATIC) return p3_len2(b->linear_velocity) > 0.0f || p3_len2(b->angular_velocity) > 0.0f;
    return 0;
}

/* ---- the solver's building blocks, shared by contacts and joints ------------------------------------------ */

/* 1 / the inverse mass two bodies have against an impulse along dir at ra, rb (0 when neither can move) */
P3_INLINE float p3__effective_mass(const p3_body *a, const p3_body *b, p3_vec3 ra, p3_vec3 rb, p3_vec3 dir)
{
    p3_vec3 ca = p3_cross(ra, dir), cb = p3_cross(rb, dir);
    float k = a->inv_mass + b->inv_mass + p3_dot(ca, p3_m3_mul(&a->inv_inertia_world, ca)) +
              p3_dot(cb, p3_m3_mul(&b->inv_inertia_world, cb));
    return k > 0.0f ? 1.0f / k : 0.0f;
}

/* p acts on b at rb, -p on a at ra; inverse masses of static and kinematic bodies are zero */
P3_INLINE void p3__apply(p3_body *a, p3_body *b, p3_vec3 ra, p3_vec3 rb, p3_vec3 p)
{
    a->linear_velocity = p3_madd(a->linear_velocity, p, -a->inv_mass);
    a->angular_velocity = p3_sub(a->angular_velocity, p3_m3_mul(&a->inv_inertia_world, p3_cross(ra, p)));
    b->linear_velocity = p3_madd(b->linear_velocity, p, b->inv_mass);
    b->angular_velocity = p3_add(b->angular_velocity, p3_m3_mul(&b->inv_inertia_world, p3_cross(rb, p)));
}

/* an angular impulse l on b, -l on a */
P3_INLINE void p3__apply_angular(p3_body *a, p3_body *b, p3_vec3 l)
{
    a->angular_velocity = p3_sub(a->angular_velocity, p3_m3_mul(&a->inv_inertia_world, l));
    b->angular_velocity = p3_add(b->angular_velocity, p3_m3_mul(&b->inv_inertia_world, l));
}

/* velocity of b's point at rb relative to a's point at ra */
P3_INLINE p3_vec3 p3__relative_velocity(const p3_body *a, const p3_body *b, p3_vec3 ra, p3_vec3 rb)
{
    p3_vec3 va = p3_add(a->linear_velocity, p3_cross(a->angular_velocity, ra));
    p3_vec3 vb = p3_add(b->linear_velocity, p3_cross(b->angular_velocity, rb));
    return p3_sub(vb, va);
}

/* joints (p3dsr_joint.c). a is never NULL here: a joint to the world gets a static body at the origin. */
void p3__joint_prepare(p3_joint *j, p3_body *a, p3_body *b, float h);
void p3__joint_solve(p3_joint *j, p3_body *a, p3_body *b);
void p3__joint_finish(p3_joint *j);
void p3__joint_correct(p3_joint *j, p3_body *a, p3_body *b); /* moves the bodies; their derived data is stale after */

/* vehicles (p3dsr_vehicle.c), while the chassis is awake: sense (the wheels' rays) before the islands are built, then
   prepare, solve with the contacts, finish */
void p3__vehicle_sense(p3_world *world, p3_vehicle *v);
void p3__vehicle_prepare(p3_vehicle *v, float h, const p3_world_def *d);
void p3__vehicle_solve(p3_vehicle *v, int use_bias);
void p3__vehicle_finish(p3_vehicle *v);
void p3__vehicle_forget(p3_vehicle *v, const p3_body *body); /* the body is going away: no wheel stands on it */

/* cloth (p3dsr_cloth.c) */
typedef struct {
    p3_vec3 p;
    p3_quat q;
} p3__pose;

int p3__cloth_init(p3_cloth *c, const p3_cloth_def *def); /* 0 when it cannot be made */
void p3__cloth_free(p3_cloth *c);
/* A substep of the world, after the bodies have moved. from, to: every body's pose before and after it, as the cloth is
   to see them; step_begin, step_end: the part of the world's step it is, 0..1. */
void p3__cloth_step(p3_cloth *c, const p3_world_def *def, p3_body *bodies, int body_capacity, const p3__pose *from,
                    const p3__pose *to, float h, float step_begin, float step_end);
void p3__cloth_finish(p3_cloth *c); /* after the world's last substep */
int p3__cloth_attached(const p3_cloth *c, const p3_body *body);
void p3__cloth_forget(p3_cloth *c, const p3_body *body); /* the body is going away: nothing is attached to it */

#endif
