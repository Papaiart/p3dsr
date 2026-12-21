/*
 * P3DSR physics engine - bodies, the world step (broad phase, contacts, solver, integration, sleeping) and ray casts.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0 OR LicenseRef-PapaiArt-Commercial (see LICENSE, COMMERCIAL.md)
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#define _POSIX_C_SOURCE 199309L /* clock_gettime in C99, for timing the step */
#endif
#include "p3dsr_internal.h"

#include <float.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define PI_F 3.14159265f
#define SCRATCH_TRIANGLES 4096
#define MAX_LINEAR_SPEED 500.0f
#define MAX_ANGULAR_SPEED 100.0f

typedef struct { int a, b; } pair;
typedef struct { float min_x; int body; } sweep_entry;

struct p3_world {
    p3_world_def def;
    p3_body *bodies;
    int capacity, body_count;
    sweep_entry *order;      /* sweep and prune: bodies by aabb_min.x */
    pair *pairs;
    int pair_count, pair_capacity;
    p3_manifold_list manifolds, previous;
    int *hash;               /* previous manifolds by (a, b, sub), open addressing, -1 = empty */
    int hash_capacity;
    int *parent;             /* islands: union-find over body indices */
    float *island_sleep;
    int *island_awake;
    p3_joint *joints;
    int joint_capacity, joint_count;
    p3_body ground;          /* what a joint with no second body is joined to: static, at the origin */
    p3_vehicle *vehicles;
    int vehicle_capacity, vehicle_count;
    p3_cloth *cloths;
    int cloth_capacity, cloth_count;
    p3__pose *seen;          /* where the cloths last saw each body, */
    p3__pose *seeing;        /* where they see it now, */
    p3__pose *lag;           /* and how p3_body_set_transform moved it before this step: undone, then eased in */
    int *scratch;            /* the triangles of a mesh near a body; grows when a body touches more */
    int scratch_capacity;
    p3_world_stats stats;
};

/* ------------------------------------------------------------------------------------------------------------ */
/* shapes and defaults                                                                                          */
/* ------------------------------------------------------------------------------------------------------------ */

p3_shape p3_sphere(float radius)
{
    p3_shape s;
    memset(&s, 0, sizeof s);
    s.type = P3_SHAPE_SPHERE;
    s.radius = radius;
    return s;
}

p3_shape p3_capsule(float radius, float half_height)
{
    p3_shape s;
    memset(&s, 0, sizeof s);
    s.type = P3_SHAPE_CAPSULE;
    s.radius = radius;
    s.half_height = half_height;
    return s;
}

p3_shape p3_box(p3_vec3 half_extents)
{
    p3_shape s;
    memset(&s, 0, sizeof s);
    s.type = P3_SHAPE_BOX;
    s.half_extents = half_extents;
    return s;
}

p3_shape p3_cylinder(float radius, float half_height)
{
    p3_shape s;
    memset(&s, 0, sizeof s);
    s.type = P3_SHAPE_CYLINDER;
    s.radius = radius;
    s.half_height = half_height;
    return s;
}

p3_shape p3_mesh_shape(const p3_mesh *mesh)
{
    p3_shape s;
    memset(&s, 0, sizeof s);
    s.type = P3_SHAPE_MESH;
    s.mesh = mesh;
    return s;
}

p3_body_def p3_body_def_default(void)
{
    p3_body_def d;
    memset(&d, 0, sizeof d);
    d.type = P3_DYNAMIC;
    d.shape = p3_sphere(0.5f);
    d.orientation = p3_q_identity();
    d.density = 1000.0f;
    d.friction = 0.6f;
    d.restitution = 0.0f;
    d.linear_damping = 0.01f;
    d.angular_damping = 0.05f;
    d.gravity_scale = 1.0f;
    d.can_sleep = 1;
    d.layer = 1;
    d.mask = P3_ALL_LAYERS;
    return d;
}

p3_world_def p3_world_def_default(void)
{
    p3_world_def d;
    memset(&d, 0, sizeof d);
    d.gravity = p3_v3(0.0f, -9.81f, 0.0f);
    d.max_bodies = 1024;
    d.max_joints = 1024;
    d.max_vehicles = 16;
    d.max_cloths = 64;
    d.substeps = 2;
    d.velocity_iterations = 8;
    d.relax_iterations = 3;
    d.joint_iterations = 4;
    d.contact_margin = 0.02f;
    d.baumgarte = 0.2f;
    d.linear_slop = 0.005f;
    d.max_correction_velocity = 3.0f;
    d.restitution_threshold = 1.0f;
    d.sleep_linear = 0.05f;
    d.sleep_angular = 0.08f;
    d.time_to_sleep = 0.5f;
    return d;
}

/* mass and principal moments for density 1 */
static int unit_mass(const p3_shape *s, float *mass, p3_vec3 *inertia)
{
    switch (s->type) {
    case P3_SHAPE_SPHERE: {
        float r = s->radius;
        if (r <= 0.0f) return 0;
        *mass = 4.0f / 3.0f * PI_F * r * r * r;
        float i = 0.4f * *mass * r * r;
        *inertia = p3_v3(i, i, i);
        return 1;
    }
    case P3_SHAPE_CAPSULE: {
        float r = s->radius, h = s->half_height;
        if (r <= 0.0f || h < 0.0f) return 0;
        float mc = PI_F * r * r * 2.0f * h;            /* the cylinder */
        float ms = 4.0f / 3.0f * PI_F * r * r * r;     /* both caps */
        float iy = mc * r * r * 0.5f + ms * 0.4f * r * r;
        float ix = mc * (r * r * 0.25f + (2.0f * h) * (2.0f * h) / 12.0f) + ms * (0.4f * r * r + h * h + 0.75f * h * r);
        *mass = mc + ms;
        *inertia = p3_v3(ix, iy, ix);
        return 1;
    }
    case P3_SHAPE_BOX: {
        p3_vec3 e = s->half_extents;
        if (e.x <= 0.0f || e.y <= 0.0f || e.z <= 0.0f) return 0;
        *mass = 8.0f * e.x * e.y * e.z;
        *inertia = p3_v3(*mass / 3.0f * (e.y * e.y + e.z * e.z), *mass / 3.0f * (e.x * e.x + e.z * e.z),
                         *mass / 3.0f * (e.x * e.x + e.y * e.y));
        return 1;
    }
    case P3_SHAPE_CYLINDER: {
        float r = s->radius, h = s->half_height;
        if (r <= 0.0f || h <= 0.0f) return 0;
        *mass = PI_F * r * r * 2.0f * h;
        float ix = *mass * (3.0f * r * r + 4.0f * h * h) / 12.0f;
        *inertia = p3_v3(ix, 0.5f * *mass * r * r, ix);
        return 1;
    }
    case P3_SHAPE_MESH:
        if (!s->mesh) return 0;
        *mass = 0.0f;
        *inertia = p3_v3_zero();
        return 1;
    }
    return 0;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* bodies                                                                                                       */
/* ------------------------------------------------------------------------------------------------------------ */

static float *m3_at(p3_mat3 *m, int row, int col)
{
    p3_vec3 *c = col == 0 ? &m->c0 : col == 1 ? &m->c1 : &m->c2;
    return row == 0 ? &c->x : row == 1 ? &c->y : &c->z;
}

/*
 * The inverse inertia of a body that can only turn about the free world axes: the world inertia tensor cut down
 * to the free rows and columns and inverted there, zero along the locked axes. (Cutting down the inverse instead
 * would be wrong for a tilted body whose free axes are not principal axes.)
 */
static p3_mat3 locked_inverse_inertia(const p3_mat3 *r, p3_vec3 inertia_local, int lock)
{
    p3_mat3 inertia = p3_m3_rotate_diagonal(r, inertia_local), inv;
    memset(&inv, 0, sizeof inv);
    int free_axes[3], n = 0;
    for (int i = 0; i < 3; i++)
        if (!(lock & (1 << i))) free_axes[n++] = i;
    if (n == 1) {
        int a = free_axes[0];
        *m3_at(&inv, a, a) = 1.0f / *m3_at(&inertia, a, a);
    } else if (n == 2) {
        int a = free_axes[0], c = free_axes[1];
        float iaa = *m3_at(&inertia, a, a), icc = *m3_at(&inertia, c, c), iac = *m3_at(&inertia, a, c);
        float det = iaa * icc - iac * iac; /* > 0: a principal minor of a positive definite tensor */
        *m3_at(&inv, a, a) = icc / det;
        *m3_at(&inv, c, c) = iaa / det;
        *m3_at(&inv, a, c) = *m3_at(&inv, c, a) = -iac / det;
    }
    return inv;
}

static p3_vec3 lock_angular(const p3_body *b, p3_vec3 w)
{
    if (b->type != P3_DYNAMIC) return w;
    if (b->lock_rotation & P3_LOCK_ROTATION_X) w.x = 0.0f;
    if (b->lock_rotation & P3_LOCK_ROTATION_Y) w.y = 0.0f;
    if (b->lock_rotation & P3_LOCK_ROTATION_Z) w.z = 0.0f;
    return w;
}

static void update_derived(p3_body *b)
{
    b->orientation = p3_q_normalize(b->orientation);
    p3__shape_bounds(&b->shape, p3__shape_position(b), b->orientation, &b->aabb_min, &b->aabb_max);
    if (b->type == P3_DYNAMIC) {
        p3_mat3 r = p3_q_to_mat3(b->orientation);
        if (b->lock_rotation & P3_LOCK_ROTATION)
            b->inv_inertia_world = locked_inverse_inertia(&r, b->inertia_local, b->lock_rotation);
        else
            b->inv_inertia_world = p3_m3_rotate_diagonal(&r, b->inv_inertia_local);
    } else {
        memset(&b->inv_inertia_world, 0, sizeof b->inv_inertia_world);
    }
}

void p3_body_wake(p3_body *body)
{
    if (body->type == P3_STATIC) return;
    body->awake = 1;
    body->sleep_time = 0.0f;
}

/* the next step wakes the sleeping bodies that touch these bounds (and the body's present ones) */
static void mark_moved(p3_body *body, p3_vec3 min, p3_vec3 max)
{
    if (!body->moved) {
        body->moved = 1;
        body->moved_min = min;
        body->moved_max = max;
    }
    body->moved_min = p3_min(body->moved_min, p3_min(min, body->aabb_min));
    body->moved_max = p3_max(body->moved_max, p3_max(max, body->aabb_max));
}

void p3_body_set_transform(p3_body *body, p3_vec3 position, p3_quat orientation)
{
    p3_vec3 old_min = body->aabb_min, old_max = body->aabb_max;
    body->position = position;
    body->orientation = orientation;
    update_derived(body);
    p3_body_wake(body);
    if (body->type == P3_DYNAMIC) return;
    /* a static or kinematic body moved by hand: the next step wakes what touched it, where it was and where it is */
    mark_moved(body, old_min, old_max);
}

p3_vec3 p3_body_shape_position(const p3_body *body) { return p3__shape_position(body); }

void p3_body_set_filter(p3_body *body, uint32_t layer, uint32_t mask)
{
    body->layer = layer;
    body->mask = mask;
    p3_body_wake(body);
    mark_moved(body, body->aabb_min, body->aabb_max);
}

void p3_body_set_sensor(p3_body *body, int sensor)
{
    body->sensor = sensor != 0;
    p3_body_wake(body);
    mark_moved(body, body->aabb_min, body->aabb_max);
}

void p3_body_set_velocity(p3_body *body, p3_vec3 linear, p3_vec3 angular)
{
    if (body->type == P3_STATIC) return;
    body->linear_velocity = linear;
    body->angular_velocity = lock_angular(body, angular);
    p3_body_wake(body);
}

void p3_body_set_rotation_lock(p3_body *body, int lock_rotation)
{
    body->lock_rotation = lock_rotation & P3_LOCK_ROTATION;
    if (body->type != P3_DYNAMIC) return;
    body->angular_velocity = lock_angular(body, body->angular_velocity);
    update_derived(body);
    p3_body_wake(body);
}

void p3_body_apply_force(p3_body *body, p3_vec3 force, p3_vec3 world_point)
{
    if (body->type != P3_DYNAMIC) return;
    body->force = p3_add(body->force, force);
    body->torque = p3_add(body->torque, p3_cross(p3_sub(world_point, body->position), force));
    p3_body_wake(body);
}

void p3_body_apply_impulse(p3_body *body, p3_vec3 impulse, p3_vec3 world_point)
{
    if (body->type != P3_DYNAMIC) return;
    body->linear_velocity = p3_madd(body->linear_velocity, impulse, body->inv_mass);
    p3_vec3 t = p3_cross(p3_sub(world_point, body->position), impulse);
    body->angular_velocity = p3_add(body->angular_velocity, p3_m3_mul(&body->inv_inertia_world, t));
    p3_body_wake(body);
}

p3_vec3 p3_body_point_velocity(const p3_body *body, p3_vec3 world_point)
{
    return p3_add(body->linear_velocity, p3_cross(body->angular_velocity, p3_sub(world_point, body->position)));
}

p3_vec3 p3_body_to_world(const p3_body *body, p3_vec3 local_point)
{
    return p3_add(body->position, p3_rotate(body->orientation, local_point));
}

p3_vec3 p3_body_to_local(const p3_body *body, p3_vec3 world_point)
{
    return p3_unrotate(body->orientation, p3_sub(world_point, body->position));
}

/* ------------------------------------------------------------------------------------------------------------ */
/* world                                                                                                        */
/* ------------------------------------------------------------------------------------------------------------ */

p3_manifold *p3__manifold_push(p3_manifold_list *list)
{
    if (list->count == list->capacity) {
        int capacity = list->capacity ? list->capacity * 2 : 256;
        p3_manifold *items = (p3_manifold *)realloc(list->items, sizeof *items * (size_t)capacity);
        if (!items) return NULL;
        list->items = items;
        list->capacity = capacity;
    }
    return &list->items[list->count++];
}

p3_world *p3_world_create(const p3_world_def *def)
{
    p3_world_def d = def ? *def : p3_world_def_default();
    if (d.max_bodies <= 0) return NULL;
    if (d.substeps < 1) d.substeps = 1;
    if (d.velocity_iterations < 1) d.velocity_iterations = 1;
    p3_world *w = (p3_world *)calloc(1, sizeof *w);
    if (!w) return NULL;
    w->def = d;
    w->capacity = d.max_bodies;
    w->bodies = (p3_body *)calloc((size_t)w->capacity, sizeof *w->bodies);
    w->order = (sweep_entry *)malloc(sizeof *w->order * (size_t)w->capacity);
    w->scratch_capacity = SCRATCH_TRIANGLES;
    w->scratch = (int *)malloc(sizeof *w->scratch * (size_t)w->scratch_capacity);
    w->parent = (int *)malloc(sizeof *w->parent * (size_t)w->capacity);
    w->island_sleep = (float *)malloc(sizeof *w->island_sleep * (size_t)w->capacity);
    w->island_awake = (int *)malloc(sizeof *w->island_awake * (size_t)w->capacity);
    w->joint_capacity = d.max_joints > 0 ? d.max_joints : 0;
    w->joints = (p3_joint *)calloc((size_t)(w->joint_capacity > 0 ? w->joint_capacity : 1), sizeof *w->joints);
    w->vehicle_capacity = d.max_vehicles > 0 ? d.max_vehicles : 0;
    w->vehicles = (p3_vehicle *)calloc((size_t)(w->vehicle_capacity > 0 ? w->vehicle_capacity : 1), sizeof *w->vehicles);
    w->cloth_capacity = d.max_cloths > 0 ? d.max_cloths : 0;
    w->cloths = (p3_cloth *)calloc((size_t)(w->cloth_capacity > 0 ? w->cloth_capacity : 1), sizeof *w->cloths);
    w->seen = (p3__pose *)malloc(sizeof *w->seen * (size_t)w->capacity);
    w->seeing = (p3__pose *)malloc(sizeof *w->seeing * (size_t)w->capacity);
    w->lag = (p3__pose *)malloc(sizeof *w->lag * (size_t)w->capacity);
    if (!w->bodies || !w->order || !w->scratch || !w->parent || !w->island_sleep || !w->island_awake || !w->joints || !w->vehicles ||
        !w->cloths || !w->seen || !w->seeing || !w->lag) {
        p3_world_destroy(w);
        return NULL;
    }
    w->ground.type = P3_STATIC;
    w->ground.orientation = p3_q_identity();
    w->ground.index = -1;
    w->ground.joint_list = -1;
    return w;
}

void p3_world_destroy(p3_world *world)
{
    if (!world) return;
    free(world->bodies);
    free(world->order);
    free(world->scratch);
    free(world->pairs);
    free(world->manifolds.items);
    free(world->previous.items);
    free(world->hash);
    free(world->parent);
    free(world->island_sleep);
    free(world->island_awake);
    free(world->joints);
    free(world->vehicles);
    if (world->cloths)
        for (int i = 0; i < world->cloth_capacity; i++) p3__cloth_free(&world->cloths[i]);
    free(world->cloths);
    free(world->seen);
    free(world->seeing);
    free(world->lag);
    free(world);
}

static void see_body(p3_world *w, int index)
{
    w->seen[index].p = w->bodies[index].position;
    w->seen[index].q = w->bodies[index].orientation;
}

p3_body *p3_world_create_body(p3_world *world, const p3_body_def *def)
{
    float mass;
    p3_vec3 inertia;
    if (!unit_mass(&def->shape, &mass, &inertia)) return NULL;
    if (def->shape.type == P3_SHAPE_MESH && def->type == P3_DYNAMIC) return NULL;
    int slot = -1;
    for (int i = 0; i < world->capacity; i++)
        if (!world->bodies[i].in_use) { slot = i; break; }
    if (slot < 0) return NULL;

    p3_body *b = &world->bodies[slot];
    memset(b, 0, sizeof *b);
    b->type = def->type;
    b->shape = def->shape;
    b->position = def->position;
    b->orientation = def->orientation;
    b->friction = def->friction;
    b->restitution = def->restitution;
    b->linear_damping = def->linear_damping;
    b->angular_damping = def->angular_damping;
    b->rolling_resistance = def->rolling_resistance;
    b->gravity_scale = def->gravity_scale;
    b->lock_rotation = def->lock_rotation & P3_LOCK_ROTATION;
    b->can_sleep = def->can_sleep;
    b->layer = def->layer;
    b->mask = def->mask;
    b->sensor = def->sensor != 0;
    b->user = def->user;
    b->index = slot;
    b->in_use = 1;
    b->joint_list = -1;
    if (def->type == P3_DYNAMIC) {
        float density = def->density > 0.0f ? def->density : 1.0f;
        b->mass = mass * density;
        b->inv_mass = 1.0f / b->mass;
        b->inertia_local = p3_scale(inertia, density);
        b->inv_inertia_local = p3_v3(1.0f / b->inertia_local.x, 1.0f / b->inertia_local.y, 1.0f / b->inertia_local.z);
    }
    if (def->type != P3_STATIC) {
        b->linear_velocity = def->linear_velocity;
        b->angular_velocity = lock_angular(b, def->angular_velocity);
        b->awake = 1;
    }
    update_derived(b);
    see_body(world, slot);
    world->body_count++;
    return b;
}

static int bounds_touch(const p3_body *a, const p3_body *b, float margin)
{
    return a->aabb_min.x <= b->aabb_max.x + margin && a->aabb_max.x + margin >= b->aabb_min.x &&
           a->aabb_min.y <= b->aabb_max.y + margin && a->aabb_max.y + margin >= b->aabb_min.y &&
           a->aabb_min.z <= b->aabb_max.z + margin && a->aabb_max.z + margin >= b->aabb_min.z;
}

static int bounds_touch_cloth(p3_vec3 min, p3_vec3 max, const p3_cloth *c, float margin)
{
    return min.x <= c->aabb_max.x + margin && max.x + margin >= c->aabb_min.x && min.y <= c->aabb_max.y + margin &&
           max.y + margin >= c->aabb_min.y && min.z <= c->aabb_max.z + margin && max.z + margin >= c->aabb_min.z;
}

void p3_world_destroy_body(p3_world *world, p3_body *body)
{
    if (!body || !body->in_use) return;
    while (body->joint_list >= 0) p3_world_destroy_joint(world, &world->joints[body->joint_list]);
    for (int i = 0; i < world->vehicle_capacity; i++) {
        p3_vehicle *v = &world->vehicles[i];
        if (!v->in_use) continue;
        if (v->chassis == body) p3_world_destroy_vehicle(world, v);
        else p3__vehicle_forget(v, body);
    }
    for (int i = 0; i < world->cloth_capacity; i++) {
        p3_cloth *c = &world->cloths[i];
        if (!c->in_use) continue;
        p3__cloth_forget(c, body);
        if (bounds_touch_cloth(body->aabb_min, body->aabb_max, c, world->def.contact_margin)) p3_cloth_wake(c);
    }
    /* whatever rested on it must fall */
    for (int i = 0; i < world->capacity; i++) {
        p3_body *o = &world->bodies[i];
        if (o->in_use && o != body && o->type == P3_DYNAMIC && bounds_touch(o, body, world->def.contact_margin))
            p3_body_wake(o);
    }
    for (int i = 0; i < world->previous.count; i++) {
        p3_manifold *m = &world->previous.items[i];
        if (m->a == body || m->b == body) m->a = m->b = NULL;
    }
    /* the last step's contacts with it go; the others stay */
    int kept = 0;
    for (int i = 0; i < world->manifolds.count; i++) {
        const p3_manifold *m = &world->manifolds.items[i];
        if (m->a != body && m->b != body) world->manifolds.items[kept++] = *m;
    }
    world->manifolds.count = kept;
    body->in_use = 0;
    world->body_count--;
}

void p3_world_clear(p3_world *world)
{
    for (int i = 0; i < world->capacity; i++) world->bodies[i].in_use = 0;
    for (int i = 0; i < world->joint_capacity; i++) world->joints[i].in_use = 0;
    for (int i = 0; i < world->vehicle_capacity; i++) world->vehicles[i].in_use = 0;
    for (int i = 0; i < world->cloth_capacity; i++) p3__cloth_free(&world->cloths[i]);
    world->body_count = 0;
    world->joint_count = 0;
    world->vehicle_count = 0;
    world->cloth_count = 0;
    world->manifolds.count = 0;
    world->previous.count = 0;
}

int p3_world_body_capacity(const p3_world *world) { return world->capacity; }

p3_body *p3_world_body(p3_world *world, int index)
{
    if (index < 0 || index >= world->capacity || !world->bodies[index].in_use) return NULL;
    return &world->bodies[index];
}

const p3_manifold *p3_world_manifolds(const p3_world *world, int *count)
{
    *count = world->manifolds.count;
    return world->manifolds.items;
}

p3_world_stats p3_world_get_stats(const p3_world *world) { return world->stats; }

void p3_world_set_gravity(p3_world *world, p3_vec3 gravity)
{
    world->def.gravity = gravity;
    for (int i = 0; i < world->capacity; i++)
        if (world->bodies[i].in_use) p3_body_wake(&world->bodies[i]); /* a resting body must feel the change */
    for (int i = 0; i < world->cloth_capacity; i++)
        if (world->cloths[i].in_use) p3_cloth_wake(&world->cloths[i]);
}

p3_vec3 p3_world_gravity(const p3_world *world) { return world->def.gravity; }

void p3_world_set_center_of_mass(p3_world *world, p3_body *body, p3_vec3 com)
{
    if (!body || !body->in_use || body->type != P3_DYNAMIC) return;
    /* the new centre in the body's present frame: the shape's centre, then com from it */
    p3_vec3 shift = p3_add(body->shape.center, com);
    body->shape.center = p3_neg(com);
    if (shift.x == 0.0f && shift.y == 0.0f && shift.z == 0.0f) return;
    p3_vec3 position = p3_body_to_world(body, shift);
    body->linear_velocity = p3_body_point_velocity(body, position);
    body->position = position;
    /* everything held in the body's frame stays where it is on the body */
    for (int i = body->joint_list; i >= 0;) {
        p3_joint *j = &world->joints[i];
        if (j->b == body) j->local_anchor_b = p3_sub(j->local_anchor_b, shift);
        if (j->a == body) j->local_anchor_a = p3_sub(j->local_anchor_a, shift);
        i = j->b == body ? j->next_b : j->next_a;
    }
    for (int i = 0; i < world->vehicle_capacity; i++) {
        p3_vehicle *v = &world->vehicles[i];
        if (!v->in_use || v->chassis != body) continue;
        for (int k = 0; k < v->wheel_count; k++) v->wheels[k].position = p3_sub(v->wheels[k].position, shift);
    }
    for (int i = 0; i < world->manifolds.count; i++) { /* so the next step's contacts find them to warm start */
        p3_manifold *m = &world->manifolds.items[i];
        for (int k = 0; k < m->count; k++) {
            if (m->a == body) m->points[k].local_a = p3_sub(m->points[k].local_a, shift);
            if (m->b == body) m->points[k].local_b = p3_sub(m->points[k].local_b, shift);
        }
    }
    update_derived(body);
    p3_body_wake(body);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* joints (the solver is in p3dsr_joint.c)                                                                        */
/* ------------------------------------------------------------------------------------------------------------ */

p3_joint *p3_world_create_joint(p3_world *world, const p3_joint_def *def)
{
    p3_body *a = def->a, *b = def->b;
    if (!b || !b->in_use || a == b || (a && !a->in_use)) return NULL;
    if (b->type != P3_DYNAMIC && (!a || a->type != P3_DYNAMIC)) return NULL;
    if ((int)def->type < P3_JOINT_BALL || (int)def->type > P3_JOINT_DISTANCE) return NULL;
    p3_vec3 axis = def->axis;
    if (def->type == P3_JOINT_HINGE || def->type == P3_JOINT_SLIDER) {
        if (p3_len2(axis) < 1e-12f) return NULL;
        axis = p3_normalize(axis);
    }
    int slot = -1;
    for (int i = 0; i < world->joint_capacity; i++)
        if (!world->joints[i].in_use) { slot = i; break; }
    if (slot < 0) return NULL;

    const p3_body *aa = a ? a : &world->ground;
    p3_vec3 anchor_b = def->type == P3_JOINT_DISTANCE ? def->anchor_b : def->anchor;
    p3_joint *j = &world->joints[slot];
    memset(j, 0, sizeof *j);
    j->type = def->type;
    j->a = a;
    j->b = b;
    j->local_anchor_a = p3_body_to_local(aa, def->anchor);
    j->local_anchor_b = p3_body_to_local(b, anchor_b);
    j->local_axis_a = p3_unrotate(aa->orientation, axis);
    j->local_axis_b = p3_unrotate(b->orientation, axis);
    j->reference = p3_q_normalize(p3_q_mul(p3_q_conj(aa->orientation), b->orientation));
    j->enable_limit = def->enable_limit;
    j->lower = p3_minf(def->lower, def->upper);
    j->upper = p3_maxf(def->lower, def->upper);
    j->enable_motor = def->enable_motor;
    j->motor_speed = def->motor_speed;
    j->max_motor_force = p3_maxf(def->max_motor_force, 0.0f);
    j->length = def->length > 0.0f ? def->length : p3_len(p3_sub(anchor_b, def->anchor));
    j->spring_hz = p3_maxf(def->spring_hz, 0.0f);
    j->spring_damping = p3_maxf(def->spring_damping, 0.0f);
    j->collide_connected = def->collide_connected;
    j->user = def->user;
    j->index = slot;
    j->in_use = 1;
    j->next_b = b->joint_list;
    b->joint_list = slot;
    j->next_a = -1;
    if (a) {
        j->next_a = a->joint_list;
        a->joint_list = slot;
    }
    world->joint_count++;
    p3_joint_wake(j);
    return j;
}

static void unlink_joint(p3_world *w, p3_body *body, int index)
{
    int *link = &body->joint_list;
    while (*link >= 0) {
        p3_joint *o = &w->joints[*link];
        int *next = o->b == body ? &o->next_b : &o->next_a;
        if (*link == index) {
            *link = *next;
            return;
        }
        link = next;
    }
}

void p3_world_destroy_joint(p3_world *world, p3_joint *joint)
{
    if (!joint || !joint->in_use) return;
    p3_joint_wake(joint);
    if (joint->a) unlink_joint(world, joint->a, joint->index);
    unlink_joint(world, joint->b, joint->index);
    joint->in_use = 0;
    world->joint_count--;
}

int p3_world_joint_capacity(const p3_world *world) { return world->joint_capacity; }

p3_joint *p3_world_joint(p3_world *world, int index)
{
    if (index < 0 || index >= world->joint_capacity || !world->joints[index].in_use) return NULL;
    return &world->joints[index];
}

/* ------------------------------------------------------------------------------------------------------------ */
/* vehicles (the solver is in p3dsr_vehicle.c)                                                                    */
/* ------------------------------------------------------------------------------------------------------------ */

p3_vehicle *p3_world_create_vehicle(p3_world *world, const p3_vehicle_def *def)
{
    p3_body *c = def->chassis;
    if (!c || !c->in_use || c->type != P3_DYNAMIC) return NULL;
    if (def->wheel_count < 1 || def->wheel_count > P3_MAX_WHEELS) return NULL;
    for (int i = 0; i < def->wheel_count; i++)
        if (!(def->wheels[i].radius > 0.0f)) return NULL;
    if (p3_len2(def->up) < 1e-12f) return NULL;
    p3_vec3 up = p3_normalize(def->up);
    p3_vec3 forward = p3_madd(def->forward, up, -p3_dot(def->forward, up));
    if (p3_len2(forward) < 1e-12f) return NULL;
    int slot = -1;
    for (int i = 0; i < world->vehicle_capacity; i++)
        if (!world->vehicles[i].in_use) { slot = i; break; }
    if (slot < 0) return NULL;

    p3_vehicle *v = &world->vehicles[slot];
    memset(v, 0, sizeof *v);
    v->chassis = c;
    v->up = up;
    v->forward = p3_normalize(forward);
    v->wheel_count = def->wheel_count;
    for (int i = 0; i < def->wheel_count; i++) {
        const p3_wheel_def *wd = &def->wheels[i];
        p3_wheel *w = &v->wheels[i];
        w->position = wd->position;
        w->radius = wd->radius;
        w->rest_length = wd->rest_length;
        w->stiffness = wd->stiffness;
        w->damping = wd->damping;
        w->friction = wd->friction;
        w->cornering_stiffness = wd->cornering_stiffness;
        w->inertia = wd->inertia;
        w->suspension_length = p3_maxf(wd->rest_length, 0.0f);
    }
    v->user = def->user;
    v->index = slot;
    v->in_use = 1;
    world->vehicle_count++;
    p3_body_wake(c);
    return v;
}

void p3_world_destroy_vehicle(p3_world *world, p3_vehicle *vehicle)
{
    if (!vehicle || !vehicle->in_use) return;
    p3_body_wake(vehicle->chassis); /* it falls onto its chassis */
    vehicle->in_use = 0;
    world->vehicle_count--;
}

int p3_world_vehicle_capacity(const p3_world *world) { return world->vehicle_capacity; }

p3_vehicle *p3_world_vehicle(p3_world *world, int index)
{
    if (index < 0 || index >= world->vehicle_capacity || !world->vehicles[index].in_use) return NULL;
    return &world->vehicles[index];
}

static int vehicle_awake(const p3_vehicle *v) { return v->in_use && v->chassis->awake; }

/* ------------------------------------------------------------------------------------------------------------ */
/* cloth (the simulation is in p3dsr_cloth.c)                                                                     */
/* ------------------------------------------------------------------------------------------------------------ */

p3_cloth *p3_world_create_cloth(p3_world *world, const p3_cloth_def *def)
{
    int slot = -1;
    for (int i = 0; i < world->cloth_capacity; i++)
        if (!world->cloths[i].in_use) { slot = i; break; }
    if (slot < 0 || !p3__cloth_init(&world->cloths[slot], def)) return NULL;
    world->cloths[slot].index = slot;
    if (world->cloth_count++ == 0) /* nobody has been looking at the bodies */
        for (int i = 0; i < world->capacity; i++)
            if (world->bodies[i].in_use) see_body(world, i);
    return &world->cloths[slot];
}

void p3_world_destroy_cloth(p3_world *world, p3_cloth *cloth)
{
    if (!cloth || !cloth->in_use) return;
    for (int i = 0; i < world->capacity; i++) { /* what lay in it or hung from it falls */
        p3_body *b = &world->bodies[i];
        if (!b->in_use || b->type != P3_DYNAMIC || b->awake) continue;
        if (bounds_touch_cloth(b->aabb_min, b->aabb_max, cloth, world->def.contact_margin) || p3__cloth_attached(cloth, b))
            p3_body_wake(b);
    }
    p3__cloth_free(cloth);
    world->cloth_count--;
}

int p3_world_cloth_capacity(const p3_world *world) { return world->cloth_capacity; }

p3_cloth *p3_world_cloth(p3_world *world, int index)
{
    if (index < 0 || index >= world->cloth_capacity || !world->cloths[index].in_use) return NULL;
    return &world->cloths[index];
}

/* Before the step: how far each body is from where the cloths last saw it. Only p3_body_set_transform moves one between
   steps, a character driven by its animation for one. The cloths see that move spread over the whole step, instead of
   a jump in its first substep. */
static void begin_cloths(p3_world *w)
{
    if (!w->cloth_count) return;
    for (int i = 0; i < w->capacity; i++) {
        const p3_body *b = &w->bodies[i];
        if (!b->in_use) continue;
        w->lag[i].p = p3_sub(w->seen[i].p, b->position);
        w->lag[i].q = p3_q_identity();
        const p3_quat *s = &w->seen[i].q, *q = &b->orientation;
        if (s->x == q->x && s->y == q->y && s->z == q->z && s->w == q->w) continue;
        w->lag[i].q = p3_q_mul(*s, p3_q_conj(*q));
        if (w->lag[i].q.w < 0.0f) w->lag[i].q = p3_q(-w->lag[i].q.x, -w->lag[i].q.y, -w->lag[i].q.z, -w->lag[i].q.w);
    }
}

static void step_cloths(p3_world *w, float h, int substep)
{
    if (!w->cloth_count) return;
    float begin = (float)substep / (float)w->def.substeps, end = (float)(substep + 1) / (float)w->def.substeps;
    for (int i = 0; i < w->capacity; i++) {
        const p3_body *b = &w->bodies[i];
        if (!b->in_use) continue;
        float left = 1.0f - end;
        const p3_quat *l = &w->lag[i].q;
        w->seeing[i].p = p3_madd(b->position, w->lag[i].p, left);
        w->seeing[i].q = p3_q_normalize(p3_q_mul(p3_q(l->x * left, l->y * left, l->z * left, 1.0f + (l->w - 1.0f) * left),
                                                 b->orientation));
    }
    for (int i = 0; i < w->cloth_capacity; i++)
        if (w->cloths[i].in_use)
            p3__cloth_step(&w->cloths[i], &w->def, w->bodies, w->capacity, w->seen, w->seeing, h, begin, end);
    p3__pose *swap = w->seen;
    w->seen = w->seeing;
    w->seeing = swap;
}

static void finish_cloths(p3_world *w)
{
    if (!w->cloth_count) return;
    for (int i = 0; i < w->capacity; i++)
        if (w->bodies[i].in_use) see_body(w, i);
    for (int i = 0; i < w->cloth_capacity; i++)
        if (w->cloths[i].in_use) p3__cloth_finish(&w->cloths[i]);
}

/* a joint between them that keeps them from colliding */
static int joined(const p3_world *w, const p3_body *a, const p3_body *b)
{
    for (int i = a->joint_list; i >= 0;) {
        const p3_joint *j = &w->joints[i];
        if (!j->collide_connected && (j->a == b || j->b == b)) return 1;
        i = j->b == a ? j->next_b : j->next_a;
    }
    return 0;
}

static p3_body *joint_a(p3_world *w, p3_joint *j) { return j->a ? j->a : &w->ground; }

/* solved while either body is awake; islands make both sleep or wake together */
static int joint_awake(const p3_joint *j)
{
    return (j->b->type == P3_DYNAMIC && j->b->awake) || (j->a && j->a->type == P3_DYNAMIC && j->a->awake);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* broad phase                                                                                                  */
/* ------------------------------------------------------------------------------------------------------------ */

/* each entry carries its own key, so the comparison needs no global and worlds can step on several threads */
static int by_min_x(const void *x, const void *y)
{
    const sweep_entry *a = (const sweep_entry *)x, *b = (const sweep_entry *)y;
    return a->min_x < b->min_x ? -1 : a->min_x > b->min_x ? 1 : a->body - b->body;
}

static void add_pair(p3_world *w, int a, int b)
{
    if (w->pair_count == w->pair_capacity) {
        int capacity = w->pair_capacity ? w->pair_capacity * 2 : 256;
        pair *p = (pair *)realloc(w->pairs, sizeof *p * (size_t)capacity);
        if (!p) return;
        w->pairs = p;
        w->pair_capacity = capacity;
    }
    w->pairs[w->pair_count].a = a;
    w->pairs[w->pair_count].b = b;
    w->pair_count++;
}

/* the distance a body can cover in one substep, from its speed and how far its surface is from its centre */
static float speculative_distance(const p3_body *b, float h)
{
    if (b->type == P3_STATIC || (b->type == P3_DYNAMIC && !b->awake)) return 0.0f;
    float reach = 0.0f;
    switch (b->shape.type) {
    case P3_SHAPE_SPHERE: reach = b->shape.radius; break;
    case P3_SHAPE_CAPSULE: reach = b->shape.radius + b->shape.half_height; break;
    case P3_SHAPE_BOX: reach = p3_len(b->shape.half_extents); break;
    case P3_SHAPE_CYLINDER: reach = sqrtf(b->shape.radius * b->shape.radius + b->shape.half_height * b->shape.half_height); break;
    case P3_SHAPE_MESH: reach = p3_len(p3_sub(b->aabb_max, b->aabb_min)) * 0.5f; break;
    }
    if (b->shape.center.x != 0.0f || b->shape.center.y != 0.0f || b->shape.center.z != 0.0f) reach += p3_len(b->shape.center);
    return h * (p3_len(b->linear_velocity) + p3_len(b->angular_velocity) * reach);
}

/* each one's layer is in the other's mask */
static int filter_pass(const p3_body *a, const p3_body *b) { return (a->layer & b->mask) && (b->layer & a->mask); }

/* a sensor looks at what is kinematic or awake */
static int sensor_active(const p3_body *b) { return b->type == P3_KINEMATIC || (b->type == P3_DYNAMIC && b->awake); }

static void find_pairs(p3_world *w, float h)
{
    int n = 0;
    float most = 0.0f;
    for (int i = 0; i < w->capacity; i++) {
        p3_body *b = &w->bodies[i];
        if (!b->in_use) continue;
        w->order[n].min_x = b->aabb_min.x;
        w->order[n++].body = i;
        b->speculative = speculative_distance(b, h);
        if (b->speculative > most) most = b->speculative;
    }
    qsort(w->order, (size_t)n, sizeof *w->order, by_min_x);
    w->pair_count = 0;
    for (int i = 0; i < n; i++) {
        p3_body *a = &w->bodies[w->order[i].body];
        float reach = w->def.contact_margin + a->speculative + most;
        for (int j = i + 1; j < n; j++) {
            p3_body *b = &w->bodies[w->order[j].body];
            if (b->aabb_min.x > a->aabb_max.x + reach) break;
            if (!filter_pass(a, b)) continue;
            if (a->sensor || b->sensor) {
                if (!sensor_active(a) && !sensor_active(b)) continue;
            } else {
                if (a->type != P3_DYNAMIC && b->type != P3_DYNAMIC) continue;
                if (!p3__moving(a) && !p3__moving(b)) continue;
            }
            if (!bounds_touch(a, b, w->def.contact_margin + a->speculative + b->speculative)) continue;
            if (a->joint_list >= 0 && b->joint_list >= 0 && joined(w, a, b)) continue;
            if (a->shape.type <= b->shape.type) add_pair(w, a->index, b->index);
            else add_pair(w, b->index, a->index);
        }
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* contact persistence: impulses carried over from the last step warm start the solver                          */
/* ------------------------------------------------------------------------------------------------------------ */

static unsigned key_hash(int a, int b, int sub)
{
    unsigned h = (unsigned)a * 73856093u ^ (unsigned)b * 19349663u ^ (unsigned)sub * 83492791u;
    return h ^ (h >> 15);
}

static void build_hash(p3_world *w)
{
    int need = 16;
    while (need < w->previous.count * 2) need *= 2;
    if (need > w->hash_capacity) {
        int *h = (int *)realloc(w->hash, sizeof *h * (size_t)need);
        if (!h) { w->previous.count = 0; return; }
        w->hash = h;
        w->hash_capacity = need;
    }
    for (int i = 0; i < w->hash_capacity; i++) w->hash[i] = -1;
    unsigned mask = (unsigned)w->hash_capacity - 1;
    for (int i = 0; i < w->previous.count; i++) {
        const p3_manifold *m = &w->previous.items[i];
        if (!m->a) continue;
        unsigned k = key_hash(m->a->index, m->b->index, m->sub) & mask;
        while (w->hash[k] >= 0) k = (k + 1) & mask;
        w->hash[k] = i;
    }
}

static const p3_manifold *find_previous(const p3_world *w, const p3_manifold *m)
{
    if (!w->hash_capacity || !w->previous.count) return NULL;
    unsigned mask = (unsigned)w->hash_capacity - 1;
    unsigned k = key_hash(m->a->index, m->b->index, m->sub) & mask;
    while (w->hash[k] >= 0) {
        const p3_manifold *o = &w->previous.items[w->hash[k]];
        if (o->a == m->a && o->b == m->b && o->sub == m->sub) return o;
        k = (k + 1) & mask;
    }
    return NULL;
}

static void warm_start_from(p3_manifold *m, const p3_manifold *old)
{
    const float match = 0.02f * 0.02f;
    for (int i = 0; i < m->count; i++) {
        p3_contact *c = &m->points[i];
        for (int j = 0; j < old->count; j++) {
            const p3_contact *o = &old->points[j];
            if (p3_len2(p3_sub(c->local_a, o->local_a)) < match && p3_len2(p3_sub(c->local_b, o->local_b)) < match) {
                c->normal_impulse = o->normal_impulse;
                /* friction as a world vector, re-projected onto this step's tangents */
                p3_vec3 f = p3_add(p3_scale(old->tangent[0], o->tangent_impulse[0]), p3_scale(old->tangent[1], o->tangent_impulse[1]));
                c->tangent_impulse[0] = p3_dot(f, m->tangent[0]);
                c->tangent_impulse[1] = p3_dot(f, m->tangent[1]);
                break;
            }
        }
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* islands                                                                                                      */
/* ------------------------------------------------------------------------------------------------------------ */

static int find_root(int *parent, int i)
{
    while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    return i;
}

static void build_islands(p3_world *w)
{
    for (int i = 0; i < w->capacity; i++) w->parent[i] = i;
    for (int i = 0; i < w->manifolds.count; i++) {
        const p3_manifold *m = &w->manifolds.items[i];
        if (m->sensor || m->a->type != P3_DYNAMIC || m->b->type != P3_DYNAMIC) continue;
        int ra = find_root(w->parent, m->a->index), rb = find_root(w->parent, m->b->index);
        if (ra != rb) w->parent[ra] = rb;
    }
    for (int i = 0; i < w->joint_capacity; i++) {
        const p3_joint *j = &w->joints[i];
        if (!j->in_use || !j->a || j->a->type != P3_DYNAMIC || j->b->type != P3_DYNAMIC) continue;
        int ra = find_root(w->parent, j->a->index), rb = find_root(w->parent, j->b->index);
        if (ra != rb) w->parent[ra] = rb;
    }
    for (int i = 0; i < w->vehicle_capacity; i++) {
        const p3_vehicle *v = &w->vehicles[i];
        if (!v->in_use) continue;
        for (int k = 0; k < v->wheel_count; k++) {
            const p3_body *g = v->wheels[k].contact ? v->wheels[k].ground : NULL;
            if (!g || g->type != P3_DYNAMIC) continue;
            int ra = find_root(w->parent, v->chassis->index), rb = find_root(w->parent, g->index);
            if (ra != rb) w->parent[ra] = rb;
        }
    }
    for (int i = 0; i < w->capacity; i++) {
        p3_body *b = &w->bodies[i];
        b->island = b->in_use ? find_root(w->parent, i) : -1;
    }
}

/* a sleeping body touched by something awake (or a moving kinematic body) wakes up with its whole island */
static void wake_islands(p3_world *w)
{
    for (int i = 0; i < w->capacity; i++) w->island_awake[i] = 0;
    for (int i = 0; i < w->capacity; i++) {
        const p3_body *b = &w->bodies[i];
        if (b->in_use && b->type == P3_DYNAMIC && b->awake) w->island_awake[b->island] = 1;
    }
    for (int i = 0; i < w->manifolds.count; i++) {
        const p3_manifold *m = &w->manifolds.items[i];
        if (m->sensor) continue;
        const p3_body *k = m->a->type == P3_KINEMATIC ? m->a : m->b->type == P3_KINEMATIC ? m->b : NULL;
        const p3_body *d = k == m->a ? m->b : m->a;
        if (k && d->type == P3_DYNAMIC && p3__moving(k)) w->island_awake[d->island] = 2;
    }
    for (int i = 0; i < w->joint_capacity; i++) {
        const p3_joint *j = &w->joints[i];
        if (!j->in_use || !j->a) continue;
        const p3_body *k = j->a->type == P3_KINEMATIC ? j->a : j->b->type == P3_KINEMATIC ? j->b : NULL;
        const p3_body *d = k == j->a ? j->b : j->a;
        if (k && d->type == P3_DYNAMIC && p3__moving(k)) w->island_awake[d->island] = 2;
    }
    for (int i = 0; i < w->vehicle_capacity; i++) {
        p3_vehicle *v = &w->vehicles[i];
        if (!v->in_use) continue;
        for (int k = 0; k < v->wheel_count; k++) {
            p3_wheel *wh = &v->wheels[k];
            float input[3] = { wh->steering, wh->drive_torque, wh->brake_torque };
            if (memcmp(input, wh->last_input, sizeof input) && !w->island_awake[v->chassis->island])
                w->island_awake[v->chassis->island] = 1; /* the inputs changed */
            memcpy(wh->last_input, input, sizeof input);
            if (wh->drive_torque != 0.0f) w->island_awake[v->chassis->island] = 2; /* driven: stays awake */
            if (wh->contact && wh->ground->type == P3_KINEMATIC && p3__moving(wh->ground))
                w->island_awake[v->chassis->island] = 2;
        }
    }
    for (int i = 0; i < w->capacity; i++) {
        p3_body *b = &w->bodies[i];
        if (!b->in_use || b->type != P3_DYNAMIC) continue;
        int state = w->island_awake[b->island];
        if (state && !b->awake) p3_body_wake(b);
        if (state == 2) b->sleep_time = 0.0f; /* carried by a moving kinematic body: stays awake */
    }
}

static void sleep_islands(p3_world *w)
{
    for (int i = 0; i < w->capacity; i++) w->island_sleep[i] = FLT_MAX;
    for (int i = 0; i < w->capacity; i++) {
        const p3_body *b = &w->bodies[i];
        if (!b->in_use || b->type != P3_DYNAMIC) continue;
        float s = b->can_sleep ? b->sleep_time : 0.0f;
        if (s < w->island_sleep[b->island]) w->island_sleep[b->island] = s;
    }
    for (int i = 0; i < w->capacity; i++) {
        p3_body *b = &w->bodies[i];
        if (!b->in_use || b->type != P3_DYNAMIC || !b->awake) continue;
        if (w->island_sleep[b->island] >= w->def.time_to_sleep) {
            b->awake = 0;
            b->linear_velocity = b->angular_velocity = p3_v3_zero();
        }
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* solver                                                                                                       */
/* ------------------------------------------------------------------------------------------------------------ */

static void prepare_contacts(p3_world *w, float h)
{
    const p3_world_def *d = &w->def;
    for (int i = 0; i < w->manifolds.count; i++) {
        p3_manifold *m = &w->manifolds.items[i];
        p3_body *a = m->a, *b = m->b;
        if (m->sensor) continue;
        for (int k = 0; k < m->count; k++) {
            p3_contact *c = &m->points[k];
            c->ra = p3_sub(c->point, a->position);
            c->rb = p3_sub(c->point, b->position);
            c->normal_mass = p3__effective_mass(a, b, c->ra, c->rb, m->normal);
            c->tangent_mass[0] = p3__effective_mass(a, b, c->ra, c->rb, m->tangent[0]);
            c->tangent_mass[1] = p3__effective_mass(a, b, c->ra, c->rb, m->tangent[1]);
            if (c->depth > 0.0f)
                c->bias = p3_minf(d->baumgarte / h * p3_maxf(c->depth - d->linear_slop, 0.0f), d->max_correction_velocity);
            else
                c->bias = c->depth / h; /* speculative: may close the gap, no more */
            float vn = p3_dot(p3__relative_velocity(a, b, c->ra, c->rb), m->normal);
            c->restitution_bias = 0.0f;
            if (vn < -d->restitution_threshold && c->depth - vn * h >= 0.0f) c->restitution_bias = -m->restitution * vn;
            /* warm start */
            p3_vec3 p = p3_add(p3_scale(m->normal, c->normal_impulse),
                               p3_add(p3_scale(m->tangent[0], c->tangent_impulse[0]), p3_scale(m->tangent[1], c->tangent_impulse[1])));
            p3__apply(a, b, c->ra, c->rb, p);
        }
    }
}

/* use_bias 0 is the relax pass after the positions have moved: it takes the push-out velocity back out (pushing
   apart overlapping bodies must not leave them flying apart), but keeps bounces and the speculative limits */
static void solve_contacts(p3_world *w, int use_bias)
{
    for (int i = 0; i < w->manifolds.count; i++) {
        p3_manifold *m = &w->manifolds.items[i];
        p3_body *a = m->a, *b = m->b;
        if (m->sensor) continue;
        if (m->rolling_resistance > 0.0f && m->rolling_radius > 0.0f) {
            /* an angular impulse against the relative spin, up to resistance * radius * contact force */
            p3_vec3 wr = p3_sub(b->angular_velocity, a->angular_velocity);
            float speed = p3_len(wr);
            if (speed > 1e-9f) {
                p3_vec3 dir = p3_scale(wr, 1.0f / speed);
                float k = p3_dot(dir, p3_m3_mul(&a->inv_inertia_world, dir)) + p3_dot(dir, p3_m3_mul(&b->inv_inertia_world, dir));
                if (k > 0.0f) {
                    float normal = 0.0f;
                    for (int p = 0; p < m->count; p++) normal += m->points[p].normal_impulse;
                    float limit = m->rolling_resistance * m->rolling_radius * normal;
                    p3_vec3 total = p3_madd(m->rolling_impulse, dir, -speed / k);
                    float l = p3_len(total);
                    if (l > limit) total = p3_scale(total, limit / l);
                    p3_vec3 delta = p3_sub(total, m->rolling_impulse);
                    m->rolling_impulse = total;
                    a->angular_velocity = p3_sub(a->angular_velocity, p3_m3_mul(&a->inv_inertia_world, delta));
                    b->angular_velocity = p3_add(b->angular_velocity, p3_m3_mul(&b->inv_inertia_world, delta));
                }
            }
        }
        for (int k = 0; k < m->count; k++) {
            p3_contact *c = &m->points[k];
            /* friction inside a circular cone */
            p3_vec3 dv = p3__relative_velocity(a, b, c->ra, c->rb);
            float j0 = c->tangent_impulse[0] - c->tangent_mass[0] * p3_dot(dv, m->tangent[0]);
            float j1 = c->tangent_impulse[1] - c->tangent_mass[1] * p3_dot(dv, m->tangent[1]);
            float limit = m->friction * c->normal_impulse, l2 = j0 * j0 + j1 * j1;
            if (l2 > limit * limit) {
                float s = l2 > 0.0f ? limit / sqrtf(l2) : 0.0f;
                j0 *= s;
                j1 *= s;
            }
            p3_vec3 p = p3_add(p3_scale(m->tangent[0], j0 - c->tangent_impulse[0]), p3_scale(m->tangent[1], j1 - c->tangent_impulse[1]));
            c->tangent_impulse[0] = j0;
            c->tangent_impulse[1] = j1;
            p3__apply(a, b, c->ra, c->rb, p);

            /* non-penetration */
            dv = p3__relative_velocity(a, b, c->ra, c->rb);
            float vn = p3_dot(dv, m->normal);
            float bias = use_bias || c->depth <= 0.0f ? c->bias : 0.0f;
            float target = c->restitution_bias > 0.0f ? p3_maxf(bias, c->restitution_bias) : bias;
            float jn = p3_maxf(c->normal_impulse - c->normal_mass * (vn - target), 0.0f);
            p3__apply(a, b, c->ra, c->rb, p3_scale(m->normal, jn - c->normal_impulse));
            c->normal_impulse = jn;
        }
    }
}

static void solve_joints(p3_world *w)
{
    for (int i = 0; i < w->joint_capacity; i++) {
        p3_joint *j = &w->joints[i];
        if (j->in_use && joint_awake(j)) p3__joint_solve(j, joint_a(w, j), j->b);
    }
}

static void solve_vehicles(p3_world *w, int use_bias)
{
    for (int i = 0; i < w->vehicle_capacity; i++)
        if (vehicle_awake(&w->vehicles[i])) p3__vehicle_solve(&w->vehicles[i], use_bias);
}

/* what the velocities left of the joints' errors is taken out of the positions */
static void correct_joints(p3_world *w)
{
    if (!w->joint_count) return;
    for (int it = 0; it < w->def.joint_iterations; it++)
        for (int i = 0; i < w->joint_capacity; i++) {
            p3_joint *j = &w->joints[i];
            if (j->in_use && joint_awake(j)) p3__joint_correct(j, joint_a(w, j), j->b);
        }
    for (int i = 0; i < w->capacity; i++) {
        p3_body *b = &w->bodies[i];
        if (b->in_use && b->type == P3_DYNAMIC && b->awake && b->joint_list >= 0) update_derived(b);
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* the step                                                                                                     */
/* ------------------------------------------------------------------------------------------------------------ */

static void substep(p3_world *w, float h, int index)
{
    const p3_world_def *d = &w->def;

    /* 1. forces */
    for (int i = 0; i < w->capacity; i++) {
        p3_body *b = &w->bodies[i];
        if (!b->in_use || b->type != P3_DYNAMIC || !b->awake) continue;
        p3_vec3 acc = p3_madd(p3_scale(d->gravity, b->gravity_scale), b->force, b->inv_mass);
        b->linear_velocity = p3_madd(b->linear_velocity, acc, h);
        b->angular_velocity = p3_madd(b->angular_velocity, p3_m3_mul(&b->inv_inertia_world, b->torque), h);
        b->linear_velocity = p3_scale(b->linear_velocity, 1.0f / (1.0f + h * b->linear_damping));
        b->angular_velocity = p3_scale(b->angular_velocity, 1.0f / (1.0f + h * b->angular_damping));
        b->angular_velocity = lock_angular(b, b->angular_velocity); /* a value written straight into the field */
    }

    /* 2. pairs and contacts */
    find_pairs(w, h);
    p3_manifold_list swap = w->previous;
    w->previous = w->manifolds;
    w->manifolds = swap;
    w->manifolds.count = 0;
    build_hash(w);
    for (int i = 0; i < w->pair_count; i++) {
        p3_body *a = &w->bodies[w->pairs[i].a], *b = &w->bodies[w->pairs[i].b];
        int first = w->manifolds.count;
        float margin = d->contact_margin + a->speculative + b->speculative;
        p3__collide(a, b, margin, &w->manifolds, &w->scratch, &w->scratch_capacity);
        if (a->sensor || b->sensor) {
            /* a sensor keeps the manifolds that overlap, and nothing is solved */
            int kept = first;
            for (int k = first; k < w->manifolds.count; k++) {
                p3_manifold *m = &w->manifolds.items[k];
                int overlap = 0;
                for (int p = 0; p < m->count; p++) overlap |= m->points[p].depth >= 0.0f;
                if (!overlap) continue;
                m->sensor = 1;
                w->manifolds.items[kept++] = *m;
            }
            w->manifolds.count = kept;
            continue;
        }
        for (int k = first; k < w->manifolds.count; k++) {
            p3_manifold *m = &w->manifolds.items[k];
            m->friction = sqrtf(p3_maxf(a->friction, 0.0f) * p3_maxf(b->friction, 0.0f));
            m->restitution = p3_maxf(a->restitution, b->restitution);
            p3_basis(m->normal, &m->tangent[0], &m->tangent[1]);
            /* rolling resistance needs something that rolls: the round shape's radius (a has the lower type) */
            m->rolling_resistance = p3_maxf(a->rolling_resistance, b->rolling_resistance);
            m->rolling_radius = a->shape.type <= P3_SHAPE_CAPSULE || a->shape.type == P3_SHAPE_CYLINDER ? a->shape.radius
                                : b->shape.type == P3_SHAPE_CYLINDER ? b->shape.radius : 0.0f;
            m->rolling_impulse = p3_v3_zero();
            const p3_manifold *old = find_previous(w, m);
            if (old) warm_start_from(m, old);
        }
    }

    /* the wheels look for the ground (a sleeping vehicle keeps what it stood on, for its island) */
    for (int i = 0; i < w->vehicle_capacity; i++)
        if (vehicle_awake(&w->vehicles[i])) p3__vehicle_sense(w, &w->vehicles[i]);

    /* 3. islands wake together */
    build_islands(w);
    wake_islands(w);

    /* 4. velocities: joints first, so the contacts have the last word against overlapping */
    prepare_contacts(w, h);
    for (int i = 0; i < w->joint_capacity; i++) {
        p3_joint *j = &w->joints[i];
        if (j->in_use && joint_awake(j)) p3__joint_prepare(j, joint_a(w, j), j->b, h);
    }
    for (int i = 0; i < w->vehicle_capacity; i++)
        if (vehicle_awake(&w->vehicles[i])) p3__vehicle_prepare(&w->vehicles[i], h, d);
    for (int it = 0; it < d->velocity_iterations; it++) {
        solve_joints(w);
        solve_vehicles(w, 1);
        solve_contacts(w, 1);
    }

    /* 5. positions */
    for (int i = 0; i < w->capacity; i++) {
        p3_body *b = &w->bodies[i];
        if (!b->in_use || b->type == P3_STATIC) continue;
        if (b->type == P3_DYNAMIC && !b->awake) continue;
        float v2 = p3_len2(b->linear_velocity), w2 = p3_len2(b->angular_velocity);
        if (v2 > MAX_LINEAR_SPEED * MAX_LINEAR_SPEED)
            b->linear_velocity = p3_scale(b->linear_velocity, MAX_LINEAR_SPEED / sqrtf(v2));
        if (w2 > MAX_ANGULAR_SPEED * MAX_ANGULAR_SPEED)
            b->angular_velocity = p3_scale(b->angular_velocity, MAX_ANGULAR_SPEED / sqrtf(w2));
        b->position = p3_madd(b->position, b->linear_velocity, h);
        b->orientation = p3_q_integrate(b->orientation, b->angular_velocity, h);
        update_derived(b);
    }
    correct_joints(w);

    /* 6. relax: velocities without the position correction */
    for (int it = 0; it < d->relax_iterations; it++) {
        solve_joints(w);
        solve_vehicles(w, 0);
        solve_contacts(w, 0);
    }
    for (int i = 0; i < w->joint_capacity; i++) {
        p3_joint *j = &w->joints[i];
        if (j->in_use && joint_awake(j)) p3__joint_finish(j);
    }
    for (int i = 0; i < w->vehicle_capacity; i++)
        if (vehicle_awake(&w->vehicles[i])) p3__vehicle_finish(&w->vehicles[i]);

    for (int i = 0; i < w->capacity; i++) {
        p3_body *b = &w->bodies[i];
        if (!b->in_use) continue;
        if (b->type == P3_DYNAMIC && b->awake) {
            int still = p3_len2(b->linear_velocity) < d->sleep_linear * d->sleep_linear &&
                        p3_len2(b->angular_velocity) < d->sleep_angular * d->sleep_angular;
            b->sleep_time = still ? b->sleep_time + h : 0.0f;
        }
    }

    /* 7. the cloths follow the bodies; what they push them with counts from the next substep on */
    step_cloths(w, h, index);

    /* 8. islands fall asleep together */
    sleep_islands(w);
    for (int i = 0; i < w->vehicle_capacity; i++) {
        p3_vehicle *v = &w->vehicles[i];
        if (!v->in_use || v->chassis->awake) continue;
        for (int k = 0; k < v->wheel_count; k++) v->wheels[k].spin = 0.0f;
    }
}

/* for p3_world_stats.step_ms only: timespec_get where there is C11 (or MSVC), the POSIX clock in C99, else clock() */
static double seconds_now(void)
{
#if defined(TIME_UTC) && (defined(_MSC_VER) || (defined(__STDC_VERSION__) && __STDC_VERSION__ >= 201112L))
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
#elif defined(CLOCK_MONOTONIC)
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
#else
    return (double)clock() / (double)CLOCKS_PER_SEC;
#endif
}

/* bodies resting on or against a static or kinematic body that p3_body_set_transform moved */
static void wake_around_moved(p3_world *w)
{
    float margin = w->def.contact_margin;
    for (int i = 0; i < w->capacity; i++) {
        p3_body *m = &w->bodies[i];
        if (!m->in_use || !m->moved) continue;
        m->moved = 0;
        for (int j = 0; j < w->cloth_capacity; j++) {
            p3_cloth *c = &w->cloths[j];
            if (c->in_use && !c->awake &&
                (bounds_touch_cloth(m->moved_min, m->moved_max, c, margin) || p3__cloth_attached(c, m)))
                p3_cloth_wake(c);
        }
        for (int j = 0; j < w->capacity; j++) {
            p3_body *o = &w->bodies[j];
            if (!o->in_use || o->type != P3_DYNAMIC || o->awake) continue;
            if (o->aabb_min.x <= m->moved_max.x + margin && o->aabb_max.x + margin >= m->moved_min.x &&
                o->aabb_min.y <= m->moved_max.y + margin && o->aabb_max.y + margin >= m->moved_min.y &&
                o->aabb_min.z <= m->moved_max.z + margin && o->aabb_max.z + margin >= m->moved_min.z)
                p3_body_wake(o);
        }
    }
}

void p3_world_step(p3_world *world, float dt)
{
    if (dt <= 0.0f) return;
    double begin = seconds_now();
    float h = dt / (float)world->def.substeps;
    begin_cloths(world);
    wake_around_moved(world);
    for (int s = 0; s < world->def.substeps; s++) substep(world, h, s);
    finish_cloths(world);
    for (int i = 0; i < world->capacity; i++) {
        p3_body *b = &world->bodies[i];
        b->force = b->torque = p3_v3_zero();
    }

    p3_world_stats *st = &world->stats;
    st->bodies = world->body_count;
    st->awake_bodies = 0;
    for (int i = 0; i < world->capacity; i++)
        if (world->bodies[i].in_use && world->bodies[i].type == P3_DYNAMIC && world->bodies[i].awake) st->awake_bodies++;
    st->joints = world->joint_count;
    st->vehicles = world->vehicle_count;
    st->cloths = world->cloth_count;
    st->awake_cloths = 0;
    for (int i = 0; i < world->cloth_capacity; i++)
        if (world->cloths[i].in_use && world->cloths[i].awake) st->awake_cloths++;
    st->pairs = world->pair_count;
    st->manifolds = world->manifolds.count;
    st->contacts = 0;
    for (int i = 0; i < world->manifolds.count; i++) st->contacts += world->manifolds.items[i].count;
    st->step_ms = (seconds_now() - begin) * 1000.0;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* ray casts                                                                                                    */
/* ------------------------------------------------------------------------------------------------------------ */

/* smallest t >= 0 with |o + d t - c| = r (o outside the sphere) */
static int ray_sphere(p3_vec3 o, p3_vec3 d, p3_vec3 c, float r, float *t)
{
    p3_vec3 m = p3_sub(o, c);
    float a = p3_dot(d, d), b = p3_dot(m, d), cc = p3_dot(m, m) - r * r;
    if (cc > 0.0f && b > 0.0f) return 0;
    float disc = b * b - a * cc;
    if (disc < 0.0f || a <= 0.0f) return 0;
    float s = (-b - sqrtf(disc)) / a;
    if (s < 0.0f) return 0; /* starts inside */
    *t = s;
    return 1;
}

int p3_body_raycast(const p3_body *body, p3_vec3 origin, p3_vec3 direction, float max_distance, p3_raycast_hit *hit)
{
    p3_vec3 o = p3_unrotate(body->orientation, p3_sub(origin, p3__shape_position(body)));
    p3_vec3 d = p3_unrotate(body->orientation, direction);
    float t = FLT_MAX;
    p3_vec3 n = p3_v3(0.0f, 1.0f, 0.0f);
    int triangle = -1, found = 0;
    const p3_shape *s = &body->shape;
    switch (s->type) {
    case P3_SHAPE_SPHERE:
        if (ray_sphere(o, d, p3_v3_zero(), s->radius, &t)) { found = 1; n = p3_madd(o, d, t); }
        break;
    case P3_SHAPE_CAPSULE: {
        float hh = s->half_height, r = s->radius, tc;
        for (int k = 0; k < 2; k++) {
            p3_vec3 c = p3_v3(0.0f, k ? hh : -hh, 0.0f);
            if (ray_sphere(o, d, c, r, &tc) && tc < t) { t = tc; found = 1; n = p3_sub(p3_madd(o, d, tc), c); }
        }
        /* the side: an infinite cylinder around Y, cut to the core's length */
        float a = d.x * d.x + d.z * d.z, b = o.x * d.x + o.z * d.z, c = o.x * o.x + o.z * o.z - r * r;
        if (a > 1e-12f) {
            float disc = b * b - a * c;
            if (disc >= 0.0f) {
                tc = (-b - sqrtf(disc)) / a;
                float y = o.y + d.y * tc;
                if (tc >= 0.0f && tc < t && y >= -hh && y <= hh) {
                    t = tc;
                    found = 1;
                    n = p3_v3(o.x + d.x * tc, 0.0f, o.z + d.z * tc);
                }
            }
        }
        break;
    }
    case P3_SHAPE_BOX: {
        float t0 = 0.0f, t1 = FLT_MAX;
        int axis = -1;
        float sign = 1.0f;
        for (int k = 0; k < 3; k++) {
            float ok = p3_comp(o, k), dk = p3_comp(d, k), hk = p3_comp(s->half_extents, k);
            if (fabsf(dk) < 1e-12f) {
                if (ok < -hk || ok > hk) { t0 = 1.0f; t1 = 0.0f; break; }
                continue;
            }
            float n0 = (-hk - ok) / dk, f0 = (hk - ok) / dk, sg = -1.0f;
            if (n0 > f0) { float tmp = n0; n0 = f0; f0 = tmp; sg = 1.0f; }
            if (n0 > t0) { t0 = n0; axis = k; sign = sg; }
            if (f0 < t1) t1 = f0;
        }
        if (t0 <= t1 && axis >= 0) {
            t = t0;
            found = 1;
            n = p3_v3(axis == 0 ? sign : 0.0f, axis == 1 ? sign : 0.0f, axis == 2 ? sign : 0.0f);
        }
        break;
    }
    case P3_SHAPE_CYLINDER: {
        float hh = s->half_height, r = s->radius, tc;
        /* the flat ends, entered from outside */
        if (fabsf(d.y) > 1e-12f) {
            for (int k = 0; k < 2; k++) {
                float y = k ? hh : -hh;
                if (k ? o.y < hh : o.y > -hh) continue;
                tc = (y - o.y) / d.y;
                float x = o.x + d.x * tc, z = o.z + d.z * tc;
                if (tc >= 0.0f && tc < t && x * x + z * z <= r * r) { t = tc; found = 1; n = p3_v3(0.0f, k ? 1.0f : -1.0f, 0.0f); }
            }
        }
        /* the side, as the capsule's */
        float a = d.x * d.x + d.z * d.z, b = o.x * d.x + o.z * d.z, c = o.x * o.x + o.z * o.z - r * r;
        if (a > 1e-12f && c >= 0.0f) {
            float disc = b * b - a * c;
            if (disc >= 0.0f) {
                tc = (-b - sqrtf(disc)) / a;
                float y = o.y + d.y * tc;
                if (tc >= 0.0f && tc < t && y >= -hh && y <= hh) {
                    t = tc;
                    found = 1;
                    n = p3_v3(o.x + d.x * tc, 0.0f, o.z + d.z * tc);
                }
            }
        }
        break;
    }
    case P3_SHAPE_MESH:
        found = p3__mesh_raycast(s->mesh, o, d, max_distance, &t, &triangle, &n);
        break;
    }
    if (!found || t > max_distance) return 0;
    hit->body = (p3_body *)body;
    hit->distance = t;
    hit->point = p3_madd(origin, direction, t);
    hit->normal = p3_normalize(p3_rotate(body->orientation, n));
    hit->triangle = triangle;
    return 1;
}

int p3__world_raycast(p3_world *world, p3_vec3 origin, p3_vec3 direction, float max_distance, const p3_body *ignore,
                      uint32_t mask, uint32_t layer, p3_raycast_hit *hit)
{
    int found = 0;
    float best = max_distance;
    p3_vec3 inv = p3_v3(direction.x != 0.0f ? 1.0f / direction.x : 1e30f, direction.y != 0.0f ? 1.0f / direction.y : 1e30f,
                        direction.z != 0.0f ? 1.0f / direction.z : 1e30f);
    for (int i = 0; i < world->capacity; i++) {
        const p3_body *b = &world->bodies[i];
        if (!b->in_use || b == ignore || b->sensor) continue;
        if (!(b->layer & mask) || (layer && !(b->mask & layer))) continue;
        /* bounds first */
        float t0 = 0.0f, t1 = best;
        int miss = 0;
        for (int k = 0; k < 3 && !miss; k++) {
            float ok = p3_comp(origin, k), ik = p3_comp(inv, k);
            float n = (p3_comp(b->aabb_min, k) - ok) * ik, f = (p3_comp(b->aabb_max, k) - ok) * ik;
            if (n > f) { float s = n; n = f; f = s; }
            if (n > t0) t0 = n;
            if (f < t1) t1 = f;
            miss = t0 > t1;
        }
        if (miss) continue;
        p3_raycast_hit h;
        if (p3_body_raycast(b, origin, direction, best, &h) && h.distance <= best) {
            best = h.distance;
            *hit = h;
            found = 1;
        }
    }
    return found;
}

int p3_world_raycast(p3_world *world, p3_vec3 origin, p3_vec3 direction, float max_distance, const p3_body *ignore,
                     p3_raycast_hit *hit)
{
    return p3__world_raycast(world, origin, direction, max_distance, ignore, P3_ALL_LAYERS, 0, hit);
}

int p3_world_raycast_mask(p3_world *world, p3_vec3 origin, p3_vec3 direction, float max_distance, const p3_body *ignore,
                          uint32_t mask, p3_raycast_hit *hit)
{
    return p3__world_raycast(world, origin, direction, max_distance, ignore, mask, 0, hit);
}
