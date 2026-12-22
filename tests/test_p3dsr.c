/*
 * P3DSR tests: resting contacts, stacking, rolling and sliding against analytic results, restitution, momentum,
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0 OR LicenseRef-PapaiArt-Commercial (see LICENSE, COMMERCIAL.md)
 * meshes, tunnelling, ray casts, sleeping, kinematic bodies, determinism, rotation locks, joints and vehicles,
 * P3DSR's own sine, cosine and arctangent, cylinders, collision layers, sensors, the centre of mass and cloth.
 */
#include "p3dsr.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures, checks;

#define CHECK(cond, ...)                                                                                           \
    do {                                                                                                           \
        checks++;                                                                                                  \
        if (!(cond)) {                                                                                             \
            failures++;                                                                                            \
            printf("  FAIL %s:%d: ", __FILE__, __LINE__);                                                          \
            printf(__VA_ARGS__);                                                                                   \
            printf("\n");                                                                                          \
        }                                                                                                          \
    } while (0)

#define DT (1.0f / 60.0f)
#define DEG (3.14159265f / 180.0f)

static p3_world *new_world(void)
{
    p3_world_def wd = p3_world_def_default();
    return p3_world_create(&wd);
}

static p3_body *add(p3_world *w, p3_body_type type, p3_shape shape, p3_vec3 p, p3_quat q)
{
    p3_body_def bd = p3_body_def_default();
    bd.type = type;
    bd.shape = shape;
    bd.position = p;
    bd.orientation = q;
    return p3_world_create_body(w, &bd);
}

/* a static box whose top is at y = 0 */
static p3_body *ground(p3_world *w)
{
    return add(w, P3_STATIC, p3_box(p3_v3(50.0f, 0.5f, 50.0f)), p3_v3(0.0f, -0.5f, 0.0f), p3_q_identity());
}

static void run(p3_world *w, float seconds)
{
    int steps = (int)(seconds / DT + 0.5f);
    for (int i = 0; i < steps; i++) p3_world_step(w, DT);
}

static p3_vec3 axis_y(const p3_body *b) { return p3_rotate(b->orientation, p3_v3(0.0f, 1.0f, 0.0f)); }

static int finite3(p3_vec3 v) { return v.x == v.x && v.y == v.y && v.z == v.z && fabsf(v.x) < 1e6f && fabsf(v.y) < 1e6f && fabsf(v.z) < 1e6f; }

/* A grid mesh on the XZ plane, cells x cells, size wide, rotated by a slope about Z (positive: rises towards -x).
   Returns its triangles' normal direction as up. */
static p3_mesh *plane_mesh(int cells, float size, float slope_radians)
{
    int n = cells + 1;
    float *pos = (float *)malloc(sizeof(float) * 3 * (size_t)(n * n));
    uint32_t *idx = (uint32_t *)malloc(sizeof(uint32_t) * 6 * (size_t)(cells * cells));
    float c = cosf(slope_radians), s = sinf(slope_radians);
    for (int z = 0; z < n; z++)
        for (int x = 0; x < n; x++) {
            float px = ((float)x / cells - 0.5f) * size, pz = ((float)z / cells - 0.5f) * size;
            float *p = &pos[(z * n + x) * 3];
            p[0] = px * c;
            p[1] = -px * s;
            p[2] = pz;
        }
    int k = 0;
    for (int z = 0; z < cells; z++)
        for (int x = 0; x < cells; x++) {
            uint32_t i0 = (uint32_t)(z * n + x), i1 = i0 + 1, i2 = i0 + (uint32_t)n, i3 = i2 + 1;
            /* counter-clockwise seen from above */
            idx[k++] = i0; idx[k++] = i2; idx[k++] = i1;
            idx[k++] = i1; idx[k++] = i2; idx[k++] = i3;
        }
    p3_mesh *m = p3_mesh_create(pos, 0, n * n, idx, 4, cells * cells * 2);
    free(pos);
    free(idx);
    return m;
}

static float terrain_height(float x, float z) { return 0.6f * sinf(x * 0.5f) * cosf(z * 0.4f) + 0.3f * sinf(x * 1.3f + z * 0.9f); }

static p3_mesh *terrain_mesh(int cells, float size)
{
    int n = cells + 1;
    float *pos = (float *)malloc(sizeof(float) * 3 * (size_t)(n * n));
    uint16_t *idx = (uint16_t *)malloc(sizeof(uint16_t) * 6 * (size_t)(cells * cells));
    for (int z = 0; z < n; z++)
        for (int x = 0; x < n; x++) {
            float px = ((float)x / cells - 0.5f) * size, pz = ((float)z / cells - 0.5f) * size;
            float *p = &pos[(z * n + x) * 3];
            p[0] = px;
            p[1] = terrain_height(px, pz);
            p[2] = pz;
        }
    int k = 0;
    for (int z = 0; z < cells; z++)
        for (int x = 0; x < cells; x++) {
            uint16_t i0 = (uint16_t)(z * n + x), i1 = (uint16_t)(i0 + 1), i2 = (uint16_t)(i0 + n), i3 = (uint16_t)(i2 + 1);
            idx[k++] = i0; idx[k++] = i2; idx[k++] = i1;
            idx[k++] = i1; idx[k++] = i2; idx[k++] = i3;
        }
    p3_mesh *m = p3_mesh_create(pos, 0, n * n, idx, 2, cells * cells * 2);
    free(pos);
    free(idx);
    return m;
}

static uint32_t rng = 12345u;
static float frand(float lo, float hi)
{
    rng = rng * 1664525u + 1013904223u;
    return lo + (hi - lo) * (float)(rng >> 8) / 16777216.0f;
}

/* ------------------------------------------------------------------------------------------------------------ */

static void test_sphere_rests(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_body *s = add(w, P3_DYNAMIC, p3_sphere(0.5f), p3_v3(0.0f, 3.0f, 0.0f), p3_q_identity());
    run(w, 3.0f);
    CHECK(fabsf(s->position.y - 0.5f) < 0.02f, "sphere height %.4f, expected 0.5", s->position.y);
    run(w, 2.0f);
    CHECK(!s->awake, "sphere should be asleep");
    p3_world_destroy(w);
}

static void test_box_rests_flat(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_body *b = add(w, P3_DYNAMIC, p3_box(p3_v3(0.5f, 0.3f, 0.4f)), p3_v3(0.2f, 2.0f, -0.3f), p3_q_identity());
    run(w, 3.0f);
    CHECK(fabsf(b->position.y - 0.3f) < 0.02f, "box height %.4f, expected 0.3", b->position.y);
    CHECK(fabsf(b->position.x - 0.2f) < 0.01f && fabsf(b->position.z + 0.3f) < 0.01f, "box drifted to %.3f %.3f",
          b->position.x, b->position.z);
    CHECK(axis_y(b).y > 0.9999f, "box tilted: up.y %.5f", axis_y(b).y);
    run(w, 2.0f);
    CHECK(!b->awake, "box should be asleep");
    p3_world_destroy(w);
}

static void test_box_stack(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_body *boxes[8];
    for (int i = 0; i < 8; i++)
        boxes[i] = add(w, P3_DYNAMIC, p3_box(p3_v3(0.5f, 0.5f, 0.5f)), p3_v3(0.0f, 0.5f + 1.01f * (float)i, 0.0f), p3_q_identity());
    run(w, 8.0f);
    p3_body *top = boxes[7];
    CHECK(fabsf(top->position.x) < 0.05f && fabsf(top->position.z) < 0.05f, "stack top drifted to %.3f %.3f",
          top->position.x, top->position.z);
    CHECK(fabsf(top->position.y - 7.5f) < 0.06f, "stack top at %.3f, expected 7.5", top->position.y);
    int asleep = 0;
    for (int i = 0; i < 8; i++) asleep += !boxes[i]->awake;
    CHECK(asleep == 8, "%d of 8 stacked boxes asleep", asleep);

    /* a push on the bottom box wakes the whole stack */
    p3_body_apply_impulse(boxes[0], p3_v3(200.0f, 0.0f, 0.0f), boxes[0]->position);
    p3_world_step(w, DT);
    p3_world_step(w, DT);
    int awake = 0;
    for (int i = 0; i < 8; i++) awake += boxes[i]->awake;
    CHECK(awake >= 2, "only %d boxes woke after the push", awake);
    p3_world_destroy(w);
}

static void test_capsule_lying(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_body *c = add(w, P3_DYNAMIC, p3_capsule(0.3f, 0.5f), p3_v3(0.0f, 1.0f, 0.0f), p3_q_axis_angle(p3_v3(0, 0, 1), 90.0f * DEG));
    run(w, 3.0f);
    CHECK(fabsf(c->position.y - 0.3f) < 0.02f, "capsule height %.4f, expected 0.3", c->position.y);
    CHECK(fabsf(axis_y(c).y) < 0.02f, "capsule axis tilted: %.4f", axis_y(c).y);
    CHECK(fabsf(c->position.x) < 0.02f, "capsule rolled to x %.3f", c->position.x);
    p3_world_destroy(w);
}

static void test_capsule_falls_over(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_body *c = add(w, P3_DYNAMIC, p3_capsule(0.25f, 0.6f), p3_v3(0.0f, 0.9f, 0.0f), p3_q_axis_angle(p3_v3(1, 0, 0), 8.0f * DEG));
    run(w, 5.0f);
    CHECK(fabsf(axis_y(c).y) < 0.05f, "capsule should lie down, axis.y %.3f", axis_y(c).y);
    CHECK(fabsf(c->position.y - 0.25f) < 0.03f, "capsule height %.3f, expected 0.25", c->position.y);
    p3_world_destroy(w);
}

static void test_box_settles_flat(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_quat q = p3_q_mul(p3_q_axis_angle(p3_v3(0, 0, 1), 35.0f * DEG), p3_q_axis_angle(p3_v3(1, 0, 0), 25.0f * DEG));
    p3_body *b = add(w, P3_DYNAMIC, p3_box(p3_v3(0.4f, 0.4f, 0.4f)), p3_v3(0.0f, 2.0f, 0.0f), q);
    run(w, 5.0f);
    p3_mat3 r = p3_q_to_mat3(b->orientation);
    float up = p3_maxf(fabsf(r.c0.y), p3_maxf(fabsf(r.c1.y), fabsf(r.c2.y)));
    CHECK(up > 0.999f, "box did not land on a face: best axis.y %.4f", up);
    CHECK(fabsf(b->position.y - 0.4f) < 0.02f, "box height %.4f, expected 0.4", b->position.y);
    p3_world_destroy(w);
}

static void test_sphere_rolls_down_ramp(void)
{
    const float slope = 20.0f * DEG;
    p3_mesh *mesh = plane_mesh(16, 30.0f, slope);
    p3_world *w = new_world();
    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_mesh_shape(mesh);
    p3_world_create_body(w, &bd);
    /* resting on the slope: centre one radius along the normal */
    p3_vec3 n = p3_v3(sinf(slope), cosf(slope), 0.0f);
    p3_body *s = add(w, P3_DYNAMIC, p3_sphere(0.5f), p3_scale(n, 0.5f), p3_q_identity());
    s->linear_damping = s->angular_damping = 0.0f;
    p3_vec3 start = s->position;
    run(w, 1.0f);
    float travelled = p3_len(p3_sub(s->position, start));
    float expected = 0.5f * (5.0f / 7.0f) * 9.81f * sinf(slope) * 1.0f;
    CHECK(fabsf(travelled - expected) < 0.08f * expected, "rolled %.3f m in 1 s, expected %.3f (5/7 g sin)", travelled, expected);
    float height = p3_dot(p3_sub(s->position, p3_v3_zero()), n);
    CHECK(fabsf(height - 0.5f) < 0.03f, "sphere left the ramp surface: %.3f", height);
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

static void test_box_friction_on_ramp(void)
{
    const float slope = 30.0f * DEG;
    p3_mesh *mesh = plane_mesh(8, 30.0f, slope);
    p3_vec3 n = p3_v3(sinf(slope), cosf(slope), 0.0f);
    p3_quat tilt = p3_q_axis_angle(p3_v3(0, 0, 1), -slope); /* the box's up becomes the ramp's normal */
    for (int sliding = 0; sliding < 2; sliding++) {
        float mu = sliding ? 0.2f : 0.8f;
        p3_world *w = new_world();
        p3_body_def bd = p3_body_def_default();
        bd.type = P3_STATIC;
        bd.shape = p3_mesh_shape(mesh);
        bd.friction = mu;
        p3_world_create_body(w, &bd);
        p3_body *b = add(w, P3_DYNAMIC, p3_box(p3_v3(0.4f, 0.25f, 0.4f)), p3_scale(n, 0.25f), tilt);
        b->friction = mu;
        b->linear_damping = b->angular_damping = 0.0f;
        p3_vec3 start = b->position;
        run(w, 1.0f);
        float travelled = p3_len(p3_sub(b->position, start));
        if (!sliding) {
            CHECK(travelled < 0.03f, "box with mu 0.8 on a 30 degree slope moved %.3f m", travelled);
        } else {
            float expected = 0.5f * 9.81f * (sinf(slope) - mu * cosf(slope));
            CHECK(fabsf(travelled - expected) < 0.08f * expected, "box slid %.3f m in 1 s, expected %.3f", travelled, expected);
            CHECK(axis_y(b).x > 0.45f, "sliding box tipped over: up %.3f %.3f", axis_y(b).x, axis_y(b).y);
        }
        p3_world_destroy(w);
    }
    p3_mesh_destroy(mesh);
}

static void test_restitution(void)
{
    for (int bouncy = 0; bouncy < 2; bouncy++) {
        p3_world *w = new_world();
        p3_body *g = ground(w);
        p3_body *s = add(w, P3_DYNAMIC, p3_sphere(0.25f), p3_v3(0.0f, 2.25f, 0.0f), p3_q_identity());
        s->restitution = g->restitution = bouncy ? 0.8f : 0.0f;
        s->linear_damping = 0.0f;
        int hit = 0;
        float peak = 0.0f;
        for (int i = 0; i < 240; i++) {
            float vy = s->linear_velocity.y;
            p3_world_step(w, DT);
            if (!hit && vy < 0.0f && s->linear_velocity.y > 0.0f) hit = 1;
            if (hit && s->position.y - 0.25f > peak) peak = s->position.y - 0.25f;
            if (hit && s->linear_velocity.y < 0.0f && peak > 0.0f) break;
        }
        if (bouncy) {
            float expected = 0.8f * 0.8f * 2.0f;
            CHECK(hit && fabsf(peak - expected) < 0.12f * expected, "bounced to %.3f m, expected %.3f", peak, expected);
        } else {
            CHECK(peak < 0.02f, "inelastic ball bounced to %.3f m", peak);
        }
        p3_world_destroy(w);
    }
}

static void test_momentum(void)
{
    p3_world_def wd = p3_world_def_default();
    wd.gravity = p3_v3_zero();
    p3_world *w = p3_world_create(&wd);
    p3_body *a = add(w, P3_DYNAMIC, p3_sphere(0.5f), p3_v3(-2.0f, 0.0f, 0.0f), p3_q_identity());
    p3_body *b = add(w, P3_DYNAMIC, p3_sphere(0.5f), p3_v3(2.0f, 0.0f, 0.0f), p3_q_identity());
    a->restitution = b->restitution = 1.0f;
    a->linear_damping = b->linear_damping = 0.0f;
    p3_body_set_velocity(a, p3_v3(3.0f, 0.0f, 0.0f), p3_v3_zero());
    p3_body_set_velocity(b, p3_v3(-1.0f, 0.0f, 0.0f), p3_v3_zero());
    run(w, 2.0f);
    CHECK(fabsf(a->linear_velocity.x + 1.0f) < 0.05f && fabsf(b->linear_velocity.x - 3.0f) < 0.05f,
          "elastic collision of equal masses should swap velocities: %.3f %.3f", a->linear_velocity.x, b->linear_velocity.x);
    float p = a->mass * a->linear_velocity.x + b->mass * b->linear_velocity.x, p0 = a->mass * 2.0f;
    CHECK(fabsf(p - p0) < 1e-3f * fabsf(p0), "momentum %.3f, expected %.3f", p, p0);
    p3_world_destroy(w);
}

static void test_capsule_pairs(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_quat lying_x = p3_q_axis_angle(p3_v3(0, 0, 1), 90.0f * DEG), lying_z = p3_q_axis_angle(p3_v3(1, 0, 0), 90.0f * DEG);
    /* a capsule across another, and one on a box */
    p3_body *lower = add(w, P3_DYNAMIC, p3_capsule(0.2f, 0.8f), p3_v3(0.0f, 0.2f, 0.0f), lying_x);
    p3_body *upper = add(w, P3_DYNAMIC, p3_capsule(0.2f, 0.8f), p3_v3(0.0f, 0.65f, 0.0f), lying_z);
    p3_body *box = add(w, P3_STATIC, p3_box(p3_v3(1.0f, 0.5f, 1.0f)), p3_v3(5.0f, 0.5f, 0.0f), p3_q_identity());
    p3_body *on_box = add(w, P3_DYNAMIC, p3_capsule(0.2f, 0.5f), p3_v3(5.0f, 1.4f, 0.0f), lying_x);
    /* two side by side, the upper one resting in the groove... a single pair parallel: on top */
    p3_body *p1 = add(w, P3_DYNAMIC, p3_capsule(0.2f, 0.6f), p3_v3(-5.0f, 0.2f, 0.0f), lying_x);
    p3_body *p2 = add(w, P3_DYNAMIC, p3_capsule(0.2f, 0.6f), p3_v3(-5.0f, 0.62f, 0.0f), lying_x);
    (void)box;
    run(w, 3.0f);
    CHECK(fabsf(upper->position.y - 0.6f) < 0.03f, "crossed capsule at %.3f, expected 0.6", upper->position.y);
    CHECK(fabsf(lower->position.y - 0.2f) < 0.02f, "lower capsule at %.3f, expected 0.2", lower->position.y);
    CHECK(fabsf(on_box->position.y - 1.2f) < 0.02f, "capsule on the box at %.3f, expected 1.2", on_box->position.y);
    CHECK(fabsf(axis_y(on_box).y) < 0.02f, "capsule on the box tilted %.3f", axis_y(on_box).y);
    /* a capsule balanced on a parallel one rolls off to one side or the other, but never sinks into it */
    float gap = p3_len(p3_sub(p2->position, p1->position));
    CHECK(gap > 0.38f, "parallel capsules overlap: centres %.3f apart", gap);
    p3_world_destroy(w);
}

/* resting across the seams of a triangle grid: no bumps from the inner edges */
static void test_resting_on_mesh(void)
{
    p3_mesh *mesh = plane_mesh(20, 20.0f, 0.0f);
    p3_world *w = new_world();
    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_mesh_shape(mesh);
    p3_world_create_body(w, &bd);
    /* cells are 1 m: put everything over the edges and corners */
    p3_body *s = add(w, P3_DYNAMIC, p3_sphere(0.3f), p3_v3(1.0f, 1.0f, 1.0f), p3_q_identity());
    p3_body *b = add(w, P3_DYNAMIC, p3_box(p3_v3(0.7f, 0.2f, 0.45f)), p3_v3(-2.0f, 1.0f, 0.0f), p3_q_axis_angle(p3_v3(0, 1, 0), 0.3f));
    p3_body *c = add(w, P3_DYNAMIC, p3_capsule(0.2f, 0.6f), p3_v3(3.0f, 1.0f, -2.0f),
                     p3_q_mul(p3_q_axis_angle(p3_v3(0, 1, 0), 0.7f), p3_q_axis_angle(p3_v3(0, 0, 1), 90.0f * DEG)));
    run(w, 3.0f);
    CHECK(fabsf(s->position.y - 0.3f) < 0.02f, "sphere on the mesh at %.4f, expected 0.3", s->position.y);
    CHECK(fabsf(b->position.y - 0.2f) < 0.02f && axis_y(b).y > 0.9999f, "box on the mesh at %.4f, up.y %.5f", b->position.y,
          axis_y(b).y);
    CHECK(fabsf(c->position.y - 0.2f) < 0.02f && fabsf(axis_y(c).y) < 0.02f, "capsule on the mesh at %.4f, axis.y %.4f",
          c->position.y, axis_y(c).y);
    CHECK(fabsf(b->position.x + 2.0f) < 0.01f && fabsf(b->position.z) < 0.01f, "box crept to %.3f %.3f", b->position.x, b->position.z);
    run(w, 2.0f);
    CHECK(!s->awake && !b->awake && !c->awake, "bodies on the mesh should sleep (%d %d %d awake)", s->awake, b->awake, c->awake);
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

static void test_rolling_resistance(void)
{
    float travelled[2];
    for (int k = 0; k < 2; k++) {
        p3_world *w = new_world();
        ground(w);
        p3_body *s = add(w, P3_DYNAMIC, p3_sphere(0.5f), p3_v3(0.0f, 0.5f, 0.0f), p3_q_identity());
        s->linear_damping = s->angular_damping = 0.0f;
        s->rolling_resistance = k ? 0.1f : 0.0f;
        /* rolling without slipping at 3 m/s */
        p3_body_set_velocity(s, p3_v3(3.0f, 0.0f, 0.0f), p3_v3(0.0f, 0.0f, -6.0f));
        run(w, 4.0f);
        travelled[k] = s->position.x;
    }
    CHECK(fabsf(travelled[0] - 12.0f) < 0.3f, "a free ball should roll on at 3 m/s: %.3f m in 4 s", travelled[0]);
    /* resistance torque 0.1 * r * m g against rolling: deceleration 5/7 * 0.1 g, stops after v / a */
    float a = 5.0f / 7.0f * 0.1f * 9.81f, expected = 3.0f * 3.0f / (2.0f * a);
    CHECK(fabsf(travelled[1] - expected) < 0.1f * expected, "ball with rolling resistance stopped after %.3f m, expected %.3f",
          travelled[1], expected);
}

static void test_mixed_on_terrain(void)
{
    p3_mesh *mesh = terrain_mesh(40, 40.0f);
    p3_world *w = new_world();
    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_mesh_shape(mesh);
    p3_world_create_body(w, &bd);
    p3_body *bodies[60];
    for (int i = 0; i < 60; i++) {
        p3_shape shape = i % 3 == 0 ? p3_sphere(frand(0.2f, 0.5f))
                         : i % 3 == 1 ? p3_box(p3_v3(frand(0.2f, 0.5f), frand(0.2f, 0.5f), frand(0.2f, 0.5f)))
                                      : p3_capsule(frand(0.15f, 0.35f), frand(0.2f, 0.5f));
        p3_quat q = p3_q_axis_angle(p3_v3(frand(-1, 1), frand(-1, 1), frand(-1, 1)), frand(0.0f, 3.0f));
        bodies[i] = add(w, P3_DYNAMIC, shape, p3_v3(frand(-8, 8), frand(3, 10), frand(-8, 8)), q);
        bodies[i]->rolling_resistance = 0.1f; /* or the balls roll to and fro in the valleys for a long time */
    }
    run(w, 8.0f);
    int below = 0, broken = 0, asleep = 0;
    for (int i = 0; i < 60; i++) {
        p3_body *b = bodies[i];
        if (!finite3(b->position) || !finite3(b->linear_velocity)) broken++;
        if (b->position.y < terrain_height(b->position.x, b->position.z) - 0.05f) below++;
        asleep += !b->awake;
    }
    CHECK(broken == 0, "%d bodies have NaN or exploding state", broken);
    CHECK(below == 0, "%d bodies fell through the terrain", below);
    CHECK(asleep >= 50, "only %d of 60 bodies on the terrain are asleep after 8 s", asleep);
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

static void test_no_tunnelling(void)
{
    p3_world *w = new_world();
    add(w, P3_STATIC, p3_box(p3_v3(5.0f, 0.05f, 5.0f)), p3_v3(0.0f, 0.0f, 0.0f), p3_q_identity());
    p3_mesh *mesh = plane_mesh(4, 10.0f, 0.0f);
    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_mesh_shape(mesh);
    bd.position = p3_v3(20.0f, 0.0f, 0.0f);
    p3_world_create_body(w, &bd);
    p3_body *s = add(w, P3_DYNAMIC, p3_sphere(0.1f), p3_v3(0.0f, 5.0f, 0.0f), p3_q_identity());
    p3_body *b = add(w, P3_DYNAMIC, p3_box(p3_v3(0.1f, 0.1f, 0.1f)), p3_v3(20.0f, 5.0f, 0.0f), p3_q_identity());
    p3_body *c = add(w, P3_DYNAMIC, p3_capsule(0.08f, 0.1f), p3_v3(21.0f, 5.0f, 0.0f), p3_q_identity());
    p3_body_set_velocity(s, p3_v3(0.0f, -150.0f, 0.0f), p3_v3_zero());
    p3_body_set_velocity(b, p3_v3(0.0f, -150.0f, 0.0f), p3_v3(0.0f, 0.0f, 0.0f));
    p3_body_set_velocity(c, p3_v3(0.0f, -150.0f, 0.0f), p3_v3_zero());
    run(w, 1.0f);
    CHECK(s->position.y > 0.0f, "fast sphere went through the thin box: y %.3f", s->position.y);
    CHECK(b->position.y > 0.0f, "fast box went through the mesh: y %.3f", b->position.y);
    CHECK(c->position.y > 0.0f, "fast capsule went through the mesh: y %.3f", c->position.y);
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

static void test_raycast(void)
{
    p3_mesh *mesh = plane_mesh(4, 10.0f, 0.0f);
    p3_world *w = new_world();
    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_mesh_shape(mesh);
    p3_world_create_body(w, &bd);
    p3_body *sphere = add(w, P3_STATIC, p3_sphere(0.5f), p3_v3(0.0f, 1.0f, 0.0f), p3_q_identity());
    p3_body *box = add(w, P3_STATIC, p3_box(p3_v3(0.5f, 0.5f, 0.5f)), p3_v3(3.0f, 1.0f, 0.0f), p3_q_axis_angle(p3_v3(0, 1, 0), 45.0f * DEG));
    p3_body *capsule = add(w, P3_STATIC, p3_capsule(0.3f, 0.5f), p3_v3(-3.0f, 1.0f, 0.0f), p3_q_identity());
    p3_raycast_hit hit;

    int ok = p3_world_raycast(w, p3_v3(0.0f, 1.0f, -5.0f), p3_v3(0.0f, 0.0f, 1.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.body == sphere && fabsf(hit.distance - 4.5f) < 1e-3f && hit.normal.z < -0.999f,
          "sphere ray: hit %d dist %.4f", ok, ok ? hit.distance : 0.0f);
    ok = p3_world_raycast(w, p3_v3(3.0f, 1.0f, -5.0f), p3_v3(0.0f, 0.0f, 2.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.body == box && fabsf(hit.distance - (5.0f - 0.70710678f) / 2.0f) < 1e-3f,
          "rotated box ray: hit %d dist %.4f (direction of length 2)", ok, ok ? hit.distance : 0.0f);
    ok = p3_world_raycast(w, p3_v3(-3.0f, 1.2f, -5.0f), p3_v3(0.0f, 0.0f, 1.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.body == capsule && fabsf(hit.distance - 4.7f) < 1e-3f, "capsule side ray: dist %.4f", ok ? hit.distance : 0.0f);
    ok = p3_world_raycast(w, p3_v3(-3.0f, 5.0f, 0.0f), p3_v3(0.0f, -1.0f, 0.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.body == capsule && fabsf(hit.distance - (5.0f - 1.8f)) < 1e-3f && hit.normal.y > 0.999f,
          "capsule cap ray: dist %.4f", ok ? hit.distance : 0.0f);
    ok = p3_world_raycast(w, p3_v3(1.5f, 5.0f, 1.5f), p3_v3(0.0f, -1.0f, 0.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.triangle >= 0 && fabsf(hit.distance - 5.0f) < 1e-3f && hit.normal.y > 0.999f, "mesh ray: dist %.4f",
          ok ? hit.distance : 0.0f);
    ok = p3_world_raycast(w, p3_v3(1.5f, 5.0f, 1.5f), p3_v3(0.0f, 1.0f, 0.0f), 100.0f, NULL, &hit);
    CHECK(!ok, "a ray pointing away should miss");
    ok = p3_world_raycast(w, p3_v3(0.0f, 1.0f, -5.0f), p3_v3(0.0f, 0.0f, 1.0f), 4.0f, NULL, &hit);
    CHECK(!ok, "a ray shorter than the distance should miss");
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

static void test_kinematic_platform(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_body *platform = add(w, P3_KINEMATIC, p3_box(p3_v3(2.0f, 0.1f, 2.0f)), p3_v3(0.0f, 1.0f, 0.0f), p3_q_identity());
    p3_body *rider = add(w, P3_DYNAMIC, p3_box(p3_v3(0.3f, 0.3f, 0.3f)), p3_v3(0.0f, 1.45f, 0.0f), p3_q_identity());
    run(w, 1.0f);
    p3_body_set_velocity(platform, p3_v3(1.0f, 0.0f, 0.0f), p3_v3_zero());
    run(w, 1.5f);
    CHECK(fabsf(rider->linear_velocity.x - 1.0f) < 0.05f, "rider moves at %.3f m/s, platform at 1", rider->linear_velocity.x);
    CHECK(fabsf(rider->position.x - platform->position.x) < 0.1f, "rider slipped %.3f m",
          rider->position.x - platform->position.x);
    CHECK(rider->awake, "a rider on a moving platform must not sleep");
    p3_world_destroy(w);
}

static void simulate_scene(float *out, int count)
{
    rng = 777u;
    p3_world *w = new_world();
    ground(w);
    p3_body *b[30];
    for (int i = 0; i < 30; i++) {
        p3_shape shape = i % 3 == 0 ? p3_sphere(0.3f) : i % 3 == 1 ? p3_box(p3_v3(0.3f, 0.2f, 0.4f)) : p3_capsule(0.2f, 0.3f);
        b[i] = add(w, P3_DYNAMIC, shape, p3_v3(frand(-1, 1), 1.0f + (float)i * 0.6f, frand(-1, 1)),
                   p3_q_axis_angle(p3_v3(frand(-1, 1), 1.0f, frand(-1, 1)), frand(0.0f, 3.0f)));
    }
    run(w, 4.0f);
    for (int i = 0; i < count / 7; i++) {
        float *o = &out[i * 7];
        o[0] = b[i]->position.x; o[1] = b[i]->position.y; o[2] = b[i]->position.z;
        o[3] = b[i]->orientation.x; o[4] = b[i]->orientation.y; o[5] = b[i]->orientation.z; o[6] = b[i]->orientation.w;
    }
    p3_world_destroy(w);
}

static void test_determinism(void)
{
    float a[30 * 7], b[30 * 7];
    simulate_scene(a, 30 * 7);
    simulate_scene(b, 30 * 7);
    CHECK(memcmp(a, b, sizeof a) == 0, "two runs of the same scene differ");
}

static void test_destroy_wakes(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_body *bottom = add(w, P3_DYNAMIC, p3_box(p3_v3(0.5f, 0.5f, 0.5f)), p3_v3(0.0f, 0.5f, 0.0f), p3_q_identity());
    p3_body *top = add(w, P3_DYNAMIC, p3_sphere(0.4f), p3_v3(0.0f, 1.4f, 0.0f), p3_q_identity());
    run(w, 3.0f);
    CHECK(!top->awake && !bottom->awake, "both should sleep");
    p3_world_destroy_body(w, bottom);
    run(w, 2.0f);
    CHECK(fabsf(top->position.y - 0.4f) < 0.02f, "the sphere should fall to the ground once its support is gone: y %.3f",
          top->position.y);
    p3_world_destroy(w);
}

/* the triangle a point of plane_mesh(cells, size, 0) lies in, numbered as plane_mesh numbers them */
static int plane_triangle(int cells, float size, float x, float z)
{
    float u = (x / size + 0.5f) * (float)cells, v = (z / size + 0.5f) * (float)cells;
    int cx = (int)u, cz = (int)v;
    return 2 * (cz * cells + cx) + (u - (float)cx + v - (float)cz >= 1.0f ? 1 : 0);
}

static void test_mesh_numbering(void)
{
    /* rays and contacts name a triangle by its place in the caller's index array, not the BVH's order */
    p3_mesh *mesh = plane_mesh(8, 8.0f, 0.0f);
    p3_world *w = new_world();
    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_mesh_shape(mesh);
    p3_world_create_body(w, &bd);
    static const float spots[][2] = { { 0.3f, 0.2f }, { -3.1f, 2.7f }, { 2.9f, -3.6f }, { -0.6f, -0.9f }, { 3.7f, 3.8f } };
    int wrong = 0;
    for (int i = 0; i < 5; i++) {
        p3_raycast_hit hit;
        int ok = p3_world_raycast(w, p3_v3(spots[i][0], 2.0f, spots[i][1]), p3_v3(0.0f, -1.0f, 0.0f), 10.0f, NULL, &hit);
        if (!ok || hit.triangle != plane_triangle(8, 8.0f, spots[i][0], spots[i][1])) wrong++;
    }
    CHECK(wrong == 0, "%d of 5 rays reported another triangle than the one they hit", wrong);
    p3_body *ball = add(w, P3_DYNAMIC, p3_sphere(0.2f), p3_v3(0.3f, 0.2f, 0.2f), p3_q_identity());
    run(w, 0.5f);
    int count, found = 0;
    const p3_manifold *m = p3_world_manifolds(w, &count);
    for (int i = 0; i < count; i++)
        if ((m[i].a == ball || m[i].b == ball) && m[i].sub == plane_triangle(8, 8.0f, 0.3f, 0.2f)) found = 1;
    CHECK(found, "the sphere's contact should name the triangle under it (%d)", plane_triangle(8, 8.0f, 0.3f, 0.2f));
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);

    /* a 32-bit index of 2^31 or more is past the last vertex: it becomes vertex 0 instead of reading out of bounds */
    static const float square[] = { 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 1 };
    static const uint32_t indices[] = { 0, 2, 1, 0x80000000u, 3, 2 };
    mesh = p3_mesh_create(square, 0, 4, indices, 4, 2);
    CHECK(mesh != NULL, "a mesh with a huge index should still be made");
    if (mesh) {
        w = new_world();
        bd.shape = p3_mesh_shape(mesh);
        p3_world_create_body(w, &bd);
        p3_raycast_hit hit;
        int ok = p3_world_raycast(w, p3_v3(0.6f, 1.0f, 0.2f), p3_v3(0.0f, -1.0f, 0.0f), 10.0f, NULL, &hit);
        CHECK(ok && hit.triangle == 0, "ray onto the square: hit %d, triangle %d", ok, ok ? hit.triangle : -1);
        p3_world_destroy(w);
        p3_mesh_destroy(mesh);
    }
}

static void test_many_triangles(void)
{
    /* a body whose bounds take in more than 4096 triangles of a fine mesh still finds the one under it */
    p3_mesh *mesh = plane_mesh(48, 1.6f, 0.0f);
    CHECK(p3_mesh_triangle_count(mesh) > 4096, "the mesh should have more than 4096 triangles");
    p3_world *w = new_world();
    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_mesh_shape(mesh);
    p3_world_create_body(w, &bd);
    p3_body *ball = add(w, P3_DYNAMIC, p3_sphere(0.75f), p3_v3(0.013f, 0.8f, 0.021f), p3_q_identity());
    run(w, 1.0f);
    CHECK(fabsf(ball->position.y - 0.75f) < 0.01f, "the sphere should rest on the fine mesh: y %.4f", ball->position.y);
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

static void test_destroy_keeps_contacts(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_body *a = add(w, P3_DYNAMIC, p3_box(p3_v3(0.5f, 0.5f, 0.5f)), p3_v3(-2.0f, 0.5f, 0.0f), p3_q_identity());
    p3_body *b = add(w, P3_DYNAMIC, p3_box(p3_v3(0.5f, 0.5f, 0.5f)), p3_v3(2.0f, 0.5f, 0.0f), p3_q_identity());
    run(w, 0.2f);
    int before, after, with_b = 0;
    const p3_manifold *m = p3_world_manifolds(w, &before);
    for (int i = 0; i < before; i++) with_b += m[i].a == b || m[i].b == b;
    p3_world_destroy_body(w, b);
    m = p3_world_manifolds(w, &after);
    int stale = 0, with_a = 0;
    for (int i = 0; i < after; i++) {
        stale += m[i].a == b || m[i].b == b;
        with_a += m[i].a == a || m[i].b == a;
    }
    CHECK(with_b > 0 && after == before - with_b && stale == 0 && with_a > 0,
          "destroying a body should drop its %d contacts and keep the other %d (now %d, %d stale)", with_b,
          before - with_b, after, stale);
    p3_world_destroy(w);
}

static void test_moved_static_wakes(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_body *shelf = add(w, P3_STATIC, p3_box(p3_v3(1.0f, 0.1f, 1.0f)), p3_v3(0.0f, 1.0f, 0.0f), p3_q_identity());
    p3_body *ball = add(w, P3_DYNAMIC, p3_sphere(0.3f), p3_v3(0.0f, 1.4f, 0.0f), p3_q_identity());
    p3_body *box = add(w, P3_DYNAMIC, p3_box(p3_v3(0.3f, 0.3f, 0.3f)), p3_v3(6.0f, 0.3f, 0.0f), p3_q_identity());
    run(w, 3.0f);
    CHECK(!ball->awake && !box->awake, "both should sleep");
    p3_body_set_transform(shelf, p3_v3(0.0f, 1.0f, 10.0f), p3_q_identity());
    run(w, 2.0f);
    CHECK(fabsf(ball->position.y - 0.3f) < 0.02f, "the sphere should fall once the shelf is moved away: y %.3f",
          ball->position.y);
    /* moved onto a sleeping box: the box wakes and is pushed out */
    p3_body_set_transform(shelf, p3_v3(6.0f, 0.5f, 0.0f), p3_q_identity());
    run(w, 0.1f);
    CHECK(box->awake, "a static body moved into a sleeping one should wake it");
    p3_world_destroy(w);
}

static void test_reversed_limits(void)
{
    p3_world *w = new_world();
    p3_body *door = add(w, P3_DYNAMIC, p3_box(p3_v3(0.5f, 1.0f, 0.05f)), p3_v3(0.5f, 1.0f, 0.0f), p3_q_identity());
    p3_joint_def jd = p3_joint_def_default();
    jd.type = P3_JOINT_HINGE;
    jd.b = door;
    jd.anchor = p3_v3(0.0f, 1.0f, 0.0f);
    jd.axis = p3_v3(0.0f, 1.0f, 0.0f);
    jd.enable_limit = 1;
    jd.lower = 1.0f;
    jd.upper = -1.0f;
    p3_joint *j = p3_world_create_joint(w, &jd);
    CHECK(j && j->lower == -1.0f && j->upper == 1.0f, "limits given the wrong way round should be swapped, as by p3_joint_set_limit");
    p3_world_destroy(w);
}

/* a capsule character: X and Z locked, walked into the corner of a box and pushed at the head, stays upright */
static void test_upright_capsule(void)
{
    p3_world *w = new_world();
    ground(w);
    add(w, P3_STATIC, p3_box(p3_v3(1.0f, 0.5f, 1.0f)), p3_v3(1.6f, 0.5f, 0.6f), p3_q_identity());
    p3_body_def bd = p3_body_def_default();
    bd.shape = p3_capsule(0.4f, 0.5f);
    bd.position = p3_v3(0.0f, 0.9f, 0.0f);
    bd.lock_rotation = P3_LOCK_ROTATION_X | P3_LOCK_ROTATION_Z;
    bd.can_sleep = 0;
    p3_body *c = p3_world_create_body(w, &bd);
    float lowest = 1.0f;
    for (int i = 0; i < 180; i++) {
        p3_vec3 v = c->linear_velocity;
        v.x = 3.0f;
        v.z = 1.5f;
        p3_body_set_velocity(c, v, p3_v3(2.0f, c->angular_velocity.y, 2.0f)); /* x and z are thrown away */
        if (i % 30 == 0) p3_body_apply_impulse(c, p3_v3(0.0f, 0.0f, 400.0f), p3_body_to_world(c, p3_v3(0.0f, 0.9f, 0.0f)));
        p3_world_step(w, DT);
        lowest = p3_minf(lowest, axis_y(c).y);
    }
    CHECK(lowest > 0.9999f, "locked capsule tilted: lowest up.y %.5f", lowest);
    CHECK(c->angular_velocity.x == 0.0f && c->angular_velocity.z == 0.0f, "locked capsule turns about x or z: %g %g",
          c->angular_velocity.x, c->angular_velocity.z);
    CHECK(fabsf(c->position.y - 0.9f) < 0.03f, "capsule height %.3f, expected 0.9", c->position.y);
    CHECK(c->position.x > 3.0f, "capsule did not get past the box: x %.3f", c->position.x);

    /* still turns about Y: a torque gives it the angular acceleration of its own moment */
    p3_body_set_velocity(c, p3_v3_zero(), p3_v3_zero());
    c->angular_damping = 0.0f;
    p3_body_apply_force(c, p3_v3(0.0f, 0.0f, -10.0f), p3_add(c->position, p3_v3(1.0f, 0.0f, 0.0f)));
    p3_body_apply_force(c, p3_v3(0.0f, 0.0f, 10.0f), p3_sub(c->position, p3_v3(1.0f, 0.0f, 0.0f)));
    p3_world_step(w, DT);
    float expected = 20.0f / c->inertia_local.y * DT;
    CHECK(fabsf(c->angular_velocity.y - expected) < 0.02f * expected, "yaw rate %.4f, expected %.4f", c->angular_velocity.y,
          expected);

    /* freed, it falls over */
    p3_body_set_rotation_lock(c, 0);
    p3_body_apply_impulse(c, p3_v3(0.0f, 0.0f, 400.0f), p3_body_to_world(c, p3_v3(0.0f, 0.9f, 0.0f)));
    run(w, 3.0f);
    CHECK(fabsf(axis_y(c).y) < 0.05f, "a freed capsule should fall over: up.y %.3f", axis_y(c).y);
    p3_world_destroy(w);
}

/* a sphere that cannot turn slides down a ramp like a box, at g (sin - mu cos), instead of rolling */
static void test_locked_sphere_slides(void)
{
    const float slope = 30.0f * DEG, mu = 0.3f;
    p3_mesh *mesh = plane_mesh(8, 30.0f, slope);
    p3_world *w = new_world();
    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_mesh_shape(mesh);
    bd.friction = mu;
    p3_world_create_body(w, &bd);
    p3_vec3 n = p3_v3(sinf(slope), cosf(slope), 0.0f);
    bd = p3_body_def_default();
    bd.shape = p3_sphere(0.5f);
    bd.position = p3_scale(n, 0.5f);
    bd.friction = mu;
    bd.linear_damping = bd.angular_damping = 0.0f;
    bd.rolling_resistance = 0.05f; /* with nothing to roll, its solver step must not divide by zero */
    bd.lock_rotation = P3_LOCK_ROTATION;
    p3_body *s = p3_world_create_body(w, &bd);
    p3_vec3 start = s->position;
    run(w, 1.0f);
    float travelled = p3_len(p3_sub(s->position, start));
    float expected = 0.5f * 9.81f * (sinf(slope) - mu * cosf(slope));
    CHECK(fabsf(travelled - expected) < 0.08f * expected, "locked sphere slid %.3f m in 1 s, expected %.3f", travelled,
          expected);
    CHECK(p3_len2(s->angular_velocity) == 0.0f, "locked sphere turns: %g", p3_len(s->angular_velocity));
    CHECK(fabsf(s->orientation.w) == 1.0f, "locked sphere's orientation changed: w %.6f", s->orientation.w);
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

/* one free axis that is not a principal axis of the tilted body: the moment about it is n.I.n, not 1 / n.I^-1.n */
static void test_locked_tilted_inertia(void)
{
    p3_world_def wd = p3_world_def_default();
    wd.gravity = p3_v3_zero();
    p3_world *w = p3_world_create(&wd);
    p3_body_def bd = p3_body_def_default();
    bd.shape = p3_box(p3_v3(0.5f, 0.2f, 1.0f));
    bd.orientation = p3_q_axis_angle(p3_v3(1, 0, 0), 30.0f * DEG);
    bd.angular_damping = 0.0f;
    bd.lock_rotation = P3_LOCK_ROTATION_X | P3_LOCK_ROTATION_Z;
    p3_body *b = p3_world_create_body(w, &bd);
    p3_vec3 local_y = p3_unrotate(b->orientation, p3_v3(0.0f, 1.0f, 0.0f));
    float moment = local_y.x * local_y.x * b->inertia_local.x + local_y.y * local_y.y * b->inertia_local.y +
                   local_y.z * local_y.z * b->inertia_local.z;
    p3_body_apply_impulse(b, p3_v3(0.0f, 0.0f, -100.0f), p3_v3(1.0f, 0.0f, 0.0f)); /* 100 N m s about +Y */
    float expected = 100.0f / moment;
    CHECK(fabsf(b->angular_velocity.y - expected) < 1e-4f * expected, "yaw rate %.5f, expected %.5f", b->angular_velocity.y,
          expected);
    run(w, 1.0f);
    /* turned about world Y by expected * 1 s, on top of the 30 degrees about X */
    p3_quat back = p3_q_mul(p3_q_axis_angle(p3_v3(0, 1, 0), -expected), b->orientation);
    p3_quat tilt = p3_q_axis_angle(p3_v3(1, 0, 0), 30.0f * DEG);
    float match = fabsf(back.x * tilt.x + back.y * tilt.y + back.z * tilt.z + back.w * tilt.w);
    CHECK(match > 0.99999f, "the body did not turn %.3f rad about world Y (match %.6f)", expected, match);
    p3_world_destroy(w);
}

/* ---- joints ----------------------------------------------------------------------------------------------- */

static p3_body *add_free(p3_world *w, p3_shape shape, p3_vec3 p, p3_quat q)
{
    p3_body_def bd = p3_body_def_default();
    bd.shape = shape;
    bd.position = p;
    bd.orientation = q;
    bd.linear_damping = bd.angular_damping = 0.0f;
    return p3_world_create_body(w, &bd);
}

static p3_joint *join(p3_world *w, p3_joint_type type, p3_body *a, p3_body *b, p3_vec3 anchor, p3_vec3 axis)
{
    p3_joint_def jd = p3_joint_def_default();
    jd.type = type;
    jd.a = a;
    jd.b = b;
    jd.anchor = anchor;
    jd.axis = axis;
    return p3_world_create_joint(w, &jd);
}

/* how far apart the joint's anchor points are on its two bodies */
static float joint_gap(const p3_joint *j)
{
    p3_vec3 pa = j->a ? p3_body_to_world(j->a, j->local_anchor_a) : j->local_anchor_a;
    p3_vec3 pb = p3_body_to_world(j->b, j->local_anchor_b);
    return p3_len(p3_sub(pb, pa));
}

/* the mean time between upward crossings of zero of a sampled signal, 0 if fewer than two */
typedef struct { float last, first_time, last_time; int crossings, started; } crossing_counter;

static void count_crossing(crossing_counter *c, float value, float time)
{
    if (c->started && c->last < 0.0f && value >= 0.0f) {
        float t = time - DT * value / (value - c->last);
        if (!c->crossings) c->first_time = t;
        c->last_time = t;
        c->crossings++;
    }
    c->last = value;
    c->started = 1;
}

static float mean_period(const crossing_counter *c)
{
    return c->crossings > 1 ? (c->last_time - c->first_time) / (float)(c->crossings - 1) : 0.0f;
}

/* a sphere on a ball joint to the world swings with the period of a physical pendulum, 2 pi sqrt(I / (m g L)) */
static void test_pendulum(void)
{
    const float L = 1.0f, r = 0.1f, angle = 10.0f * DEG;
    p3_world *w = new_world();
    p3_vec3 pivot = p3_v3(0.0f, 3.0f, 0.0f);
    p3_body *bob = add_free(w, p3_sphere(r), p3_add(pivot, p3_v3(L * sinf(angle), -L * cosf(angle), 0.0f)), p3_q_identity());
    bob->can_sleep = 0;
    p3_joint *j = join(w, P3_JOINT_BALL, NULL, bob, pivot, p3_v3_zero());
    CHECK(j != NULL, "no joint");
    crossing_counter c = { 0 };
    float worst = 0.0f;
    for (int i = 0; i < 600; i++) {
        p3_world_step(w, DT);
        count_crossing(&c, bob->position.x, (float)(i + 1) * DT);
        worst = p3_maxf(worst, fabsf(p3_len(p3_sub(bob->position, pivot)) - L));
    }
    float inertia = 0.4f * r * r + L * L; /* about the pivot, per unit mass */
    float expected = 2.0f * 3.14159265f * sqrtf(inertia / (9.81f * L)) * (1.0f + angle * angle / 16.0f);
    float period = mean_period(&c);
    CHECK(fabsf(period - expected) < 0.01f * expected, "pendulum period %.4f s, expected %.4f", period, expected);
    CHECK(worst < 0.003f, "pendulum length changed by %.4f m", worst);
    CHECK(fabsf(bob->position.z) < 1e-4f, "pendulum left its plane: z %.5f", bob->position.z);
    p3_world_destroy(w);
}

/* 12 capsules on ball joints, hung from the world, swing down onto the ground and come to rest */
static void test_chain(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_joint *joints[12];
    p3_body *link[12];
    const float half = 0.15f, r = 0.05f, step = 2.0f * (half + r);
    p3_quat flat = p3_q_axis_angle(p3_v3(0, 0, 1), 90.0f * DEG); /* capsule axis along x */
    for (int i = 0; i < 12; i++) {
        p3_body_def bd = p3_body_def_default();
        bd.shape = p3_capsule(r, half);
        bd.position = p3_v3(step * ((float)i + 0.5f), 2.0f, 0.0f);
        bd.orientation = flat;
        link[i] = p3_world_create_body(w, &bd);
        joints[i] = join(w, P3_JOINT_BALL, i ? link[i - 1] : NULL, link[i], p3_v3(step * (float)i, 2.0f, 0.0f), p3_v3_zero());
        /* links rub on each other: without it the hanging part swings for a minute */
        p3_joint_set_motor(joints[i], 1, 0.0f, 0.5f);
    }
    float worst = 0.0f, lowest = 10.0f;
    for (int s = 0; s < 600; s++) {
        p3_world_step(w, DT);
        for (int i = 0; i < 12; i++) {
            worst = p3_maxf(worst, joint_gap(joints[i]));
            lowest = p3_minf(lowest, link[i]->aabb_min.y);
        }
    }
    CHECK(worst < 0.02f, "a chain joint opened %.4f m", worst);
    CHECK(lowest > -0.03f, "the chain went %.3f m into the ground", -lowest);
    CHECK(finite3(link[11]->position) && link[11]->position.y < 0.2f, "the chain's end should lie on the ground: y %.3f",
          link[11]->position.y);
    run(w, 10.0f);
    CHECK(!link[0]->awake && !link[11]->awake, "the chain should fall asleep");
    p3_world_destroy(w);
}

/* a door on a vertical hinge: it turns only about the hinge, does not sag, and the angle can be read back */
static void test_hinge_door(void)
{
    p3_world *w = new_world();
    p3_body *frame = add(w, P3_STATIC, p3_box(p3_v3(0.05f, 1.0f, 0.05f)), p3_v3(0.0f, 1.0f, 0.0f), p3_q_identity());
    p3_body *door = add_free(w, p3_box(p3_v3(0.5f, 1.0f, 0.03f)), p3_v3(0.55f, 1.0f, 0.0f), p3_q_identity());
    p3_joint *hinge = join(w, P3_JOINT_HINGE, frame, door, p3_v3(0.05f, 1.0f, 0.0f), p3_v3(0, 1, 0));
    CHECK(hinge != NULL, "no hinge");
    p3_body_apply_impulse(door, p3_v3(0.0f, 0.0f, -20.0f), p3_v3(1.0f, 1.5f, 0.0f));
    float worst_gap = 0.0f, worst_tilt = 1.0f;
    for (int i = 0; i < 60; i++) {
        p3_world_step(w, DT);
        worst_gap = p3_maxf(worst_gap, joint_gap(hinge));
        worst_tilt = p3_minf(worst_tilt, axis_y(door).y);
    }
    p3_vec3 x = p3_rotate(door->orientation, p3_v3(1, 0, 0));
    float angle = atan2f(-x.z, x.x);
    float moment = door->inertia_local.y + door->mass * 0.5f * 0.5f, expected = 20.0f * 0.95f / moment * 1.0f;
    CHECK(fabsf(angle - expected) < 0.01f * expected, "the door turned %.4f rad in 1 s, expected %.4f", angle, expected);
    CHECK(fabsf(p3_joint_value(hinge) - angle) < 1e-3f, "hinge angle %.4f, the door turned %.4f", p3_joint_value(hinge), angle);
    CHECK(worst_gap < 0.005f, "the hinge opened %.4f m", worst_gap);
    CHECK(worst_tilt > 0.9995f, "the door tilted off its axis: up.y %.5f", worst_tilt);
    p3_world_destroy(w);
}

/* a lever on a hinge: a motor holds it against gravity only with the torque that takes; limits stop it */
static void test_hinge_motor_and_limits(void)
{
    p3_world *w = new_world();
    p3_shape bar = p3_box(p3_v3(0.5f, 0.05f, 0.05f));
    p3_body *held = add_free(w, bar, p3_v3(0.5f, 2.0f, 0.0f), p3_q_identity());
    p3_body *weak = add_free(w, bar, p3_v3(0.5f, 2.0f, 2.0f), p3_q_identity());
    p3_body *stopped = add_free(w, bar, p3_v3(0.5f, 2.0f, 4.0f), p3_q_identity());
    p3_body *wheel = add_free(w, p3_box(p3_v3(0.3f, 0.3f, 0.1f)), p3_v3(0.0f, 2.0f, 6.0f), p3_q_identity());
    float needed = held->mass * 9.81f * 0.5f; /* N m to hold a lever by its end */
    p3_joint *h1 = join(w, P3_JOINT_HINGE, NULL, held, p3_v3(0.0f, 2.0f, 0.0f), p3_v3(0, 0, 1));
    p3_joint *h2 = join(w, P3_JOINT_HINGE, NULL, weak, p3_v3(0.0f, 2.0f, 2.0f), p3_v3(0, 0, 1));
    p3_joint *h3 = join(w, P3_JOINT_HINGE, NULL, stopped, p3_v3(0.0f, 2.0f, 4.0f), p3_v3(0, 0, 1));
    p3_joint *h4 = join(w, P3_JOINT_HINGE, NULL, wheel, p3_v3(0.0f, 2.0f, 6.0f), p3_v3(0, 0, 1));
    p3_joint_set_motor(h1, 1, 0.0f, needed * 1.2f);
    p3_joint_set_motor(h2, 1, 0.0f, needed * 0.8f);
    p3_joint_set_limit(h3, 1, -0.5f, 0.5f);
    p3_joint_set_motor(h4, 1, 3.0f, 1000.0f);
    /* a ball joint at the centre of a spinning sphere: its friction slows it by torque / I */
    p3_body *ball = add_free(w, p3_sphere(0.3f), p3_v3(0.0f, 2.0f, 8.0f), p3_q_identity());
    p3_joint *socket = join(w, P3_JOINT_BALL, NULL, ball, ball->position, p3_v3_zero());
    float moment = ball->inertia_local.x;
    p3_joint_set_motor(socket, 1, 0.0f, moment * 1.0f);
    p3_vec3 spin = p3_scale(p3_normalize(p3_v3(1.0f, 2.0f, -1.0f)), 5.0f);
    p3_body_set_velocity(ball, p3_v3_zero(), spin);
    run(w, 1.0f);
    CHECK(fabsf(p3_len(ball->angular_velocity) - 4.0f) < 0.02f, "ball joint friction left %.3f rad/s, expected 4",
          p3_len(ball->angular_velocity));
    CHECK(p3_dot(ball->angular_velocity, spin) > 0.9999f * p3_len(ball->angular_velocity) * 5.0f,
          "ball joint friction turned the spin axis");
    run(w, 1.0f);
    CHECK(fabsf(p3_joint_value(h1)) < 0.01f, "a motor with 1.2x the torque let the lever drop to %.3f rad", p3_joint_value(h1));
    CHECK(p3_joint_value(h2) < -1.0f, "a motor with 0.8x the torque held the lever at %.3f rad", p3_joint_value(h2));
    CHECK(fabsf(p3_joint_value(h3) + 0.5f) < 0.02f, "the limit should stop the lever at -0.5 rad: %.3f", p3_joint_value(h3));
    CHECK(fabsf(wheel->angular_velocity.z - 3.0f) < 0.01f, "the motor turns the wheel at %.3f rad/s, not 3",
          wheel->angular_velocity.z);
    CHECK(fabsf(h1->torque.z - needed) < 0.02f * needed, "the holding motor's torque %.2f N m, expected %.2f", h1->torque.z,
          needed);
    CHECK(fabsf(h1->force.y - held->mass * 9.81f) < 0.02f * held->mass * 9.81f, "the hinge carries %.2f N, the lever weighs %.2f",
          h1->force.y, held->mass * 9.81f);
    p3_world_destroy(w);
}

/* two boxes welded into an L fall onto the ground and land as one body */
static void test_fixed(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_quat tilt = p3_q_axis_angle(p3_v3(1, 0, 1), 25.0f * DEG);
    p3_vec3 at = p3_v3(0.0f, 2.0f, 0.0f);
    p3_body *a = add(w, P3_DYNAMIC, p3_box(p3_v3(0.6f, 0.1f, 0.1f)), at, tilt);
    p3_body *b = add(w, P3_DYNAMIC, p3_box(p3_v3(0.1f, 0.4f, 0.1f)), p3_add(at, p3_rotate(tilt, p3_v3(0.5f, 0.5f, 0.0f))), tilt);
    p3_joint *weld = join(w, P3_JOINT_FIXED, a, b, p3_add(at, p3_rotate(tilt, p3_v3(0.5f, 0.1f, 0.0f))), p3_v3_zero());
    float worst_gap = 0.0f, worst_turn = 1.0f;
    for (int i = 0; i < 240; i++) {
        p3_world_step(w, DT);
        worst_gap = p3_maxf(worst_gap, joint_gap(weld));
        p3_quat rel = p3_q_mul(p3_q_conj(a->orientation), b->orientation);
        worst_turn = p3_minf(worst_turn, fabsf(rel.w));
    }
    CHECK(worst_gap < 0.01f, "the weld opened %.4f m", worst_gap);
    CHECK(worst_turn > cosf(0.5f * 1.0f * DEG), "the welded boxes turned %.2f degrees apart", 2.0f * acosf(worst_turn) / DEG);
    CHECK(!a->awake && !b->awake, "the welded pair should come to rest and sleep");
    CHECK(fabsf(a->position.y - 0.1f) < 0.02f, "the L should lie on its long arm: y %.3f", a->position.y);
    p3_world_destroy(w);
}

/* a box on a sloping slider moves along it at g sin, a limit stops it, a motor lifts at its speed */
static void test_slider(void)
{
    const float slope = 30.0f * DEG;
    p3_world *w = new_world();
    p3_vec3 down = p3_v3(cosf(slope), -sinf(slope), 0.0f);
    p3_body *free_box = add_free(w, p3_box(p3_v3(0.2f, 0.2f, 0.2f)), p3_v3(0.0f, 5.0f, 0.0f), p3_q_identity());
    p3_body *stopped = add_free(w, p3_box(p3_v3(0.2f, 0.2f, 0.2f)), p3_v3(0.0f, 5.0f, 2.0f), p3_q_identity());
    p3_body *lift = add_free(w, p3_box(p3_v3(0.2f, 0.2f, 0.2f)), p3_v3(0.0f, 5.0f, 4.0f), p3_q_identity());
    p3_joint *s1 = join(w, P3_JOINT_SLIDER, NULL, free_box, free_box->position, down);
    p3_joint *s2 = join(w, P3_JOINT_SLIDER, NULL, stopped, stopped->position, down);
    p3_joint *s3 = join(w, P3_JOINT_SLIDER, NULL, lift, lift->position, p3_v3(0, 1, 0));
    p3_joint_set_limit(s2, 1, -1.0f, 1.0f);
    p3_joint_set_motor(s3, 1, 0.5f, lift->mass * 9.81f * 2.0f);
    p3_body_apply_impulse(free_box, p3_v3(0.0f, 0.0f, 5.0f), p3_add(free_box->position, p3_v3(0.2f, 0.2f, 0.0f)));
    run(w, 1.0f);
    float expected = 0.5f * 9.81f * sinf(slope);
    CHECK(fabsf(p3_joint_value(s1) - expected) < 0.01f * expected, "slid %.3f m along the slider in 1 s, expected %.3f",
          p3_joint_value(s1), expected);
    p3_vec3 off = p3_sub(free_box->position, p3_scale(down, p3_joint_value(s1)));
    CHECK(p3_len(p3_sub(off, p3_v3(0.0f, 5.0f, 0.0f))) < 0.005f, "the box left the slider's line by %.4f m",
          p3_len(p3_sub(off, p3_v3(0.0f, 5.0f, 0.0f))));
    CHECK(fabsf(free_box->orientation.w) > 0.99999f, "a box on a slider turned: w %.6f", free_box->orientation.w);
    CHECK(fabsf(p3_joint_value(s2) - 1.0f) < 0.02f, "the limit should stop it at 1 m: %.3f", p3_joint_value(s2));
    CHECK(fabsf(lift->linear_velocity.y - 0.5f) < 0.01f, "the lift moves at %.3f m/s, not 0.5", lift->linear_velocity.y);
    p3_world_destroy(w);
}

/* a ball on a spring of f Hz bounces with that frequency about a stretch of g / (2 pi f)^2; damped, it rests there */
static void test_spring(void)
{
    const float hz = 1.0f, omega = 2.0f * 3.14159265f * hz, sag = 9.81f / (omega * omega);
    p3_world *w = new_world();
    p3_vec3 top = p3_v3(0.0f, 5.0f, 0.0f), top2 = p3_v3(3.0f, 5.0f, 0.0f);
    p3_body *ball = add_free(w, p3_sphere(0.1f), p3_v3(0.0f, 4.0f, 0.0f), p3_q_identity());
    p3_body *damped = add_free(w, p3_sphere(0.1f), p3_v3(3.0f, 4.0f, 0.0f), p3_q_identity());
    ball->can_sleep = 0;
    p3_joint_def jd = p3_joint_def_default();
    jd.type = P3_JOINT_DISTANCE;
    jd.b = ball;
    jd.anchor = top;
    jd.anchor_b = ball->position;
    jd.spring_hz = hz;
    jd.spring_damping = 0.0f;
    p3_joint *spring = p3_world_create_joint(w, &jd);
    jd.b = damped;
    jd.anchor = top2;
    jd.anchor_b = damped->position;
    jd.spring_damping = 1.0f;
    p3_joint *critical = p3_world_create_joint(w, &jd);
    CHECK(spring && fabsf(spring->length - 1.0f) < 1e-6f, "rest length %.4f, expected the 1 m between the anchors",
          spring ? spring->length : 0.0f);
    crossing_counter c = { 0 };
    float longest = 0.0f;
    for (int i = 0; i < 300; i++) {
        p3_world_step(w, DT);
        float stretch = p3_joint_value(spring) - 1.0f;
        count_crossing(&c, stretch - sag, (float)(i + 1) * DT);
        longest = p3_maxf(longest, stretch);
    }
    float period = mean_period(&c);
    CHECK(fabsf(period - 1.0f / hz) < 0.02f / hz, "spring period %.4f s, expected %.4f", period, 1.0f / hz);
    CHECK(fabsf(longest - 2.0f * sag) < 0.05f * 2.0f * sag, "the spring stretched to %.4f m, expected %.4f", longest,
          2.0f * sag);
    CHECK(fabsf(p3_joint_value(critical) - 1.0f - sag) < 0.01f * sag, "the damped spring rests stretched %.4f m, expected %.4f",
          p3_joint_value(critical) - 1.0f, sag);
    CHECK(fabsf(critical->force.y - damped->mass * 9.81f) < 0.01f * damped->mass * 9.81f,
          "the spring holds the ball up with %.2f N, it weighs %.2f", critical->force.y, damped->mass * 9.81f);
    p3_world_destroy(w);
}

/* a rope: slack, the ball falls freely; taut, it is held at the rope's length; a rigid rod keeps its length */
static void test_rope_and_rod(void)
{
    p3_world *w = new_world();
    p3_vec3 top = p3_v3(0.0f, 5.0f, 0.0f);
    p3_body *ball = add_free(w, p3_sphere(0.1f), p3_v3(0.0f, 4.0f, 0.0f), p3_q_identity());
    p3_body *rod_ball = add_free(w, p3_sphere(0.1f), p3_v3(2.0f, 5.0f, 0.0f), p3_q_identity());
    p3_joint_def jd = p3_joint_def_default();
    jd.type = P3_JOINT_DISTANCE;
    jd.b = ball;
    jd.anchor = top;
    jd.anchor_b = ball->position;
    jd.enable_limit = 1;
    jd.lower = 0.0f;
    jd.upper = 2.0f;
    p3_joint *rope = p3_world_create_joint(w, &jd);
    jd = p3_joint_def_default();
    jd.type = P3_JOINT_DISTANCE;
    jd.b = rod_ball;
    jd.anchor = p3_v3(1.0f, 5.0f, 0.0f);
    jd.anchor_b = rod_ball->position;
    p3_joint *rod = p3_world_create_joint(w, &jd);
    run(w, 0.3f);
    CHECK(fabsf(ball->linear_velocity.y + 9.81f * 0.3f) < 0.05f, "a slack rope should let the ball fall: vy %.3f",
          ball->linear_velocity.y);
    float longest = 0.0f, rod_worst = 0.0f;
    for (int i = 0; i < 240; i++) {
        p3_world_step(w, DT);
        longest = p3_maxf(longest, p3_joint_value(rope));
        rod_worst = p3_maxf(rod_worst, fabsf(p3_joint_value(rod) - 1.0f));
    }
    CHECK(longest < 2.02f, "the rope stretched to %.3f m", longest);
    CHECK(rod_worst < 0.005f, "the rod's length changed by %.4f m", rod_worst);
    run(w, 6.0f);
    CHECK(fabsf(ball->position.y - 3.0f) < 0.01f, "the ball should hang 2 m below: y %.3f", ball->position.y);
    p3_world_destroy(w);
}

/* jointed bodies do not collide with each other unless asked to */
static void test_collide_connected(void)
{
    p3_world_def wd = p3_world_def_default();
    wd.gravity = p3_v3_zero();
    p3_world *w = p3_world_create(&wd);
    p3_body *a = add(w, P3_DYNAMIC, p3_box(p3_v3(0.5f, 0.5f, 0.5f)), p3_v3(0.0f, 0.0f, 0.0f), p3_q_identity());
    p3_body *b = add(w, P3_DYNAMIC, p3_box(p3_v3(0.5f, 0.5f, 0.5f)), p3_v3(0.6f, 0.0f, 0.0f), p3_q_identity());
    p3_body *c = add(w, P3_DYNAMIC, p3_box(p3_v3(0.5f, 0.5f, 0.5f)), p3_v3(0.0f, 0.0f, 5.0f), p3_q_identity());
    p3_body *d = add(w, P3_DYNAMIC, p3_box(p3_v3(0.5f, 0.5f, 0.5f)), p3_v3(0.6f, 0.0f, 5.0f), p3_q_identity());
    join(w, P3_JOINT_BALL, a, b, p3_v3(0.3f, 0.0f, 0.0f), p3_v3_zero());
    p3_joint_def jd = p3_joint_def_default();
    jd.type = P3_JOINT_DISTANCE;
    jd.a = c;
    jd.b = d;
    jd.anchor = c->position;
    jd.anchor_b = d->position;
    jd.enable_limit = 1;
    jd.upper = 10.0f;
    jd.collide_connected = 1;
    p3_world_create_joint(w, &jd);
    p3_world_step(w, DT);
    int count, ab = 0, cd = 0;
    const p3_manifold *m = p3_world_manifolds(w, &count);
    for (int i = 0; i < count; i++) {
        if ((m[i].a == a && m[i].b == b) || (m[i].a == b && m[i].b == a)) ab++;
        if ((m[i].a == c && m[i].b == d) || (m[i].a == d && m[i].b == c)) cd++;
    }
    CHECK(ab == 0, "bodies on a joint collided");
    CHECK(cd == 1, "bodies with collide_connected did not collide");
    run(w, 1.0f);
    CHECK(p3_len(p3_sub(b->position, a->position)) < 0.61f, "the jointed boxes were pushed apart");
    CHECK(d->position.x - c->position.x > 0.95f, "collide_connected boxes still overlap: %.3f apart", d->position.x - c->position.x);
    p3_world_destroy(w);
}

/* a chain sleeps as one island, wakes as one, and destroying a link destroys its joints */
static void test_joint_islands(void)
{
    p3_world *w = new_world();
    p3_body *link[3];
    p3_joint *joint[3];
    for (int i = 0; i < 3; i++) {
        link[i] = add(w, P3_DYNAMIC, p3_sphere(0.1f), p3_v3(0.0f, 4.0f - 0.5f * (float)(i + 1), 0.0f), p3_q_identity());
        joint[i] = join(w, P3_JOINT_BALL, i ? link[i - 1] : NULL, link[i], p3_v3(0.0f, 4.0f - 0.5f * (float)i, 0.0f),
                        p3_v3_zero());
    }
    run(w, 3.0f);
    CHECK(!link[0]->awake && !link[2]->awake, "a hanging chain should sleep");
    p3_body_apply_impulse(link[2], p3_v3(1.0f, 0.0f, 0.0f), link[2]->position);
    p3_world_step(w, DT);
    CHECK(link[0]->awake && link[1]->awake, "pushing the end should wake the whole chain");
    CHECK(link[0]->linear_velocity.x > 0.0f, "the top link should move with the end");
    p3_world_destroy_body(w, link[1]);
    CHECK(p3_world_joint(w, joint[1]->index) == NULL && p3_world_joint(w, joint[2]->index) == NULL &&
              p3_world_joint(w, joint[0]->index) == joint[0], "destroying a link should destroy its two joints only");
    CHECK(p3_world_get_stats(w).joints == 3, "stats are from the last step");
    run(w, 1.0f);
    CHECK(p3_world_get_stats(w).joints == 1, "%d joints left, expected 1", p3_world_get_stats(w).joints);
    CHECK(link[2]->position.y < 0.0f, "the end should fall once its link is gone: y %.3f", link[2]->position.y);
    CHECK(fabsf(link[0]->position.y - 3.5f) < 0.01f, "the top link should still hang: y %.3f", link[0]->position.y);
    p3_world_def wd = p3_world_def_default();
    wd.max_joints = 1;
    p3_world *small = p3_world_create(&wd);
    p3_body *s = add(small, P3_DYNAMIC, p3_sphere(0.1f), p3_v3_zero(), p3_q_identity());
    CHECK(join(small, P3_JOINT_HINGE, NULL, s, p3_v3_zero(), p3_v3_zero()) == NULL, "a hinge with no axis is invalid");
    CHECK(join(small, P3_JOINT_BALL, s, s, p3_v3_zero(), p3_v3_zero()) == NULL, "a body cannot be joined to itself");
    CHECK(join(small, P3_JOINT_BALL, NULL, s, p3_v3_zero(), p3_v3_zero()) != NULL, "the first joint should fit");
    CHECK(join(small, P3_JOINT_BALL, NULL, s, p3_v3_zero(), p3_v3_zero()) == NULL, "a full world should refuse a joint");
    p3_world_destroy(small);
    p3_world_destroy(w);
}

/* ---- vehicles --------------------------------------------------------------------------------------------- */

#define CAR_MASS 1000.0f
#define CAR_MU 0.7745967f /* sqrt(tyre 1.0 * ground 0.6) */

/* a 1000 kg box car, 4 m long, on default wheels 2.8 m apart: 0 front left, 1 front right, 2 rear left, 3 rear right.
   On flat ground at y = 0 its centre rests at 0.4 (radius) + 0.3 (rest length) - sag + 0.2 (the mounts' depth). */
static p3_vehicle *add_car(p3_world *w, p3_vec3 p, p3_quat q)
{
    p3_body_def bd = p3_body_def_default();
    bd.shape = p3_box(p3_v3(0.9f, 0.25f, 2.0f));
    bd.density = CAR_MASS / (1.8f * 0.5f * 4.0f);
    bd.position = p;
    bd.orientation = q;
    bd.linear_damping = bd.angular_damping = 0.0f;
    p3_vehicle_def vd = p3_vehicle_def_default();
    vd.chassis = p3_world_create_body(w, &bd);
    vd.wheel_count = 4;
    for (int i = 0; i < 4; i++) vd.wheels[i].position = p3_v3(i & 1 ? -0.8f : 0.8f, -0.2f, i < 2 ? 1.4f : -1.4f);
    return p3_world_create_vehicle(w, &vd);
}

static float car_rest_y(const p3_vehicle *v)
{
    return 0.4f + 0.3f - CAR_MASS * 9.81f / 4.0f / v->wheels[0].stiffness + 0.2f;
}

/* rolling: every wheel's tyre surface moves with the ground, 4 wheels spinning up with the car */
static void car_rolling(p3_vehicle *v, float speed)
{
    p3_vec3 fwd = p3_rotate(v->chassis->orientation, v->forward);
    p3_body_set_velocity(v->chassis, p3_scale(fwd, speed), p3_v3_zero());
    for (int i = 0; i < v->wheel_count; i++) v->wheels[i].spin = speed / v->wheels[i].radius;
}

/* the chassis bounces on 4 springs at sqrt(4 k / m), settles at its sag, sleeps, and wakes when driven */
static void test_vehicle_suspension(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_vehicle *v = add_car(w, p3_v3(0.0f, 0.88f, 0.0f), p3_q_identity());
    CHECK(v != NULL, "the car should be created");
    if (!v) return;
    p3_body *c = v->chassis;
    for (int i = 0; i < 4; i++) v->wheels[i].damping = 0.0f;
    float rest = car_rest_y(v), k = v->wheels[0].stiffness;
    crossing_counter cc = { 0 };
    for (int s = 0; s < 240; s++) {
        p3_world_step(w, DT);
        count_crossing(&cc, c->position.y - rest, (float)(s + 1) * DT);
    }
    float expected = 2.0f * 3.14159265f / sqrtf(4.0f * k / CAR_MASS), period = mean_period(&cc);
    CHECK(fabsf(period - expected) < 0.02f * expected, "bounce period %.4f s, expected %.4f", period, expected);

    for (int i = 0; i < 4; i++) v->wheels[i].damping = 2500.0f;
    run(w, 3.0f);
    CHECK(fabsf(c->position.y - rest) < 0.002f, "the chassis rests at y %.4f, expected %.4f", c->position.y, rest);
    float total = 0.0f;
    for (int i = 0; i < 4; i++) {
        total += v->wheels[i].suspension_force;
        p3_vec3 p;
        p3_quat q;
        p3_vehicle_wheel_transform(v, i, &p, &q);
        CHECK(v->wheels[i].contact && fabsf(p.y - 0.4f) < 0.002f, "wheel %d centre at y %.4f, expected its radius", i, p.y);
    }
    CHECK(fabsf(total - CAR_MASS * 9.81f) < 0.005f * CAR_MASS * 9.81f, "the springs carry %.0f N, the car weighs %.0f",
          total, CAR_MASS * 9.81f);
    run(w, 2.0f);
    CHECK(!c->awake, "a parked car should fall asleep");
    v->wheels[2].drive_torque = 50.0f;
    p3_world_step(w, DT);
    CHECK(c->awake, "driving a wheel should wake the car");
    v->wheels[2].drive_torque = 0.0f;
    v->wheels[2].brake_torque = 100.0f;
    run(w, 4.0f);
    CHECK(!c->awake, "the car should fall asleep again");
    v->wheels[0].steering = 0.3f;
    p3_world_step(w, DT);
    CHECK(c->awake, "steering should wake the car");
    p3_world_destroy(w);
}

/* rear-wheel drive below the grip: a = 2 T / r / (m + 4 I / r^2), every wheel rolling */
static void test_vehicle_drive(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_vehicle *v = add_car(w, p3_v3(0.0f, 0.82f, 0.0f), p3_q_identity());
    p3_body *c = v->chassis;
    run(w, 1.0f);
    const float torque = 600.0f, r = v->wheels[0].radius, inertia = v->wheels[0].inertia;
    v->wheels[2].drive_torque = v->wheels[3].drive_torque = torque;
    run(w, 2.0f);
    float a = 2.0f * torque / r / (CAR_MASS + 4.0f * inertia / (r * r)), speed = p3_vehicle_speed(v);
    CHECK(fabsf(speed - 2.0f * a) < 0.02f * 2.0f * a, "speed %.3f m/s after 2 s, expected %.3f", speed, 2.0f * a);
    CHECK(c->position.z > 5.0f && fabsf(c->position.x) < 0.01f, "the car should drive straight along +z: (%.3f, %.3f)",
          c->position.x, c->position.z);
    for (int i = 0; i < 4; i++)
        CHECK(fabsf(v->wheels[i].spin * r - speed) < 0.05f, "wheel %d should roll: surface %.3f m/s, car %.3f", i,
              v->wheels[i].spin * r, speed);
    float spin_up = -inertia * a / (r * r); /* a free wheel is spun up by the ground pulling back on it */
    CHECK(v->wheels[2].longitudinal_force > 0.0f, "the ground should push the driven wheels forward (%.0f N)",
          v->wheels[2].longitudinal_force);
    CHECK(fabsf(v->wheels[0].longitudinal_force - spin_up) < 0.05f * -spin_up,
          "a free wheel takes %.1f N to spin up, expected %.1f", v->wheels[0].longitudinal_force, spin_up);
    CHECK(v->wheels[2].suspension_force > v->wheels[0].suspension_force, "accelerating moves weight to the rear");
    p3_world_destroy(w);
}

/* locked wheels skid to a stop in v^2 / (2 mu g); too much torque spins the wheels instead of the car */
static void test_vehicle_grip(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_vehicle *v = add_car(w, p3_v3(0.0f, 0.82f, 0.0f), p3_q_identity());
    p3_body *c = v->chassis;
    run(w, 1.0f);
    const float v0 = 15.0f;
    car_rolling(v, v0);
    for (int i = 0; i < 4; i++) v->wheels[i].brake_torque = 5000.0f;
    float z0 = c->position.z;
    int steps = 0, locked = 1;
    while (p3_vehicle_speed(v) > 0.001f && steps < 600) {
        p3_world_step(w, DT);
        if (++steps == 30)
            for (int i = 0; i < 4; i++) locked &= fabsf(v->wheels[i].spin) < 0.01f;
    }
    float expected = v0 * v0 / (2.0f * CAR_MU * 9.81f), distance = c->position.z - z0;
    CHECK(locked, "a 5000 N m brake should lock the wheels");
    CHECK(fabsf(distance - expected) < 0.03f * expected, "skidded %.2f m, expected %.2f", distance, expected);

    for (int i = 0; i < 4; i++) v->wheels[i].brake_torque = 0.0f;
    v->wheels[2].drive_torque = v->wheels[3].drive_torque = 3000.0f;
    run(w, 0.5f);
    float speed = p3_vehicle_speed(v), surface = v->wheels[2].spin * v->wheels[2].radius;
    CHECK(surface > speed + 1.0f, "3000 N m should spin the rear wheels: surface %.2f m/s, car %.2f", surface, speed);
    CHECK(v->wheels[2].longitudinal_slip > 1.0f, "a spinning wheel reports its slip (%.2f m/s)", v->wheels[2].longitudinal_slip);
    CHECK(speed < 0.5f * CAR_MU * 9.81f, "the car cannot accelerate faster than its grip: %.2f m/s in 0.5 s", speed);
    p3_world_destroy(w);
}

/* with Ackermann steering for a 10 m radius the car turns at speed / 10 rad/s; too fast, it slides */
static void test_vehicle_cornering(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_vehicle *v = add_car(w, p3_v3(0.0f, 0.82f, 0.0f), p3_q_identity());
    p3_body *c = v->chassis;
    run(w, 1.0f);
    const float radius = 10.0f, base = 2.8f, track = 1.6f;
    v->wheels[0].steering = atanf(base / (radius - 0.5f * track)); /* left turn: the left wheel is inside */
    v->wheels[1].steering = atanf(base / (radius + 0.5f * track));
    car_rolling(v, 4.0f);
    run(w, 1.5f);
    float speed = p3_vehicle_speed(v), yaw = c->angular_velocity.y;
    CHECK(fabsf(yaw / speed - 1.0f / radius) < 0.03f / radius, "turning at %.4f rad/s at %.3f m/s: radius %.2f m, expected %.1f",
          yaw, speed, speed / yaw, radius);
    CHECK(c->position.x > 0.5f, "a left turn heads towards +x (the left): x %.3f", c->position.x);
    for (int i = 0; i < 4; i++)
        CHECK(v->wheels[i].lateral_force > 0.0f, "every tyre should push the car to the left: wheel %d %.0f N", i,
              v->wheels[i].lateral_force);

    car_rolling(v, 20.0f);
    float most = 0.0f;
    for (int s = 0; s < 60; s++) {
        p3_vec3 before = c->linear_velocity;
        p3_world_step(w, DT);
        p3_vec3 change = p3_scale(p3_sub(c->linear_velocity, before), 1.0f / DT);
        float horizontal = sqrtf(change.x * change.x + change.z * change.z);
        if (s > 2 && horizontal > most) most = horizontal;
    }
    CHECK(most < 1.03f * CAR_MU * 9.81f, "at 20 m/s the tyres cannot turn the car harder than their grip: %.2f m/s^2 (%.2f)",
          most, CAR_MU * 9.81f);
    CHECK(fabsf(v->wheels[0].lateral_slip) > 0.5f, "the sliding front reports its slip (%.2f m/s)", v->wheels[0].lateral_slip);
    p3_world_destroy(w);
}

/* braked, the car holds on a 20 degree mesh slope; released, it rolls down at g sin / (1 + 4 I / (m r^2)) */
static void test_vehicle_slope(void)
{
    p3_world *w = new_world();
    const float slope = 20.0f * DEG;
    p3_mesh *mesh = plane_mesh(10, 40.0f, slope);
    add(w, P3_STATIC, p3_mesh_shape(mesh), p3_v3_zero(), p3_q_identity());
    p3_quat q = p3_q_mul(p3_q_axis_angle(p3_v3(0, 0, 1), -slope), p3_q_axis_angle(p3_v3(0, 1, 0), 90.0f * DEG));
    p3_vehicle *v = add_car(w, p3_v3(0.85f * sinf(slope), 0.85f * cosf(slope), 0.0f), q);
    p3_body *c = v->chassis;
    for (int i = 0; i < 4; i++) v->wheels[i].brake_torque = 3000.0f;
    run(w, 1.5f);
    p3_vec3 p0 = c->position;
    run(w, 2.0f);
    float moved = p3_len(p3_sub(c->position, p0));
    CHECK(moved < 0.02f, "a braked car should hold on 20 degrees: moved %.4f m", moved);
    for (int i = 0; i < 4; i++) v->wheels[i].brake_torque = 0.0f;
    float r = v->wheels[0].radius, s0 = p3_vehicle_speed(v);
    run(w, 1.0f);
    float a = 9.81f * sinf(slope) / (1.0f + 4.0f * v->wheels[0].inertia / (CAR_MASS * r * r));
    float speed = p3_vehicle_speed(v) - s0;
    CHECK(fabsf(speed - a) < 0.03f * a, "rolled down to %.3f m/s in 1 s, expected %.3f", speed, a);
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

/* over a bumpy mesh, steering: the car stays on its wheels and its numbers stay finite */
static void test_vehicle_terrain(void)
{
    p3_world *w = new_world();
    p3_mesh *mesh = terrain_mesh(40, 60.0f);
    add(w, P3_STATIC, p3_mesh_shape(mesh), p3_v3_zero(), p3_q_identity());
    p3_vehicle *v = add_car(w, p3_v3(0.0f, terrain_height(0.0f, 0.0f) + 1.2f, 0.0f), p3_q_identity());
    p3_body *c = v->chassis;
    v->wheels[2].drive_torque = v->wheels[3].drive_torque = 400.0f;
    int ok = 1, grounded = 0;
    for (int s = 0; s < 360; s++) {
        v->wheels[0].steering = v->wheels[1].steering = 0.25f * sinf((float)s * DT * 1.5f);
        p3_world_step(w, DT);
        ok &= finite3(c->position) && finite3(c->linear_velocity) && finite3(c->angular_velocity);
        for (int i = 0; i < 4; i++) grounded += v->wheels[i].contact;
    }
    CHECK(ok, "the car's state should stay finite");
    CHECK(axis_y(c).y > 0.7f, "the car should stay on its wheels: up.y %.3f", axis_y(c).y);
    CHECK(grounded > 360 * 4 * 6 / 10, "the wheels should touch the terrain most of the time (%d of %d)", grounded, 360 * 4);
    CHECK(p3_len(p3_v3(c->position.x, 0.0f, c->position.z)) > 10.0f, "the car should have driven away: (%.2f, %.2f)",
          c->position.x, c->position.z);
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

/* a car parked on a dynamic platform sleeps with it, falls when it is destroyed; validation and destroying */
static void test_vehicle_world(void)
{
    p3_world *w = new_world();
    p3_body *floor = ground(w);
    p3_body *deck = add(w, P3_DYNAMIC, p3_box(p3_v3(2.0f, 0.25f, 3.0f)), p3_v3(0.0f, 0.25f, 0.0f), p3_q_identity());
    p3_vehicle *v = add_car(w, p3_v3(0.0f, 0.5f + 0.82f, 0.0f), p3_q_identity());
    p3_body *c = v->chassis;
    run(w, 4.0f);
    CHECK(v->wheels[0].ground == deck && v->wheels[3].ground == deck, "the car should stand on the platform");
    CHECK(!c->awake && !deck->awake, "car and platform should sleep together");
    p3_body_apply_impulse(deck, p3_v3(100.0f, 0.0f, 0.0f), deck->position);
    p3_world_step(w, DT);
    CHECK(c->awake, "pushing the platform should wake the car on it");
    run(w, 3.0f);
    p3_world_destroy_body(w, deck);
    CHECK(!v->wheels[0].contact && v->wheels[0].ground == NULL, "no wheel should stand on a destroyed body");
    run(w, 2.0f);
    CHECK(v->wheels[0].ground == floor && fabsf(c->position.y - car_rest_y(v)) < 0.01f,
          "the car should land on the floor: y %.3f", c->position.y);
    CHECK(p3_world_get_stats(w).vehicles == 1, "%d vehicles, expected 1", p3_world_get_stats(w).vehicles);
    int index = v->index;
    p3_world_destroy_body(w, c);
    CHECK(p3_world_vehicle(w, index) == NULL, "destroying the chassis should destroy the vehicle");

    p3_world_def wd = p3_world_def_default();
    wd.max_vehicles = 1;
    p3_world *small = p3_world_create(&wd);
    p3_body *box = add(small, P3_DYNAMIC, p3_box(p3_v3(1, 0.3f, 2)), p3_v3_zero(), p3_q_identity());
    p3_body *wall = add(small, P3_STATIC, p3_box(p3_v3(1, 1, 1)), p3_v3(5, 0, 0), p3_q_identity());
    p3_vehicle_def vd = p3_vehicle_def_default();
    vd.wheel_count = 4;
    vd.chassis = wall;
    CHECK(p3_world_create_vehicle(small, &vd) == NULL, "a static chassis is invalid");
    vd.chassis = box;
    vd.wheel_count = 0;
    CHECK(p3_world_create_vehicle(small, &vd) == NULL, "a vehicle needs wheels");
    vd.wheel_count = P3_MAX_WHEELS + 1;
    CHECK(p3_world_create_vehicle(small, &vd) == NULL, "too many wheels");
    vd.wheel_count = 4;
    vd.wheels[3].radius = 0.0f;
    CHECK(p3_world_create_vehicle(small, &vd) == NULL, "a wheel with no radius is invalid");
    vd.wheels[3].radius = 0.4f;
    vd.forward = p3_v3(0, 2, 0);
    CHECK(p3_world_create_vehicle(small, &vd) == NULL, "forward cannot be along up");
    vd.forward = p3_v3(1, 1, 0);
    p3_vehicle *ok = p3_world_create_vehicle(small, &vd);
    CHECK(ok && fabsf(p3_dot(ok->forward, ok->up)) < 1e-6f && fabsf(p3_len(ok->forward) - 1.0f) < 1e-6f,
          "forward should be made perpendicular to up and unit length");
    CHECK(p3_world_create_vehicle(small, &vd) == NULL, "a full world should refuse a vehicle");
    p3_world_destroy(small);
    p3_world_destroy(w);
}

/* gravity changed on a world whose bodies sleep: they wake and fall the new way, at its g */
static void test_set_gravity(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_body *ball = add(w, P3_DYNAMIC, p3_sphere(0.5f), p3_v3(0.0f, 0.5f, 0.0f), p3_q_identity());
    run(w, 3.0f);
    CHECK(!ball->awake, "the ball rests and sleeps");
    p3_world_set_gravity(w, p3_v3(0.0f, 4.0f, 0.0f));
    CHECK(ball->awake && p3_world_gravity(w).y == 4.0f, "set: awake %d, gravity %g", ball->awake, p3_world_gravity(w).y);
    run(w, 1.0f);
    /* up and away from the ground at 4 m/s^2 (less the damping of 0.01 a second) */
    CHECK(fabsf(ball->linear_velocity.y - 4.0f) < 0.1f, "after 1 s up: %g m/s", ball->linear_velocity.y);
    p3_world_destroy(w);
}

/* how many floats apart a and b are (both finite) */
static long ulps(float a, float b)
{
    int32_t ia, ib;
    memcpy(&ia, &a, 4);
    memcpy(&ib, &b, 4);
    if (ia < 0) ia = (int32_t)(0x80000000u - (uint32_t)ia);
    if (ib < 0) ib = (int32_t)(0x80000000u - (uint32_t)ib);
    return labs((long)ia - (long)ib);
}

/* p3_sin_cos and p3_atan2 against the C library's double sin, cos and atan2 rounded to float: within one unit in the
   last place, exact where the answer is exact, NaN for NaN */
static void test_trig(void)
{
    volatile float zero = 0.0f; /* not folded: a constant 1 / 0 is an error to some compilers */
    float s, c;
    long worst_s = 0, worst_c = 0, worst_a = 0;
    p3_sin_cos(0.0f, &s, &c);
    CHECK(s == 0.0f && c == 1.0f, "sin, cos 0 = %g, %g", s, c);
    p3_sin_cos(1e-20f, &s, &c);
    CHECK(s == 1e-20f && c == 1.0f, "sin, cos 1e-20 = %g, %g", s, c);
    for (int i = -200000; i <= 200000; i++) {
        float x = (float)i * 0.000731f; /* -146 .. 146 radians, about 23 turns each way */
        p3_sin_cos(x, &s, &c);
        long es = ulps(s, (float)sin((double)x)), ec = ulps(c, (float)cos((double)x));
        if (fabs(sin((double)x)) > 1e-6 && es > worst_s) worst_s = es;
        if (fabs(cos((double)x)) > 1e-6 && ec > worst_c) worst_c = ec;
    }
    CHECK(worst_s <= 1 && worst_c <= 1, "sin %ld, cos %ld units in the last place off", worst_s, worst_c);
    p3_sin_cos(3.14159265f, &s, &c); /* the float nearest pi is a little more than pi */
    CHECK(s == (float)sin((double)3.14159265f) && c == -1.0f, "sin, cos pi = %g, %g", s, c);
    p3_sin_cos(1.0f / zero, &s, &c);
    CHECK(s != s && c != c, "sin, cos of infinity = %g, %g", s, c);

    CHECK(p3_atan2(0.0f, 0.0f) == 0.0f && p3_atan2(0.0f, 1.0f) == 0.0f, "atan2 of 0");
    CHECK(p3_atan2(1.0f, 0.0f) == (float)(3.14159265358979 / 2) && p3_atan2(-1.0f, 0.0f) == -(float)(3.14159265358979 / 2),
          "atan2 of the y axis = %.9g", p3_atan2(1.0f, 0.0f));
    CHECK(p3_atan2(0.0f, -1.0f) == (float)3.14159265358979 && p3_atan2(1.0f, 1.0f) == (float)(3.14159265358979 / 4),
          "atan2(0, -1) = %.9g, atan2(1, 1) = %.9g", p3_atan2(0.0f, -1.0f), p3_atan2(1.0f, 1.0f));
    for (int i = 0; i < 4000; i++) {
        float angle = (float)i * 0.0015707963f - 3.14159265f, r = 0.001f + (float)(i % 7) * 3.0f;
        float y = r * (float)sin((double)angle), x = r * (float)cos((double)angle);
        long e = ulps(p3_atan2(y, x), (float)atan2((double)y, (double)x));
        if (e > worst_a) worst_a = e;
    }
    CHECK(worst_a <= 1, "atan2 %ld units in the last place off", worst_a);
    CHECK(p3_atan2(zero / zero, 1.0f) != p3_atan2(zero / zero, 1.0f), "atan2 of NaN");
}

/* ---- cylinders ------------------------------------------------------------------------------------------------ */

static p3_quat lying_x(void) { return p3_q_axis_angle(p3_v3(0.0f, 0.0f, 1.0f), 90.0f * DEG); } /* local Y along X */

static void test_cylinder_stands_and_lies(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_body *up = add(w, P3_DYNAMIC, p3_cylinder(0.3f, 0.5f), p3_v3(0.0f, 2.0f, 0.0f), p3_q_identity());
    p3_body *side = add(w, P3_DYNAMIC, p3_cylinder(0.3f, 0.5f), p3_v3(3.0f, 2.0f, 0.0f), lying_x());
    run(w, 3.0f);
    CHECK(fabsf(up->position.y - 0.5f) < 0.01f && axis_y(up).y > 0.999f, "standing cylinder at %.4f, axis y %.4f",
          up->position.y, axis_y(up).y);
    CHECK(fabsf(side->position.y - 0.3f) < 0.01f && fabsf(axis_y(side).y) < 0.01f, "lying cylinder at %.4f, axis y %.4f",
          side->position.y, axis_y(side).y);
    CHECK(fabsf(side->position.x - 3.0f) < 0.02f && fabsf(side->position.z) < 0.02f, "lying cylinder rolled away to %.3f, %.3f",
          side->position.x, side->position.z);
    run(w, 2.0f);
    CHECK(!up->awake && !side->awake, "both should sleep (%d, %d)", up->awake, side->awake);
    p3_world_destroy(w);
}

static void test_cylinder_rolls_down_ramp(void)
{
    const float slope = 20.0f * DEG, r = 0.3f;
    p3_mesh *mesh = plane_mesh(16, 30.0f, slope);
    p3_world *w = new_world();
    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_mesh_shape(mesh);
    p3_world_create_body(w, &bd);
    /* lying across the slope (its axis along Z), its side one radius above the ramp */
    p3_vec3 n = p3_v3(sinf(slope), cosf(slope), 0.0f);
    p3_body *c = add(w, P3_DYNAMIC, p3_cylinder(r, 0.5f), p3_scale(n, r), p3_q_axis_angle(p3_v3(1.0f, 0.0f, 0.0f), 90.0f * DEG));
    c->linear_damping = c->angular_damping = 0.0f;
    p3_vec3 start = c->position;
    run(w, 1.0f);
    float travelled = p3_len(p3_sub(c->position, start));
    float expected = 0.5f * (2.0f / 3.0f) * 9.81f * sinf(slope);
    CHECK(fabsf(travelled - expected) < 0.08f * expected, "rolled %.3f m in 1 s, expected %.3f (2/3 g sin)", travelled, expected);
    CHECK(fabsf(p3_dot(c->position, n) - r) < 0.02f, "cylinder left the ramp surface: %.3f", p3_dot(c->position, n));
    CHECK(fabsf(axis_y(c).z) > 0.995f, "cylinder turned off its rolling axis: %.4f", axis_y(c).z);
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

static void test_cylinder_falls_over(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_quat tilt = p3_q_axis_angle(p3_v3(0.0f, 0.0f, 1.0f), 25.0f * DEG);
    p3_body *c = add(w, P3_DYNAMIC, p3_cylinder(0.2f, 0.8f), p3_v3(0.0f, 0.9f, 0.0f), tilt);
    run(w, 5.0f);
    CHECK(fabsf(axis_y(c).y) < 0.02f && fabsf(c->position.y - 0.2f) < 0.01f, "tall cylinder should lie down: axis y %.3f, height %.3f",
          axis_y(c).y, c->position.y);
    p3_world_destroy(w);
}

static void test_cylinder_pairs(void)
{
    p3_mesh *mesh = plane_mesh(8, 20.0f, 0.0f);
    p3_world *w = new_world();
    ground(w);
    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_mesh_shape(mesh);
    bd.position = p3_v3(20.0f, 0.0f, 0.0f);
    p3_world_create_body(w, &bd);
    /* a cylinder on a cylinder, a sphere on a cylinder, a cylinder on a box, a capsule across a lying cylinder */
    p3_body *low = add(w, P3_DYNAMIC, p3_cylinder(0.4f, 0.5f), p3_v3(0.0f, 0.6f, 0.0f), p3_q_identity());
    p3_body *high = add(w, P3_DYNAMIC, p3_cylinder(0.3f, 0.5f), p3_v3(0.0f, 1.7f, 0.0f), p3_q_identity());
    p3_body *drum = add(w, P3_DYNAMIC, p3_cylinder(0.4f, 0.3f), p3_v3(3.0f, 0.4f, 0.0f), p3_q_identity());
    p3_body *ball = add(w, P3_DYNAMIC, p3_sphere(0.25f), p3_v3(3.0f, 1.5f, 0.0f), p3_q_identity());
    p3_body *box = add(w, P3_DYNAMIC, p3_box(p3_v3(0.5f, 0.5f, 0.5f)), p3_v3(-3.0f, 0.6f, 0.0f), p3_q_identity());
    p3_body *top = add(w, P3_DYNAMIC, p3_cylinder(0.3f, 0.4f), p3_v3(-3.0f, 1.6f, 0.0f), p3_q_identity());
    p3_body *on_mesh = add(w, P3_DYNAMIC, p3_cylinder(0.3f, 0.5f), p3_v3(20.5f, 1.0f, 0.5f), p3_q_identity());
    p3_body *log = add(w, P3_DYNAMIC, p3_cylinder(0.3f, 1.0f), p3_v3(0.0f, 0.4f, 4.0f), lying_x());
    p3_body *cap = add(w, P3_DYNAMIC, p3_capsule(0.2f, 0.4f), p3_v3(0.0f, 1.2f, 4.0f), p3_q_axis_angle(p3_v3(1.0f, 0.0f, 0.0f), 90.0f * DEG));
    run(w, 4.0f);
    CHECK(fabsf(low->position.y - 0.5f) < 0.01f && fabsf(high->position.y - 1.5f) < 0.02f, "cylinder stack at %.3f, %.3f",
          low->position.y, high->position.y);
    CHECK(fabsf(ball->position.y - 0.85f) < 0.02f, "sphere on a cylinder at %.3f, expected 0.85", ball->position.y);
    CHECK(fabsf(top->position.y - 1.4f) < 0.02f, "cylinder on a box at %.3f, expected 1.4", top->position.y);
    CHECK(fabsf(on_mesh->position.y - 0.5f) < 0.01f && axis_y(on_mesh).y > 0.999f, "cylinder on a mesh at %.3f", on_mesh->position.y);
    CHECK(fabsf(log->position.y - 0.3f) < 0.01f && fabsf(cap->position.y - 0.8f) < 0.03f, "capsule on a log at %.3f, log at %.3f",
          cap->position.y, log->position.y);
    CHECK(fabsf(drum->position.y - 0.3f) < 0.01f && fabsf(box->position.y - 0.5f) < 0.01f, "drum %.3f, box %.3f",
          drum->position.y, box->position.y);
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

static void test_cylinder_raycast(void)
{
    p3_world *w = new_world();
    p3_body *c = add(w, P3_STATIC, p3_cylinder(0.3f, 0.5f), p3_v3(6.0f, 1.0f, 0.0f), p3_q_identity());
    p3_body *tilted = add(w, P3_STATIC, p3_cylinder(0.3f, 0.5f), p3_v3(-6.0f, 1.0f, 0.0f), lying_x());
    p3_raycast_hit hit;
    int ok = p3_world_raycast(w, p3_v3(6.0f, 1.2f, -5.0f), p3_v3(0.0f, 0.0f, 1.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.body == c && fabsf(hit.distance - 4.7f) < 1e-3f && hit.normal.z < -0.999f, "side ray: dist %.4f",
          ok ? hit.distance : 0.0f);
    ok = p3_world_raycast(w, p3_v3(6.1f, 5.0f, 0.1f), p3_v3(0.0f, -1.0f, 0.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.body == c && fabsf(hit.distance - 3.5f) < 1e-3f && hit.normal.y > 0.999f, "cap ray: dist %.4f",
          ok ? hit.distance : 0.0f);
    ok = p3_world_raycast(w, p3_v3(6.29f, 5.0f, 0.29f), p3_v3(0.0f, -1.0f, 0.0f), 100.0f, NULL, &hit);
    CHECK(!ok, "a ray past the rim should miss");
    ok = p3_world_raycast(w, p3_v3(6.0f, 1.0f, 0.0f), p3_v3(0.0f, 1.0f, 0.0f), 100.0f, NULL, &hit);
    CHECK(!ok, "a ray from inside should miss");
    ok = p3_world_raycast(w, p3_v3(-10.0f, 1.0f, 0.0f), p3_v3(1.0f, 0.0f, 0.0f), 100.0f, NULL, &hit);
    CHECK(ok && hit.body == tilted && fabsf(hit.distance - 3.5f) < 1e-3f && hit.normal.x < -0.999f, "end of a lying one: dist %.4f",
          ok ? hit.distance : 0.0f);
    p3_world_destroy(w);
}

/* ---- filtering, sensors, centre of mass ------------------------------------------------------------------------ */

static void test_layers(void)
{
    p3_world *w = new_world();
    p3_body *g = ground(w);
    p3_body_set_filter(g, 2, P3_ALL_LAYERS);
    p3_body *stays = add(w, P3_DYNAMIC, p3_sphere(0.5f), p3_v3(0.0f, 1.0f, 0.0f), p3_q_identity());
    p3_body *through = add(w, P3_DYNAMIC, p3_sphere(0.5f), p3_v3(2.0f, 1.0f, 0.0f), p3_q_identity());
    p3_body_set_filter(through, 1, 1);                     /* collides with layer 1 only */
    p3_body *unwanted = add(w, P3_DYNAMIC, p3_sphere(0.5f), p3_v3(4.0f, 1.0f, 0.0f), p3_q_identity());
    p3_body_set_filter(unwanted, 4, P3_ALL_LAYERS);        /* the ground's mask lets it through, but ... */
    p3_body_set_filter(g, 2, ~4u);                         /* ... not any more */
    p3_body *later = add(w, P3_DYNAMIC, p3_sphere(0.5f), p3_v3(6.0f, 1.0f, 0.0f), p3_q_identity());
    run(w, 3.0f);
    CHECK(fabsf(stays->position.y - 0.5f) < 0.02f, "sphere on the ground at %.3f", stays->position.y);
    CHECK(through->position.y < -5.0f && unwanted->position.y < -5.0f, "masked out spheres at %.1f, %.1f, should fall",
          through->position.y, unwanted->position.y);
    CHECK(fabsf(later->position.y - 0.5f) < 0.02f && !later->awake, "the last sphere should rest and sleep (%d)", later->awake);
    p3_body_set_filter(later, 1, 1);                       /* asleep on the ground: it must wake up and fall */
    run(w, 1.0f);
    CHECK(later->position.y < 0.0f, "a sphere whose mask lost the ground stays at %.3f", later->position.y);

    p3_raycast_hit hit;
    int ok = p3_world_raycast_mask(w, p3_v3(0.0f, 5.0f, 0.0f), p3_v3(0.0f, -1.0f, 0.0f), 10.0f, NULL, 2, &hit);
    CHECK(ok && hit.body == g, "a ray with the ground's layer should hit it");
    ok = p3_world_raycast_mask(w, p3_v3(0.0f, 5.0f, 0.0f), p3_v3(0.0f, -1.0f, 0.0f), 10.0f, NULL, 1, &hit);
    CHECK(ok && hit.body == stays, "a ray with layer 1 should hit the sphere only");
    ok = p3_world_raycast_mask(w, p3_v3(1.0f, 5.0f, 0.0f), p3_v3(0.0f, -1.0f, 0.0f), 10.0f, NULL, 1, &hit);
    CHECK(!ok, "a ray with layer 1 should go through the ground");

    /* wheels touch what the chassis collides with */
    p3_body *chassis = add(w, P3_DYNAMIC, p3_box(p3_v3(1.0f, 0.2f, 2.0f)), p3_v3(10.0f, 0.6f, 0.0f), p3_q_identity());
    p3_vehicle_def vd = p3_vehicle_def_default();
    vd.chassis = chassis;
    vd.wheel_count = 4;
    for (int i = 0; i < 4; i++) {
        vd.wheels[i] = p3_wheel_def_default();
        vd.wheels[i].position = p3_v3(i & 1 ? 0.9f : -0.9f, 0.0f, i & 2 ? 1.5f : -1.5f);
    }
    p3_vehicle *v = p3_world_create_vehicle(w, &vd);
    p3_world_step(w, DT);
    int touching = 0;
    for (int i = 0; i < 4; i++) touching += v->wheels[i].contact;
    CHECK(touching == 4, "the car's wheels should stand on the ground (%d)", touching);
    p3_body_set_filter(chassis, 1, 1);
    p3_world_step(w, DT);
    touching = 0;
    for (int i = 0; i < 4; i++) touching += v->wheels[i].contact;
    CHECK(touching == 0, "the wheels of a car whose mask lost the ground still touch it (%d)", touching);
    /* and the other way: the ground's mask must have the chassis's layer */
    p3_body_set_filter(chassis, 1, P3_ALL_LAYERS);
    p3_body_set_filter(g, 2, P3_ALL_LAYERS & ~1u);
    p3_world_step(w, DT);
    touching = 0;
    for (int i = 0; i < 4; i++) touching += v->wheels[i].contact;
    CHECK(touching == 0, "the wheels touch a ground whose mask leaves the car's layer out (%d)", touching);
    p3_body_set_filter(g, 2, P3_ALL_LAYERS);
    p3_world_step(w, DT);
    touching = 0;
    for (int i = 0; i < 4; i++) touching += v->wheels[i].contact;
    CHECK(touching == 4, "the wheels should find the ground again (%d)", touching);
    p3_world_destroy(w);
}

static int sensor_sees(p3_world *w, const p3_body *sensor, const p3_body *other)
{
    int count;
    const p3_manifold *m = p3_world_manifolds(w, &count);
    for (int i = 0; i < count; i++)
        if (m[i].sensor && ((m[i].a == sensor && m[i].b == other) || (m[i].b == sensor && m[i].a == other))) return 1;
    return 0;
}

static void test_sensor(void)
{
    p3_world *w = new_world(), *plain = new_world();
    ground(w);
    ground(plain);
    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_box(p3_v3(1.0f, 1.0f, 1.0f));
    bd.position = p3_v3(0.0f, 2.0f, 0.0f);
    bd.sensor = 1;
    p3_body *zone = p3_world_create_body(w, &bd);
    p3_body *ball = add(w, P3_DYNAMIC, p3_sphere(0.5f), p3_v3(0.0f, 5.0f, 0.0f), p3_q_identity());
    p3_body *twin = add(plain, P3_DYNAMIC, p3_sphere(0.5f), p3_v3(0.0f, 5.0f, 0.0f), p3_q_identity());
    int seen = 0, before = 0, same = 1;
    for (int i = 0; i < 120; i++) {
        p3_world_step(w, DT);
        p3_world_step(plain, DT);
        int in = ball->position.y - 0.5f <= 3.0f && ball->position.y + 0.5f >= 1.0f;
        int sees = sensor_sees(w, zone, ball);
        if (sees) seen++;
        if (sees != in && fabsf(ball->position.y - 3.5f) > 0.2f && fabsf(ball->position.y - 0.5f) > 0.2f) before++;
        same &= ball->position.y == twin->position.y;
    }
    CHECK(seen > 5 && before == 0, "the sensor saw the falling ball in %d steps, %d of them wrong", seen, before);
    CHECK(same, "a sensor must not change how the ball falls");
    CHECK(fabsf(ball->position.y - 0.5f) < 0.02f, "the ball should land on the ground, not on the sensor: %.3f", ball->position.y);
    p3_raycast_hit hit;
    int ok = p3_world_raycast(w, p3_v3(0.0f, 5.0f, 0.0f), p3_v3(0.0f, -1.0f, 0.0f), 10.0f, NULL, &hit);
    CHECK(ok && hit.body == ball, "a ray should go through the sensor");

    /* a box someone stands on turns into a sensor: they fall through */
    p3_body *shelf = add(w, P3_STATIC, p3_box(p3_v3(1.0f, 0.1f, 1.0f)), p3_v3(5.0f, 2.0f, 0.0f), p3_q_identity());
    p3_body *on = add(w, P3_DYNAMIC, p3_box(p3_v3(0.3f, 0.3f, 0.3f)), p3_v3(5.0f, 2.45f, 0.0f), p3_q_identity());
    run(w, 3.0f);
    CHECK(fabsf(on->position.y - 2.4f) < 0.02f && !on->awake, "the box should rest on the shelf (%.3f)", on->position.y);
    p3_body_set_sensor(shelf, 1);
    run(w, 2.0f);
    CHECK(fabsf(on->position.y - 0.3f) < 0.02f, "the box should fall through the sensor shelf: %.3f", on->position.y);
    p3_world_destroy(w);
    p3_world_destroy(plain);
}

static void test_center_of_mass(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_quat tilt = p3_q_axis_angle(p3_v3(0.0f, 0.0f, 1.0f), 25.0f * DEG);
    p3_vec3 h = p3_v3(0.2f, 0.8f, 0.2f);
    p3_body *plain = add(w, P3_DYNAMIC, p3_box(h), p3_v3(0.0f, 0.9f, 0.0f), tilt);
    p3_body *weeble = add(w, P3_DYNAMIC, p3_box(h), p3_v3(3.0f, 0.9f, 0.0f), tilt);
    p3_vec3 shape_at = p3_body_shape_position(weeble);
    p3_world_set_center_of_mass(w, weeble, p3_v3(0.0f, -0.7f, 0.0f));
    p3_vec3 moved = p3_sub(weeble->position, shape_at), expected = p3_rotate(tilt, p3_v3(0.0f, -0.7f, 0.0f));
    CHECK(p3_len(p3_sub(p3_body_shape_position(weeble), shape_at)) < 1e-5f && p3_len(p3_sub(moved, expected)) < 1e-5f,
          "the shape should stay and the centre move by 0.7 down its axis");
    run(w, 5.0f);
    CHECK(fabsf(axis_y(plain).y) < 0.02f, "the tall box should fall over (axis y %.3f)", axis_y(plain).y);
    CHECK(axis_y(weeble).y > 0.999f && fabsf(p3_body_shape_position(weeble).y - 0.8f) < 0.01f,
          "the box with its centre of mass low should stand up again (axis y %.3f)", axis_y(weeble).y);

    /* back to the middle: it moves nothing but the centre */
    p3_world_set_center_of_mass(w, weeble, p3_v3_zero());
    CHECK(p3_len(p3_sub(weeble->position, p3_body_shape_position(weeble))) < 1e-6f, "the centre should be the shape's again");

    /* the wheels and a joint's anchor stay where they were on the body */
    p3_body *car = add(w, P3_DYNAMIC, p3_box(p3_v3(1.0f, 0.2f, 2.0f)), p3_v3(10.0f, 3.0f, 0.0f), p3_q_identity());
    p3_vehicle_def vd = p3_vehicle_def_default();
    vd.chassis = car;
    vd.wheel_count = 1;
    vd.wheels[0].position = p3_v3(0.9f, 0.0f, 1.5f);
    p3_vehicle *v = p3_world_create_vehicle(w, &vd);
    p3_joint_def jd = p3_joint_def_default();
    jd.type = P3_JOINT_BALL;
    jd.b = car;
    jd.anchor = p3_v3(10.0f, 3.0f, 2.0f);
    p3_joint *j = p3_world_create_joint(w, &jd);
    p3_vec3 mount = p3_body_to_world(car, v->wheels[0].position), anchor = p3_body_to_world(car, j->local_anchor_b);
    p3_world_set_center_of_mass(w, car, p3_v3(0.0f, -0.5f, 0.3f));
    CHECK(p3_len(p3_sub(p3_body_to_world(car, v->wheels[0].position), mount)) < 1e-5f &&
          p3_len(p3_sub(p3_body_to_world(car, j->local_anchor_b), anchor)) < 1e-5f, "the wheel or the anchor moved");
    p3_world_destroy(w);
}

/* ---- cloth --------------------------------------------------------------------------------------------------- */

#define MAX_GRID 41
static p3_vec3 grid_positions[MAX_GRID * MAX_GRID];
static uint32_t grid_indices[(MAX_GRID - 1) * (MAX_GRID - 1) * 6];

/* a sheet lying on the XZ plane; vertex (column, row) is row * (columns + 1) + column */
static p3_cloth_def sheet(int columns, int rows, float width, float height, p3_vec3 at)
{
    p3_cloth_grid(columns, rows, width, height, grid_positions, grid_indices);
    p3_cloth_def cd = p3_cloth_def_default();
    cd.positions = &grid_positions[0].x;
    cd.vertex_count = (columns + 1) * (rows + 1);
    cd.indices = grid_indices;
    cd.triangle_count = columns * rows * 2;
    cd.position = at;
    return cd;
}

static p3_quat hanging(void) { return p3_q_axis_angle(p3_v3(1.0f, 0.0f, 0.0f), 90.0f * DEG); } /* row 0 on top */

static int cloth_finite(const p3_cloth *c)
{
    for (int i = 0; i < c->particle_count; i++)
        if (!finite3(c->positions[i])) return 0;
    return 1;
}

/* the longest any edge is against its rest length */
static float worst_stretch(const p3_cloth *c, const p3_cloth_def *cd)
{
    float worst = 0.0f;
    const uint32_t *idx = (const uint32_t *)cd->indices;
    for (int t = 0; t < cd->triangle_count * 3; t++) {
        int a = (int)idx[t], b = (int)idx[t % 3 == 2 ? t - 2 : t + 1];
        float rest = p3_len(p3_sub(grid_positions[a], grid_positions[b]));
        worst = p3_maxf(worst, p3_len(p3_sub(p3_cloth_position(c, a), p3_cloth_position(c, b))) / rest);
    }
    return worst;
}

static void test_cloth_terminal_velocity(void)
{
    p3_world *w = new_world();
    p3_cloth_def cd = sheet(10, 10, 1.0f, 1.0f, p3_v3(0.0f, 100.0f, 0.0f));
    cd.damping = 0.0f;
    p3_cloth *c = p3_world_create_cloth(w, &cd);
    run(w, 3.0f);
    /* weight = drag: density g = 1/2 rho Cd v^2 */
    float expected = sqrtf(2.0f * cd.density * 9.81f / (1.2f * cd.drag)), v = -p3_cloth_velocity(c, 60).y;
    CHECK(fabsf(v - expected) < 0.02f * expected, "falls at %.3f m/s, expected %.3f", v, expected);
    CHECK(fabsf(c->mass - 0.2f) < 1e-4f, "1 m^2 weighs %.4f kg", c->mass);
    cd.drag = 0.0f;
    p3_cloth *d = p3_world_create_cloth(w, &cd);
    run(w, 1.0f);
    v = -p3_cloth_velocity(d, 60).y;
    CHECK(fabsf(v - 9.81f) < 0.05f, "without air it falls at %.3f m/s after 1 s", v);
    p3_world_destroy(w);
}

static void test_cloth_stretch(void)
{
    p3_world *w = new_world();
    p3_cloth_def cd = sheet(20, 40, 1.0f, 2.0f, p3_v3(0.0f, 3.0f, 0.0f));
    cd.orientation = hanging();
    cd.damping = 2.0f;
    p3_cloth *c = p3_world_create_cloth(w, &cd);
    for (int i = 0; i <= 20; i++) p3_cloth_attach(c, i, NULL);
    run(w, 5.0f);
    float length = p3_cloth_position(c, 10).y - p3_cloth_position(c, 40 * 21 + 10).y;
    CHECK(length > 1.99f && length < 2.08f, "a 2 m curtain hangs %.3f m long", length);
    CHECK(fabsf(p3_cloth_position(c, 0).y - 4.0f) < 1e-4f, "the top moved to %.4f", p3_cloth_position(c, 0).y);

    /* a soft one stretches as its stiffness says: density g L^2 / (2 K) */
    cd.stretch_stiffness = 20.0f;
    cd.bend_stiffness = 0.0f;
    p3_cloth *s = p3_world_create_cloth(w, &cd);
    for (int i = 0; i <= 20; i++) p3_cloth_attach(s, i, NULL);
    run(w, 8.0f);
    length = p3_cloth_position(s, 10).y - p3_cloth_position(s, 40 * 21 + 10).y;
    float expected = 0.2f * 9.81f * 4.0f / (2.0f * 20.0f);
    CHECK(length - 2.0f > 0.5f * expected && length - 2.0f < 1.3f * expected, "a soft curtain stretches by %.3f m, expected about %.3f",
          length - 2.0f, expected);
    p3_world_destroy(w);
}

static void test_cloth_bend(void)
{
    p3_world *w = new_world();
    p3_cloth_def cd = sheet(4, 7, 0.1f, 0.175f, p3_v3(0.0f, 1.0f, 0.0f));
    cd.bend_stiffness = 0.008f;
    cd.substeps = 16;
    cd.damping = 3.0f;
    p3_cloth *c = p3_world_create_cloth(w, &cd);
    for (int i = 0; i < 10; i++) p3_cloth_attach(c, i, NULL); /* two rows: held flat */
    run(w, 6.0f);
    float length = 0.175f - 0.025f, sag = 1.0f - p3_cloth_position(c, 7 * 5 + 2).y;
    float expected = 0.2f * 9.81f * length * length * length * length / (8.0f * 0.008f);
    CHECK(fabsf(sag - expected) < 0.35f * expected, "the end sags %.4f m, a plate's %.4f", sag, expected);
    p3_world_destroy(w);
}

static void test_cloth_fold(void)
{
    /* a strip whose rest shape is a right angle, laid out flat without gravity: it folds back, the way it was */
    for (int up = 0; up < 2; up++) {
        p3_world *w = new_world();
        p3_world_set_gravity(w, p3_v3_zero());
        float y = up ? 0.1f : -0.1f;
        float bent[12] = { 0, 0, 0,  0, 0, 0.1f,  0.1f, 0, 0,  0, y, 0 };
        uint16_t idx[6] = { 0, 1, 2, 0, 3, 1 };
        p3_cloth_def cd = p3_cloth_def_default();
        cd.positions = bent;
        cd.vertex_count = 4;
        cd.indices = idx;
        cd.index_size = 2;
        cd.triangle_count = 2;
        cd.bend_stiffness = 0.01f;
        cd.damping = 5.0f;
        cd.can_sleep = 0;
        p3_cloth *c = p3_world_create_cloth(w, &cd);
        for (int i = 0; i < 3; i++) p3_cloth_attach(c, i, NULL);
        p3_cloth_set_target(c, 3, p3_v3(-0.099f, -0.01f * y, 0.0f), 0.0f);
        run(w, 0.5f);
        p3_cloth_release(c, 3);
        run(w, 5.0f);
        p3_vec3 p = p3_cloth_position(c, 3);
        CHECK(fabsf(p.x) < 0.01f && fabsf(p.y - y) < 0.01f, "folds back to %.3f, %.3f, expected 0, %.1f", p.x, p.y, y);
        p3_world_destroy(w);
    }
}

static void test_cloth_slope(void)
{
    const float slope = 30.0f * DEG;
    p3_mesh *mesh = plane_mesh(16, 30.0f, slope);
    for (int on_mesh = 0; on_mesh < 2; on_mesh++) {
        p3_world *w = new_world();
        p3_vec3 n = p3_v3(sinf(slope), cosf(slope), 0.0f);
        p3_quat q = p3_q_axis_angle(p3_v3(0.0f, 0.0f, 1.0f), -slope);
        p3_body *ramp = on_mesh ? add(w, P3_STATIC, p3_mesh_shape(mesh), p3_v3_zero(), p3_q_identity())
                                : add(w, P3_STATIC, p3_box(p3_v3(15.0f, 0.5f, 15.0f)), p3_scale(n, -0.5f), q);
        ramp->friction = 1.0f;
        p3_cloth_def cd = sheet(8, 8, 0.4f, 0.4f, p3_scale(n, 0.01f));
        cd.orientation = q;
        cd.drag = cd.damping = 0.0f;
        cd.friction = 0.09f; /* 0.3 with the ramp's */
        p3_cloth *slides = p3_world_create_cloth(w, &cd);
        cd.position.z = 3.0f;
        cd.friction = 0.49f; /* 0.7 > tan 30 */
        p3_cloth *stays = p3_world_create_cloth(w, &cd);
        p3_vec3 from = p3_cloth_position(slides, 40), rest = p3_cloth_position(stays, 40);
        run(w, 1.0f);
        float went = p3_len(p3_sub(p3_cloth_position(slides, 40), from));
        float expected = 0.5f * 9.81f * (sinf(slope) - 0.3f * cosf(slope));
        CHECK(fabsf(went - expected) < 0.05f * expected, "%s: slid %.3f m in 1 s, expected %.3f", on_mesh ? "mesh" : "box", went, expected);
        went = p3_len(p3_sub(p3_cloth_position(stays, 40), rest));
        CHECK(went < 0.002f, "%s: a rough one crept %.4f m", on_mesh ? "mesh" : "box", went);
        run(w, 1.0f);
        CHECK(!stays->awake, "%s: it should sleep", on_mesh ? "mesh" : "box");
        p3_world_destroy(w);
    }
    p3_mesh_destroy(mesh);
}

/* a sheet dropped on a shape (over the ground), or for P3_SHAPE_MESH on a terrain */
static void cloth_drapes(p3_shape shape)
{
    int mesh = shape.type == P3_SHAPE_MESH;
    p3_mesh *terrain = mesh ? terrain_mesh(40, 20.0f) : NULL;
    p3_world *w = new_world();
    p3_body *b = NULL;
    if (mesh) {
        add(w, P3_STATIC, p3_mesh_shape(terrain), p3_v3_zero(), p3_q_identity());
    } else {
        ground(w);
        b = add(w, P3_STATIC, shape, p3_v3(0.0f, 0.65f, 0.0f), p3_q_identity());
    }
    p3_cloth_def cd = sheet(30, 30, 1.8f, 1.8f, p3_v3(0.02f, 1.6f, 0.01f));
    p3_cloth *c = p3_world_create_cloth(w, &cd);
    int slept = -1;
    for (int i = 0; i < 60 * 12 && slept < 0; i++) {
        p3_world_step(w, DT);
        if (!c->awake) slept = i;
    }
    float inside = 0.0f, below = 0.0f, middle = p3_cloth_position(c, 15 * 31 + 15).y;
    for (int i = 0; i < c->particle_count; i++) {
        p3_vec3 p = c->positions[i];
        below = p3_maxf(below, mesh ? terrain_height(p.x, p.z) - p.y : -p.y);
        if (shape.type == P3_SHAPE_SPHERE) inside = p3_maxf(inside, shape.radius - p3_len(p3_sub(p, b->position)));
    }
    CHECK(cloth_finite(c) && worst_stretch(c, &cd) < 1.15f, "stretched to %.3f", worst_stretch(c, &cd));
    CHECK(inside < 0.002f && below < (mesh ? 0.05f : 0.002f), "%.4f inside, %.4f below the ground", inside, below);
    CHECK(mesh || middle > 1.0f, "slid off (middle at %.3f)", middle);
    CHECK(slept > 0, "still awake after 12 s");
    p3_world_destroy(w);
    p3_mesh_destroy(terrain);
}

static void test_cloth_on_sphere(void) { cloth_drapes(p3_sphere(0.4f)); }
static void test_cloth_on_capsule(void) { cloth_drapes(p3_capsule(0.25f, 0.4f)); }
static void test_cloth_on_box(void) { cloth_drapes(p3_box(p3_v3(0.4f, 0.4f, 0.4f))); }
static void test_cloth_on_cylinder(void) { cloth_drapes(p3_cylinder(0.4f, 0.4f)); }
static void test_cloth_on_terrain(void) { cloth_drapes(p3_mesh_shape(NULL)); }

/* a square plate of a mesh, half wide each way from the middle, its top at y = 0; 0 thick: one sheet with triangles both ways */
static p3_mesh *plate_mesh(float half, float thickness)
{
    static const uint32_t idx[] = { 2, 6, 7, 2, 7, 3, 0, 1, 5, 0, 5, 4, 0, 4, 6, 0, 6, 2, 1, 3, 7, 1, 7, 5, 0, 2, 3, 0, 3, 1, 4, 5, 7, 4, 7, 6 };
    float pos[8][3];
    for (int i = 0; i < 8; i++) {
        pos[i][0] = i & 1 ? half : -half;
        pos[i][1] = i & 2 ? 0.0f : -thickness;
        pos[i][2] = i & 4 ? half : -half;
    }
    return p3_mesh_create(pos[0], 0, 8, idx, 4, thickness > 0.0f ? 12 : 4);
}

/* A cloth stays on its side of a mesh however thin that is, and one with triangles both ways. */
static void test_cloth_on_thin_mesh(void)
{
    static const float thick[] = { 0.0f, 0.001f, 0.02f, 0.04f, 0.1f };
    enum { LAID, FAST, FROM_BELOW, UNDER_BALL, HEAVED, PRESSED, CASES };
    static const char *const names[] = { "laid on it", "at 40 m/s", "from below", "under a ball", "heaved about", "pressed on it" };
    static p3_vec3 end[2][13 * 13];
    for (int k = 0; k < 5; k++) {
        p3_mesh *mesh = plate_mesh(3.0f, thick[k]);
        for (int kind = 0; kind < CASES; kind++) {
            float side = kind == FROM_BELOW ? -1.0f : 1.0f;
            for (int again = 0; again < 2; again++) {
                p3_world *w = new_world();
                p3_world_set_gravity(w, p3_v3(0.0f, -9.81f * side, 0.0f));
                p3_body *b = add(w, kind == HEAVED ? P3_KINEMATIC : P3_STATIC, p3_mesh_shape(mesh), p3_v3_zero(), p3_q_identity()), *press = NULL;
                p3_cloth_def cd = sheet(12, 12, 1.0f, 1.0f, p3_v3(0.0f, side > 0.0f ? 0.3f : -0.3f - thick[k], 0.0f));
                if (kind == FAST) {
                    cd.drag = cd.damping = 0.0f;
                    cd.position.y = 1600.0f / (2.0f * 9.81f);
                }
                p3_cloth *c = p3_world_create_cloth(w, &cd);
                if (kind == UNDER_BALL) add(w, P3_DYNAMIC, p3_sphere(0.25f), p3_v3(0.05f, 1.5f, 0.0f), p3_q_identity());
                if (kind == PRESSED) press = add(w, P3_KINEMATIC, p3_sphere(0.3f), p3_v3(0.0f, 1.0f, 0.0f), p3_q_identity());
                for (int i = 0; i < (kind == FAST ? 330 : 150); i++) {
                    float t = (float)i * DT;
                    if (kind == HEAVED) p3_body_set_transform(b, p3_v3(0.0f, 0.3f * sinf(6.0f * t), 0.0f), p3_q_identity());
                    if (press) p3_body_set_transform(press, p3_v3(0.0f, p3_maxf(1.0f - t, 0.27f), 0.0f), p3_q_identity());
                    p3_world_step(w, DT);
                }
                int through = 0;
                for (int i = 0; i < c->particle_count; i++) {
                    float over = c->positions[i].y - b->position.y;
                    through += side > 0.0f ? !(over > 0.0f) : !(over < -thick[k]);
                }
                CHECK(!through && cloth_finite(c), "%.3f thick, %s: %d of %d vertices went through", thick[k], names[kind], through, c->particle_count);
                memcpy(end[again], c->positions, sizeof end[again]);
                p3_world_destroy(w);
            }
            CHECK(!memcmp(end[0], end[1], sizeof end[0]), "%.3f thick, %s: two runs differ", thick[k], names[kind]);
        }
        p3_mesh_destroy(mesh);

        /* a small one is a table: the cloth hangs down around it, nowhere caught in it, and sleeps */
        mesh = plate_mesh(0.4f, thick[k]);
        p3_world *w = new_world();
        add(w, P3_STATIC, p3_mesh_shape(mesh), p3_v3(0.0f, 1.0f, 0.0f), p3_q_identity());
        p3_cloth_def cd = sheet(24, 24, 1.2f, 1.2f, p3_v3(0.0f, 1.2f, 0.0f));
        p3_cloth *c = p3_world_create_cloth(w, &cd);
        run(w, 8.0f);
        int inside = 0;
        for (int i = 0; i < c->particle_count; i++) {
            p3_vec3 p = c->positions[i];
            inside += fabsf(p.x) < 0.399f && fabsf(p.z) < 0.399f && p.y < 1.0f;
        }
        CHECK(cloth_finite(c) && worst_stretch(c, &cd) < 1.15f, "%.3f thick: over its edge stretched to %.3f", thick[k], worst_stretch(c, &cd));
        CHECK(!inside && p3_cloth_position(c, 0).y < 0.9f, "%.3f thick: %d in or under the table, a corner at %.3f", thick[k], inside, p3_cloth_position(c, 0).y);
        CHECK(!c->awake, "%.3f thick: still awake on the table after 8 s", thick[k]);
        p3_world_destroy(w);
        p3_mesh_destroy(mesh);
    }

    /* made a little inside a solid mesh it comes out where it is nearest */
    p3_mesh *mesh = plate_mesh(3.0f, 0.1f);
    p3_world *w = new_world();
    add(w, P3_STATIC, p3_mesh_shape(mesh), p3_v3_zero(), p3_q_identity());
    p3_cloth_def cd = sheet(12, 12, 1.0f, 1.0f, p3_v3(0.0f, -0.02f, 0.0f));
    p3_cloth *c = p3_world_create_cloth(w, &cd);
    run(w, 1.0f);
    CHECK(fabsf(p3_cloth_position(c, 84).y - cd.thickness) < 1e-3f, "from inside it came to %.4f", p3_cloth_position(c, 84).y);
    p3_world_destroy(w);
    p3_mesh_destroy(mesh);
}

static void test_cloth_hammock(void)
{
    p3_world *w = new_world();
    ground(w);
    p3_cloth_def cd = sheet(24, 24, 1.8f, 1.8f, p3_v3(0.0f, 2.0f, 0.0f));
    cd.density = 0.4f;
    p3_cloth *c = p3_world_create_cloth(w, &cd);
    for (int i = 0; i <= 24; i++) {
        p3_cloth_attach(c, i, NULL);
        p3_cloth_attach(c, 24 * 25 + i, NULL);
        p3_cloth_attach(c, i * 25, NULL); /* the other two sides too, or it rolls out */
        p3_cloth_attach(c, i * 25 + 24, NULL);
    }
    p3_body_def bd = p3_body_def_default();
    bd.shape = p3_sphere(0.25f);
    bd.density = 5.0f / (4.0f / 3.0f * 3.14159265f * 0.015625f); /* 5 kg */
    bd.position = p3_v3(0.05f, 3.0f, 0.0f);
    p3_body *ball = p3_world_create_body(w, &bd);
    run(w, 15.0f);
    CHECK(ball->position.y > 1.2f && ball->position.y < 2.25f, "the ball lies at %.3f, not in the hammock", ball->position.y);
    CHECK(!ball->awake && !c->awake, "ball and hammock should sleep (%d, %d)", ball->awake, c->awake);
    float at = ball->position.y;
    run(w, 1.0f);
    CHECK(ball->position.y == at, "asleep it moved");
    for (int i = 0; i < c->vertex_count; i++) p3_cloth_release(c, i);
    run(w, 2.0f);
    CHECK(fabsf(ball->position.y - 0.25f) < 0.05f, "the net let go, the ball stays at %.3f", ball->position.y);
    p3_world_destroy(w);
}

static void test_cloth_momentum(void)
{
    /* without gravity and air a ball flies into a free cloth: together they keep the momentum */
    p3_world *w = new_world();
    p3_world_set_gravity(w, p3_v3_zero());
    p3_cloth_def cd = sheet(12, 12, 0.8f, 0.8f, p3_v3(0.0f, 0.0f, 1.0f));
    cd.orientation = hanging();
    cd.drag = cd.damping = 0.0f;
    cd.density = 1.0f;
    p3_cloth *c = p3_world_create_cloth(w, &cd);
    p3_body_def bd = p3_body_def_default();
    bd.shape = p3_sphere(0.25f);
    bd.density = 200.0f;
    bd.linear_damping = 0.0f;
    bd.linear_velocity = p3_v3(0.0f, 0.0f, 3.0f);
    p3_body *ball = p3_world_create_body(w, &bd);
    float before = ball->mass * 3.0f;
    run(w, 1.0f);
    float with = 0.0f;
    for (int t = 0; t < cd.triangle_count * 3; t++) with += p3_cloth_velocity(c, (int)grid_indices[t]).z;
    with *= c->mass / (float)(cd.triangle_count * 3); /* every triangle weighs the same */
    float after = ball->mass * ball->linear_velocity.z + with;
    CHECK(with > 0.5f && fabsf(after - before) < 0.02f * before, "momentum %.3f, was %.3f (%.3f in the cloth)", after, before, with);
    p3_world_destroy(w);

    /* a box hung by its top edge from a cloth hangs there */
    w = new_world();
    cd = sheet(6, 12, 0.3f, 0.6f, p3_v3(0.0f, 2.0f, 0.0f));
    cd.orientation = hanging();
    c = p3_world_create_cloth(w, &cd);
    p3_body *box = add(w, P3_DYNAMIC, p3_box(p3_v3(0.15f, 0.05f, 0.05f)), p3_v3(0.0f, 1.65f, 0.0f), p3_q_identity()); /* 3 kg */
    c->substeps = 12;
    for (int i = 0; i < 7; i++) {
        p3_cloth_attach(c, i, NULL);
        p3_cloth_attach(c, 12 * 7 + i, box);
    }
    run(w, 6.0f);
    CHECK(box->position.y > 1.3f && box->position.y < 1.65f, "the box hangs at %.3f", box->position.y);
    CHECK(p3_len(box->linear_velocity) < 0.1f, "and swings at %.3f m/s", p3_len(box->linear_velocity));
    p3_world_destroy_body(w, box);
    CHECK(c->awake, "losing the box should wake the cloth");
    run(w, 1.0f);
    CHECK(cloth_finite(c), "cloth broken by its box's end");
    p3_world_destroy(w);
}

static void test_cloth_cape(void)
{
    /* the same walk driven by a velocity and by p3_body_set_transform */
    for (int by_hand = 0; by_hand < 2; by_hand++) {
        p3_world *w = new_world();
        ground(w);
        p3_body *hero = add(w, P3_KINEMATIC, p3_capsule(0.25f, 0.6f), p3_v3(0.0f, 0.85f, 0.0f), p3_q_identity());
        p3_cloth_def cd = sheet(14, 24, 0.6f, 1.2f, p3_v3(0.0f, 0.85f, -0.27f));
        cd.orientation = p3_q_axis_angle(p3_v3(1.0f, 0.0f, 0.0f), 90.0f * DEG); /* down the back, which faces -z */
        p3_cloth *c = p3_world_create_cloth(w, &cd);
        for (int i = 3; i <= 11; i++) p3_cloth_attach(c, i, hero);
        run(w, 1.0f);
        float worst = 0.0f, inside = 0.0f, behind = 0.0f;
        p3_vec3 local = p3_body_to_local(hero, p3_cloth_position(c, 7));
        for (int i = 0; i < 240; i++) {
            float turn = i >= 120 ? 1.5f : 0.0f; /* rad/s */
            p3_vec3 forward = p3_rotate(hero->orientation, p3_v3(0.0f, 0.0f, 1.0f));
            if (by_hand) {
                p3_body_set_transform(hero, p3_madd(hero->position, forward, 4.0f * DT),
                                      p3_q_integrate(hero->orientation, p3_v3(0.0f, turn, 0.0f), DT));
            } else {
                p3_body_set_velocity(hero, p3_scale(forward, 4.0f), p3_v3(0.0f, turn, 0.0f));
            }
            p3_world_step(w, DT);
            worst = p3_maxf(worst, worst_stretch(c, &cd));
            for (int k = 0; k < c->particle_count; k++) {
                p3_vec3 p = p3_body_to_local(hero, c->positions[k]);
                p.y -= p3_clampf(p.y, -0.6f, 0.6f);
                if (k < 3 || k > 11) inside = p3_maxf(inside, 0.25f - p3_len(p));
            }
            if (i == 110) behind = -p3_body_to_local(hero, p3_cloth_position(c, 24 * 15 + 7)).z;
        }
        p3_vec3 now = p3_body_to_local(hero, p3_cloth_position(c, 7));
        CHECK(p3_len(p3_sub(now, local)) < 1e-3f, "%d: the shoulder slipped by %.4f", by_hand, p3_len(p3_sub(now, local)));
        CHECK(worst < 1.25f, "%d: an edge stretched to %.3f", by_hand, worst);
        CHECK(inside < 0.01f, "%d: the cape went %.4f into the body", by_hand, inside);
        CHECK(behind > 0.5f, "%d: running at 4 m/s it should stream behind (%.3f)", by_hand, behind);

        /* they stop, then are moved to the other end of the world, and the cape with them */
        p3_body_set_velocity(hero, p3_v3_zero(), p3_v3_zero());
        run(w, 1.0f);
        p3_vec3 from = hero->position, to = p3_v3(30.0f, 0.85f, 20.0f);
        p3_quat q = p3_q_axis_angle(p3_v3(0.0f, 1.0f, 0.0f), 2.0f);
        p3_vec3 hem = p3_body_to_local(hero, p3_cloth_position(c, 24 * 15 + 7));
        p3_body_set_transform(hero, to, p3_q_normalize(p3_q_mul(q, hero->orientation)));
        p3_cloth_teleport(c, from, to, q);
        CHECK(p3_len(p3_sub(p3_body_to_local(hero, p3_cloth_position(c, 24 * 15 + 7)), hem)) < 1e-3f, "%d: the hem moved on them", by_hand);
        worst = 0.0f;
        for (int i = 0; i < 30; i++) {
            p3_world_step(w, DT);
            worst = p3_maxf(worst, worst_stretch(c, &cd));
        }
        CHECK(worst < 1.2f, "%d: teleporting stretched it to %.3f", by_hand, worst);
        p3_world_destroy(w);
    }
}

static void test_cloth_flag(void)
{
    p3_world *w = new_world();
    p3_cloth_def cd = sheet(12, 20, 0.8f, 1.4f, p3_v3(0.0f, 5.0f, 0.7f));
    cd.orientation = p3_q_axis_angle(p3_v3(0.0f, 0.0f, 1.0f), 90.0f * DEG); /* upright, row 0 along the pole */
    p3_cloth *c = p3_world_create_cloth(w, &cd);
    for (int i = 0; i <= 12; i++) p3_cloth_attach(c, i, NULL);
    run(w, 6.0f);
    float calm = p3_cloth_position(c, 20 * 13 + 6).z;
    p3_cloth_set_wind(c, p3_v3(1.0f, 0.0f, 15.0f));
    float out = 0.0f, lo = 1e9f, hi = -1e9f, worst = 0.0f;
    for (int i = 0; i < 600; i++) {
        p3_world_step(w, DT);
        p3_vec3 p = p3_cloth_position(c, 20 * 13 + 6);
        if (i < 300) continue;
        out += p.z / 300.0f;
        lo = p3_minf(lo, p.x);
        hi = p3_maxf(hi, p.x);
        worst = p3_maxf(worst, worst_stretch(c, &cd));
    }
    CHECK(calm < 0.7f, "with no wind the flag hangs down (%.3f out)", calm);
    CHECK(out > 1.0f, "a 15 m/s wind should hold it out (%.3f of 1.4)", out);
    CHECK(worst < 1.25f && cloth_finite(c), "an edge stretched to %.3f", worst);
    CHECK(c->awake, "a flag in the wind should not sleep (moved over %.4f m)", hi - lo);
    /* a hurricane (41 m/s) does not break it */
    p3_cloth_set_wind(c, p3_v3(20.0f, 5.0f, 35.0f));
    run(w, 3.0f);
    CHECK(cloth_finite(c) && p3_len(p3_sub(p3_cloth_position(c, 20 * 13 + 6), p3_cloth_position(c, 6))) < 2.0f, "torn by a hurricane (%.3f long)",
          p3_len(p3_sub(p3_cloth_position(c, 20 * 13 + 6), p3_cloth_position(c, 6))));
    p3_world_destroy(w);
}

static void test_cloth_targets(void)
{
    /* a tube around an animated body: the top held by it, the rest allowed further and further from the skin */
    enum { AROUND = 24, DOWN = 12, N = AROUND * (DOWN + 1) };
    static float skin[N * 3], moved[N * 3], allowed[N];
    static uint16_t idx[AROUND * DOWN * 6];
    for (int r = 0; r <= DOWN; r++)
        for (int a = 0; a < AROUND; a++) {
            float *p = &skin[(r * AROUND + a) * 3], s = sinf(2.0f * 3.14159265f * a / AROUND), k = cosf(2.0f * 3.14159265f * a / AROUND);
            p[0] = 0.3f * k;
            p[1] = 1.2f - 0.05f * r;
            p[2] = 0.3f * s;
            allowed[r * AROUND + a] = 0.01f * r;
        }
    int n = 0;
    for (int r = 0; r < DOWN; r++)
        for (int a = 0; a < AROUND; a++) {
            uint16_t i0 = (uint16_t)(r * AROUND + a), i1 = (uint16_t)(r * AROUND + (a + 1) % AROUND);
            uint16_t i2 = (uint16_t)(i0 + AROUND), i3 = (uint16_t)(i1 + AROUND);
            idx[n++] = i0; idx[n++] = i1; idx[n++] = i2;
            idx[n++] = i1; idx[n++] = i3; idx[n++] = i2;
        }
    p3_world *w = new_world();
    p3_cloth_def cd = p3_cloth_def_default();
    cd.positions = skin;
    cd.vertex_count = N;
    cd.indices = idx;
    cd.index_size = 2;
    cd.triangle_count = AROUND * DOWN * 2;
    p3_cloth *c = p3_world_create_cloth(w, &cd);
    float worst = 0.0f, held = 0.0f, loose = 0.0f;
    for (int i = 0; i < 240; i++) {
        float x = 0.3f * sinf(i * DT * 6.0f);
        for (int k = 0; k < N; k++) {
            moved[k * 3] = skin[k * 3] + x;
            moved[k * 3 + 1] = skin[k * 3 + 1];
            moved[k * 3 + 2] = skin[k * 3 + 2];
        }
        p3_cloth_set_targets(c, moved, 0, allowed);
        p3_world_step(w, DT);
        for (int k = 0; k < N; k++) {
            float off = p3_len(p3_sub(p3_cloth_position(c, k), p3_v3(moved[k * 3], moved[k * 3 + 1], moved[k * 3 + 2])));
            worst = p3_maxf(worst, off - allowed[k]);
            if (k < AROUND) held = p3_maxf(held, off);
            else loose = p3_maxf(loose, off);
        }
    }
    CHECK(held < 1e-4f, "a held vertex was %.5f from its target", held);
    CHECK(worst < 1e-3f, "a vertex went %.5f further than allowed", worst);
    CHECK(loose > 0.03f, "the loose part should swing (%.4f)", loose);
    /* the same targets again and again let it sleep */
    for (int i = 0; i < 600; i++) {
        p3_cloth_set_targets(c, moved, 0, allowed);
        p3_world_step(w, DT);
    }
    CHECK(!c->awake, "standing still it should sleep");
    /* and the vertices can be written into a renderer's array */
    struct { float p[3], uv[2], n[3]; } v[N];
    p3_cloth_write(c, v[0].p, sizeof v[0], v[0].n, sizeof v[0]);
    p3_vec3 at = p3_cloth_position(c, 100);
    CHECK(v[100].p[0] == at.x && v[100].p[1] == at.y && v[100].p[2] == at.z, "p3_cloth_write wrote another place");
    CHECK(fabsf(v[100].n[0] * v[100].n[0] + v[100].n[1] * v[100].n[1] + v[100].n[2] * v[100].n[2] - 1.0f) < 1e-3f, "normal not of unit length");
    p3_world_destroy(w);
}

/* how close two vertices come that are not neighbours in the sheet */
static float closest_pair(const p3_cloth *c, float rest)
{
    float best = 1e9f;
    for (int i = 0; i < c->particle_count; i++)
        for (int j = i + 1; j < c->particle_count; j++)
            if (p3_len(p3_sub(grid_positions[i], grid_positions[j])) > rest)
                best = p3_minf(best, p3_len(p3_sub(c->positions[i], c->positions[j])));
    return best;
}

static void test_cloth_self(void)
{
    float closest[2], height[2];
    for (int on = 0; on < 2; on++) {
        p3_world *w = new_world();
        ground(w);
        /* an upright strip let go falls in folds on itself */
        p3_cloth_def cd = sheet(8, 40, 0.24f, 1.2f, p3_v3(0.0f, 0.65f, 0.0f));
        cd.orientation = hanging();
        cd.self_distance = on ? 0.028f : 0.0f;
        p3_cloth *c = p3_world_create_cloth(w, &cd);
        run(w, 6.0f);
        CHECK(cloth_finite(c) && worst_stretch(c, &cd) < 1.2f, "stretched to %.3f", worst_stretch(c, &cd));
        closest[on] = closest_pair(c, 0.045f);
        height[on] = c->aabb_max.y;
        p3_world_destroy(w);
    }
    CHECK(closest[1] > 0.02f && closest[0] < closest[1], "vertices come within %.4f m, without self_distance %.4f", closest[1], closest[0]);
    CHECK(height[1] > height[0], "the heap is %.3f high, without self_distance %.3f", height[1], height[0]);
}

static void test_cloth_wakes(void)
{
    p3_world *w = new_world();
    p3_body *shelf = add(w, P3_STATIC, p3_box(p3_v3(1.0f, 0.1f, 1.0f)), p3_v3(0.0f, 1.0f, 0.0f), p3_q_identity());
    ground(w);
    p3_cloth_def cd = sheet(10, 10, 0.8f, 0.8f, p3_v3(0.0f, 1.12f, 0.0f));
    p3_cloth *c = p3_world_create_cloth(w, &cd);
    run(w, 3.0f);
    CHECK(!c->awake && p3_world_get_stats(w).awake_cloths == 0 && p3_world_get_stats(w).cloths == 1, "a rag on a shelf should sleep");
    add(w, P3_DYNAMIC, p3_box(p3_v3(0.1f, 0.1f, 0.1f)), p3_v3(0.0f, 1.6f, 0.0f), p3_q_identity());
    run(w, 0.5f);
    CHECK(c->awake, "a box that lands on it should wake it");
    run(w, 5.0f);
    CHECK(!c->awake, "and let it sleep again");
    p3_body_set_transform(shelf, p3_v3(5.0f, 1.0f, 0.0f), p3_q_identity());
    run(w, 3.0f);
    CHECK(p3_cloth_position(c, 60).y < 0.3f, "the shelf taken away, it stays at %.3f", p3_cloth_position(c, 60).y);
    run(w, 3.0f);
    CHECK(!c->awake, "it should sleep on the ground");
    p3_world_set_gravity(w, p3_v3(0.0f, 3.0f, 0.0f));
    run(w, 1.0f);
    CHECK(p3_cloth_position(c, 60).y > 0.5f, "gravity turned round, it stays at %.3f", p3_cloth_position(c, 60).y);
    p3_world_destroy_cloth(w, c);
    CHECK(p3_world_cloth(w, 0) == NULL && p3_world_get_stats(w).cloths == 1, "destroyed");
    p3_world_step(w, DT);
    CHECK(p3_world_get_stats(w).cloths == 0, "no cloth left");

    /* layers: one falls through a shelf it does not collide with */
    p3_world_set_gravity(w, p3_v3(0.0f, -9.81f, 0.0f));
    cd.position = p3_v3(5.0f, 1.3f, 0.0f);
    cd.layer = 2;
    p3_body_set_filter(shelf, 1, ~2u);
    c = p3_world_create_cloth(w, &cd);
    run(w, 2.0f);
    CHECK(p3_cloth_position(c, 60).y < 0.5f, "it should fall through the shelf (%.3f)", p3_cloth_position(c, 60).y);
    cd.triangle_count = 0;
    CHECK(p3_world_create_cloth(w, &cd) == NULL, "a cloth without triangles");
    p3_world_clear(w);
    CHECK(p3_world_cloth(w, 0) == NULL, "cleared");
    p3_world_destroy(w);
}

static void test_cloth_misc(void)
{
    /* two halves with their own vertices along the seam hold together */
    float pos[8][3] = { { 0, 0, 0 }, { 0, 0, 1 }, { 1, 0, 0 }, { 1, 0, 1 }, { 1, 0, 0 }, { 1, 0, 1 }, { 2, 0, 0 }, { 2, 0, 1 } };
    uint32_t idx[12] = { 0, 1, 2, 2, 1, 3, 4, 5, 6, 6, 5, 7 };
    p3_world *w = new_world();
    p3_cloth_def cd = p3_cloth_def_default();
    cd.positions = pos[0];
    cd.vertex_count = 8;
    cd.indices = idx;
    cd.triangle_count = 4;
    p3_cloth *c = p3_world_create_cloth(w, &cd);
    CHECK(c->particle_count == 6 && c->vertex_particle[2] == c->vertex_particle[4], "8 vertices are %d particles", c->particle_count);
    p3_cloth_attach(c, 0, NULL);
    p3_cloth_attach(c, 1, NULL);
    run(w, 2.0f);
    CHECK(p3_len(p3_cloth_position(c, 6)) < 2.1f, "the far half came off");
    p3_world_destroy(w);

    /* 10 km from the origin it still hangs and falls as it should */
    w = new_world();
    cd = sheet(10, 10, 1.0f, 1.0f, p3_v3(10000.0f, 100.0f, -10000.0f));
    c = p3_world_create_cloth(w, &cd);
    run(w, 3.0f);
    float expected = sqrtf(2.0f * cd.density * 9.81f / (1.2f * cd.drag)), v = -p3_cloth_velocity(c, 60).y;
    CHECK(fabsf(v - expected) < 0.05f * expected, "far away it falls at %.3f m/s, expected %.3f", v, expected);
    CHECK(worst_stretch(c, &cd) < 1.03f, "and stretches to %.3f", worst_stretch(c, &cd));
    p3_world_destroy(w);

    /* the same scene twice: the same bits */
    p3_vec3 end[2][31 * 31];
    p3_vec3 ball_end[2];
    for (int k = 0; k < 2; k++) {
        w = new_world();
        ground(w);
        cd = sheet(30, 30, 1.5f, 1.5f, p3_v3(0.0f, 1.5f, 0.0f));
        cd.self_distance = 0.04f;
        cd.wind = p3_v3(2.0f, 0.0f, 1.0f);
        c = p3_world_create_cloth(w, &cd);
        p3_cloth_attach(c, 0, NULL);
        p3_cloth_attach(c, 30, NULL);
        p3_body *ball = add(w, P3_DYNAMIC, p3_sphere(0.15f), p3_v3(0.1f, 2.0f, 0.2f), p3_q_identity());
        run(w, 4.0f);
        memcpy(end[k], c->positions, sizeof end[k]);
        ball_end[k] = ball->position;
        p3_world_destroy(w);
    }
    CHECK(!memcmp(end[0], end[1], sizeof end[0]) && !memcmp(&ball_end[0], &ball_end[1], sizeof ball_end[0]), "two runs differ");
}

/* p3dsr_tests cloth: only the tests with cloth in their names. p3dsr_tests 2/6: the third of six parts of the suite,
   0/6 .. 5/6, to run them side by side */
int main(int argc, char **argv)
{
    int part = 0, parts = 1;
    const char *name = argc > 1 && sscanf(argv[1], "%d/%d", &part, &parts) != 2 ? argv[1] : "";
    if (parts < 1) parts = 1;
    struct { const char *name; void (*run)(void); } tests[] = {
        { "sphere rests on a box", test_sphere_rests },
        { "box rests flat", test_box_rests_flat },
        { "stack of 8 boxes", test_box_stack },
        { "capsule lying down", test_capsule_lying },
        { "standing capsule falls over", test_capsule_falls_over },
        { "tilted box lands on a face", test_box_settles_flat },
        { "sphere rolls down a mesh ramp (5/7 g sin)", test_sphere_rolls_down_ramp },
        { "box friction on a mesh ramp", test_box_friction_on_ramp },
        { "restitution", test_restitution },
        { "elastic collision and momentum", test_momentum },
        { "capsule on capsule and on box", test_capsule_pairs },
        { "sphere, box and capsule resting on a mesh", test_resting_on_mesh },
        { "rolling resistance", test_rolling_resistance },
        { "60 mixed bodies on a terrain mesh", test_mixed_on_terrain },
        { "fast bodies do not tunnel", test_no_tunnelling },
        { "ray casts", test_raycast },
        { "mesh triangles numbered as given", test_mesh_numbering },
        { "a body over more than 4096 triangles", test_many_triangles },
        { "kinematic platform", test_kinematic_platform },
        { "determinism", test_determinism },
        { "destroying a support wakes what rests on it", test_destroy_wakes },
        { "destroying a body keeps the others' contacts", test_destroy_keeps_contacts },
        { "moving a static body wakes its neighbours", test_moved_static_wakes },
        { "capsule character with locked tilt", test_upright_capsule },
        { "sphere with locked rotation slides", test_locked_sphere_slides },
        { "one free axis on a tilted body", test_locked_tilted_inertia },
        { "pendulum period (ball joint)", test_pendulum },
        { "chain of 12 links onto the ground", test_chain },
        { "door on a hinge", test_hinge_door },
        { "hinge motor torque and limits", test_hinge_motor_and_limits },
        { "limits given the wrong way round", test_reversed_limits },
        { "fixed joint: welded L lands as one", test_fixed },
        { "slider at g sin, limit and motor", test_slider },
        { "spring frequency and sag", test_spring },
        { "rope and rod", test_rope_and_rod },
        { "jointed bodies do not collide", test_collide_connected },
        { "joint islands, destroying a link", test_joint_islands },
        { "vehicle suspension: bounce, sag, sleep", test_vehicle_suspension },
        { "vehicle drive: acceleration and rolling", test_vehicle_drive },
        { "vehicle grip: skid distance, wheelspin", test_vehicle_grip },
        { "vehicle cornering radius and sliding", test_vehicle_cornering },
        { "vehicle on a slope: brake hold, roll", test_vehicle_slope },
        { "vehicle over a terrain mesh", test_vehicle_terrain },
        { "vehicle on a platform, validation", test_vehicle_world },
        { "gravity changed while bodies sleep", test_set_gravity },
        { "sine, cosine and arctangent of its own", test_trig },
        { "cylinder standing and lying", test_cylinder_stands_and_lies },
        { "cylinder rolls down a mesh ramp (2/3 g sin)", test_cylinder_rolls_down_ramp },
        { "tall cylinder falls over", test_cylinder_falls_over },
        { "cylinders on cylinders, boxes, a mesh", test_cylinder_pairs },
        { "ray casts against cylinders", test_cylinder_raycast },
        { "collision layers and masks", test_layers },
        { "sensors", test_sensor },
        { "centre of mass", test_center_of_mass },
        { "cloth: terminal velocity in air", test_cloth_terminal_velocity },
        { "cloth: stretch under its own weight", test_cloth_stretch },
        { "cloth: a clamped strip bends (w L^4 / 8 D)", test_cloth_bend },
        { "cloth: keeps a folded rest shape", test_cloth_fold },
        { "cloth: sliding on a slope", test_cloth_slope },
        { "cloth: drapes over a sphere and sleeps", test_cloth_on_sphere },
        { "cloth: drapes over a capsule and sleeps", test_cloth_on_capsule },
        { "cloth: drapes over a box and sleeps", test_cloth_on_box },
        { "cloth: drapes over a cylinder and sleeps", test_cloth_on_cylinder },
        { "cloth: drapes over a terrain and sleeps", test_cloth_on_terrain },
        { "cloth: on thin and double-sided meshes", test_cloth_on_thin_mesh },
        { "cloth: a ball in a hammock", test_cloth_hammock },
        { "cloth: momentum, a weight hung on it", test_cloth_momentum },
        { "cloth: cape on a moving character", test_cloth_cape },
        { "cloth: flag in the wind", test_cloth_flag },
        { "cloth: targets of a skinned mesh", test_cloth_targets },
        { "cloth: folded on itself", test_cloth_self },
        { "cloth: waking", test_cloth_wakes },
        { "cloth: welded seams, far away, determinism", test_cloth_misc },
    };
    int count = (int)(sizeof tests / sizeof tests[0]);
    for (int i = 0; i < count; i++) {
        int before = failures;
        if (i % parts != part || !strstr(tests[i].name, name)) continue;
        printf("%-48s", tests[i].name);
        fflush(stdout);
        tests[i].run();
        printf("%s\n", failures == before ? "ok" : "");
    }
    printf("\n%d checks, %d failed\n", checks, failures);
    return failures ? 1 : 0;
}
