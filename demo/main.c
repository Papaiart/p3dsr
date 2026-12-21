/*
 * P3DSR demo - the physics engine in a Win32 window, drawn by the R3DSR software renderer.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0 OR LicenseRef-PapaiArt-Commercial (see LICENSE, COMMERCIAL.md)
 *
 *   - a terrain triangle mesh (the same vertices go to R3DSR for drawing and to P3DSR as a collision mesh)
 *   - spheres, boxes and capsules; a box pyramid, a tower, a ramp, steps and walls
 *   - a kinematic paddle sweeping through the middle
 *   - joints: a wrecking ball on a chain, a bridge of planks on hinges, a windmill turned by a hinge motor
 *   - cloth: a flag in the wind, a cape on someone walking, a sheet that falls on a ball
 *   - a car on four ray cast wheels, with a cabin welded on, in front of the ramp
 *   - stencil shadows from the sun, sleeping bodies shown darker, contact points and joints on request
 *
 * It opens with a tour, a camera flying through the scene while things happen in it; any key or mouse button takes
 * over, T plays it again.
 *
 * Controls: left mouse drag a body, right mouse + WASD/QE fly, wheel moves a held body nearer or further,
 * arrows drive the car, B handbrake, F follow the car, Space shoot a ball, 1/2/3 drop a sphere/box/capsule,
 * 4 rain, 5 pyramid, 6 a cloth, R reset, P pause, C contacts, J joints, Z sleeping tint, H shadows, F1 panel, Esc quit.
 */
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <dwmapi.h>

#include "p3dsr.h"
#include "r3dsr.h"
#include "ui3dsr_r3dsr.h"
#include "r3dsr_bmp.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265f
#define MAX_BODIES 800
#define WORLD_HALF 30.0f
#define FIXED_DT (1.0f / 60.0f)

/* ------------------------------------------------------------------------------------------------------------ */
/* textures                                                                                                     */
/* ------------------------------------------------------------------------------------------------------------ */

#define COLOR_COUNT 8
static const int palette[COLOR_COUNT][3] = { { 230, 90, 70 }, { 240, 180, 60 }, { 90, 190, 110 }, { 80, 150, 230 },
                                             { 170, 110, 220 }, { 220, 220, 225 }, { 120, 120, 130 }, { 62, 62, 70 } };
enum { GREY = 6, TYRE = 7 };

/* 16 x 16 two-tone checker per colour: bright (awake), dark (asleep), white-hot (held) */
static uint16_t checker_texels[COLOR_COUNT][3][16 * 16];
static r3_texture checker[COLOR_COUNT][3];

static uint16_t ground_texels[R3_MIP_TEXELS(6, 6)];
static r3_texture ground_texture;

static uint32_t noise_state = 7;
static int noise(void) { noise_state = noise_state * 1103515245u + 12345u; return (int)((noise_state >> 16) & 255); }
static float frand(float lo, float hi) { return lo + (hi - lo) * (float)noise() / 255.0f; }

static void make_textures(void)
{
    for (int c = 0; c < COLOR_COUNT; c++)
        for (int v = 0; v < 3; v++) {
            for (int y = 0; y < 16; y++)
                for (int x = 0; x < 16; x++) {
                    int odd = ((x / 8) + (y / 8)) & 1;
                    float k = odd ? 0.78f : 1.0f;
                    if (v == 1) k *= 0.45f;
                    int r = (int)(palette[c][0] * k), g = (int)(palette[c][1] * k), b = (int)(palette[c][2] * k);
                    if (v == 2) { r = (r + 255 * 2) / 3; g = (g + 255 * 2) / 3; b = (b + 200) / 2; }
                    checker_texels[c][v][y * 16 + x] = r3_rgb565(r, g, b);
                }
            r3_texture *t = &checker[c][v];
            t->texels = checker_texels[c][v];
            t->width_bits = t->height_bits = 4;
            t->alpha = NULL;
            t->mip_levels = 0;
        }
    for (int y = 0; y < 64; y++)
        for (int x = 0; x < 64; x++) {
            int grain = noise() & 31, line = (x % 16) == 0 || (y % 16) == 0;
            ground_texels[y * 64 + x] = line ? r3_rgb565(70 + grain, 105 + grain, 60) : r3_rgb565(95 + grain, 140 + grain, 70 + grain / 2);
        }
    r3_texture_build_mips(&ground_texture, ground_texels, NULL, 6, 6, 0);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* render meshes for the shapes, made once per size                                                             */
/* ------------------------------------------------------------------------------------------------------------ */

typedef struct {
    p3_shape shape;
    r3_vertex *vertices;
    uint16_t *indices;
    int32_t *adjacency;
    r3_mesh mesh;
} shape_mesh;

#define MAX_SHAPE_MESHES 64
static shape_mesh shape_meshes[MAX_SHAPE_MESHES];
static int shape_mesh_count;

static int same_shape(const p3_shape *a, const p3_shape *b)
{
    return a->type == b->type && a->radius == b->radius && a->half_height == b->half_height &&
           a->half_extents.x == b->half_extents.x && a->half_extents.y == b->half_extents.y &&
           a->half_extents.z == b->half_extents.z;
}

/* triangles of a convex mesh around the origin, turned to face outwards, with slivers dropped */
static int add_triangle(shape_mesh *s, int *count, int a, int b, int c)
{
    r3_vec3 pa = s->vertices[a].position, pb = s->vertices[b].position, pc = s->vertices[c].position;
    p3_vec3 e1 = p3_v3(pb.x - pa.x, pb.y - pa.y, pb.z - pa.z), e2 = p3_v3(pc.x - pa.x, pc.y - pa.y, pc.z - pa.z);
    p3_vec3 n = p3_cross(e1, e2);
    if (p3_len2(n) < 1e-12f) return 0;
    p3_vec3 centre = p3_v3((pa.x + pb.x + pc.x) / 3, (pa.y + pb.y + pc.y) / 3, (pa.z + pb.z + pc.z) / 3);
    uint16_t *o = &s->indices[*count * 3];
    o[0] = (uint16_t)a;
    if (p3_dot(n, centre) >= 0.0f) { o[1] = (uint16_t)b; o[2] = (uint16_t)c; }
    else { o[1] = (uint16_t)c; o[2] = (uint16_t)b; }
    (*count)++;
    return 1;
}

/* sphere and capsule: rings from the top pole to the bottom one; a capsule repeats the equator ring, once
   at +half_height and once at -half_height, so the band between them is its cylinder */
static void build_round(shape_mesh *s)
{
    const int slices = 16, stacks = 10;
    int capsule = s->shape.type == P3_SHAPE_CAPSULE;
    float r = s->shape.radius, hh = capsule ? s->shape.half_height : 0.0f;
    int rings = stacks + 1 + capsule;
    s->vertices = (r3_vertex *)calloc((size_t)(rings * (slices + 1)), sizeof *s->vertices);
    s->indices = (uint16_t *)malloc(sizeof(uint16_t) * 6 * (size_t)((rings - 1) * slices));
    for (int k = 0; k < rings; k++) {
        int stack = capsule && k > stacks / 2 ? k - 1 : k;
        float theta = PI * (float)stack / (float)stacks;
        float offset = capsule ? (k <= stacks / 2 ? hh : -hh) : 0.0f;
        for (int j = 0; j <= slices; j++) {
            float phi = 2.0f * PI * (float)j / (float)slices;
            r3_vertex *v = &s->vertices[k * (slices + 1) + j];
            r3_vec3 n = r3_vec3_make(sinf(theta) * cosf(phi), cosf(theta), sinf(theta) * sinf(phi));
            v->normal = n;
            v->position = r3_vec3_make(n.x * r, n.y * r + offset, n.z * r);
            v->u = (float)j / (float)slices * 4.0f;
            v->v = (float)k / (float)(rings - 1) * 2.0f;
        }
    }
    int count = 0;
    for (int k = 0; k < rings - 1; k++)
        for (int j = 0; j < slices; j++) {
            int a = k * (slices + 1) + j, b = a + 1, c = a + slices + 1, d = c + 1;
            add_triangle(s, &count, a, b, d);
            add_triangle(s, &count, a, d, c);
        }
    s->mesh.vertex_count = rings * (slices + 1);
    s->mesh.triangle_count = count;
}

static void build_box(shape_mesh *s)
{
    static const float normals[6][3] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    static const float tangents[6][3] = { { 0, 0, -1 }, { 0, 0, 1 }, { 1, 0, 0 }, { 1, 0, 0 }, { 1, 0, 0 }, { -1, 0, 0 } };
    static const float corners[4][2] = { { -1, -1 }, { 1, -1 }, { 1, 1 }, { -1, 1 } };
    p3_vec3 h = s->shape.half_extents;
    s->vertices = (r3_vertex *)calloc(24, sizeof *s->vertices);
    s->indices = (uint16_t *)malloc(sizeof(uint16_t) * 36);
    int count = 0;
    for (int f = 0; f < 6; f++) {
        p3_vec3 n = p3_v3(normals[f][0], normals[f][1], normals[f][2]), t = p3_v3(tangents[f][0], tangents[f][1], tangents[f][2]);
        p3_vec3 b = p3_cross(n, t);
        for (int k = 0; k < 4; k++) {
            r3_vertex *v = &s->vertices[f * 4 + k];
            float cu = corners[k][0], cv = corners[k][1];
            p3_vec3 p = p3_mul(p3_add(n, p3_add(p3_scale(t, cu), p3_scale(b, cv))), h);
            v->position = r3_vec3_make(p.x, p.y, p.z);
            v->normal = r3_vec3_make(n.x, n.y, n.z);
            /* one checker square per 0.25 m */
            float su = fabsf(p3_dot(t, h)), sv = fabsf(p3_dot(b, h));
            v->u = (cu + 1.0f) * su * 2.0f;
            v->v = (1.0f - cv) * sv * 2.0f;
        }
        add_triangle(s, &count, f * 4, f * 4 + 1, f * 4 + 2);
        add_triangle(s, &count, f * 4, f * 4 + 2, f * 4 + 3);
    }
    s->mesh.vertex_count = 24;
    s->mesh.triangle_count = count;
}

static const r3_mesh *mesh_for(const p3_shape *shape)
{
    for (int i = 0; i < shape_mesh_count; i++)
        if (same_shape(&shape_meshes[i].shape, shape)) return &shape_meshes[i].mesh;
    if (shape_mesh_count == MAX_SHAPE_MESHES) return NULL;
    shape_mesh *s = &shape_meshes[shape_mesh_count++];
    memset(s, 0, sizeof *s);
    s->shape = *shape;
    if (shape->type == P3_SHAPE_BOX) build_box(s);
    else build_round(s);
    s->mesh.vertices = s->vertices;
    s->mesh.indices = s->indices;
    s->adjacency = (int32_t *)malloc(sizeof(int32_t) * 3 * (size_t)s->mesh.triangle_count);
    r3_mesh_build_adjacency(&s->mesh, s->adjacency);
    return &s->mesh;
}

/* a wheel: a closed cylinder along X, centred on the origin (the seam reuses angle 0 exactly, so its edges match
   for the shadow volumes) */
static shape_mesh tyre;

static void build_tyre(float radius, float width)
{
    const int sides = 18, ring = sides + 1;
    shape_mesh *s = &tyre;
    float hw = 0.5f * width;
    s->vertices = (r3_vertex *)calloc((size_t)(4 * ring + 2), sizeof *s->vertices);
    s->indices = (uint16_t *)malloc(sizeof(uint16_t) * 3 * (size_t)(4 * sides));
    for (int k = 0; k < 4; k++) /* 0, 1: the tread's two edges; 2, 3: the same rings for the side walls */
        for (int j = 0; j < ring; j++) {
            float a = 2.0f * PI * (float)(j % sides) / (float)sides, c = cosf(a), sn = sinf(a);
            float x = k & 1 ? hw : -hw;
            r3_vertex *v = &s->vertices[k * ring + j];
            v->position = r3_vec3_make(x, radius * c, radius * sn);
            v->normal = k < 2 ? r3_vec3_make(0.0f, c, sn) : r3_vec3_make(k & 1 ? 1.0f : -1.0f, 0.0f, 0.0f);
            v->u = k < 2 ? (float)j / (float)sides * 4.0f : 1.0f + c;
            v->v = k < 2 ? (float)k : 1.0f + sn;
        }
    for (int k = 0; k < 2; k++) {
        r3_vertex *v = &s->vertices[4 * ring + k];
        v->position = r3_vec3_make(k ? hw : -hw, 0.0f, 0.0f);
        v->normal = r3_vec3_make(k ? 1.0f : -1.0f, 0.0f, 0.0f);
        v->u = v->v = 1.0f;
    }
    int count = 0;
    for (int j = 0; j < sides; j++) {
        add_triangle(s, &count, j, j + 1, ring + j + 1);
        add_triangle(s, &count, j, ring + j + 1, ring + j);
        add_triangle(s, &count, 4 * ring, 2 * ring + j, 2 * ring + j + 1);
        add_triangle(s, &count, 4 * ring + 1, 3 * ring + j, 3 * ring + j + 1);
    }
    s->mesh.vertices = s->vertices;
    s->mesh.indices = s->indices;
    s->mesh.vertex_count = 4 * ring + 2;
    s->mesh.triangle_count = count;
    s->mesh.texture = &checker[TYRE][0];
    s->adjacency = (int32_t *)malloc(sizeof(int32_t) * 3 * (size_t)count);
    r3_mesh_build_adjacency(&s->mesh, s->adjacency);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* the terrain: one vertex array for drawing and for collision                                                  */
/* ------------------------------------------------------------------------------------------------------------ */

#define TERRAIN_CELLS 64
#define TERRAIN_SIZE (2.0f * WORLD_HALF)

static r3_vertex terrain_vertices[(TERRAIN_CELLS + 1) * (TERRAIN_CELLS + 1)];
static uint16_t terrain_indices[TERRAIN_CELLS * TERRAIN_CELLS * 6];
static r3_mesh terrain_render;
static p3_mesh *terrain_collision;

static float smoothstep(float a, float b, float x)
{
    float t = p3_clampf((x - a) / (b - a), 0.0f, 1.0f);
    return t * t * (3.0f - 2.0f * t);
}

/* flat in the middle, hills and valleys around it, rising towards the walls */
static float terrain_height(float x, float z)
{
    float r = sqrtf(x * x + z * z);
    float hills = 1.4f * sinf(x * 0.23f + 0.5f) * cosf(z * 0.19f) + 0.7f * sinf(x * 0.47f + z * 0.33f) + 0.35f * cosf(x * 0.9f - z * 0.8f);
    return smoothstep(10.0f, 20.0f, r) * (hills + 1.2f) + smoothstep(22.0f, 30.0f, p3_maxf(fabsf(x), fabsf(z))) * 2.5f;
}

static void make_terrain(void)
{
    const int n = TERRAIN_CELLS + 1;
    for (int z = 0; z < n; z++)
        for (int x = 0; x < n; x++) {
            float px = ((float)x / TERRAIN_CELLS - 0.5f) * TERRAIN_SIZE, pz = ((float)z / TERRAIN_CELLS - 0.5f) * TERRAIN_SIZE;
            r3_vertex *v = &terrain_vertices[z * n + x];
            v->position = r3_vec3_make(px, terrain_height(px, pz), pz);
            const float e = 0.25f;
            p3_vec3 normal = p3_normalize(p3_v3(terrain_height(px - e, pz) - terrain_height(px + e, pz), 2.0f * e,
                                                terrain_height(px, pz - e) - terrain_height(px, pz + e)));
            v->normal = r3_vec3_make(normal.x, normal.y, normal.z);
            v->u = px * 0.25f;
            v->v = pz * 0.25f;
        }
    int k = 0;
    for (int z = 0; z < TERRAIN_CELLS; z++)
        for (int x = 0; x < TERRAIN_CELLS; x++) {
            uint16_t i0 = (uint16_t)(z * n + x), i1 = (uint16_t)(i0 + 1), i2 = (uint16_t)(i0 + n), i3 = (uint16_t)(i2 + 1);
            terrain_indices[k++] = i0; terrain_indices[k++] = i2; terrain_indices[k++] = i1;
            terrain_indices[k++] = i1; terrain_indices[k++] = i2; terrain_indices[k++] = i3;
        }
    terrain_render.vertices = terrain_vertices;
    terrain_render.indices = terrain_indices;
    terrain_render.vertex_count = n * n;
    terrain_render.triangle_count = TERRAIN_CELLS * TERRAIN_CELLS * 2;
    terrain_render.texture = &ground_texture;
    /* positions straight out of the r3_vertex array: stride sizeof(r3_vertex), 16-bit indices */
    terrain_collision = p3_mesh_create(&terrain_vertices[0].position.x, (int)sizeof(r3_vertex), n * n, terrain_indices, 2,
                                       terrain_render.triangle_count);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* the world                                                                                                    */
/* ------------------------------------------------------------------------------------------------------------ */

static p3_world *world;
static int body_color[MAX_BODIES];
static p3_body *paddle, *held, *wrecker;
static p3_vehicle *car;
static float car_steering; /* where the steering wheel is, -1 (right) .. 1 (left) */
static int key_held[256];
static p3_vec3 held_anchor; /* in the held body's frame */
static float held_distance;
static int spawn_counter;

static struct {
    int show_panel, paused, shadows, contacts, sleep_tint, paddle_on, vsync, joints, follow;
    float time_scale;
} settings = { 1, 0, 1, 0, 1, 1, 1, 0, 0, 1.0f };

/* a cloth and the mesh it is drawn with: its triangles twice, facing both ways, so it can be seen from both sides */
typedef struct {
    p3_cloth *cloth;
    r3_vertex *vertices;
    uint16_t *indices;
    int32_t *adjacency;
    int color;
} drawn_cloth;

#define MAX_CLOTHS 12
static drawn_cloth cloths[MAX_CLOTHS];
static p3_cloth *flag;
static int without_cloth; /* for the README's older pictures, which show the scene as it was */
static p3_body *walker, *walker_head;
static float walk_angle, wind_time;
#define WALK_CENTRE p3_v3(-9.0f, 0.0f, -5.5f)

static p3_body *spawn(p3_body_type type, p3_shape shape, p3_vec3 p, p3_quat q, int color)
{
    p3_body_def bd = p3_body_def_default();
    bd.type = type;
    bd.shape = shape;
    bd.position = p;
    bd.orientation = q;
    bd.rolling_resistance = 0.05f;
    p3_body *b = p3_world_create_body(world, &bd);
    if (b) {
        body_color[b->index] = color;
        mesh_for(&shape);
    }
    return b;
}

static p3_shape random_shape(int kind)
{
    static const float radii[3] = { 0.25f, 0.35f, 0.5f };
    static const float boxes[4][3] = { { 0.4f, 0.4f, 0.4f }, { 0.5f, 0.25f, 0.35f }, { 0.3f, 0.3f, 0.6f }, { 0.6f, 0.15f, 0.6f } };
    static const float capsules[3][2] = { { 0.2f, 0.4f }, { 0.3f, 0.3f }, { 0.15f, 0.6f } };
    int pick = noise() % 4;
    if (kind == 0) return p3_sphere(radii[pick % 3]);
    if (kind == 1) return p3_box(p3_v3(boxes[pick][0], boxes[pick][1], boxes[pick][2]));
    return p3_capsule(capsules[pick % 3][0], capsules[pick % 3][1]);
}

static p3_quat random_orientation(void)
{
    return p3_q_axis_angle(p3_v3(frand(-1, 1), frand(-1, 1), frand(-1, 1)), frand(0.0f, 2.0f * PI));
}

static void drop(int kind, p3_vec3 at)
{
    spawn(P3_DYNAMIC, random_shape(kind), at, random_orientation(), spawn_counter++ % 5);
}

static void rain(void)
{
    for (int i = 0; i < 40; i++) drop(i % 3, p3_v3(frand(-7, 7), 8.0f + frand(0, 10), frand(-7, 7)));
}

static void pyramid(p3_vec3 base, int rows)
{
    const float h = 0.4f, gap = 0.02f;
    for (int row = 0; row < rows; row++)
        for (int i = 0; i < rows - row; i++) {
            float x = base.x + ((float)i - (float)(rows - row - 1) * 0.5f) * (2.0f * h + gap);
            spawn(P3_DYNAMIC, p3_box(p3_v3(h, h, h)), p3_v3(x, base.y + h + (float)row * (2.0f * h + gap), base.z), p3_q_identity(),
                  (row + i) % 2 ? 1 : 0);
        }
}

/* a heavy ball on a chain of capsules, hung from the world beside the pyramid: drag it back and let go */
static p3_body *wrecking_ball(p3_vec3 top, int links)
{
    const float r = 0.08f, half = 0.17f, step = 2.0f * (half + r);
    p3_body *previous = NULL; /* the world */
    for (int i = 0; i <= links; i++) {
        p3_vec3 anchor = p3_v3(top.x, top.y - step * (float)i, top.z);
        p3_body *b;
        if (i < links) {
            b = spawn(P3_DYNAMIC, p3_capsule(r, half), p3_v3(anchor.x, anchor.y - 0.5f * step, anchor.z), p3_q_identity(), GREY);
        } else {
            p3_body_def bd = p3_body_def_default();
            bd.shape = p3_sphere(0.55f);
            bd.position = p3_v3(anchor.x, anchor.y - 0.55f, anchor.z);
            bd.density = 4000.0f;
            b = p3_world_create_body(world, &bd);
            if (b) { body_color[b->index] = 5; mesh_for(&bd.shape); }
        }
        if (!b) return NULL;
        p3_joint_def jd = p3_joint_def_default();
        jd.type = P3_JOINT_BALL;
        jd.a = previous;
        jd.b = b;
        jd.anchor = anchor;
        jd.enable_motor = 1;            /* links that rub: the swing dies down */
        jd.max_motor_force = 2.0f;
        p3_world_create_joint(world, &jd);
        previous = b;
    }
    return previous;
}

/* planks on hinges, sagging between two posts */
static void bridge(p3_vec3 left, p3_vec3 right, int planks, float slack)
{
    p3_body *post_a = spawn(P3_STATIC, p3_box(p3_v3(0.2f, 0.5f * left.y, 0.8f)), p3_v3(left.x - 0.2f, 0.5f * left.y, left.z),
                            p3_q_identity(), GREY);
    p3_body *post_b = spawn(P3_STATIC, p3_box(p3_v3(0.2f, 0.5f * right.y, 0.8f)), p3_v3(right.x + 0.2f, 0.5f * right.y, right.z),
                            p3_q_identity(), GREY);
    /* the hinges lie on a circular arc whose length is the span times slack: sin(t) / t = 1 / slack */
    float half_span = 0.5f * (right.x - left.x), t = 0.5f;
    for (int i = 0; i < 20; i++) t -= (sinf(t) - t / slack) / (cosf(t) - 1.0f / slack);
    float radius = half_span / sinf(t);
    p3_vec3 centre = p3_v3(0.5f * (left.x + right.x), left.y + radius * cosf(t), left.z);
    p3_body *previous = post_a;
    p3_vec3 p0 = left;
    for (int i = 1; i <= planks; i++) {
        float angle = -t + 2.0f * t * (float)i / (float)planks;
        p3_vec3 p1 = i == planks ? right : p3_v3(centre.x + radius * sinf(angle), centre.y - radius * cosf(angle), centre.z);
        p3_vec3 d = p3_sub(p1, p0);
        p3_body *plank = spawn(P3_DYNAMIC, p3_box(p3_v3(0.5f * p3_len(d) - 0.01f, 0.05f, 0.6f)), p3_scale(p3_add(p0, p1), 0.5f),
                               p3_q_axis_angle(p3_v3(0, 0, 1), atan2f(d.y, d.x)), i % 2 ? 1 : 2);
        if (!plank) return;
        p3_joint_def jd = p3_joint_def_default();
        jd.type = P3_JOINT_HINGE;
        jd.a = previous;
        jd.b = plank;
        jd.anchor = p0;
        jd.axis = p3_v3(0, 0, 1);
        p3_world_create_joint(world, &jd);
        previous = plank;
        p0 = p1;
    }
    p3_joint_def jd = p3_joint_def_default();
    jd.type = P3_JOINT_HINGE;
    jd.a = previous;
    jd.b = post_b;
    jd.anchor = right;
    jd.axis = p3_v3(0, 0, 1);
    p3_world_create_joint(world, &jd);
}

/* two blades welded into a cross, turned by a hinge motor on a tower */
static void windmill(p3_vec3 hub)
{
    p3_body *tower = spawn(P3_STATIC, p3_box(p3_v3(0.15f, 0.5f * hub.y + 0.3f, 0.15f)),
                           p3_v3(hub.x, 0.5f * hub.y + 0.3f, hub.z - 0.35f), p3_q_identity(), GREY);
    p3_body *blade_a = spawn(P3_DYNAMIC, p3_box(p3_v3(1.4f, 0.15f, 0.06f)), hub, p3_q_identity(), 0);
    p3_body *blade_b = spawn(P3_DYNAMIC, p3_box(p3_v3(0.15f, 1.4f, 0.06f)), hub, p3_q_identity(), 0);
    if (!blade_a || !blade_b) return;
    p3_joint_def jd = p3_joint_def_default();
    jd.type = P3_JOINT_FIXED;
    jd.a = blade_a;
    jd.b = blade_b;
    jd.anchor = hub;
    p3_world_create_joint(world, &jd);
    jd = p3_joint_def_default();
    jd.type = P3_JOINT_HINGE;
    jd.a = tower;
    jd.b = blade_a;
    jd.anchor = hub;
    jd.axis = p3_v3(0, 0, 1);
    jd.enable_motor = 1;
    jd.motor_speed = -1.2f;
    jd.max_motor_force = 3000.0f;
    p3_world_create_joint(world, &jd);
}

/* ---- cloth ---- */

static void remove_cloth(drawn_cloth *d)
{
    if (!d->cloth) return;
    p3_world_destroy_cloth(world, d->cloth);
    free(d->vertices);
    free(d->indices);
    free(d->adjacency);
    memset(d, 0, sizeof *d);
}

/* a rectangle of columns x rows, lying flat when q is the identity; cd: anything but its shape and place */
static p3_cloth *spawn_cloth(p3_cloth_def cd, int columns, int rows, float w, float h, p3_vec3 p, p3_quat q, int color)
{
    drawn_cloth *d = NULL;
    for (int i = 0; i < MAX_CLOTHS && !d; i++)
        if (!cloths[i].cloth) d = &cloths[i];
    if (!d) { /* the oldest that was dropped makes room; the first three belong to the scene */
        remove_cloth(&cloths[3]);
        memmove(&cloths[3], &cloths[4], sizeof cloths[0] * (MAX_CLOTHS - 4));
        d = &cloths[MAX_CLOTHS - 1];
        memset(d, 0, sizeof *d);
    }
    int n = (columns + 1) * (rows + 1), triangles = columns * rows * 2;
    p3_vec3 *positions = (p3_vec3 *)malloc(sizeof *positions * (size_t)n);
    uint32_t *indices = (uint32_t *)malloc(sizeof *indices * 3 * (size_t)triangles);
    d->vertices = (r3_vertex *)calloc((size_t)n * 2, sizeof *d->vertices);
    d->indices = (uint16_t *)malloc(sizeof *d->indices * 6 * (size_t)triangles);
    d->adjacency = (int32_t *)malloc(sizeof *d->adjacency * 6 * (size_t)triangles);
    if (positions && indices && d->vertices && d->indices && d->adjacency) {
        p3_cloth_grid(columns, rows, w, h, positions, indices);
        cd.positions = &positions[0].x;
        cd.vertex_count = n;
        cd.indices = indices;
        cd.triangle_count = triangles;
        cd.position = p;
        cd.orientation = q;
        d->cloth = p3_world_create_cloth(world, &cd);
        d->color = color;
        for (int i = 0; i < n * 2; i++) { /* checks of 20 cm */
            d->vertices[i].u = positions[i % n].x / 0.4f;
            d->vertices[i].v = positions[i % n].z / 0.4f;
        }
        for (int t = 0; t < triangles; t++)
            for (int k = 0; k < 3; k++) {
                d->indices[t * 3 + k] = (uint16_t)indices[t * 3 + k];
                d->indices[(triangles + t) * 3 + k] = (uint16_t)(n + (int)indices[t * 3 + 2 - k]);
            }
        for (int i = 0; i < n; i++) { /* the shape it is made in, for the adjacency */
            d->vertices[i].position = d->vertices[n + i].position = r3_vec3_make(positions[i].x, positions[i].y, positions[i].z);
        }
        r3_mesh m;
        memset(&m, 0, sizeof m);
        m.vertices = d->vertices;
        m.indices = d->indices;
        m.vertex_count = n; /* each side by itself: the numbers of the other one's triangles follow */
        m.triangle_count = triangles;
        r3_mesh_build_adjacency(&m, d->adjacency);
        for (int t = 0; t < triangles; t++)
            for (int k = 0; k < 3; k++) { /* edge k of the reversed triangle is edge 1 - k (mod 3) of the first */
                int a = d->adjacency[t * 3 + (4 - k) % 3];
                d->adjacency[(triangles + t) * 3 + k] = a < 0 ? -1 : a + triangles;
            }
    }
    free(positions);
    free(indices);
    if (!d->cloth) {
        free(d->vertices);
        free(d->indices);
        free(d->adjacency);
        memset(d, 0, sizeof *d);
        return NULL;
    }
    return d->cloth;
}

static r3_mesh cloth_mesh(drawn_cloth *d)
{
    int n = d->cloth->vertex_count;
    p3_cloth_write(d->cloth, &d->vertices[0].position.x, (int)sizeof(r3_vertex), &d->vertices[0].normal.x, (int)sizeof(r3_vertex));
    for (int i = 0; i < n; i++) {
        r3_vec3 m = d->vertices[i].normal;
        d->vertices[n + i].position = d->vertices[i].position;
        d->vertices[n + i].normal = r3_vec3_make(-m.x, -m.y, -m.z);
    }
    r3_mesh m;
    memset(&m, 0, sizeof m);
    m.vertices = d->vertices;
    m.indices = d->indices;
    m.adjacency = d->adjacency;
    m.vertex_count = n * 2;
    m.triangle_count = d->cloth->triangle_count * 2;
    m.texture = &checker[d->color][settings.sleep_tint && !d->cloth->awake ? 1 : 0];
    return m;
}

static void drop_cloth(p3_vec3 at)
{
    p3_cloth_def cd = p3_cloth_def_default();
    cd.self_distance = 0.05f;
    spawn_cloth(cd, 28, 28, 1.8f, 1.8f, at, p3_q_axis_angle(p3_v3(0, 1, 0), 0.4f), spawn_counter++ % 6);
}

/* where the walker is on the circle, and which way they look */
static void walker_pose(p3_vec3 *p, p3_quat *q)
{
    *p = p3_add(WALK_CENTRE, p3_v3(1.3f * sinf(walk_angle), 0.0f, 1.3f * cosf(walk_angle)));
    p->y = terrain_height(p->x, p->z) + 0.75f;
    *q = p3_q_axis_angle(p3_v3(0, 1, 0), walk_angle + 0.5f * PI);
}

/* a flag on a pole, someone in a cape who walks in a circle, and a ball for a sheet to fall on */
static void cloth_scene(void)
{
    p3_vec3 pole = p3_v3(-9.0f, terrain_height(-9.0f, -9.0f), -9.0f);
    spawn(P3_STATIC, p3_capsule(0.05f, 2.0f), p3_add(pole, p3_v3(0.0f, 2.0f, 0.0f)), p3_q_identity(), GREY);
    p3_cloth_def cd = p3_cloth_def_default();
    cd.density = 0.12f;
    /* upright, row 0 along the pole */
    flag = spawn_cloth(cd, 14, 22, 1.0f, 1.6f, p3_add(pole, p3_v3(0.0f, 3.4f, 0.86f)), p3_q_axis_angle(p3_v3(0, 0, 1), 0.5f * PI), 0);
    for (int i = 0; flag && i <= 14; i++) p3_cloth_attach(flag, i, NULL);

    p3_vec3 p;
    p3_quat q;
    walk_angle = wind_time = 0.0f;
    walker_pose(&p, &q);
    walker = spawn(P3_KINEMATIC, p3_capsule(0.2f, 0.5f), p, q, 3);
    walker_head = spawn(P3_KINEMATIC, p3_sphere(0.15f), p3_add(p, p3_v3(0.0f, 0.83f, 0.0f)), q, 1);
    cd = p3_cloth_def_default();
    cd.density = 0.35f;
    cd.self_distance = 0.04f;
    /* down the back, held along the shoulders */
    p3_quat down = p3_q_axis_angle(p3_v3(1, 0, 0), 0.5f * PI);
    p3_cloth *cape = spawn_cloth(cd, 14, 22, 0.7f, 1.1f, p3_add(p, p3_rotate(q, p3_v3(0.0f, 0.03f, -0.22f))), p3_q_mul(q, down), 0);
    for (int i = 4; cape && walker && i <= 10; i++) p3_cloth_attach(cape, i, walker);

    p3_vec3 ball = p3_v3(-6.3f, 0.6f, -10.0f);
    spawn(P3_STATIC, p3_sphere(0.6f), ball, p3_q_identity(), 5);
    drop_cloth(p3_add(ball, p3_v3(0.05f, 1.2f, 0.0f)));
}

static void step_world(float h)
{
    if (h > 0.0f && walker && walker_head) {
        /* moved by hand, as an animation would */
        p3_vec3 p;
        p3_quat q;
        walk_angle += 0.9f * h;
        walker_pose(&p, &q);
        p3_body_set_transform(walker, p, q);
        p3_body_set_transform(walker_head, p3_add(p, p3_v3(0.0f, 0.83f, 0.0f)), q);
    }
    wind_time += h;
    if (flag) { /* gusts */
        float gust = 6.0f + 2.5f * sinf(wind_time * 0.9f) + 1.5f * sinf(wind_time * 2.3f + 1.0f);
        p3_cloth_set_wind(flag, p3_v3(gust * (0.5f + 0.25f * sinf(wind_time * 0.6f)), 0.0f, gust));
    }
    p3_world_step(world, h);
}

/* a 1 t car: a chassis on four ray cast wheels, a light cabin welded on top. The wheels stick out of the chassis a
   little, for the look: they do not collide, only the chassis and the cabin do. */
#define CAR_BASE 2.6f   /* between the axles */
#define CAR_TRACK 1.9f  /* between the left and right wheels */
#define CAR_RADIUS 0.38f

static p3_vehicle *spawn_car(p3_vec3 at, float heading)
{
    p3_quat q = p3_q_axis_angle(p3_v3(0, 1, 0), heading);
    p3_body_def bd = p3_body_def_default();
    bd.shape = p3_box(p3_v3(0.75f, 0.3f, 1.9f));
    bd.position = at;
    bd.orientation = q;
    bd.density = 1000.0f / (1.5f * 0.6f * 3.8f);
    p3_body *chassis = p3_world_create_body(world, &bd);
    if (!chassis) return NULL;
    body_color[chassis->index] = 0;
    mesh_for(&bd.shape);
    bd.shape = p3_box(p3_v3(0.62f, 0.25f, 0.9f));
    bd.position = p3_add(at, p3_rotate(q, p3_v3(0.0f, 0.55f, -0.3f)));
    bd.density = 40.0f;
    p3_body *cabin = p3_world_create_body(world, &bd);
    if (cabin) {
        body_color[cabin->index] = 5;
        mesh_for(&bd.shape);
        p3_joint_def jd = p3_joint_def_default();
        jd.type = P3_JOINT_FIXED;
        jd.a = chassis;
        jd.b = cabin;
        jd.anchor = bd.position;
        p3_world_create_joint(world, &jd);
    }
    p3_vehicle_def vd = p3_vehicle_def_default();
    vd.chassis = chassis;
    vd.wheel_count = 4; /* 0 front left, 1 front right, 2 rear left, 3 rear right */
    for (int i = 0; i < 4; i++) {
        p3_wheel_def *w = &vd.wheels[i];
        w->position = p3_v3((i & 1 ? -0.5f : 0.5f) * CAR_TRACK, -0.2f, (i < 2 ? 0.5f : -0.5f) * CAR_BASE);
        w->radius = CAR_RADIUS;
        w->rest_length = 0.32f;
        w->stiffness = 32000.0f;
        w->damping = 3000.0f;
    }
    return p3_world_create_vehicle(world, &vd);
}

/* throttle 1 forward (the tour goes over 1 for a run at the ramp), -1 brake and then reverse; turn 1 left, -1 right, the steering following it at a steady
   rate and turning less at speed (the inner front wheel more, Ackermann); the handbrake on the rear wheels.
   Four-wheel drive, 40 % front. */
static void drive_car(float throttle, float turn, int handbrake, float dt)
{
    if (!car) return;
    float speed = p3_vehicle_speed(car);
    float step = 3.0f * dt;
    car_steering += p3_clampf(turn - car_steering, -step, step);
    float lock = 0.6f / (1.0f + 0.08f * fabsf(speed)), angle = car_steering * lock;
    float inner = 0.0f, outer = 0.0f;
    if (fabsf(angle) > 1e-4f) {
        float radius = CAR_BASE / tanf(fabsf(angle));
        inner = atanf(CAR_BASE / (radius - 0.5f * CAR_TRACK));
        outer = atanf(CAR_BASE / (radius + 0.5f * CAR_TRACK));
    }
    float sign = angle < 0.0f ? -1.0f : 1.0f;
    car->wheels[0].steering = sign * (angle > 0.0f ? inner : outer); /* the left wheel is inside a left turn */
    car->wheels[1].steering = sign * (angle > 0.0f ? outer : inner);

    float drive = 0.0f, brake = 0.0f;
    if (throttle > 0.0f) {
        if (speed < -0.5f) brake = 3000.0f; else drive = throttle;
    } else if (throttle < 0.0f) {
        if (speed > 0.5f) brake = 3000.0f; else drive = 0.6f * throttle;
    }
    float torque = 2000.0f * drive * p3_maxf(1.0f - fabsf(speed) / 24.0f, 0.0f);
    for (int i = 0; i < 4; i++) {
        car->wheels[i].drive_torque = torque * (i < 2 ? 0.2f : 0.3f);
        car->wheels[i].brake_torque = brake * (i < 2 ? 0.6f : 0.4f);
    }
    if (handbrake) car->wheels[2].brake_torque = car->wheels[3].brake_torque = 4000.0f;
}

/* the arrows and B */
static void drive_car_by_keys(float dt)
{
    drive_car((float)(key_held[VK_UP] - key_held[VK_DOWN]), (float)(key_held[VK_LEFT] - key_held[VK_RIGHT]),
              key_held['B'], dt);
}

static void reset_world(void)
{
    held = NULL;
    car = NULL;
    car_steering = 0.0f;
    flag = NULL;
    walker = walker_head = NULL;
    for (int i = 0; i < MAX_CLOTHS; i++) remove_cloth(&cloths[i]);
    p3_world_clear(world);
    noise_state = 7;
    spawn_counter = 0;

    p3_body_def bd = p3_body_def_default();
    bd.type = P3_STATIC;
    bd.shape = p3_mesh_shape(terrain_collision);
    bd.friction = 0.7f;
    p3_body *ground = p3_world_create_body(world, &bd);
    if (ground) body_color[ground->index] = -1;

    /* walls around the terrain */
    for (int i = 0; i < 4; i++) {
        float s = i & 1 ? 1.0f : -1.0f;
        p3_vec3 h = i < 2 ? p3_v3(0.5f, 2.0f, WORLD_HALF) : p3_v3(WORLD_HALF, 2.0f, 0.5f);
        p3_vec3 p = i < 2 ? p3_v3(s * (WORLD_HALF - 0.5f), 4.5f, 0.0f) : p3_v3(0.0f, 4.5f, s * (WORLD_HALF - 0.5f));
        spawn(P3_STATIC, p3_box(h), p, p3_q_identity(), GREY);
    }
    /* a ramp, wide enough for the car between the spheres rolling down its edges, and some steps */
    spawn(P3_STATIC, p3_box(p3_v3(3.0f, 0.15f, 2.0f)), p3_v3(-6.0f, 1.0f, 5.0f), p3_q_axis_angle(p3_v3(0, 0, 1), -20.0f * PI / 180.0f), GREY);
    for (int i = 0; i < 4; i++)
        spawn(P3_STATIC, p3_box(p3_v3(0.5f, 0.2f + 0.2f * (float)i, 1.5f)), p3_v3(5.0f + (float)i, 0.2f + 0.2f * (float)i, 5.5f),
              p3_q_identity(), GREY);

    /* the paddle: kinematic, so it pushes everything and nothing pushes it */
    paddle = spawn(P3_KINEMATIC, p3_box(p3_v3(3.2f, 0.3f, 0.12f)), p3_v3(0.0f, 0.3f, 0.0f), p3_q_identity(), 4);
    if (paddle) p3_body_set_velocity(paddle, p3_v3_zero(), p3_v3(0.0f, settings.paddle_on ? 0.5f : 0.0f, 0.0f));

    pyramid(p3_v3(0.0f, 0.0f, -6.5f), 6);
    /* a tower of planks, crossing */
    for (int i = 0; i < 10; i++)
        spawn(P3_DYNAMIC, p3_box(p3_v3(0.6f, 0.15f, 0.6f)), p3_v3(7.0f, 0.15f + 0.31f * (float)i, -2.0f),
              p3_q_axis_angle(p3_v3(0, 1, 0), (float)i * 0.3f), 2 + (i & 1));
    /* capsules lying in a pile, spheres at the top of the ramp, on its edges */
    for (int i = 0; i < 6; i++)
        spawn(P3_DYNAMIC, p3_capsule(0.2f, 0.6f), p3_v3(-6.0f + (float)(i % 3) * 0.5f, 0.3f + (float)(i / 3) * 0.45f, -3.0f),
              p3_q_axis_angle(p3_v3(1, 0, 0), PI * 0.5f), 3);
    for (int i = 0; i < 4; i++) spawn(P3_DYNAMIC, p3_sphere(0.35f), p3_v3(-8.0f, 3.0f + (float)i, i % 2 ? 6.6f : 3.4f), p3_q_identity(), i);

    /* joints: a wrecking ball beside the pyramid, a bridge of planks on hinges, a windmill turned by a motor */
    wrecker = wrecking_ball(p3_v3(-2.3f, 7.5f, -6.5f), 8);
    bridge(p3_v3(-3.0f, 1.5f, 8.5f), p3_v3(3.0f, 1.5f, 8.5f), 12, 1.04f);
    windmill(p3_v3(6.0f, 2.6f, -7.2f));

    /* the car, facing the ramp */
    car = spawn_car(p3_v3(2.5f, 0.9f, 5.0f), -0.5f * PI);

    if (!without_cloth) cloth_scene();
}

/* ------------------------------------------------------------------------------------------------------------ */
/* camera, buffers                                                                                              */
/* ------------------------------------------------------------------------------------------------------------ */

static const int resolutions[][2] = { { 480, 270 }, { 640, 360 }, { 800, 450 }, { 960, 540 }, { 1280, 720 } };
#define RESOLUTION_COUNT 5
static int resolution = 2;
static int width, height;
static uint16_t *color_buffer, *depth_buffer;
static uint8_t *stencil_buffer;
static r3_clip_vertex *scratch;
static const int scratch_capacity = 16384;
static r3_context ctx;
static ui3 ui;
static float fov = 65.0f * PI / 180.0f;

static struct { p3_vec3 eye; float yaw, pitch; } camera;

static void set_resolution(int index)
{
    resolution = index < 0 ? 0 : index >= RESOLUTION_COUNT ? RESOLUTION_COUNT - 1 : index;
    width = resolutions[resolution][0];
    height = resolutions[resolution][1];
    free(color_buffer); free(depth_buffer); free(stencil_buffer);
    color_buffer = (uint16_t *)malloc((size_t)width * height * sizeof *color_buffer);
    depth_buffer = (uint16_t *)malloc((size_t)width * height * sizeof *depth_buffer);
    stencil_buffer = (uint8_t *)malloc((size_t)width * height);
    r3_init(&ctx, width, height, color_buffer, depth_buffer, stencil_buffer, scratch, scratch_capacity);
    int scale = height / 300;
    ui3_init_r3dsr(&ui, &ctx, scale < 1 ? 1 : scale);
}

static p3_vec3 camera_forward(void)
{
    float cp = cosf(camera.pitch);
    return p3_v3(sinf(camera.yaw) * cp, sinf(camera.pitch), -cosf(camera.yaw) * cp);
}

static void camera_look_at(p3_vec3 eye, p3_vec3 target)
{
    p3_vec3 d = p3_normalize(p3_sub(target, eye));
    camera.eye = eye;
    camera.yaw = atan2f(d.x, -d.z);
    camera.pitch = asinf(d.y);
}

/* the chase camera: behind the car and above it, eased towards there, looking a little ahead of it */
static void follow_car(float dt)
{
    if (!car || !settings.follow) return;
    const p3_body *c = car->chassis;
    p3_vec3 fwd = p3_rotate(c->orientation, car->forward);
    fwd = p3_normalize(p3_v3(fwd.x, 0.0f, fwd.z));
    p3_vec3 want = p3_add(c->position, p3_v3(-7.5f * fwd.x, 3.2f, -7.5f * fwd.z));
    want.y = p3_maxf(want.y, terrain_height(want.x, want.z) + 1.0f);
    p3_vec3 eye = p3_lerp(camera.eye, want, 1.0f - expf(-4.0f * dt));
    camera_look_at(eye, p3_add(c->position, p3_v3(2.0f * fwd.x, 0.6f, 2.0f * fwd.z)));
}

/* the ray through a pixel of the colour buffer, unit length */
static p3_vec3 pixel_ray(int x, int y)
{
    p3_vec3 f = camera_forward();
    p3_vec3 right = p3_normalize(p3_cross(f, p3_v3(0, 1, 0)));
    p3_vec3 up = p3_cross(right, f);
    float t = tanf(fov * 0.5f), aspect = (float)width / (float)height;
    float nx = (2.0f * ((float)x + 0.5f) / (float)width - 1.0f) * t * aspect;
    float ny = (1.0f - 2.0f * ((float)y + 0.5f) / (float)height) * t;
    return p3_normalize(p3_add(f, p3_add(p3_scale(right, nx), p3_scale(up, ny))));
}

/* ------------------------------------------------------------------------------------------------------------ */
/* drawing                                                                                                      */
/* ------------------------------------------------------------------------------------------------------------ */

static r3_mat4 pose_matrix(p3_vec3 p, p3_quat q)
{
    p3_mat3 r = p3_q_to_mat3(q);
    r3_mat4 m = r3_mat4_identity();
    m.m[0] = r.c0.x; m.m[1] = r.c0.y; m.m[2] = r.c0.z;
    m.m[4] = r.c1.x; m.m[5] = r.c1.y; m.m[6] = r.c1.z;
    m.m[8] = r.c2.x; m.m[9] = r.c2.y; m.m[10] = r.c2.z;
    m.m[12] = p.x; m.m[13] = p.y; m.m[14] = p.z;
    return m;
}

static r3_mat4 body_matrix(const p3_body *b) { return pose_matrix(b->position, b->orientation); }

static r3_sprite contact_sprites[4096];
static int triangles_drawn;

static void render(void)
{
    p3_vec3 f = camera_forward();
    r3_mat4 view = r3_mat4_look_at(r3_vec3_make(camera.eye.x, camera.eye.y, camera.eye.z),
                                   r3_vec3_make(camera.eye.x + f.x, camera.eye.y + f.y, camera.eye.z + f.z), r3_vec3_make(0, 1, 0));
    r3_set_camera(&ctx, &view, fov, 0.05f);
    ctx.ambient = r3_vec3_make(0.32f, 0.34f, 0.40f);
    ctx.light_count = 1;
    r3_light *sun = &ctx.lights[0];
    memset(sun, 0, sizeof *sun);
    sun->type = R3_LIGHT_DIRECTIONAL;
    sun->direction = r3_vec3_normalize(r3_vec3_make(0.45f, -1.0f, 0.35f));
    sun->color = r3_vec3_make(0.95f, 0.9f, 0.8f);
    ctx.shadow_brightness = 150;
    r3_set_fog(&ctx, r3_rgb565(150, 185, 225), 35.0f, 75.0f);
    r3_clear(&ctx, r3_rgb565(150, 185, 225));

    triangles_drawn = terrain_render.triangle_count;
    r3_mat4 identity = r3_mat4_identity();
    r3_draw_mesh(&ctx, &terrain_render, &identity);

    int capacity = p3_world_body_capacity(world);
    for (int i = 0; i < capacity; i++) {
        p3_body *b = p3_world_body(world, i);
        if (!b || b->shape.type == P3_SHAPE_MESH) continue;
        const r3_mesh *source = mesh_for(&b->shape);
        if (!source) continue;
        r3_mesh m = *source;
        int color = body_color[i] < 0 ? GREY : body_color[i];
        int variant = b == held ? 2 : (settings.sleep_tint && b->type == P3_DYNAMIC && !b->awake) ? 1 : 0;
        m.texture = &checker[color][variant];
        r3_mat4 matrix = body_matrix(b);
        r3_draw_mesh(&ctx, &m, &matrix);
        triangles_drawn += m.triangle_count;
    }
    /* the car's wheels, where the vehicle puts them: steered and turning */
    for (int i = 0; car && i < car->wheel_count; i++) {
        p3_vec3 p;
        p3_quat q;
        p3_vehicle_wheel_transform(car, i, &p, &q);
        r3_mat4 matrix = pose_matrix(p, q);
        r3_mesh m = tyre.mesh;
        int variant = settings.sleep_tint && !car->chassis->awake ? 1 : 0;
        m.texture = &checker[TYRE][variant];
        r3_draw_mesh(&ctx, &m, &matrix);
        triangles_drawn += m.triangle_count;
    }

    for (int i = 0; i < MAX_CLOTHS; i++) {
        if (!cloths[i].cloth) continue;
        r3_mesh m = cloth_mesh(&cloths[i]);
        r3_draw_mesh(&ctx, &m, &identity);
        triangles_drawn += m.triangle_count;
    }

    if (settings.shadows) {
        for (int i = 0; i < MAX_CLOTHS; i++) {
            if (!cloths[i].cloth) continue;
            r3_mesh m = cloth_mesh(&cloths[i]);
            r3_draw_shadow_volume(&ctx, &m, &identity, sun, 15.0f);
        }
        for (int i = 0; i < capacity; i++) {
            p3_body *b = p3_world_body(world, i);
            if (!b || b->shape.type == P3_SHAPE_MESH) continue;
            if (b->type == P3_STATIC && b->shape.half_extents.y > 1.5f) continue; /* the walls */
            const r3_mesh *m = mesh_for(&b->shape);
            if (!m) continue;
            r3_mat4 matrix = body_matrix(b);
            r3_draw_shadow_volume(&ctx, m, &matrix, sun, 15.0f);
        }
        for (int i = 0; car && i < car->wheel_count; i++) {
            p3_vec3 p;
            p3_quat q;
            p3_vehicle_wheel_transform(car, i, &p, &q);
            r3_mat4 matrix = pose_matrix(p, q);
            r3_draw_shadow_volume(&ctx, &tyre.mesh, &matrix, sun, 15.0f);
        }
        r3_apply_shadows(&ctx);
    }

    if (settings.contacts) {
        int count, n = 0;
        const p3_manifold *ms = p3_world_manifolds(world, &count);
        for (int i = 0; i < count && n < 4096; i++)
            for (int k = 0; k < ms[i].count && n < 4096; k++) {
                r3_sprite *s = &contact_sprites[n++];
                p3_vec3 p = ms[i].points[k].point;
                s->position = r3_vec3_make(p.x, p.y, p.z);
                s->size = 0.13f;
                int touching = ms[i].points[k].depth >= 0.0f;
                s->r = 255; s->g = (uint8_t)(touching ? 40 : 220); s->b = (uint8_t)(touching ? 40 : 60); s->a = 255;
            }
        r3_draw_sprites(&ctx, contact_sprites, n, NULL, R3_BLEND_OPAQUE, 0);
    }
    if (settings.joints) {
        int capacity_j = p3_world_joint_capacity(world), n = 0;
        for (int i = 0; i < capacity_j && n < 4096; i++) {
            const p3_joint *j = p3_world_joint(world, i);
            if (!j) continue;
            r3_sprite *s = &contact_sprites[n++];
            p3_vec3 p = p3_body_to_world(j->b, j->local_anchor_b);
            s->position = r3_vec3_make(p.x, p.y, p.z);
            s->size = 0.11f;
            s->r = 60; s->g = 120; s->b = 255; s->a = 255;
        }
        r3_draw_sprites(&ctx, contact_sprites, n, NULL, R3_BLEND_OPAQUE, 0);
    }
    if (held) {
        p3_vec3 p = p3_body_to_world(held, held_anchor);
        r3_sprite s = { r3_vec3_make(p.x, p.y, p.z), 0.12f, 255, 255, 255, 255 };
        r3_draw_sprites(&ctx, &s, 1, NULL, R3_BLEND_OPAQUE, 0);
    }
}

/* ------------------------------------------------------------------------------------------------------------ */
/* the tour: a camera flies through the scene while things happen in it, made to be recorded as a video         */
/* ------------------------------------------------------------------------------------------------------------ */

/* Everything is timed in screen seconds from the reset and stepped in fixed steps of 1/60 s, so the tour is the
   same every time it plays. In slow motion a step moves the physics on by less than 1/60 s. */
#define TOUR_LENGTH 70.0f

typedef struct { float begin, end; const char *title, *subtitle; } tour_caption;

static const tour_caption tour_captions[] = {
    { 1.6f, 6.4f, "P3DSR", "A rigid body physics engine in C99" },
    { 7.8f, 13.6f, "Vehicles", "Ray cast wheels, suspension, tyre grip" },
    { 16.2f, 21.8f, "Collisions", "Spheres, boxes and capsules on a triangle mesh" },
    { 23.4f, 30.0f, "Joints", "A 2.8 t ball on a chain of ball joints" },
    { 32.0f, 37.4f, "Contacts", "Stacks, friction, speculative contacts" },
    { 39.0f, 44.6f, "Hinges", "A bridge of twelve planks" },
    { 46.4f, 51.0f, "Motors", "A hinge motor turns two welded blades" },
    { 52.6f, 57.2f, "Cloth", "A flag, a cape and a sheet" },
    { 59.5f, 63.9f, "Sleeping", "Islands at rest cost nothing" },
    { 65.1f, 69.1f, "P3DSR", "github.com/Papaiart/p3dsr" },
};
#define TOUR_CAPTIONS (int)(sizeof tour_captions / sizeof tour_captions[0])

/* where each shot starts; the camera cuts there */
static const float tour_cuts[] = { 0.0f, 7.0f, 9.1f, 11.4f, 15.0f, 22.5f, 31.0f, 38.0f, 45.5f, 51.5f, 58.0f };
#define TOUR_SHOTS (int)(sizeof tour_cuts / sizeof tour_cuts[0])

/* the car's inputs from these times on */
static const struct { float at, throttle, turn; int handbrake; } tour_inputs[] = {
    { 0.0f, 0.0f, 0.0f, 0 },
    { 7.3f, 1.6f, 0.0f, 0 },
    { 12.3f, -1.0f, -0.6f, 0 },
    { 13.5f, 0.0f, 0.0f, 1 },
};
#define TOUR_INPUTS (int)(sizeof tour_inputs / sizeof tour_inputs[0])

static struct {
    int active, step, shot;
    p3_vec3 look; /* where the camera looks, eased towards the car in the shots that follow it */
} tour;

static int tour_at(float seconds) { return tour.step == (int)(seconds / FIXED_DT + 0.5f); }

static float ease(float u)
{
    u = p3_clampf(u, 0.0f, 1.0f);
    return u * u * (3.0f - 2.0f * u);
}

/* 0 before a, 1 after b, eased in between */
static float between(float t, float a, float b) { return ease((t - a) / (b - a)); }

/* scale from a to b, 1 elsewhere, eased over 0.4 s at either end */
static float slow_motion(float t, float a, float b, float scale)
{
    float in = between(t, a - 0.4f, a) * (1.0f - between(t, b, b + 0.4f));
    return 1.0f - (1.0f - scale) * in;
}

static float tour_time_scale(float t)
{
    float s = slow_motion(t, 9.5f, 11.3f, 0.35f);           /* the car in the air */
    s = p3_minf(s, slow_motion(t, 25.6f, 27.6f, 0.3f));     /* the pyramid coming apart */
    s = p3_minf(s, slow_motion(t, 31.7f, 33.2f, 0.25f));    /* the ball goes through the tower */
    return s;
}

/* a heavy ball from from that reaches to in seconds, gravity included */
static void tour_fire(p3_vec3 from, p3_vec3 to, float seconds)
{
    p3_body_def bd = p3_body_def_default();
    bd.shape = p3_sphere(0.35f);
    bd.position = from;
    bd.linear_velocity = p3_add(p3_scale(p3_sub(to, from), 1.0f / seconds), p3_v3(0.0f, 0.5f * 9.81f * seconds, 0.0f));
    bd.density = 6000.0f;
    bd.rolling_resistance = 0.05f;
    p3_body *ball = p3_world_create_body(world, &bd);
    if (ball) {
        body_color[ball->index] = 5;
        mesh_for(&bd.shape);
    }
}

/* one step of the tour: what happens now, the car's inputs, the physics */
static void tour_step(void)
{
    float t = (float)tour.step * FIXED_DT;
    if (tour_at(15.3f)) /* a rain over the paddle, long after the car has gone */
        for (int i = 0; i < 40; i++) drop(i % 3, p3_v3(frand(-2.5f, 3.0f), 6.0f + frand(0.0f, 8.0f), frand(-2.5f, 2.5f)));
    if (tour_at(22.6f) && wrecker) p3_body_set_velocity(wrecker, p3_v3(-8.5f, 0.0f, 0.0f), p3_v3_zero()); /* back, and then in */
    if (tour_at(31.4f)) tour_fire(p3_v3(7.0f, 2.4f, 9.0f), p3_v3(7.0f, 1.4f, -2.0f), 0.45f);
    if (tour_at(38.6f))
        for (int i = 0; i < 6; i++) drop(i % 3, p3_v3(-2.0f + 0.8f * (float)i, 3.0f + 0.7f * (float)(i % 2), 8.5f));
    if (tour_at(45.9f))
        for (int i = 0; i < 5; i++) drop(i % 2 ? 0 : 1, p3_v3(4.9f + 0.55f * (float)i, 6.0f + 0.9f * (float)i, -7.2f));

    if (tour_at(51.5f)) remove_cloth(&cloths[2]); /* cloths do not collide with each other: a new sheet for the ball */
    if (tour_at(52.8f)) drop_cloth(p3_v3(-6.35f, 3.2f, -10.05f));

    int k = 0;
    while (k + 1 < TOUR_INPUTS && t >= tour_inputs[k + 1].at) k++;
    float h = FIXED_DT * tour_time_scale(t);
    drive_car(tour_inputs[k].throttle, tour_inputs[k].turn, tour_inputs[k].handbrake, h);
    step_world(h);
    tour.step++;
}

static void tour_start(void)
{
    reset_world();
    tour.active = 1;
    tour.step = 0;
    tour.shot = -1;
    settings.contacts = settings.joints = 0;
}

static void tour_stop(void)
{
    if (!tour.active) return;
    tour.active = 0;
    settings.sleep_tint = 1;
}

static p3_vec3 orbit(p3_vec3 centre, float radius, float rise, float angle)
{
    return p3_add(centre, p3_v3(radius * sinf(angle), rise, radius * cosf(angle)));
}

/* the camera at screen time t, dt after the last call */
static void tour_camera(float t, float dt)
{
    int shot = 0;
    while (shot + 1 < TOUR_SHOTS && t >= tour_cuts[shot + 1]) shot++;
    float u = t - tour_cuts[shot];
    int cut = shot != tour.shot;
    tour.shot = shot;
    settings.sleep_tint = shot == TOUR_SHOTS - 1; /* the last shot shows the islands asleep */

    p3_vec3 eye, look;
    int track = 0; /* follow the car: turn towards it smoothly, the way a camera operator would */
    switch (shot) {
    case 0: /* the whole scene from high up, coming down */
        eye = orbit(p3_v3(0.0f, 0.0f, -1.0f), 27.0f - 6.0f * between(u, 0, 7), 15.0f - 6.0f * between(u, 0, 7),
                    0.95f - 0.75f * u / 7.0f);
        look = p3_v3(0.0f, 1.0f, -2.0f);
        break;
    case 1: /* low, ahead of the car, as it sets off for the ramp and goes by */
        eye = p3_v3(-6.8f, 2.9f, 8.6f);
        look = car ? car->chassis->position : p3_v3(2.5f, 0.8f, 5.0f);
        track = 1;
        break;
    case 2: /* from the side as it leaves the ramp */
        eye = p3_v3(-12.0f, 2.2f, -3.0f);
        look = car ? p3_add(car->chassis->position, p3_v3(0.0f, -0.3f, 0.0f)) : p3_v3(-10.0f, 2.0f, 5.0f);
        track = 1;
        break;
    case 3: /* ahead of where it lands, as it comes down and skids to a stop */
        eye = p3_v3(-23.0f, 4.4f, 1.0f);
        look = car ? car->chassis->position : p3_v3(-20.0f, 2.0f, 6.0f);
        track = 1;
        break;
    case 4: /* the rain over the paddle, the camera coming down as the bodies do */
        eye = p3_lerp(p3_v3(6.5f, 7.0f, 9.0f), p3_v3(4.5f, 3.6f, 6.5f), between(u, 0, 7.5f));
        look = p3_lerp(p3_v3(0.3f, 4.5f, 0.0f), p3_v3(0.3f, 0.8f, 0.0f), between(u, 0, 3.0f));
        break;
    case 5: /* the wrecking ball swings into the pyramid, seen from behind it */
        eye = p3_lerp(p3_v3(-6.0f, 3.4f, -15.5f), p3_v3(-2.5f, 2.4f, -12.0f), between(u, 0, 5.0f));
        look = p3_lerp(p3_v3(-3.8f, 3.4f, -6.5f), p3_v3(-1.0f, 1.8f, -6.5f), between(u, 2.0f, 5.0f));
        break;
    case 6: /* a heavy ball through the tower of planks */
        eye = p3_lerp(p3_v3(13.0f, 1.6f, 2.0f), p3_v3(11.5f, 2.4f, -0.2f), between(u, 0, 7));
        look = p3_v3(7.0f, 1.3f, -2.0f);
        break;
    case 7: /* along the bridge as bodies land on it */
        eye = p3_lerp(p3_v3(-6.0f, 1.1f, 12.5f), p3_v3(5.5f, 1.9f, 12.5f), between(u, 0, 8));
        look = p3_v3(p3_lerp(p3_v3(-1.5f, 0, 0), p3_v3(1.5f, 0, 0), between(u, 0, 8)).x, 0.8f, 8.5f);
        break;
    case 8: /* round the windmill, behind it */
        eye = orbit(p3_v3(6.0f, 2.2f, -7.2f), 6.5f, 0.6f, 2.5f + 1.0f * u / 6.0f);
        look = p3_v3(6.0f, 2.2f, -7.2f);
        break;
    case 9: /* past the cape to the flag, and the sheet that falls on the ball */
        eye = p3_lerp(p3_v3(-4.6f, 2.4f, -2.4f), p3_v3(-4.2f, 2.7f, -4.6f), between(u, 0, 6.5f));
        look = p3_lerp(p3_v3(-8.6f, 1.9f, -7.0f), p3_v3(-8.1f, 1.9f, -8.4f), between(u, 0.5f, 5.0f));
        break;
    default: /* rising over the scene as it falls asleep */
        eye = p3_lerp(p3_v3(4.0f, 3.0f, 19.0f), p3_v3(0.0f, 21.0f, 25.0f), between(u, 0, 12));
        look = p3_v3(0.0f, 0.0f, -2.0f);
        break;
    }
    if (track && !cut) look = p3_lerp(tour.look, look, 1.0f - expf(-8.0f * dt));
    tour.look = look;
    camera_look_at(eye, look);
}

/* black bars, the caption of the moment typed in and out, and the fades at the start and the end */
static void tour_overlay(float t)
{
    int bar = height / 10;
    r3_fill_rect(&ctx, 0, 0, width, bar, 0, 255);
    r3_fill_rect(&ctx, 0, height - bar, width, bar, 0, 255);

    ui3_input none;
    memset(&none, 0, sizeof none);
    int scale = ui.scale;
    ui3_begin(&ui, &none);
    for (int i = 0; i < TOUR_CAPTIONS; i++) {
        const tour_caption *c = &tour_captions[i];
        if (t < c->begin || t >= c->end) continue;
        float typed = 28.0f * p3_minf(t - c->begin, c->end - t); /* characters, in and back out */
        int big = height / 110 > 1 ? height / 110 : 1, fine = height / 240 > 1 ? height / 240 : 1;
        ui.scale = fine;
        int line_h = ui3_line_height(&ui);
        ui.scale = big;
        int x = width / 16, title_h = ui3_line_height(&ui);
        int y = height - bar - height / 20 - title_h - line_h - 3 * fine;
        int n = (int)p3_minf(typed, (float)strlen(c->title));
        ui3_text(&ui, x, y, r3_rgb565(255, 255, 255), "%.*s", n, c->title);
        n = (int)p3_minf(p3_maxf(typed - 4.0f, 0.0f), (float)strlen(c->subtitle));
        ui.scale = fine;
        ui3_text(&ui, x + fine, y + title_h + 3 * fine, r3_rgb565(215, 222, 235), "%.*s", n, c->subtitle);
    }
    ui3_end(&ui);
    ui.scale = scale;

    float black = p3_maxf(1.0f - between(t, 0.0f, 1.6f), between(t, TOUR_LENGTH - 2.2f, TOUR_LENGTH - 0.2f));
    if (black > 0.0f) r3_fill_rect(&ctx, 0, 0, width, height, 0, (uint8_t)(255.0f * black));
}

/* ------------------------------------------------------------------------------------------------------------ */
/* Win32                                                                                                        */
/* ------------------------------------------------------------------------------------------------------------ */

static HWND window;
static int running = 1;
static ui3_input ui_input;
static int mouse_x = -1, mouse_y = -1, mouse_down, looking, click_pending;
static POINT look_last;
static float look_dx, look_dy, wheel;
static int pending_resolution = -1;
static int panel_bottom[2]; /* where the two panels ended last frame, in buffer pixels */

static RECT view_rect(void)
{
    RECT client, r;
    GetClientRect(window, &client);
    int cw = client.right, ch = client.bottom;
    if ((long long)cw * height > (long long)ch * width) {
        int w = (int)((long long)ch * width / height);
        r.left = (cw - w) / 2; r.right = r.left + w; r.top = 0; r.bottom = ch;
    } else {
        int h = (int)((long long)cw * height / width);
        r.left = 0; r.right = cw; r.top = (ch - h) / 2; r.bottom = r.top + h;
    }
    return r;
}

static void to_buffer(int x, int y)
{
    RECT r = view_rect();
    if (r.right <= r.left || r.bottom <= r.top) { mouse_x = mouse_y = -1; return; }
    mouse_x = (int)((long long)(x - r.left) * width / (r.right - r.left));
    mouse_y = (int)((long long)(y - r.top) * height / (r.bottom - r.top));
}

static void present(HDC dc)
{
    struct { BITMAPINFOHEADER header; DWORD masks[3]; } info;
    memset(&info, 0, sizeof info);
    info.header.biSize = sizeof info.header;
    info.header.biWidth = width;
    info.header.biHeight = -height;
    info.header.biPlanes = 1;
    info.header.biBitCount = 16;
    info.header.biCompression = BI_BITFIELDS;
    info.masks[0] = 0xF800; info.masks[1] = 0x07E0; info.masks[2] = 0x001F;
    RECT client, r = view_rect(), bar;
    GetClientRect(window, &client);
    HBRUSH black = (HBRUSH)GetStockObject(BLACK_BRUSH);
    if (r.left > 0) { SetRect(&bar, 0, 0, r.left, client.bottom); FillRect(dc, &bar, black);
                      SetRect(&bar, r.right, 0, client.right, client.bottom); FillRect(dc, &bar, black); }
    if (r.top > 0) { SetRect(&bar, 0, 0, client.right, r.top); FillRect(dc, &bar, black);
                     SetRect(&bar, 0, r.bottom, client.right, client.bottom); FillRect(dc, &bar, black); }
    SetStretchBltMode(dc, COLORONCOLOR);
    StretchDIBits(dc, r.left, r.top, r.right - r.left, r.bottom - r.top, 0, 0, width, height, color_buffer,
                  (BITMAPINFO *)&info, DIB_RGB_COLORS, SRCCOPY);
}

static void shoot(void)
{
    p3_vec3 f = camera_forward();
    p3_body_def bd = p3_body_def_default();
    bd.shape = p3_sphere(0.3f);
    bd.position = p3_madd(camera.eye, f, 0.8f);
    bd.linear_velocity = p3_scale(f, 28.0f);
    bd.density = 4000.0f;
    bd.restitution = 0.3f;
    bd.rolling_resistance = 0.05f;
    p3_body *b = p3_world_create_body(world, &bd);
    if (b) { body_color[b->index] = 5; mesh_for(&bd.shape); }
}

/* the ground some way ahead of the camera */
static p3_vec3 ground_ahead(float distance)
{
    p3_vec3 f = camera_forward();
    p3_vec3 at = p3_madd(camera.eye, p3_normalize(p3_v3(f.x, 0.0f, f.z)), distance);
    at.x = p3_clampf(at.x, -WORLD_HALF + 4.0f, WORLD_HALF - 4.0f);
    at.z = p3_clampf(at.z, -WORLD_HALF + 4.0f, WORLD_HALF - 4.0f);
    at.y = terrain_height(at.x, at.z);
    return at;
}

static void drop_in_front(int kind) { drop(kind, p3_add(ground_ahead(5.0f), p3_v3(0.0f, 4.0f, 0.0f))); }

static void cloth_in_front(void) { drop_cloth(p3_add(ground_ahead(5.0f), p3_v3(0.0f, 3.0f, 0.0f))); }

static void pyramid_in_front(void) { pyramid(p3_add(ground_ahead(8.0f), p3_v3(0.0f, 0.05f, 0.0f)), 5); }

static LRESULT CALLBACK window_proc(HWND hwnd, UINT message, WPARAM wp, LPARAM lp)
{
    switch (message) {
    case WM_CLOSE: running = 0; return 0;
    case WM_DESTROY: PostQuitMessage(0); return 0;
    case WM_ERASEBKGND: return 1;
    case WM_PAINT: {
        PAINTSTRUCT ps;
        HDC dc = BeginPaint(hwnd, &ps);
        if (color_buffer) present(dc);
        EndPaint(hwnd, &ps);
        return 0;
    }
    case WM_KEYDOWN: case WM_SYSKEYDOWN: {
        int repeat = (lp >> 30) & 1;
        if (wp < 256) key_held[wp] = 1;
        if (repeat) break;
        switch (wp) { /* the arrows drive the car */
        case VK_RETURN: ui_input.pressed |= UI3_NAV_CONFIRM; break;
        case VK_BACK: ui_input.pressed |= UI3_NAV_CANCEL; break;
        }
        if (tour.active && wp != VK_ESCAPE && wp != 'P' && wp != 'V' && wp != 'T') tour_stop(); /* yours now */
        switch (wp) {
        case VK_ESCAPE: running = 0; break;
        case VK_F1: settings.show_panel = !settings.show_panel; break;
        case VK_SPACE: shoot(); break;
        case '1': drop_in_front(0); break;
        case '2': drop_in_front(1); break;
        case '3': drop_in_front(2); break;
        case '4': rain(); break;
        case '5': pyramid_in_front(); break;
        case '6': cloth_in_front(); break;
        case 'R': reset_world(); break;
        case 'T': tour_start(); break;
        case 'P': settings.paused = !settings.paused; break;
        case 'C': settings.contacts = !settings.contacts; break;
        case 'J': settings.joints = !settings.joints; break;
        case 'F': settings.follow = !settings.follow; break;
        case 'Z': settings.sleep_tint = !settings.sleep_tint; break;
        case 'H': settings.shadows = !settings.shadows; break;
        case 'V': settings.vsync = !settings.vsync; break;
        }
        if (message == WM_SYSKEYDOWN && wp != VK_F4) return 0;
        break;
    }
    case WM_KEYUP: case WM_SYSKEYUP:
        if (wp < 256) key_held[wp] = 0;
        break;
    case WM_KILLFOCUS:
        memset(key_held, 0, sizeof key_held);
        mouse_down = 0;
        held = NULL;
        if (looking) { looking = 0; ReleaseCapture(); ShowCursor(TRUE); }
        break;
    case WM_MOUSEMOVE:
        to_buffer((short)LOWORD(lp), (short)HIWORD(lp));
        if (looking) {
            POINT p;
            GetCursorPos(&p);
            look_dx += (float)(p.x - look_last.x);
            look_dy += (float)(p.y - look_last.y);
            SetCursorPos(look_last.x, look_last.y);
        }
        return 0;
    case WM_LBUTTONDOWN:
        tour_stop();
        SetCapture(hwnd);
        mouse_down = 1;
        click_pending = 1;
        to_buffer((short)LOWORD(lp), (short)HIWORD(lp));
        return 0;
    case WM_LBUTTONUP:
        if (!looking) ReleaseCapture();
        mouse_down = 0;
        held = NULL;
        return 0;
    case WM_RBUTTONDOWN:
        tour_stop();
        looking = 1;
        SetCapture(hwnd);
        GetCursorPos(&look_last);
        ShowCursor(FALSE);
        return 0;
    case WM_RBUTTONUP:
        if (looking) { looking = 0; ReleaseCapture(); ShowCursor(TRUE); }
        return 0;
    case WM_MOUSEWHEEL: wheel += (float)GET_WHEEL_DELTA_WPARAM(wp) / WHEEL_DELTA; return 0;
    }
    return DefWindowProcA(hwnd, message, wp, lp);
}

static double now_seconds(void)
{
    static LARGE_INTEGER frequency;
    LARGE_INTEGER counter;
    if (!frequency.QuadPart) QueryPerformanceFrequency(&frequency);
    QueryPerformanceCounter(&counter);
    return (double)counter.QuadPart / (double)frequency.QuadPart;
}

static void fly(float dt)
{
    if (looking) {
        camera.yaw += look_dx * 0.0025f;
        camera.pitch -= look_dy * 0.0025f;
        camera.pitch = p3_clampf(camera.pitch, -1.5f, 1.5f);
    }
    look_dx = look_dy = 0.0f;
    float speed = (key_held[VK_SHIFT] ? 14.0f : 5.0f) * dt;
    p3_vec3 f = camera_forward(), right = p3_v3(cosf(camera.yaw), 0.0f, sinf(camera.yaw));
    float move_f = (float)(key_held['W'] - key_held['S']), move_r = (float)(key_held['D'] - key_held['A']);
    float move_u = (float)(key_held['E'] - key_held['Q']);
    if (held) held_distance = p3_clampf(held_distance + wheel * 0.8f, 1.5f, 40.0f);
    else move_f += wheel * 4.0f;
    wheel = 0.0f;
    camera.eye = p3_add(camera.eye, p3_scale(p3_add(p3_scale(f, move_f), p3_add(p3_scale(right, move_r), p3_v3(0, move_u, 0))), speed));
}

/* picking up: a ray from the mouse; the hit point of a dynamic body becomes the handle */
static void handle_click(void)
{
    if (!click_pending) return;
    click_pending = 0;
    int panel_w = 150 * ui.scale, margin = 4 * ui.scale;
    if (settings.show_panel && ((mouse_x < margin + panel_w && mouse_y < panel_bottom[0]) ||
                                (mouse_x > width - margin - panel_w && mouse_y < panel_bottom[1])))
        return; /* the UI's */
    p3_raycast_hit hit;
    p3_vec3 dir = pixel_ray(mouse_x, mouse_y);
    if (p3_world_raycast(world, camera.eye, dir, 200.0f, NULL, &hit) && hit.body->type == P3_DYNAMIC) {
        held = hit.body;
        held_anchor = p3_body_to_local(held, hit.point);
        held_distance = hit.distance;
        p3_body_wake(held);
    }
}

/* the handle follows the mouse: an impulse towards the target, with damping, limited so heavy bodies lag */
static void drag(float dt)
{
    if (!held || !mouse_down) { held = NULL; return; }
    p3_vec3 target = p3_madd(camera.eye, pixel_ray(mouse_x, mouse_y), held_distance);
    p3_vec3 p = p3_body_to_world(held, held_anchor);
    p3_vec3 v = p3_body_point_velocity(held, p);
    p3_vec3 desired = p3_scale(p3_sub(target, p), 12.0f);
    p3_vec3 impulse = p3_scale(p3_sub(desired, v), held->mass * 0.25f);
    impulse = p3_add(impulse, p3_scale(p3_v3(0, 9.81f, 0), held->mass * dt)); /* carry its weight */
    float limit = held->mass * 60.0f * dt, l = p3_len(impulse);
    if (l > limit) impulse = p3_scale(impulse, limit / l);
    p3_body_apply_impulse(held, impulse, p);
    held->angular_velocity = p3_scale(held->angular_velocity, 0.95f);
}

static double physics_ms;

static void draw_ui(double render_ms, double fps)
{
    ui3_input in = ui_input;
    in.pointer_x = looking ? -1 : mouse_x;
    in.pointer_y = looking ? -1 : mouse_y;
    in.pointer_down = mouse_down && !held;
    in.held = (key_held[VK_RETURN] ? UI3_NAV_CONFIRM : 0) | (key_held[VK_BACK] ? UI3_NAV_CANCEL : 0);
    memset(&ui_input, 0, sizeof ui_input);
    ui3_begin(&ui, &in);
    int s = ui.scale, line = ui3_line_height(&ui);
    uint16_t dim = r3_rgb565(40, 50, 70);
    p3_world_stats st = p3_world_get_stats(world);
    if (settings.show_panel) {
        int panel_width = 150 * s, margin = 4 * s;
        ui3_panel_begin(&ui, "P3DSR physics", margin, margin, panel_width, 0);
        ui3_label(&ui, "%.0f fps, draw %.1f ms", fps, render_ms);
        ui3_label(&ui, "physics %.2f ms", physics_ms);
        ui3_label(&ui, "%d bodies, %d awake", st.bodies, st.awake_bodies);
        ui3_label(&ui, "%d pairs, %d contacts", st.pairs, st.contacts);
        ui3_label(&ui, "%d joints, %d vehicle", st.joints, st.vehicles);
        ui3_label(&ui, "%d cloths, %d awake", st.cloths, st.awake_cloths);
        if (car) ui3_label(&ui, "car %.0f km/h", fabsf(p3_vehicle_speed(car)) * 3.6f);
        ui3_label(&ui, "%dx%d, %d tris", width, height, triangles_drawn);
        ui3_checkbox(&ui, "Paused (P)", &settings.paused);
        if (ui3_checkbox(&ui, "Paddle", &settings.paddle_on) && paddle)
            p3_body_set_velocity(paddle, p3_v3_zero(), p3_v3(0.0f, settings.paddle_on ? 0.5f : 0.0f, 0.0f));
        ui3_checkbox(&ui, "Shadows (H)", &settings.shadows);
        ui3_checkbox(&ui, "Contacts (C)", &settings.contacts);
        ui3_checkbox(&ui, "Joints (J)", &settings.joints);
        ui3_checkbox(&ui, "Follow car (F)", &settings.follow);
        ui3_checkbox(&ui, "Sleep tint (Z)", &settings.sleep_tint);
        ui3_checkbox(&ui, "VSync (V)", &settings.vsync);
        ui3_slider(&ui, "Time", &settings.time_scale, 0.05f, 2.0f);
        if (ui3_button(&ui, "Resolution +")) pending_resolution = resolution + 1;
        if (ui3_button(&ui, "Resolution -")) pending_resolution = resolution - 1;
        panel_bottom[0] = ui.cursor_y + 4 * s;
        ui3_panel_end(&ui);

        ui3_panel_begin(&ui, "Spawn", width - margin - panel_width, margin, panel_width, 0);
        if (ui3_button(&ui, "Sphere (1)")) drop_in_front(0);
        if (ui3_button(&ui, "Box (2)")) drop_in_front(1);
        if (ui3_button(&ui, "Capsule (3)")) drop_in_front(2);
        if (ui3_button(&ui, "Rain of 40 (4)")) rain();
        if (ui3_button(&ui, "Pyramid (5)")) pyramid_in_front();
        if (ui3_button(&ui, "Cloth (6)")) cloth_in_front();
        if (ui3_button(&ui, "Shoot ball (Space)")) shoot();
        if (ui3_button(&ui, "Reset (R)")) reset_world();
        if (ui3_button(&ui, "Tour (T)")) tour_start();
        if (ui3_button(&ui, "Quit")) running = 0;
        panel_bottom[1] = ui.cursor_y + 4 * s;
        ui3_panel_end(&ui);
    }
    const char *help = "arrows drive  B handbrake  F follow  LMB drag  RMB+WASD fly  Space shoot  1-6 spawn  R reset  F1 panel";
    if (ui3_text_width(&ui, help) + 12 * s <= width) ui3_text(&ui, 6 * s, height - line - 4 * s, dim, "%s", help);
    ui3_end(&ui);
}

int WINAPI WinMain(HINSTANCE instance, HINSTANCE previous, LPSTR command_line, int show)
{
    (void)previous; (void)command_line;
    SetProcessDPIAware();

    make_textures();
    make_terrain();
    p3_world_def wd = p3_world_def_default();
    wd.max_bodies = MAX_BODIES;
    world = p3_world_create(&wd);
    if (!world || !terrain_collision) {
        MessageBoxA(NULL, "Out of memory", "P3DSR demo", MB_ICONERROR);
        return 1;
    }
    build_tyre(CAR_RADIUS, 0.26f);
    reset_world();
    scratch = (r3_clip_vertex *)malloc(sizeof *scratch * (size_t)scratch_capacity);
    set_resolution(resolution);
    camera_look_at(p3_v3(-3.0f, 7.0f, 14.0f), p3_v3(0.0f, 0.5f, -2.0f));

    /* p3dsr_demo --readme: no window. Renders the README pictures at 480x270 next to the exe: a rain of bodies and a
       ball through the pyramid (readme_hero.bmp), the contact points once it has settled (readme_contacts.bmp), the
       sleeping bodies tinted dark (readme_sleep.bmp), and the joints: the wrecking ball (readme_wrecking.bmp) and
       the bridge (readme_bridge.bmp). */
    if (strstr(command_line, "--readme")) {
        char folder[MAX_PATH], path[MAX_PATH + 64];
        GetModuleFileNameA(NULL, folder, MAX_PATH);
        char *slash = strrchr(folder, '\\');
        if (slash) *slash = '\0';
        set_resolution(0);
        without_cloth = 1;
        reset_world();
        p3_vec3 hero_eye = p3_v3(-11.0f, 4.8f, 7.5f);
        for (int step = 0; step <= 720; step++) {
            if (step == 20) rain();
            if (step == 40) {
                /* a heavy ball that reaches the middle of the pyramid half a second later, gravity included */
                const float t = 0.5f;
                p3_vec3 from = p3_v3(-6.0f, 3.0f, 2.0f), to = p3_v3(0.0f, 1.3f, -6.5f);
                p3_body_def bd = p3_body_def_default();
                bd.shape = p3_sphere(0.35f);
                bd.position = from;
                bd.linear_velocity = p3_add(p3_scale(p3_sub(to, from), 1.0f / t), p3_v3(0.0f, 0.5f * 9.81f * t, 0.0f));
                bd.density = 6000.0f;
                p3_body *ball = p3_world_create_body(world, &bd);
                if (ball) { body_color[ball->index] = 5; mesh_for(&bd.shape); }
            }
            if (step == 84) {
                camera_look_at(hero_eye, p3_v3(0.5f, 1.4f, -5.5f));
                render();
                snprintf(path, sizeof path, "%s\\readme_hero.bmp", folder);
                save_bmp_565(path, color_buffer, width, height);
            }
            if (step == 92) {
                camera_look_at(p3_v3(-3.4f, 2.4f, -10.2f), p3_v3(0.2f, 1.0f, -6.4f)); /* the sunny side */
                settings.contacts = 1;
                render();
                settings.contacts = 0;
                snprintf(path, sizeof path, "%s\\readme_contacts.bmp", folder);
                save_bmp_565(path, color_buffer, width, height);
            }
            if (step == 720) {
                camera_look_at(p3_v3(3.0f, 11.0f, 13.0f), p3_v3(0.0f, 0.0f, -3.0f));
                render();
                snprintf(path, sizeof path, "%s\\readme_sleep.bmp", folder);
                save_bmp_565(path, color_buffer, width, height);
            }
            step_world(FIXED_DT);
        }
        /* the joints, their anchors marked: the wrecking ball swung into the pyramid (readme_wrecking.bmp), and
           bodies dropped on the bridge (readme_bridge.bmp) */
        reset_world();
        settings.joints = 1;
        if (wrecker) p3_body_set_velocity(wrecker, p3_v3(8.0f, 0.0f, 0.0f), p3_v3_zero());
        for (int i = 0; i < 6; i++) drop(i % 3, p3_v3(-2.0f + 0.8f * (float)i, 3.0f + 0.7f * (float)(i % 2), 8.5f));
        for (int step = 0; step <= 75; step++) {
            if (step == 40) {
                camera_look_at(p3_v3(-1.5f, 3.4f, 0.5f), p3_v3(-2.8f, 1.9f, -6.5f));
                render();
                snprintf(path, sizeof path, "%s\\readme_wrecking.bmp", folder);
                save_bmp_565(path, color_buffer, width, height);
            }
            if (step == 75) {
                camera_look_at(p3_v3(1.0f, 3.3f, 14.0f), p3_v3(0.0f, 0.9f, 8.5f));
                render();
                snprintf(path, sizeof path, "%s\\readme_bridge.bmp", folder);
                save_bmp_565(path, color_buffer, width, height);
            }
            step_world(FIXED_DT);
        }
        settings.joints = 0;
        /* the car up the ramp at full throttle, caught in the air (readme_car.bmp) */
        reset_world();
        for (int step = 0, airborne = 0; step <= 300 && car; step++) {
            drive_car(1.0f, 0.0f, 0, FIXED_DT);
            step_world(FIXED_DT);
            int flying = car->chassis->position.x < -8.0f;
            for (int i = 0; i < car->wheel_count; i++) flying &= !car->wheels[i].contact;
            airborne = flying ? airborne + 1 : 0;
            if (airborne == 8 || step == 300) {
                p3_vec3 c = car->chassis->position; /* from the sunny side */
                camera_look_at(p3_v3(c.x + 4.0f, 2.4f, c.z - 7.5f), p3_v3(c.x + 0.8f, c.y - 0.4f, c.z));
                render();
                snprintf(path, sizeof path, "%s\\readme_car.bmp", folder);
                save_bmp_565(path, color_buffer, width, height);
                break;
            }
        }
        return 0;
    }

    /* p3dsr_demo --cloth: no window. The flag, the cape and the sheet (readme_cloth.bmp), as in --readme, and how long
       the physics took (cloth.txt). */
    if (strstr(command_line, "--cloth")) {
        char folder[MAX_PATH], path[MAX_PATH + 64];
        GetModuleFileNameA(NULL, folder, MAX_PATH);
        char *slash = strrchr(folder, '\\');
        if (slash) *slash = '\0';
        set_resolution(0);
        settings.sleep_tint = 0;
        double total_ms = 0.0;
        for (int step = 0; step < 290; step++) {
            step_world(FIXED_DT);
            total_ms += p3_world_get_stats(world).step_ms;
        }
        camera_look_at(p3_v3(-4.4f, 2.5f, -5.6f), p3_v3(-8.3f, 1.55f, -8.0f));
        render();
        snprintf(path, sizeof path, "%s\\readme_cloth.bmp", folder);
        save_bmp_565(path, color_buffer, width, height);
        snprintf(path, sizeof path, "%s\\cloth.txt", folder);
        FILE *log = fopen(path, "w");
        if (log) {
            fprintf(log, "physics: %.3f ms per step on average\n", total_ms / 290.0);
            fclose(log);
        }
        return 0;
    }

    /* p3dsr_demo --frames [--fps N] [--small]: no window. Plays the tour and saves it frame by frame, N a second
       (60 unless given), at 1280 x 720 (480 x 270 with --small), as frames\frame_<n>.bmp next to the exe: a video
       made from them is smooth whatever the computer. About 1.8 MB a frame at 1280 x 720. */
    if (strstr(command_line, "--frames")) {
        char folder[MAX_PATH], path[MAX_PATH + 64];
        GetModuleFileNameA(NULL, folder, MAX_PATH);
        char *slash = strrchr(folder, '\\');
        if (slash) *slash = '\0';
        snprintf(path, sizeof path, "%s\\frames", folder);
        CreateDirectoryA(path, NULL);
        const char *f = strstr(command_line, "--fps");
        int fps = f ? atoi(f + 5) : 60;
        if (fps < 1 || fps > 60) fps = 60;
        set_resolution(strstr(command_line, "--small") ? 0 : RESOLUTION_COUNT - 1);
        tour_start();
        int frames = (int)(TOUR_LENGTH * (float)fps);
        for (int i = 0; i < frames; i++) {
            float t = (float)i / (float)fps;
            while ((float)tour.step * FIXED_DT < t - 0.5f * FIXED_DT) tour_step();
            tour_camera(t, 1.0f / (float)fps);
            render();
            tour_overlay(t);
            snprintf(path, sizeof path, "%s\\frames\\frame_%05d.bmp", folder, i);
            save_bmp_565(path, color_buffer, width, height);
        }
        return 0;
    }

    /* p3dsr_demo --capture: no window. Simulates the scene, with a rain of bodies at 1 s, and saves frames at 0, 1.5
       and 6 seconds (capture_<t>.bmp) and the timings (capture.txt) next to the exe. */
    if (strstr(command_line, "--capture")) {
        char folder[MAX_PATH], path[MAX_PATH + 64];
        GetModuleFileNameA(NULL, folder, MAX_PATH);
        char *slash = strrchr(folder, '\\');
        if (slash) *slash = '\0';
        snprintf(path, sizeof path, "%s\\capture.txt", folder);
        FILE *log = fopen(path, "w");
        settings.contacts = strstr(command_line, "--contacts") != NULL;
        const int shots[3] = { 0, 90, 360 };
        int shot = 0;
        double total_ms = 0.0, worst_ms = 0.0;
        float worst_gap = 0.0f;
        for (int step = 0; step <= 360; step++) {
            if (step == 60) rain();
            if (step == shots[shot]) {
                render();
                snprintf(path, sizeof path, "%s\\capture_%d.bmp", folder, step);
                save_bmp_565(path, color_buffer, width, height);
                p3_world_stats st = p3_world_get_stats(world);
                if (log) fprintf(log, "t=%.2f s: %d bodies, %d awake, %d pairs, %d contacts\n", step * FIXED_DT, st.bodies,
                                 st.awake_bodies, st.pairs, st.contacts);
                if (shot < 2) shot++;
            }
            step_world(FIXED_DT);
            double ms = p3_world_get_stats(world).step_ms;
            total_ms += ms;
            if (ms > worst_ms) worst_ms = ms;
            for (int i = 0; i < p3_world_joint_capacity(world); i++) {
                const p3_joint *j = p3_world_joint(world, i);
                if (!j) continue;
                p3_vec3 pa = j->a ? p3_body_to_world(j->a, j->local_anchor_a) : j->local_anchor_a;
                float gap = j->type == P3_JOINT_DISTANCE ? 0.0f : p3_len(p3_sub(p3_body_to_world(j->b, j->local_anchor_b), pa));
                if (gap > worst_gap) worst_gap = gap;
            }
        }
        if (log) {
            fprintf(log, "physics: %.3f ms per step on average, %.3f ms at worst\n", total_ms / 361.0, worst_ms);
            fprintf(log, "joints: anchors %.1f mm apart at worst\n", worst_gap * 1000.0f);
            fclose(log);
        }
        return 0;
    }

    WNDCLASSA wc;
    memset(&wc, 0, sizeof wc);
    wc.style = CS_HREDRAW | CS_VREDRAW;
    wc.lpfnWndProc = window_proc;
    wc.hInstance = instance;
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    wc.hIcon = LoadIcon(NULL, IDI_APPLICATION);
    wc.lpszClassName = "P3DSRDemo";
    RegisterClassA(&wc);
    RECT r = { 0, 0, 1280, 720 };
    DWORD style = WS_OVERLAPPEDWINDOW;
    AdjustWindowRect(&r, style, FALSE);
    window = CreateWindowA("P3DSRDemo", "P3DSR - physics demo", style, CW_USEDEFAULT, CW_USEDEFAULT, r.right - r.left,
                           r.bottom - r.top, NULL, NULL, instance, NULL);
    ShowWindow(window, show);
    tour_start(); /* it plays until a key or the mouse takes over */

    double last = now_seconds(), fps_clock = last, render_ms = 0.0, fps = 0.0, accumulator = 0.0;
    int fps_frames = 0;
    char title[160];
    while (running) {
        MSG msg;
        while (PeekMessageA(&msg, NULL, 0, 0, PM_REMOVE)) {
            if (msg.message == WM_QUIT) running = 0;
            TranslateMessage(&msg);
            DispatchMessageA(&msg);
        }
        if (!running) break;
        if (IsIconic(window)) { Sleep(50); last = now_seconds(); continue; }

        double now = now_seconds();
        float dt = (float)(now - last);
        if (dt > 0.1f) dt = 0.1f;
        last = now;
        if (tour.active) {
            /* the tour: its own steps, the camera between them */
            if (!settings.paused) {
                accumulator += dt;
                int steps = 0;
                while (accumulator >= FIXED_DT && steps < 4) {
                    tour_step();
                    accumulator -= FIXED_DT;
                    steps++;
                }
                if (steps == 4) accumulator = 0.0;
            }
            float t = (float)tour.step * FIXED_DT + (float)accumulator;
            tour_camera(t, dt);
            if (t >= TOUR_LENGTH) tour_start(); /* and again */
        } else {
        fly(dt);
        follow_car(dt);
        handle_click();
        }

        /* fixed steps of 1/60 s, at most 4 a frame */
        if (!tour.active && !settings.paused) {
            accumulator += dt * settings.time_scale;
            int steps = 0;
            double begin = now_seconds();
            while (accumulator >= FIXED_DT && steps < 4) {
                drag(FIXED_DT);
                drive_car_by_keys(FIXED_DT);
                step_world(FIXED_DT);
                accumulator -= FIXED_DT;
                steps++;
            }
            if (steps == 4) accumulator = 0.0;
            if (steps) physics_ms = physics_ms * 0.9 + (now_seconds() - begin) * 1000.0 / steps * 0.1;
            /* whatever fell over the walls goes */
            int capacity = p3_world_body_capacity(world);
            for (int i = 0; i < capacity; i++) {
                p3_body *b = p3_world_body(world, i);
                if (b && b->type == P3_DYNAMIC && b->position.y < -20.0f) {
                    if (b == held) held = NULL;
                    if (car && b == car->chassis) car = NULL; /* its vehicle goes with it */
                    p3_world_destroy_body(world, b);
                }
            }
        } else if (!tour.active) {
            accumulator = 0.0;
        }

        double begin = now_seconds();
        render();
        render_ms = render_ms * 0.9 + (now_seconds() - begin) * 1000.0 * 0.1;
        if (tour.active) tour_overlay((float)tour.step * FIXED_DT + (float)accumulator);
        else draw_ui(render_ms, fps);

        HDC dc = GetDC(window);
        present(dc);
        ReleaseDC(window, dc);
        if (settings.vsync) DwmFlush();
        if (pending_resolution >= 0) { set_resolution(pending_resolution); pending_resolution = -1; }

        fps_frames++;
        if (now - fps_clock >= 0.5) {
            fps = fps_frames / (now - fps_clock);
            fps_frames = 0;
            fps_clock = now;
            p3_world_stats st = p3_world_get_stats(world);
            if (tour.active)
                snprintf(title, sizeof title, "P3DSR - physics demo  |  the tour: any key or the mouse takes over, T plays it again");
            else
                snprintf(title, sizeof title, "P3DSR - physics demo  |  %d bodies  |  %.0f fps  |  physics %.2f ms  |  draw %.1f ms",
                         st.bodies, fps, physics_ms, render_ms);
            SetWindowTextA(window, title);
        }
    }

    DestroyWindow(window);
    p3_world_destroy(world);
    p3_mesh_destroy(terrain_collision);
    return 0;
}
