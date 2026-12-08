/*
 * P3DSR physics engine - triangle meshes and their bounding volume hierarchy.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0 OR LicenseRef-PapaiArt-Commercial (see LICENSE, COMMERCIAL.md)
 */
#include "p3dsr_internal.h"

#include <stdlib.h>
#include <string.h>

#define LEAF_SIZE 4
#define STACK_SIZE 64

typedef struct {
    p3_mesh *mesh;
    p3_vec3 *centroids;
    int next_node;
} builder;

static void triangle_bounds(const p3_mesh *m, int t, p3_vec3 *min, p3_vec3 *max)
{
    const int *i = &m->triangles[t * 3];
    p3_vec3 a = m->vertices[i[0]], b = m->vertices[i[1]], c = m->vertices[i[2]];
    *min = p3_min(a, p3_min(b, c));
    *max = p3_max(a, p3_max(b, c));
}

static void swap_triangles(builder *b, int x, int y)
{
    p3_mesh *m = b->mesh;
    int tmp[3];
    memcpy(tmp, &m->triangles[x * 3], sizeof tmp);
    memcpy(&m->triangles[x * 3], &m->triangles[y * 3], sizeof tmp);
    memcpy(&m->triangles[y * 3], tmp, sizeof tmp);
    p3_vec3 c = b->centroids[x]; b->centroids[x] = b->centroids[y]; b->centroids[y] = c;
    int s = m->source[x]; m->source[x] = m->source[y]; m->source[y] = s;
}

/* fills node index with triangles first .. first + count - 1, splitting at the median of the longest axis */
static void build_node(builder *b, int node, int first, int count)
{
    p3_mesh *m = b->mesh;
    p3_bvh_node *n = &m->nodes[node];
    p3_vec3 cmin = b->centroids[first], cmax = cmin;
    triangle_bounds(m, first, &n->min, &n->max);
    for (int i = first + 1; i < first + count; i++) {
        p3_vec3 lo, hi;
        triangle_bounds(m, i, &lo, &hi);
        n->min = p3_min(n->min, lo);
        n->max = p3_max(n->max, hi);
        cmin = p3_min(cmin, b->centroids[i]);
        cmax = p3_max(cmax, b->centroids[i]);
    }
    if (count <= LEAF_SIZE) {
        n->first = first;
        n->count = count;
        return;
    }
    p3_vec3 extent = p3_sub(cmax, cmin);
    int axis = extent.x > extent.y ? (extent.x > extent.z ? 0 : 2) : (extent.y > extent.z ? 1 : 2);
    /* quickselect the median along the axis */
    int half = count / 2, lo = first, hi = first + count - 1, k = first + half;
    while (lo < hi) {
        float pivot = p3_comp(b->centroids[(lo + hi) / 2], axis);
        int i = lo, j = hi;
        while (i <= j) {
            while (p3_comp(b->centroids[i], axis) < pivot) i++;
            while (p3_comp(b->centroids[j], axis) > pivot) j--;
            if (i <= j) { swap_triangles(b, i, j); i++; j--; }
        }
        if (k <= j) hi = j;
        else if (k >= i) lo = i;
        else break;
    }
    int left = b->next_node;
    b->next_node += 2;
    n->first = left;
    n->count = 0;
    build_node(b, left, first, half);
    build_node(b, left + 1, first + half, count - half);
}

p3_mesh *p3_mesh_create(const float *positions, int stride, int vertex_count, const void *indices, int index_size,
                        int triangle_count)
{
    if (!positions || !indices || vertex_count <= 0 || triangle_count <= 0 || (index_size != 2 && index_size != 4))
        return NULL;
    if (stride == 0) stride = 3 * (int)sizeof(float);
    p3_mesh *m = (p3_mesh *)calloc(1, sizeof *m);
    if (!m) return NULL;
    m->vertex_count = vertex_count;
    m->triangle_count = triangle_count;
    m->vertices = (p3_vec3 *)malloc(sizeof *m->vertices * (size_t)vertex_count);
    m->triangles = (int *)malloc(sizeof *m->triangles * 3 * (size_t)triangle_count);
    m->source = (int *)malloc(sizeof *m->source * (size_t)triangle_count);
    m->normals = (p3_vec3 *)malloc(sizeof *m->normals * (size_t)triangle_count);
    m->nodes = (p3_bvh_node *)malloc(sizeof *m->nodes * (size_t)(2 * triangle_count));
    p3_vec3 *centroids = (p3_vec3 *)malloc(sizeof *centroids * (size_t)triangle_count);
    if (!m->vertices || !m->triangles || !m->source || !m->normals || !m->nodes || !centroids) {
        free(centroids);
        p3_mesh_destroy(m);
        return NULL;
    }
    for (int i = 0; i < vertex_count; i++) {
        const float *p = (const float *)((const char *)positions + (size_t)i * (size_t)stride);
        m->vertices[i] = p3_v3(p[0], p[1], p[2]);
    }
    /* an index past the last vertex becomes vertex 0 (compared unsigned: 32-bit indices of 2^31 and more too) */
    for (int i = 0; i < triangle_count * 3; i++) {
        uint32_t v = index_size == 2 ? ((const uint16_t *)indices)[i] : ((const uint32_t *)indices)[i];
        m->triangles[i] = v < (uint32_t)vertex_count ? (int)v : 0;
    }
    for (int t = 0; t < triangle_count; t++) m->source[t] = t;
    for (int t = 0; t < triangle_count; t++) {
        const int *i = &m->triangles[t * 3];
        centroids[t] = p3_scale(p3_add(m->vertices[i[0]], p3_add(m->vertices[i[1]], m->vertices[i[2]])), 1.0f / 3.0f);
    }
    builder b;
    b.mesh = m;
    b.centroids = centroids;
    b.next_node = 1;
    build_node(&b, 0, 0, triangle_count);
    m->node_count = b.next_node;
    free(centroids);
    /* normals after the BVH has reordered the triangles */
    for (int t = 0; t < triangle_count; t++) {
        const int *i = &m->triangles[t * 3];
        p3_vec3 a = m->vertices[i[0]], c = p3_cross(p3_sub(m->vertices[i[1]], a), p3_sub(m->vertices[i[2]], a));
        m->normals[t] = p3_normalize(c);
    }
    m->bounds_min = m->nodes[0].min;
    m->bounds_max = m->nodes[0].max;
    return m;
}

void p3_mesh_destroy(p3_mesh *mesh)
{
    if (!mesh) return;
    free(mesh->vertices);
    free(mesh->triangles);
    free(mesh->source);
    free(mesh->normals);
    free(mesh->nodes);
    free(mesh);
}

int p3_mesh_triangle_count(const p3_mesh *mesh) { return mesh ? mesh->triangle_count : 0; }

static int overlaps(const p3_bvh_node *n, p3_vec3 min, p3_vec3 max)
{
    return n->min.x <= max.x && n->max.x >= min.x && n->min.y <= max.y && n->max.y >= min.y && n->min.z <= max.z &&
           n->max.z >= min.z;
}

int p3__mesh_query(const p3_mesh *mesh, p3_vec3 min, p3_vec3 max, int *out, int capacity)
{
    int stack[STACK_SIZE], top = 0, found = 0;
    stack[top++] = 0;
    while (top > 0) {
        const p3_bvh_node *n = &mesh->nodes[stack[--top]];
        if (!overlaps(n, min, max)) continue;
        if (n->count > 0) {
            for (int t = n->first; t < n->first + n->count; t++) {
                p3_vec3 lo, hi;
                triangle_bounds(mesh, t, &lo, &hi);
                if (lo.x > max.x || hi.x < min.x || lo.y > max.y || hi.y < min.y || lo.z > max.z || hi.z < min.z)
                    continue;
                if (found < capacity) out[found] = t;
                found++;
            }
        } else if (top + 2 <= STACK_SIZE) {
            stack[top++] = n->first;
            stack[top++] = n->first + 1;
        }
    }
    return found;
}

/* slab test: the entry distance, or a negative number for a miss */
static float ray_box(p3_vec3 o, p3_vec3 inv, p3_vec3 min, p3_vec3 max, float max_t)
{
    float t0 = 0.0f, t1 = max_t;
    for (int a = 0; a < 3; a++) {
        float oa = p3_comp(o, a), ia = p3_comp(inv, a);
        float n = (p3_comp(min, a) - oa) * ia, f = (p3_comp(max, a) - oa) * ia;
        if (n > f) { float s = n; n = f; f = s; }
        if (n > t0) t0 = n;
        if (f < t1) t1 = f;
        if (t0 > t1) return -1.0f;
    }
    return t0;
}

int p3__mesh_raycast(const p3_mesh *mesh, p3_vec3 origin, p3_vec3 direction, float max_t, float *t_out, int *triangle,
                     p3_vec3 *normal)
{
    p3_vec3 inv = p3_v3(direction.x != 0.0f ? 1.0f / direction.x : 1e30f, direction.y != 0.0f ? 1.0f / direction.y : 1e30f,
                        direction.z != 0.0f ? 1.0f / direction.z : 1e30f);
    float best = max_t;
    int hit = -1;
    int stack[STACK_SIZE], top = 0;
    stack[top++] = 0;
    while (top > 0) {
        const p3_bvh_node *n = &mesh->nodes[stack[--top]];
        if (ray_box(origin, inv, n->min, n->max, best) < 0.0f) continue;
        if (n->count == 0) {
            if (top + 2 <= STACK_SIZE) {
                stack[top++] = n->first;
                stack[top++] = n->first + 1;
            }
            continue;
        }
        for (int tri = n->first; tri < n->first + n->count; tri++) {
            /* Moller-Trumbore */
            const int *i = &mesh->triangles[tri * 3];
            p3_vec3 a = mesh->vertices[i[0]];
            p3_vec3 e1 = p3_sub(mesh->vertices[i[1]], a), e2 = p3_sub(mesh->vertices[i[2]], a);
            p3_vec3 p = p3_cross(direction, e2);
            float det = p3_dot(e1, p);
            if (fabsf(det) < 1e-12f) continue;
            float inv_det = 1.0f / det;
            p3_vec3 s = p3_sub(origin, a);
            float u = p3_dot(s, p) * inv_det;
            if (u < 0.0f || u > 1.0f) continue;
            p3_vec3 q = p3_cross(s, e1);
            float v = p3_dot(direction, q) * inv_det;
            if (v < 0.0f || u + v > 1.0f) continue;
            float t = p3_dot(e2, q) * inv_det;
            if (t >= 0.0f && t < best) {
                best = t;
                hit = tri;
            }
        }
    }
    if (hit < 0) return 0;
    *t_out = best;
    *triangle = mesh->source[hit];
    *normal = mesh->normals[hit];
    if (p3_dot(*normal, direction) > 0.0f) *normal = p3_neg(*normal);
    return 1;
}
