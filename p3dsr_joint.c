/*
 * P3DSR physics engine - joints: ball, hinge, slider, fixed and distance, with limits, motors and springs.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0 OR LicenseRef-PapaiArt-Commercial (see LICENSE, COMMERCIAL.md)
 *
 * A joint is a set of velocity constraints solved by sequential impulses next to the contacts, with the impulses
 * kept from step to step (warm starting). Unlike contacts they get no Baumgarte bias: once the bodies have moved,
 * a few passes of non-linear Gauss-Seidel correct what is left of the errors in the positions directly, so a
 * joint never turns its error into speed. Limits are speculative like contacts: a joint still short of its limit
 * may reach it in this substep and no further. The anchor point (3 rows), the turning of a fixed joint or a
 * slider (3 rows) and the two rows that keep a hinge's axes aligned are each solved as one block.
 */
#include "p3dsr_internal.h"

#include <string.h>

p3_joint_def p3_joint_def_default(void)
{
    p3_joint_def d;
    memset(&d, 0, sizeof d);
    d.type = P3_JOINT_BALL;
    d.axis = p3_v3(0.0f, 1.0f, 0.0f);
    d.spring_damping = 0.1f;
    return d;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* what a joint measures                                                                                        */
/* ------------------------------------------------------------------------------------------------------------ */

static void pose(const p3_body *b, p3_vec3 *p, p3_quat *q)
{
    if (b) {
        *p = b->position;
        *q = b->orientation;
    } else { /* the world */
        *p = p3_v3_zero();
        *q = p3_q_identity();
    }
}

/* how far b has turned from where the joint holds it, in a's frame, w >= 0 (the shorter way round) */
static p3_quat rotation_error(const p3_joint *j, p3_quat qa, p3_quat qb)
{
    p3_quat e = p3_q_mul(p3_q_mul(p3_q_conj(qa), qb), p3_q_conj(j->reference));
    if (e.w < 0.0f) e = p3_q(-e.x, -e.y, -e.z, -e.w);
    return e;
}

static float value_at(const p3_joint *j, p3_vec3 pa, p3_quat qa, p3_vec3 pb, p3_quat qb)
{
    p3_vec3 d = p3_sub(p3_add(pb, p3_rotate(qb, j->local_anchor_b)), p3_add(pa, p3_rotate(qa, j->local_anchor_a)));
    switch (j->type) {
    case P3_JOINT_HINGE: {
        /* the twist about the axis: the rotation's part along it */
        p3_quat e = rotation_error(j, qa, qb);
        return 2.0f * p3_atan2(p3_dot(p3_v3(e.x, e.y, e.z), j->local_axis_a), e.w);
    }
    case P3_JOINT_SLIDER: return p3_dot(d, p3_rotate(qa, j->local_axis_a));
    case P3_JOINT_DISTANCE: return p3_len(d);
    default: return 0.0f;
    }
}

float p3_joint_value(const p3_joint *joint)
{
    p3_vec3 pa, pb;
    p3_quat qa, qb;
    pose(joint->a, &pa, &qa);
    pose(joint->b, &pb, &qb);
    return value_at(joint, pa, qa, pb, qb);
}

void p3_joint_wake(p3_joint *joint)
{
    if (joint->a) p3_body_wake(joint->a);
    p3_body_wake(joint->b);
}

void p3_joint_set_limit(p3_joint *joint, int enable, float lower, float upper)
{
    joint->enable_limit = enable;
    joint->lower = p3_minf(lower, upper);
    joint->upper = p3_maxf(lower, upper);
    if (!enable) joint->lower_impulse = joint->upper_impulse = 0.0f;
    p3_joint_wake(joint);
}

void p3_joint_set_motor(p3_joint *joint, int enable, float speed, float max_force)
{
    joint->enable_motor = enable;
    joint->motor_speed = speed;
    joint->max_motor_force = p3_maxf(max_force, 0.0f);
    if (!enable) joint->motor_impulse = 0.0f;
    p3_joint_wake(joint);
}

void p3_joint_set_spring(p3_joint *joint, float hz, float damping, float length)
{
    joint->spring_hz = p3_maxf(hz, 0.0f);
    joint->spring_damping = p3_maxf(damping, 0.0f);
    if (length > 0.0f) joint->length = length;
    p3_joint_wake(joint);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* blocks                                                                                                       */
/* ------------------------------------------------------------------------------------------------------------ */

static float *at(p3_mat3 *m, int row, int col)
{
    p3_vec3 *c = col == 0 ? &m->c0 : col == 1 ? &m->c1 : &m->c2;
    return row == 0 ? &c->x : row == 1 ? &c->y : &c->z;
}

/*
 * The inverse of a symmetric positive semi-definite K. It is singular only where both bodies cannot turn about a
 * world axis (rotation locks, which are world axes), and then the rows and columns of those axes are zero: the
 * rest is inverted on its own, and nothing is pushed along the locked axes.
 */
static p3_mat3 inverse_psd(const p3_mat3 *k)
{
    p3_mat3 m = *k, inv;
    memset(&inv, 0, sizeof inv);
    float trace = m.c0.x + m.c1.y + m.c2.z;
    if (trace <= 0.0f) return inv;
    int axes[3], n = 0;
    for (int i = 0; i < 3; i++)
        if (*at(&m, i, i) > 1e-6f * trace) axes[n++] = i;
    if (n == 3) {
        p3_vec3 r0 = p3_cross(m.c1, m.c2), r1 = p3_cross(m.c2, m.c0), r2 = p3_cross(m.c0, m.c1);
        float det = p3_dot(m.c0, r0);
        if (det > 1e-12f * trace * trace * trace) {
            float s = 1.0f / det;
            inv.c0 = p3_scale(r0, s); /* rows of the inverse; it is symmetric, so they are its columns too */
            inv.c1 = p3_scale(r1, s);
            inv.c2 = p3_scale(r2, s);
            return inv;
        }
        for (int i = 0; i < 3; i++) *at(&inv, i, i) = 1.0f / *at(&m, i, i);
    } else if (n == 2) {
        int a = axes[0], c = axes[1];
        float kaa = *at(&m, a, a), kcc = *at(&m, c, c), kac = *at(&m, a, c);
        float det = kaa * kcc - kac * kac;
        if (det > 1e-6f * kaa * kcc) {
            *at(&inv, a, a) = kcc / det;
            *at(&inv, c, c) = kaa / det;
            *at(&inv, a, c) = *at(&inv, c, a) = -kac / det;
        } else {
            *at(&inv, a, a) = 1.0f / kaa;
            *at(&inv, c, c) = 1.0f / kcc;
        }
    } else if (n == 1) {
        *at(&inv, axes[0], axes[0]) = 1.0f / *at(&m, axes[0], axes[0]);
    }
    return inv;
}

/* how the relative velocity of the anchor points answers an impulse at them: K p = dv */
static p3_mat3 point_matrix(const p3_body *a, const p3_body *b, p3_vec3 ra, p3_vec3 rb)
{
    p3_mat3 k;
    p3_vec3 *col[3] = { &k.c0, &k.c1, &k.c2 };
    for (int i = 0; i < 3; i++) {
        p3_vec3 e = p3_v3(i == 0 ? 1.0f : 0.0f, i == 1 ? 1.0f : 0.0f, i == 2 ? 1.0f : 0.0f);
        p3_vec3 v = p3_scale(e, a->inv_mass + b->inv_mass);
        v = p3_add(v, p3_cross(p3_m3_mul(&a->inv_inertia_world, p3_cross(ra, e)), ra));
        v = p3_add(v, p3_cross(p3_m3_mul(&b->inv_inertia_world, p3_cross(rb, e)), rb));
        *col[i] = v;
    }
    return k;
}

static p3_vec3 clamp_length(p3_vec3 v, float max)
{
    float l2 = p3_len2(v);
    return l2 > max * max ? p3_scale(v, max / sqrtf(l2)) : v;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* the axial row: about the axis (hinge), along it (slider) or along the line between the anchors (distance)     */
/* ------------------------------------------------------------------------------------------------------------ */

static float axial_velocity(const p3_joint *j, const p3_body *a, const p3_body *b)
{
    switch (j->type) {
    case P3_JOINT_HINGE: return p3_dot(p3_sub(b->angular_velocity, a->angular_velocity), j->axis);
    case P3_JOINT_SLIDER: return p3_dot(p3__relative_velocity(a, b, p3_add(j->ra, j->d), j->rb), j->axis);
    default: return p3_dot(p3__relative_velocity(a, b, j->ra, j->rb), j->axis);
    }
}

static void axial_apply(const p3_joint *j, p3_body *a, p3_body *b, float impulse)
{
    p3_vec3 p = p3_scale(j->axis, impulse);
    switch (j->type) {
    case P3_JOINT_HINGE: p3__apply_angular(a, b, p); break;
    /* a slider pushes a where b's anchor is now, which is d away from a's */
    case P3_JOINT_SLIDER: p3__apply(a, b, p3_add(j->ra, j->d), j->rb, p); break;
    default: p3__apply(a, b, j->ra, j->rb, p); break;
    }
}

/* a limit c away (c > 0 still free) may be reached in this substep and no more; one that is already passed is
   pushed back by the position pass */
static float limit_target(const p3_joint *j, float c) { return c > 0.0f ? -c * j->inv_h : 0.0f; }

static int has_axial_rod(const p3_joint *j)
{
    return j->type == P3_JOINT_DISTANCE && (j->spring_hz > 0.0f || !j->enable_limit);
}

/* the inverse of the 2x2 block of k in the plane of p0, p1 (symmetric: m[0] m[1] / m[1] m[2]) */
static void inverse_in_plane(const p3_mat3 *k, p3_vec3 p0, p3_vec3 p1, float m[3])
{
    p3_vec3 k0 = p3_m3_mul(k, p0), k1 = p3_m3_mul(k, p1);
    float k00 = p3_dot(p0, k0), k01 = p3_dot(p0, k1), k11 = p3_dot(p1, k1);
    float det = k00 * k11 - k01 * k01, tr = k00 + k11;
    if (det > 1e-6f * k00 * k11 && det > 0.0f) {
        m[0] = k11 / det;
        m[1] = -k01 / det;
        m[2] = k00 / det;
    } else if (tr > 0.0f) { /* rank 1 (locked axes): K / trace^2 is its pseudo-inverse */
        float s = 1.0f / (tr * tr);
        m[0] = k00 * s;
        m[1] = k01 * s;
        m[2] = k11 * s;
    } else {
        m[0] = m[1] = m[2] = 0.0f;
    }
}

static p3_mat3 turn_matrix(const p3_body *a, const p3_body *b)
{
    p3_mat3 k; /* how relative angular velocity answers an angular impulse */
    k.c0 = p3_add(a->inv_inertia_world.c0, b->inv_inertia_world.c0);
    k.c1 = p3_add(a->inv_inertia_world.c1, b->inv_inertia_world.c1);
    k.c2 = p3_add(a->inv_inertia_world.c2, b->inv_inertia_world.c2);
    return k;
}

/* ------------------------------------------------------------------------------------------------------------ */
/* velocities                                                                                                   */
/* ------------------------------------------------------------------------------------------------------------ */

void p3__joint_prepare(p3_joint *j, p3_body *a, p3_body *b, float h)
{
    j->inv_h = 1.0f / h;
    j->ra = p3_rotate(a->orientation, j->local_anchor_a);
    j->rb = p3_rotate(b->orientation, j->local_anchor_b);
    j->d = p3_sub(p3_add(b->position, j->rb), p3_add(a->position, j->ra));
    j->value = value_at(j, a->position, a->orientation, b->position, b->orientation);
    if (!j->enable_motor || j->type == P3_JOINT_DISTANCE) j->motor_impulse = 0.0f;
    if (j->type == P3_JOINT_BALL && !j->enable_motor) j->angular_impulse = p3_v3_zero();
    if (!j->enable_limit) j->lower_impulse = j->upper_impulse = 0.0f;
    if (!has_axial_rod(j)) j->axial_impulse = 0.0f;

    p3_mat3 turn = turn_matrix(a, b);
    if (j->type == P3_JOINT_BALL || j->type == P3_JOINT_HINGE || j->type == P3_JOINT_FIXED) {
        p3_mat3 k = point_matrix(a, b, j->ra, j->rb);
        j->point_mass = inverse_psd(&k);
    }
    if (j->type == P3_JOINT_FIXED || j->type == P3_JOINT_SLIDER || (j->type == P3_JOINT_BALL && j->enable_motor))
        j->angular_mass = inverse_psd(&turn); /* a ball joint's: its friction */

    switch (j->type) {
    case P3_JOINT_HINGE: {
        j->axis = p3_rotate(a->orientation, j->local_axis_a);
        p3_basis(j->axis, &j->perp[0], &j->perp[1]);
        inverse_in_plane(&turn, j->perp[0], j->perp[1], j->perp_mass);
        float k = p3_dot(j->axis, p3_m3_mul(&turn, j->axis));
        j->axial_mass = k > 0.0f ? 1.0f / k : 0.0f;
        break;
    }
    case P3_JOINT_SLIDER: {
        j->axis = p3_rotate(a->orientation, j->local_axis_a);
        p3_basis(j->axis, &j->perp[0], &j->perp[1]);
        p3_vec3 ra = p3_add(j->ra, j->d);
        for (int i = 0; i < 2; i++) j->perp_mass[i] = p3__effective_mass(a, b, ra, j->rb, j->perp[i]);
        j->axial_mass = p3__effective_mass(a, b, ra, j->rb, j->axis);
        break;
    }
    case P3_JOINT_DISTANCE: {
        float len = j->value;
        j->axis = len > 1e-6f ? p3_scale(j->d, 1.0f / len) : p3_v3(0.0f, 1.0f, 0.0f);
        j->axial_mass = p3__effective_mass(a, b, j->ra, j->rb, j->axis);
        j->spring_gamma = 0.0f;
        j->spring_bias = 0.0f;
        if (j->spring_hz > 0.0f) {
            /* a soft constraint: the spring and damper of that frequency for the mass the joint moves */
            float omega = 2.0f * 3.14159265f * j->spring_hz;
            float stiffness = j->axial_mass * omega * omega, damping = 2.0f * j->axial_mass * j->spring_damping * omega;
            float g = h * (damping + h * stiffness);
            j->spring_gamma = g > 0.0f ? 1.0f / g : 0.0f;
            j->spring_bias = -(len - j->length) * h * stiffness * j->spring_gamma;
        }
        break;
    }
    default: break;
    }

    /* warm start with the impulses of the last substep */
    float axial = j->motor_impulse + j->lower_impulse - j->upper_impulse + j->axial_impulse;
    p3_vec3 perp = p3_add(p3_scale(j->perp[0], j->perp_impulse[0]), p3_scale(j->perp[1], j->perp_impulse[1]));
    switch (j->type) {
    case P3_JOINT_BALL:
    case P3_JOINT_FIXED:
        p3__apply(a, b, j->ra, j->rb, j->point_impulse);
        p3__apply_angular(a, b, j->angular_impulse);
        break;
    case P3_JOINT_HINGE:
        p3__apply(a, b, j->ra, j->rb, j->point_impulse);
        p3__apply_angular(a, b, p3_madd(perp, j->axis, axial));
        break;
    case P3_JOINT_SLIDER:
        p3__apply_angular(a, b, j->angular_impulse);
        p3__apply(a, b, p3_add(j->ra, j->d), j->rb, p3_madd(perp, j->axis, axial));
        break;
    case P3_JOINT_DISTANCE: p3__apply(a, b, j->ra, j->rb, p3_scale(j->axis, axial)); break;
    }
}

/*
 * The relative velocity the joint allows is set to exactly that, with no bias: errors in position are corrected in
 * the positions themselves (p3__joint_correct), so they never turn into speed. A heavy body on a chain of light
 * links, which the iterations cannot solve exactly, then only stretches the chain a little instead of gaining
 * energy from it.
 */
void p3__joint_solve(p3_joint *j, p3_body *a, p3_body *b)
{
    int axial = j->type == P3_JOINT_HINGE || j->type == P3_JOINT_SLIDER || j->type == P3_JOINT_DISTANCE;

    if (j->enable_motor && j->type == P3_JOINT_BALL) {
        /* friction: an angular impulse against the relative turning, up to max_motor_force N m */
        float max = j->max_motor_force / j->inv_h;
        p3_vec3 old = j->angular_impulse;
        p3_vec3 l = p3_sub(old, p3_m3_mul(&j->angular_mass, p3_sub(b->angular_velocity, a->angular_velocity)));
        j->angular_impulse = clamp_length(l, max);
        p3__apply_angular(a, b, p3_sub(j->angular_impulse, old));
    }

    if (j->enable_motor && (j->type == P3_JOINT_HINGE || j->type == P3_JOINT_SLIDER)) {
        float max = j->max_motor_force / j->inv_h, old = j->motor_impulse;
        float cdot = axial_velocity(j, a, b) - j->motor_speed;
        j->motor_impulse = p3_clampf(old - j->axial_mass * cdot, -max, max);
        axial_apply(j, a, b, j->motor_impulse - old);
    }

    if (has_axial_rod(j)) {
        float cdot = axial_velocity(j, a, b), impulse;
        if (j->spring_hz > 0.0f) {
            float mass = j->axial_mass > 0.0f ? 1.0f / (1.0f / j->axial_mass + j->spring_gamma) : 0.0f;
            impulse = -mass * (cdot - j->spring_bias + j->spring_gamma * j->axial_impulse);
        } else {
            impulse = -j->axial_mass * cdot;
        }
        j->axial_impulse += impulse;
        axial_apply(j, a, b, impulse);
    }

    if (axial && j->enable_limit) {
        float target = limit_target(j, j->value - j->lower), old = j->lower_impulse;
        j->lower_impulse = p3_maxf(old - j->axial_mass * (axial_velocity(j, a, b) - target), 0.0f);
        axial_apply(j, a, b, j->lower_impulse - old);

        target = limit_target(j, j->upper - j->value);
        old = j->upper_impulse;
        j->upper_impulse = p3_maxf(old - j->axial_mass * (-axial_velocity(j, a, b) - target), 0.0f);
        axial_apply(j, a, b, old - j->upper_impulse);
    }

    if (j->type == P3_JOINT_FIXED || j->type == P3_JOINT_SLIDER) {
        p3_vec3 l = p3_neg(p3_m3_mul(&j->angular_mass, p3_sub(b->angular_velocity, a->angular_velocity)));
        j->angular_impulse = p3_add(j->angular_impulse, l);
        p3__apply_angular(a, b, l);
    }

    if (j->type == P3_JOINT_HINGE) {
        p3_vec3 w = p3_sub(b->angular_velocity, a->angular_velocity);
        float c0 = p3_dot(w, j->perp[0]), c1 = p3_dot(w, j->perp[1]);
        float l0 = -(j->perp_mass[0] * c0 + j->perp_mass[1] * c1), l1 = -(j->perp_mass[1] * c0 + j->perp_mass[2] * c1);
        j->perp_impulse[0] += l0;
        j->perp_impulse[1] += l1;
        p3__apply_angular(a, b, p3_add(p3_scale(j->perp[0], l0), p3_scale(j->perp[1], l1)));
    }

    if (j->type == P3_JOINT_SLIDER) {
        p3_vec3 ra = p3_add(j->ra, j->d);
        for (int i = 0; i < 2; i++) {
            float l = -j->perp_mass[i] * p3_dot(p3__relative_velocity(a, b, ra, j->rb), j->perp[i]);
            j->perp_impulse[i] += l;
            p3__apply(a, b, ra, j->rb, p3_scale(j->perp[i], l));
        }
    }

    if (j->type == P3_JOINT_BALL || j->type == P3_JOINT_HINGE || j->type == P3_JOINT_FIXED) {
        p3_vec3 p = p3_neg(p3_m3_mul(&j->point_mass, p3__relative_velocity(a, b, j->ra, j->rb)));
        j->point_impulse = p3_add(j->point_impulse, p);
        p3__apply(a, b, j->ra, j->rb, p);
    }
}

/* the force and torque the joint put on b in this substep */
void p3__joint_finish(p3_joint *j)
{
    p3_vec3 f = p3_v3_zero(), t = p3_v3_zero();
    float axial = j->motor_impulse + j->lower_impulse - j->upper_impulse + j->axial_impulse;
    p3_vec3 perp = p3_add(p3_scale(j->perp[0], j->perp_impulse[0]), p3_scale(j->perp[1], j->perp_impulse[1]));
    switch (j->type) {
    case P3_JOINT_BALL:
    case P3_JOINT_FIXED: f = j->point_impulse; t = j->angular_impulse; break;
    case P3_JOINT_HINGE: f = j->point_impulse; t = p3_madd(perp, j->axis, axial); break;
    case P3_JOINT_SLIDER: f = p3_madd(perp, j->axis, axial); t = j->angular_impulse; break;
    case P3_JOINT_DISTANCE: f = p3_scale(j->axis, axial); break;
    }
    j->force = p3_scale(f, j->inv_h);
    j->torque = p3_scale(t, j->inv_h);
}

/* ------------------------------------------------------------------------------------------------------------ */
/* positions                                                                                                    */
/* ------------------------------------------------------------------------------------------------------------ */

#define MAX_LINEAR_CORRECTION 0.2f   /* metres per pass: a joint pulled far apart comes back over a few steps */
#define MAX_ANGULAR_CORRECTION 0.14f /* radians (8 degrees) per pass */

/* a position impulse p on b at rb, -p on a at ra: moves and turns them, as an impulse would their velocities */
static void shift(p3_body *a, p3_body *b, p3_vec3 ra, p3_vec3 rb, p3_vec3 p)
{
    if (a->type == P3_DYNAMIC) {
        a->position = p3_madd(a->position, p, -a->inv_mass);
        a->orientation = p3_q_integrate(a->orientation, p3_neg(p3_m3_mul(&a->inv_inertia_world, p3_cross(ra, p))), 1.0f);
    }
    if (b->type == P3_DYNAMIC) {
        b->position = p3_madd(b->position, p, b->inv_mass);
        b->orientation = p3_q_integrate(b->orientation, p3_m3_mul(&b->inv_inertia_world, p3_cross(rb, p)), 1.0f);
    }
}

static void twist(p3_body *a, p3_body *b, p3_vec3 l)
{
    if (a->type == P3_DYNAMIC) a->orientation = p3_q_integrate(a->orientation, p3_neg(p3_m3_mul(&a->inv_inertia_world, l)), 1.0f);
    if (b->type == P3_DYNAMIC) b->orientation = p3_q_integrate(b->orientation, p3_m3_mul(&b->inv_inertia_world, l), 1.0f);
}

static void anchors(const p3_joint *j, const p3_body *a, const p3_body *b, p3_vec3 *ra, p3_vec3 *rb, p3_vec3 *d)
{
    *ra = p3_rotate(a->orientation, j->local_anchor_a);
    *rb = p3_rotate(b->orientation, j->local_anchor_b);
    *d = p3_sub(p3_add(b->position, *rb), p3_add(a->position, *ra));
}

/* how far value is outside lower..upper (negative below, positive above, 0 inside) */
static float outside(float value, float lower, float upper)
{
    return value < lower ? value - lower : value > upper ? value - upper : 0.0f;
}

/*
 * One pass of non-linear Gauss-Seidel: each error the joint has now (anchors apart, axes or orientations turned
 * away, a limit passed) is removed by moving and turning the two bodies, weighted by their inverse masses and
 * inertias the way an impulse would be. Velocities are not touched.
 */
void p3__joint_correct(p3_joint *j, p3_body *a, p3_body *b)
{
    p3_mat3 turn = turn_matrix(a, b);
    p3_vec3 ra, rb, d;

    /* turning first, then the anchor point that the turning moved */
    if (j->type == P3_JOINT_FIXED || j->type == P3_JOINT_SLIDER) {
        p3_quat e = rotation_error(j, a->orientation, b->orientation);
        p3_vec3 c = p3_rotate(a->orientation, p3_v3(2.0f * e.x, 2.0f * e.y, 2.0f * e.z));
        p3_mat3 m = inverse_psd(&turn);
        twist(a, b, p3_neg(p3_m3_mul(&m, clamp_length(c, MAX_ANGULAR_CORRECTION))));
    }
    if (j->type == P3_JOINT_HINGE) {
        p3_vec3 axis = p3_rotate(a->orientation, j->local_axis_a), p0, p1;
        p3_basis(axis, &p0, &p1);
        p3_vec3 lean = clamp_length(p3_cross(axis, p3_rotate(b->orientation, j->local_axis_b)), MAX_ANGULAR_CORRECTION);
        float m[3], c0 = p3_dot(lean, p0), c1 = p3_dot(lean, p1);
        inverse_in_plane(&turn, p0, p1, m);
        twist(a, b, p3_add(p3_scale(p0, -(m[0] * c0 + m[1] * c1)), p3_scale(p1, -(m[1] * c0 + m[2] * c1))));
        if (j->enable_limit) {
            float c = outside(value_at(j, a->position, a->orientation, b->position, b->orientation), j->lower, j->upper);
            float k = p3_dot(axis, p3_m3_mul(&turn, axis));
            if (c != 0.0f && k > 0.0f)
                twist(a, b, p3_scale(axis, -p3_clampf(c, -MAX_ANGULAR_CORRECTION, MAX_ANGULAR_CORRECTION) / k));
        }
    }

    anchors(j, a, b, &ra, &rb, &d);
    switch (j->type) {
    case P3_JOINT_BALL:
    case P3_JOINT_HINGE:
    case P3_JOINT_FIXED: {
        p3_mat3 k = point_matrix(a, b, ra, rb), m = inverse_psd(&k);
        shift(a, b, ra, rb, p3_neg(p3_m3_mul(&m, clamp_length(d, MAX_LINEAR_CORRECTION))));
        break;
    }
    case P3_JOINT_SLIDER: {
        p3_vec3 axis = p3_rotate(a->orientation, j->local_axis_a), perp[2];
        p3_basis(axis, &perp[0], &perp[1]);
        for (int i = 0; i < 3; i++) {
            if (i) anchors(j, a, b, &ra, &rb, &d);
            p3_vec3 dir = i < 2 ? perp[i] : axis;
            float c = p3_dot(d, dir);
            if (i == 2) c = j->enable_limit ? outside(c, j->lower, j->upper) : 0.0f;
            if (c == 0.0f) continue;
            p3_vec3 ra_d = p3_add(ra, d);
            float m = p3__effective_mass(a, b, ra_d, rb, dir);
            shift(a, b, ra_d, rb, p3_scale(dir, -m * p3_clampf(c, -MAX_LINEAR_CORRECTION, MAX_LINEAR_CORRECTION)));
        }
        break;
    }
    case P3_JOINT_DISTANCE: {
        float len = p3_len(d), c = 0.0f;
        if (len < 1e-6f) break;
        if (j->enable_limit) c = outside(len, j->lower, j->upper);
        else if (j->spring_hz <= 0.0f) c = len - j->length;
        if (c == 0.0f) break;
        p3_vec3 u = p3_scale(d, 1.0f / len);
        float m = p3__effective_mass(a, b, ra, rb, u);
        shift(a, b, ra, rb, p3_scale(u, -m * p3_clampf(c, -MAX_LINEAR_CORRECTION, MAX_LINEAR_CORRECTION)));
        break;
    }
    }
}
