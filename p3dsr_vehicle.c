/*
 * P3DSR physics engine - vehicles: ray cast wheels with suspension, tyre grip, drive, brakes and steering.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0 OR LicenseRef-PapaiArt-Commercial (see LICENSE, COMMERCIAL.md)
 *
 * Each substep a wheel casts a ray down from its mount. Where it finds ground there are three velocity rows between
 * the chassis and the ground at the contact point, solved by sequential impulses next to the contacts and joints:
 *   - the suspension, along the ground's normal: a soft constraint (the same implicit spring as a distance joint's,
 *     from stiffness and damping in N/m and N s/m), so a stiff spring on a light chassis cannot blow up; it only
 *     pushes. Past the top of its travel a bump stop takes over, rigid, with a Baumgarte bias like a contact.
 *   - the tyre along the wheel and across it, together inside the friction circle of friction * the suspension's
 *     impulse. Along the wheel the tyre's surface moves at spin * radius, so the row also takes the wheel's spin:
 *     its inertia joins the effective mass, and the ground's impulse speeds or slows the wheel as well as the car.
 *     Across it the row is soft, a damper whose force grows with the slip angle: without that give, four wheels
 *     that do not point exactly the same way would fight each other with forces nothing determines.
 * The brake is a row on the spin alone, holding it towards 0 with at most brake_torque. Drive torque is added to the
 * spin before the solve. The ground body (static, kinematic or dynamic) gets the opposite of every impulse.
 */
#include "p3dsr_internal.h"

#include <string.h>

p3_wheel_def p3_wheel_def_default(void)
{
    p3_wheel_def d;
    memset(&d, 0, sizeof d);
    d.radius = 0.4f;
    d.rest_length = 0.3f;
    d.stiffness = 30000.0f; /* 1000 kg on 4 wheels: 8 cm of sag, about 1.7 Hz */
    d.damping = 2500.0f;    /* about 0.45 of critical for that */
    d.friction = 1.0f;
    d.cornering_stiffness = 12.0f; /* full grip at about 5 degrees of slip */
    d.inertia = 1.6f;       /* a 20 kg disc of radius 0.4 */
    return d;
}

p3_vehicle_def p3_vehicle_def_default(void)
{
    p3_vehicle_def d;
    memset(&d, 0, sizeof d);
    d.up = p3_v3(0.0f, 1.0f, 0.0f);
    d.forward = p3_v3(0.0f, 0.0f, 1.0f);
    for (int i = 0; i < P3_MAX_WHEELS; i++) d.wheels[i] = p3_wheel_def_default();
    return d;
}

float p3_vehicle_speed(const p3_vehicle *v)
{
    return p3_dot(v->chassis->linear_velocity, p3_rotate(v->chassis->orientation, v->forward));
}

void p3_vehicle_wheel_transform(const p3_vehicle *v, int i, p3_vec3 *position, p3_quat *orientation)
{
    const p3_wheel *w = &v->wheels[i];
    const p3_body *c = v->chassis;
    p3_vec3 axle = p3_cross(v->up, v->forward);
    *position = p3_body_to_world(c, p3_madd(w->position, v->up, -w->suspension_length));
    p3_quat steer = p3_q_axis_angle(v->up, w->steering), roll = p3_q_axis_angle(axle, w->rotation);
    *orientation = p3_q_normalize(p3_q_mul(c->orientation, p3_q_mul(steer, roll)));
}

/* ------------------------------------------------------------------------------------------------------------ */
/* the solver                                                                                                   */
/* ------------------------------------------------------------------------------------------------------------ */

static float inverse_inertia(const p3_wheel *w) { return w->inertia > 1e-6f ? 1.0f / w->inertia : 1e6f; }

/* the inverse mass of the chassis and the ground together against an impulse along dir at the contact */
static float inverse_mass(const p3_body *g, const p3_body *c, p3_vec3 rg, p3_vec3 rc, p3_vec3 dir)
{
    p3_vec3 cg = p3_cross(rg, dir), cc = p3_cross(rc, dir);
    return g->inv_mass + c->inv_mass + p3_dot(cg, p3_m3_mul(&g->inv_inertia_world, cg)) +
           p3_dot(cc, p3_m3_mul(&c->inv_inertia_world, cc));
}

static void clear_contact(p3_wheel *w)
{
    w->contact = 0;
    w->ground = NULL;
    w->normal_impulse = w->stop_impulse = w->longitudinal_impulse = w->lateral_impulse = 0.0f;
    w->suspension_force = w->longitudinal_force = w->lateral_force = 0.0f;
    w->longitudinal_slip = w->lateral_slip = 0.0f;
}

void p3__vehicle_forget(p3_vehicle *v, const p3_body *body)
{
    for (int i = 0; i < v->wheel_count; i++)
        if (v->wheels[i].ground == body) {
            clear_contact(&v->wheels[i]);
            p3_body_wake(v->chassis); /* it stood on it: it must fall */
        }
}

void p3__vehicle_sense(p3_world *world, p3_vehicle *v)
{
    const p3_body *c = v->chassis;
    p3_vec3 down = p3_neg(p3_rotate(c->orientation, v->up));
    for (int i = 0; i < v->wheel_count; i++) {
        p3_wheel *w = &v->wheels[i];
        p3_vec3 mount = p3_body_to_world(c, w->position);
        p3_raycast_hit hit;
        float reach = p3_maxf(w->rest_length, 0.0f) + w->radius;
        if (!p3__world_raycast(world, mount, down, reach, c, c->mask, c->layer, &hit)) {
            clear_contact(w);
            w->suspension_length = p3_maxf(w->rest_length, 0.0f);
            continue;
        }
        if (w->ground != hit.body) clear_contact(w); /* new ground: last substep's impulses do not apply */
        w->contact = 1;
        w->ground = hit.body;
        w->contact_point = hit.point;
        w->contact_normal = p3_dot(hit.normal, down) > 0.0f ? p3_neg(hit.normal) : hit.normal; /* mesh backs */
        w->suspension_length = hit.distance - w->radius;
    }
}

void p3__vehicle_prepare(p3_vehicle *v, float h, const p3_world_def *d)
{
    p3_body *c = v->chassis;
    v->h = h;
    for (int i = 0; i < v->wheel_count; i++) {
        p3_wheel *w = &v->wheels[i];
        float inv_i = inverse_inertia(w);
        w->spin += w->drive_torque * h * inv_i;
        /* the brake can hold at most this much now; warm start what it held last substep */
        float hold = p3_maxf(w->brake_torque, 0.0f) * h;
        w->brake_impulse = p3_clampf(w->brake_impulse, -hold, hold);
        w->spin += w->brake_impulse * inv_i;
        if (!w->contact) continue;

        p3_body *g = w->ground;
        w->rg = p3_sub(w->contact_point, g->position);
        w->rc = p3_sub(w->contact_point, c->position);
        w->n = w->contact_normal;
        p3_vec3 heading = p3_rotate(c->orientation, p3_rotate(p3_q_axis_angle(v->up, w->steering), v->forward));
        p3_vec3 f = p3_madd(heading, w->n, -p3_dot(heading, w->n));
        if (p3_len2(f) < 1e-8f) { /* the ground is a wall in front of the wheel */
            p3_vec3 t;
            p3_basis(w->n, &f, &t);
        }
        w->f = p3_normalize(f);
        w->s = p3_cross(w->n, w->f);

        float kn = inverse_mass(g, c, w->rg, w->rc, w->n);
        float kf = inverse_mass(g, c, w->rg, w->rc, w->f) + w->radius * w->radius * inv_i;
        float ks = inverse_mass(g, c, w->rg, w->rc, w->s);
        w->longitudinal_mass = kf > 0.0f ? 1.0f / kf : 0.0f;
        w->stop_mass = kn > 0.0f ? 1.0f / kn : 0.0f;
        p3_vec3 dv = p3__relative_velocity(g, c, w->rg, w->rc);
        w->longitudinal_slip = w->spin * w->radius - p3_dot(dv, w->f);
        w->lateral_slip = p3_dot(dv, w->s);

        /* sideways the tyre is a damper: force = stiffness * load * slip angle ~ stiffness * load * lateral speed /
           rolling speed (with the load of the last substep). Slower than 0.2 m/s it is as stiff as at 0.2 m/s. */
        w->lateral_gamma = 0.0f;
        if (w->cornering_stiffness > 0.0f) {
            float load = (w->normal_impulse + w->stop_impulse) / h;
            float rolling = p3_maxf(fabsf(p3_dot(dv, w->f)), 0.2f);
            float coefficient = w->cornering_stiffness * load / rolling;
            w->lateral_gamma = coefficient > 0.0f ? 1.0f / (h * coefficient) : 0.0f;
            if (coefficient <= 0.0f) ks = 0.0f; /* no load, no grip */
        }
        w->lateral_mass = ks > 0.0f ? 1.0f / (ks + w->lateral_gamma) : 0.0f;

        /* the spring and damper, implicit: impulse = h (stiffness * compression' + damping * closing speed') */
        float k = p3_maxf(w->stiffness, 0.0f), cd = p3_maxf(w->damping, 0.0f), den = cd + h * k;
        float compression = w->rest_length - w->suspension_length;
        if (den > 0.0f && kn > 0.0f) {
            w->gamma = 1.0f / (h * den);
            w->bias = k * compression / den;
            w->normal_mass = 1.0f / (kn + w->gamma);
        } else {
            w->gamma = w->bias = w->normal_mass = 0.0f;
        }
        /* the bump stop, past the top of the travel */
        w->stop_bias = w->suspension_length < 0.0f
                           ? p3_minf(d->baumgarte / h * -w->suspension_length, d->max_correction_velocity)
                           : -1.0f;
        if (w->stop_bias < 0.0f) w->stop_impulse = 0.0f;

        p3_vec3 p = p3_scale(w->n, w->normal_impulse + w->stop_impulse);
        p = p3_madd(p, w->f, w->longitudinal_impulse);
        p = p3_madd(p, w->s, w->lateral_impulse);
        p3__apply(g, c, w->rg, w->rc, p);
        w->spin -= w->longitudinal_impulse * w->radius * inv_i;
    }
}

void p3__vehicle_solve(p3_vehicle *v, int use_bias)
{
    p3_body *c = v->chassis;
    for (int i = 0; i < v->wheel_count; i++) {
        p3_wheel *w = &v->wheels[i];
        float inv_i = inverse_inertia(w);

        /* the brake holds the spin */
        float hold = p3_maxf(w->brake_torque, 0.0f) * v->h;
        if (hold > 0.0f) {
            float total = p3_clampf(w->brake_impulse - w->spin * w->inertia, -hold, hold);
            w->spin += (total - w->brake_impulse) * inv_i;
            w->brake_impulse = total;
        }
        if (!w->contact) continue;
        p3_body *g = w->ground;

        /* the tyre: along the wheel its surface moves at spin * radius; both rows inside the friction circle */
        p3_vec3 dv = p3__relative_velocity(g, c, w->rg, w->rc);
        float jf = w->longitudinal_impulse - w->longitudinal_mass * (p3_dot(dv, w->f) - w->spin * w->radius);
        float js = w->lateral_impulse - w->lateral_mass * (p3_dot(dv, w->s) + w->lateral_gamma * w->lateral_impulse);
        float mu = sqrtf(p3_maxf(w->friction, 0.0f) * p3_maxf(g->friction, 0.0f));
        float limit = mu * (w->normal_impulse + w->stop_impulse), l2 = jf * jf + js * js;
        if (l2 > limit * limit) {
            float scale = l2 > 0.0f ? limit / sqrtf(l2) : 0.0f;
            jf *= scale;
            js *= scale;
        }
        float df = jf - w->longitudinal_impulse, ds = js - w->lateral_impulse;
        w->longitudinal_impulse = jf;
        w->lateral_impulse = js;
        p3__apply(g, c, w->rg, w->rc, p3_add(p3_scale(w->f, df), p3_scale(w->s, ds)));
        w->spin -= df * w->radius * inv_i;

        /* the spring and damper: only pushes */
        if (w->normal_mass > 0.0f) {
            float vn = p3_dot(p3__relative_velocity(g, c, w->rg, w->rc), w->n);
            float total = p3_maxf(w->normal_impulse - w->normal_mass * (vn - w->bias + w->gamma * w->normal_impulse), 0.0f);
            p3__apply(g, c, w->rg, w->rc, p3_scale(w->n, total - w->normal_impulse));
            w->normal_impulse = total;
        }
        /* the bump stop */
        if (w->stop_bias >= 0.0f) {
            float vn = p3_dot(p3__relative_velocity(g, c, w->rg, w->rc), w->n);
            float target = use_bias ? w->stop_bias : 0.0f;
            float total = p3_maxf(w->stop_impulse - w->stop_mass * (vn - target), 0.0f);
            p3__apply(g, c, w->rg, w->rc, p3_scale(w->n, total - w->stop_impulse));
            w->stop_impulse = total;
        }
    }
}

void p3__vehicle_finish(p3_vehicle *v)
{
    float h = v->h, inv_h = h > 0.0f ? 1.0f / h : 0.0f;
    for (int i = 0; i < v->wheel_count; i++) {
        p3_wheel *w = &v->wheels[i];
        if (w->contact) {
            w->suspension_force = (w->normal_impulse + w->stop_impulse) * inv_h;
            w->longitudinal_force = w->longitudinal_impulse * inv_h;
            w->lateral_force = w->lateral_impulse * inv_h;
        }
        w->rotation += w->spin * h;
        const float tau = 6.28318531f;
        if (w->rotation > 3.14159265f || w->rotation < -3.14159265f)
            w->rotation -= tau * floorf((w->rotation + 3.14159265f) / tau);
    }
}
