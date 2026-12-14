/*
 * P3DSR - a small rigid body physics engine in C99.
 * Copyright (c) 2026 PapaiArt. SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0 OR LicenseRef-PapaiArt-Commercial (see LICENSE, COMMERCIAL.md)
 *
 *   - shapes: sphere, capsule, box (oriented), cylinder and triangle mesh (static or kinematic, with a BVH); a
 *     shape may sit off the body's centre of mass
 *   - collision: every pair of sphere / capsule / box / cylinder, and each of them against a mesh; contact manifolds
 *     of up to 4 points (box-box and box-triangle by SAT and face clipping, the cylinder by SAT and its cap, side
 *     or rim), speculative contacts against tunnelling
 *   - collision layers and masks, and sensors: bodies that find what overlaps them and push nothing
 *   - solver: sequential impulses with warm starting, Coulomb friction (circular cone), restitution, Baumgarte
 *     position correction, substeps
 *   - joints: ball, hinge, slider, fixed and distance (rod, rope, spring), with limits, motors and friction
 *   - vehicles: ray cast wheels with suspension, tyre grip (a friction circle), drive, brakes and steering
 *   - sweep and prune broadphase, islands that fall asleep and wake up together
 *   - ray casts against the whole world, or the layers a mask lets through
 *
 * Conventions: right-handed, Y up, SI units (metres, kilograms, seconds). A capsule's and a cylinder's axis is
 * their local Y.
 *
 *   p3_world_def wd = p3_world_def_default();
 *   p3_world *world = p3_world_create(&wd);
 *   p3_body_def bd = p3_body_def_default();
 *   bd.type = P3_STATIC; bd.shape = p3_box(p3_v3(20, 0.5f, 20)); bd.position = p3_v3(0, -0.5f, 0);
 *   p3_world_create_body(world, &bd);
 *   bd.type = P3_DYNAMIC; bd.shape = p3_sphere(0.5f); bd.position = p3_v3(0, 5, 0);
 *   p3_body *ball = p3_world_create_body(world, &bd);
 *   for (;;) p3_world_step(world, 1.0f / 60.0f);   then read ball->position, ball->orientation
 */
#ifndef P3DSR_H
#define P3DSR_H

#include "p3dsr_math.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define P3_MAX_MANIFOLD_POINTS 4

/* ---- triangle meshes -------------------------------------------------------------------------------------- */

typedef struct p3_mesh p3_mesh;

/*
 * Copies the triangles and builds a bounding volume hierarchy over them. positions: 3 floats per vertex, stride
 * bytes apart (0 = tightly packed), so an r3_vertex array can be passed as it is. index_size: 2 (uint16_t) or 4
 * (uint32_t). Front faces are counter-clockwise; a mesh only collides from its front side, so other shapes cannot
 * get stuck inside it from behind. An index past the last vertex is taken as vertex 0. Contacts and ray hits
 * number the triangles as the indices do, the first triangle 0. Returns NULL when out of memory.
 */
p3_mesh *p3_mesh_create(const float *positions, int stride, int vertex_count, const void *indices, int index_size,
                        int triangle_count);
void p3_mesh_destroy(p3_mesh *mesh);
int p3_mesh_triangle_count(const p3_mesh *mesh);

/* ---- shapes ----------------------------------------------------------------------------------------------- */

typedef enum { P3_SHAPE_SPHERE, P3_SHAPE_CAPSULE, P3_SHAPE_BOX, P3_SHAPE_CYLINDER, P3_SHAPE_MESH } p3_shape_type;

/*
 * A shape is centred on its body's position, which is the body's centre of mass, unless center moves it: then the
 * shape's centre is at center in the body's frame (p3_world_set_center_of_mass sets it on a body that exists).
 */
typedef struct {
    p3_shape_type type;
    float radius;          /* sphere, capsule, cylinder */
    float half_height;     /* capsule: half the length of its core segment, along local Y (caps not included);
                              cylinder: half its height, along local Y */
    p3_vec3 half_extents;  /* box */
    const p3_mesh *mesh;   /* mesh: shared, must outlive the bodies that use it */
    p3_vec3 center;        /* where the shape's centre is in the body's frame; 0 for the centre of mass */
} p3_shape;

p3_shape p3_sphere(float radius);
p3_shape p3_capsule(float radius, float half_height);
p3_shape p3_box(p3_vec3 half_extents);
p3_shape p3_cylinder(float radius, float half_height); /* flat ends: stands on them, rolls on its side */
p3_shape p3_mesh_shape(const p3_mesh *mesh);

/* ---- bodies ----------------------------------------------------------------------------------------------- */

typedef enum {
    P3_STATIC,    /* never moves */
    P3_KINEMATIC, /* moved by its velocity, pushes dynamic bodies, nothing pushes it */
    P3_DYNAMIC    /* moved by forces and contacts; cannot have a mesh shape */
} p3_body_type;

/*
 * The world axes a dynamic body may not turn about, ORed together: its angular velocity keeps no component along
 * them and nothing (contacts, forces, impulses) can give it one. P3_LOCK_ROTATION_X | P3_LOCK_ROTATION_Z keeps a
 * standing capsule upright while it can still turn about Y (a character); P3_LOCK_ROTATION stops all turning.
 * Moving is not affected.
 */
enum {
    P3_LOCK_ROTATION_X = 1,
    P3_LOCK_ROTATION_Y = 2,
    P3_LOCK_ROTATION_Z = 4,
    P3_LOCK_ROTATION = 7
};

/*
 * Collision filtering: two bodies collide when each one's layer is in the other's mask,
 * (a->layer & b->mask) && (b->layer & a->mask). By default every body is on layer 1 and its mask lets every layer
 * through. A sensor finds the bodies it overlaps, as manifolds with sensor set in p3_world_manifolds, but pushes
 * nothing and nothing pushes it; it is not hit by p3_world_raycast. A sensor and a body that sleeps are not compared,
 * so a body that falls asleep in a sensor drops out of its manifolds until it moves again.
 */
#define P3_ALL_LAYERS 0xFFFFFFFFu

typedef struct {
    p3_body_type type;
    p3_shape shape;
    p3_vec3 position;           /* the centre of mass (the shape's centre unless shape.center moves it) */
    p3_quat orientation;
    p3_vec3 linear_velocity, angular_velocity;
    float density;              /* kg / m^3; mass = density * volume */
    float friction, restitution;
    float linear_damping, angular_damping; /* fraction of the velocity lost per second */
    float rolling_resistance;   /* spheres and capsules: a torque of this * radius * contact force stops rolling */
    float gravity_scale;
    int lock_rotation;          /* P3_LOCK_ROTATION_* flags, dynamic bodies */
    int can_sleep;
    uint32_t layer, mask;       /* default 1 and P3_ALL_LAYERS */
    int sensor;
    void *user;
} p3_body_def;

p3_body_def p3_body_def_default(void);

typedef struct p3_body {
    /* read freely; change through the functions below so the body wakes up */
    p3_body_type type;
    p3_shape shape;
    p3_vec3 position;           /* the centre of mass */
    p3_quat orientation;
    p3_vec3 linear_velocity, angular_velocity;
    float mass, inv_mass;
    p3_vec3 inertia_local;      /* principal moments */
    p3_vec3 inv_inertia_local;
    p3_mat3 inv_inertia_world;  /* with the locked axes taken out */
    int lock_rotation;
    float friction, restitution, linear_damping, angular_damping, rolling_resistance, gravity_scale;
    p3_vec3 force, torque;     /* accumulated by p3_body_apply_force, cleared every step */
    p3_vec3 aabb_min, aabb_max; /* world bounds, updated every step */
    int awake, can_sleep;
    float sleep_time;
    uint32_t layer, mask;       /* change through p3_body_set_filter */
    int sensor;                 /* change through p3_body_set_sensor */
    void *user;
    /* internal */
    int index, in_use, island;
    int joint_list;             /* the first of its joints, -1 for none */
    float speculative;          /* how far it can move in one substep: contacts are looked for that far out */
    int moved;                  /* static or kinematic, moved by p3_body_set_transform since the last step */
    p3_vec3 moved_min, moved_max; /* the bounds it covered, where it was and where it is */
} p3_body;

void p3_body_wake(p3_body *body);
void p3_body_set_transform(p3_body *body, p3_vec3 position, p3_quat orientation);
void p3_body_set_velocity(p3_body *body, p3_vec3 linear, p3_vec3 angular);
void p3_body_set_rotation_lock(p3_body *body, int lock_rotation); /* P3_LOCK_ROTATION_* flags, 0 frees it */
void p3_body_apply_force(p3_body *body, p3_vec3 force, p3_vec3 world_point);
void p3_body_apply_impulse(p3_body *body, p3_vec3 impulse, p3_vec3 world_point);
p3_vec3 p3_body_point_velocity(const p3_body *body, p3_vec3 world_point);
p3_vec3 p3_body_to_world(const p3_body *body, p3_vec3 local_point);
p3_vec3 p3_body_to_local(const p3_body *body, p3_vec3 world_point);
/* where the shape's centre is in the world (the position, unless shape.center moves it) */
p3_vec3 p3_body_shape_position(const p3_body *body);
/* the body's layer and mask (see P3_ALL_LAYERS); what rested on it wakes up, in case it now falls through */
void p3_body_set_filter(p3_body *body, uint32_t layer, uint32_t mask);
/* 1 makes it a sensor, 0 an ordinary body again; wakes it and what rested on it */
void p3_body_set_sensor(p3_body *body, int sensor);

/* ---- contacts --------------------------------------------------------------------------------------------- */

typedef struct {
    p3_vec3 point;             /* world, halfway between the surfaces */
    p3_vec3 local_a, local_b;  /* point in each body's frame (for matching against the last step) */
    float depth;               /* > 0 overlapping, < 0 a speculative contact that is still apart */
    float normal_impulse, tangent_impulse[2];
    /* solver data */
    p3_vec3 ra, rb;
    float normal_mass, tangent_mass[2], bias, restitution_bias;
} p3_contact;

typedef struct {
    p3_body *a, *b;
    int sub;                   /* a mesh's triangle, numbered as in p3_mesh_create's indices; otherwise 0 */
    int sensor;                /* one of the two is a sensor: they overlap (some point has depth >= 0), nothing is solved */
    p3_vec3 normal;            /* from a to b */
    p3_vec3 tangent[2];
    float friction, restitution;
    float rolling_resistance, rolling_radius;
    p3_vec3 rolling_impulse;
    int count;
    p3_contact points[P3_MAX_MANIFOLD_POINTS];
} p3_manifold;

/* ---- joints ----------------------------------------------------------------------------------------------- */

typedef enum {
    P3_JOINT_BALL,     /* the anchor stays one point on both bodies, turning is free: a chain link, a shoulder */
    P3_JOINT_HINGE,    /* a ball joint that turns only about the axis: a door, a wheel, an elbow */
    P3_JOINT_SLIDER,   /* no turning, moving only along the axis: a piston, a drawer, a lift */
    P3_JOINT_FIXED,    /* no moving and no turning: the two bodies move as one */
    P3_JOINT_DISTANCE  /* anchor and anchor_b keep their distance: a rod, a rope (with limits) or a spring */
} p3_joint_type;

/*
 * Everything is given in world space at the bodies' present poses; the joint keeps them as they are now (a hinge
 * angle and a slider's travel are 0 at creation). a is the parent and b the child: angles, travel, motors and the
 * reported force are b's, relative to a. a may be NULL, which joins b to the world.
 *   hinge:    limits are angles in radians, within -pi..pi; the motor turns b about the axis at motor_speed rad/s
 *             relative to a, with at most max_motor_force N m (positive: right-handed about the axis)
 *   slider:   limits are travel in metres along the axis; the motor moves b at motor_speed m/s, at most
 *             max_motor_force N
 *   distance: a rigid rod of length; with spring_hz > 0 a spring towards length instead; with enable_limit and no
 *             spring a rope, free between lower and upper (a spring can have limits too)
 *   ball:     no limits (enable_limit is ignored); enable_motor makes friction: it resists turning in any
 *             direction with up to max_motor_force N m (motor_speed is not used)
 * A motor with motor_speed 0 and a small max_motor_force is friction in the joint.
 */
typedef struct {
    p3_joint_type type;
    p3_body *a, *b;             /* a may be NULL: b is joined to the world */
    p3_vec3 anchor;             /* where they are joined (distance: the end on a) */
    p3_vec3 anchor_b;           /* distance: the end on b */
    p3_vec3 axis;               /* hinge: the axis it turns about; slider: the direction it moves along */
    int enable_limit;
    float lower, upper;         /* hinge: radians, slider: metres, distance: shortest and longest length */
    int enable_motor;
    float motor_speed, max_motor_force;
    float length;               /* distance: rest length, 0 = the distance between the anchors at creation */
    float spring_hz, spring_damping; /* distance: frequency (0 = rigid) and damping ratio (1 = critical) */
    int collide_connected;      /* 0: the two bodies do not collide with each other */
    void *user;
} p3_joint_def;

p3_joint_def p3_joint_def_default(void);

typedef struct p3_joint {
    /* read freely; change through the functions below so the bodies wake up */
    p3_joint_type type;
    p3_body *a, *b;             /* a is NULL for the world */
    p3_vec3 local_anchor_a, local_anchor_b;
    p3_vec3 local_axis_a, local_axis_b;
    p3_quat reference;          /* b's orientation in a's frame at creation */
    int enable_limit;
    float lower, upper;
    int enable_motor;
    float motor_speed, max_motor_force;
    float length, spring_hz, spring_damping;
    int collide_connected;
    p3_vec3 force, torque;      /* what the joint did to b in the last substep (a got the opposite): N, N m */
    void *user;
    /* internal */
    int index, in_use, next_a, next_b;
    p3_vec3 ra, rb, d, axis, perp[2];
    p3_mat3 point_mass, angular_mass;
    float perp_mass[3], axial_mass, spring_bias, spring_gamma, value, inv_h;
    p3_vec3 point_impulse, angular_impulse;
    float perp_impulse[2], axial_impulse, motor_impulse, lower_impulse, upper_impulse;
} p3_joint;

/* hinge: the angle b has turned about the axis since creation (-pi..pi); slider: how far it moved along the axis;
   distance: the distance between the anchors. 0 for other joints. */
float p3_joint_value(const p3_joint *joint);
void p3_joint_wake(p3_joint *joint);
void p3_joint_set_limit(p3_joint *joint, int enable, float lower, float upper);
void p3_joint_set_motor(p3_joint *joint, int enable, float speed, float max_force);
void p3_joint_set_spring(p3_joint *joint, float hz, float damping, float length); /* length <= 0 keeps it */

/* ---- vehicles --------------------------------------------------------------------------------------------- */

#define P3_MAX_WHEELS 8

/*
 * A vehicle is a dynamic chassis body with wheels that are not bodies: each wheel casts a ray down the chassis' up
 * axis from where its suspension is mounted, and where the ray finds ground it pushes the chassis up with a spring
 * and damper and grips the ground with its tyre. A tyre's grip is a friction circle: the ground's force on it along
 * the wheel (driving and braking) and across it (cornering) together are at most friction * the suspension force,
 * so a wheel driven too hard spins, one braked too hard locks and skids, and a car cornering too fast slides. Below
 * that a tyre gives sideways like a real one: it pushes back in proportion to its slip angle (the angle between
 * where it points and where it goes), so cars understeer or oversteer by how their grip is spread. Every wheel
 * spins with its own inertia: drive_torque turns it, brake_torque holds it, the ground turns it as it rolls.
 * The wheels touch the ground only: they go through walls (the chassis does not), so keep the chassis' shape around
 * them. The wheels touch what the chassis collides with (its layer and mask), never a sensor. Set the inputs on its
 * wheels at any time: a vehicle wakes up when they change, and stays awake while a
 * wheel is driven.
 *
 * Chassis-local axes: up (default +Y) and forward (default +Z); the axles run along up x forward (+X, the left).
 * Positive steering turns the car left (right-handed about up), positive drive_torque drives it forward.
 */
typedef struct {
    p3_vec3 position;           /* chassis-local: where the suspension is mounted, the top of the wheel centre's travel */
    float radius;
    float rest_length;          /* how far the wheel centre hangs below position with nothing pushing it up, metres */
    float stiffness;            /* suspension spring, N/m */
    float damping;              /* suspension damper, N s/m */
    float friction;             /* the tyre's; combined with the ground's friction like two bodies' are */
    float cornering_stiffness;  /* sideways force per radian of slip angle, per newton of load; 0: no give at all */
    float inertia;              /* kg m^2 about the axle */
} p3_wheel_def;

p3_wheel_def p3_wheel_def_default(void); /* radius 0.4, rest_length 0.3, for a car of about 1000 kg on 4 wheels */

typedef struct {
    p3_body *chassis;           /* dynamic */
    p3_vec3 up, forward;        /* chassis-local */
    int wheel_count;            /* 1 .. P3_MAX_WHEELS */
    p3_wheel_def wheels[P3_MAX_WHEELS];
    void *user;
} p3_vehicle_def;

p3_vehicle_def p3_vehicle_def_default(void);

typedef struct {
    /* settings, change freely */
    p3_vec3 position;
    float radius, rest_length, stiffness, damping, friction, cornering_stiffness, inertia;
    /* input, change freely */
    float steering;             /* radians */
    float drive_torque;         /* N m on the wheel, positive drives forward */
    float brake_torque;         /* N m: the most the brake can hold the wheel with */
    /* read */
    float spin;                 /* rad/s about the axle, positive rolling forward */
    float rotation;             /* radians the wheel has turned (-pi..pi), for drawing it */
    float suspension_length;    /* from position to the wheel centre along -up: rest_length in the air */
    int contact;                /* 1 when it is on the ground; ground and the four below are only set then */
    p3_body *ground;
    p3_vec3 contact_point, contact_normal;
    float suspension_force;     /* N, last substep */
    float longitudinal_force, lateral_force; /* the tyre's grip, N: along the wheel (+ forward) and across it (+ left) */
    float longitudinal_slip;    /* m/s: how much faster the tyre's surface moves than the ground under it (+ spinning) */
    float lateral_slip;         /* m/s: how fast it slides across (+ left) */
    /* internal */
    p3_vec3 rg, rc, n, f, s;
    float normal_mass, longitudinal_mass, lateral_mass, lateral_gamma, gamma, bias, stop_mass, stop_bias;
    float normal_impulse, stop_impulse, longitudinal_impulse, lateral_impulse, brake_impulse;
    float last_input[3];        /* steering, drive and brake as the last substep saw them */
} p3_wheel;

typedef struct p3_vehicle {
    p3_body *chassis;
    p3_vec3 up, forward;        /* chassis-local, unit length and perpendicular */
    int wheel_count;
    p3_wheel wheels[P3_MAX_WHEELS];
    void *user;
    /* internal */
    int index, in_use;
    float h;                    /* the substep being solved */
} p3_vehicle;

/* how fast the chassis moves along its forward axis, m/s */
float p3_vehicle_speed(const p3_vehicle *vehicle);
/* where a wheel is and how it is turned (steering, then its rotation about the axle), for drawing a wheel modelled
   in chassis-local axes around its centre */
void p3_vehicle_wheel_transform(const p3_vehicle *vehicle, int wheel, p3_vec3 *position, p3_quat *orientation);

/* ---- world ------------------------------------------------------------------------------------------------ */

typedef struct {
    p3_vec3 gravity;
    int max_bodies;
    int max_joints;
    int max_vehicles;
    int substeps;               /* each p3_world_step runs this many steps of dt / substeps */
    int velocity_iterations;
    int relax_iterations;       /* after the positions move: take the push-out velocity back out of the bodies */
    int joint_iterations;       /* after the positions move: passes that correct the joints' errors in them */
    float contact_margin;       /* contacts start this far apart (speculative), metres */
    float baumgarte, linear_slop, max_correction_velocity;
    float restitution_threshold; /* slower impacts than this (m/s) do not bounce */
    float sleep_linear, sleep_angular, time_to_sleep;
} p3_world_def;

p3_world_def p3_world_def_default(void);

typedef struct p3_world p3_world;

typedef struct {
    p3_body *body;
    p3_vec3 point, normal;
    float distance;
    int triangle;              /* mesh hits: numbered as in p3_mesh_create's indices; otherwise -1 */
} p3_raycast_hit;

typedef struct {
    int bodies, awake_bodies, pairs, manifolds, contacts, joints, vehicles;
    double step_ms;
} p3_world_stats;

p3_world *p3_world_create(const p3_world_def *def);
void p3_world_destroy(p3_world *world);
/* NULL when the world is full or the definition is invalid (a dynamic mesh, a shape with no size) */
p3_body *p3_world_create_body(p3_world *world, const p3_body_def *def);
void p3_world_destroy_body(p3_world *world, p3_body *body);
void p3_world_clear(p3_world *world); /* destroys every body and joint */
void p3_world_step(p3_world *world, float dt);

/* NULL when the world has max_joints already or the definition is invalid (no dynamic body, a == b, no axis for
   a hinge or a slider). lower and upper may come in either order, as with p3_joint_set_limit. Destroying a body
   destroys its joints. */
p3_joint *p3_world_create_joint(p3_world *world, const p3_joint_def *def);
void p3_world_destroy_joint(p3_world *world, p3_joint *joint);

/* NULL when the world has max_vehicles already or the definition is invalid (no dynamic chassis, no wheels or more
   than P3_MAX_WHEELS, a wheel with no radius, up and forward parallel). Destroying the chassis destroys it. */
p3_vehicle *p3_world_create_vehicle(p3_world *world, const p3_vehicle_def *def);
void p3_world_destroy_vehicle(p3_world *world, p3_vehicle *vehicle);

/* bodies (joints, vehicles) by slot, with gaps where they were destroyed (NULL); a new one takes the first free
   slot, so the order is the creation order only while nothing has been destroyed */
int p3_world_body_capacity(const p3_world *world);
p3_body *p3_world_body(p3_world *world, int index);
int p3_world_joint_capacity(const p3_world *world);
p3_joint *p3_world_joint(p3_world *world, int index);
int p3_world_vehicle_capacity(const p3_world *world);
p3_vehicle *p3_world_vehicle(p3_world *world, int index);

/* the contacts of the last step, and the sensors' overlaps; none between two bodies that sleep.
   p3_world_destroy_body drops those of the body it destroys. */
const p3_manifold *p3_world_manifolds(const p3_world *world, int *count);
p3_world_stats p3_world_get_stats(const p3_world *world);
/* The gravity of the world's definition, changed for the steps to come; every body is woken to feel it. */
void p3_world_set_gravity(p3_world *world, p3_vec3 gravity);
p3_vec3 p3_world_gravity(const p3_world *world);

/*
 * Moves a dynamic body's centre of mass, the point it turns about, to com: given in the shape's frame, from the
 * shape's centre (0, 0, 0 puts it back there). The shape, the joints' anchors and the wheels stay where they are on
 * the body; its position moves to the new centre of mass and shape.center becomes -com. The mass and the moments of
 * inertia stay as they are (now about the new centre). Low in a car, it keeps the car on its wheels.
 */
void p3_world_set_center_of_mass(p3_world *world, p3_body *body, p3_vec3 com);

/* The closest hit along origin + direction * t, 0 <= t <= max_distance (direction need not be unit length; the
   distance is in units of its length), on any body that is not a sensor and is on some layer. ignore may be NULL.
   Returns 1 on a hit. */
int p3_world_raycast(p3_world *world, p3_vec3 origin, p3_vec3 direction, float max_distance, const p3_body *ignore,
                     p3_raycast_hit *hit);
/* the same, against the bodies on a layer the mask lets through ((body->layer & mask) != 0); the bodies' own masks
   do not matter */
int p3_world_raycast_mask(p3_world *world, p3_vec3 origin, p3_vec3 direction, float max_distance, const p3_body *ignore,
                          uint32_t mask, p3_raycast_hit *hit);
/* the same against one body */
int p3_body_raycast(const p3_body *body, p3_vec3 origin, p3_vec3 direction, float max_distance, p3_raycast_hit *hit);

#ifdef __cplusplus
}
#endif

#endif
