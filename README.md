# P3DSR

**A small rigid body physics engine in C99** by [PapaiArt](https://github.com/Papaiart).

![A rain of spheres, boxes and capsules over a terrain mesh, a heavy ball breaking through a pyramid of boxes, a
ramp with four balls and a tower of planks](docs/images/hero.png)

*A rain of 40 bodies over a terrain mesh while a heavy ball goes through the pyramid, drawn by the
[R3DSR](https://github.com/Papaiart/r3dsr) software renderer at 480 x 270 (shown at 2x). With all 120 bodies, 25
joints and a car in the scene a physics step takes 0.77 ms on average on one core of a desktop CPU. Rendered by
`p3dsr_demo --readme` ([demo/main.c](demo/main.c)).*

P3DSR simulates spheres, capsules, boxes and cylinders that fall, roll, slide, stack and bounce, against each other and
against triangle meshes, joins them with ball, hinge, slider, fixed and distance joints, drives cars on ray
cast wheels, and hangs, drapes and blows about cloth: flags, capes, clothes and rags. It needs only the C standard library, keeps no global state, and the same scene stepped
the same way gives the same result bit for bit, on every platform: its sine, cosine and arctangent are its own,
not the C library's (build without contracted multiply-adds, as its CMakeLists.txt does). It draws nothing: read each body's position and orientation and
draw it with whatever renderer you use.

The [programmer's manual](docs/manual/p3dsr_manual.pdf) (PDF, 49 pages) explains every feature, with examples that
are compiled and run, and figures of scenes P3DSR simulated and R3DSR drew. It does not cover [cloth](#cloth) yet.

## Features

- Shapes: **sphere**, **capsule**, **box**, **cylinder** and **triangle mesh** (static or kinematic, with a
  bounding volume hierarchy; one-sided, so nothing gets stuck behind it); a shape may sit off the body's centre of
  mass, which keeps a car low on its wheels
- Contacts for every pair of sphere, capsule, box and cylinder, and for each of them against a mesh, in manifolds
  of up to 4 points: boxes stand flat on boxes and on triangles, capsules lie flat, cylinders stand on their ends
  and roll on their sides
- Collision layers and masks, and sensors: bodies that find what overlaps them and push nothing
- A sequential impulse solver with warm starting, a circular friction cone, restitution and rolling resistance
- Stable stacks: the push-out of overlapping bodies is taken back out of their velocities after it moved them
- Speculative contacts as far out as a body can move in one substep, so fast bodies do not go through thin walls
- Substeps, a sweep and prune broad phase, and islands that fall asleep and wake up together
- Joints: **ball**, **hinge**, **slider**, **fixed** and **distance** (rod, rope or spring), with limits, motors and
  friction, between two bodies or a body and the world
- Vehicles: ray cast wheels with a spring and damper, tyres that grip inside a friction circle and give sideways
  with their slip angle, wheels that spin with their own inertia, drive torque, brakes and steering
- Cloth: any triangle mesh that stretches a little and folds easily, held by bodies, points or an animated mesh, in
  the wind, on every shape and (if asked) on itself; it pushes dynamic bodies back and falls asleep at rest
- Static, kinematic and dynamic bodies; forces, impulses, ray casts (all layers or a mask's), and rotation locked
  about chosen axes (characters)
- A mesh takes positions with any stride and 16- or 32-bit indices, so a renderer's vertex array goes in as it is

| Contact points while the pyramid falls (red touching, yellow speculative) | Six seconds later: the bodies that sleep are darker |
|---|---|
| ![Boxes of a broken pyramid in the air, with their contact points marked](docs/images/contacts.png) | ![The whole scene from above, everything at rest](docs/images/sleep.png) |

## Getting started

The sources can be dropped into any project: add the six `.c` files and include `p3dsr.h`. Any C99 compiler
will do (on Linux and macOS link with `-lm`). CMake is there for convenience:

```bash
cmake -S . -B build
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
build/Release/p3dsr_demo.exe          # Windows only, see below
```

The demo is a Win32 program drawn with [R3DSR](https://github.com/Papaiart/r3dsr), its panels with
[UI3DSR](https://github.com/Papaiart/ui3dsr): CMake downloads both the first time it configures (fixed commits,
checked against their hashes), so the first configure needs the internet. To build it from copies you already
have, pass `-DFETCHCONTENT_SOURCE_DIR_R3DSR=path/to/r3dsr -DFETCHCONTENT_SOURCE_DIR_UI3DSR=path/to/ui3dsr`; to
leave the demo out, `-DP3DSR_BUILD_DEMO=OFF`.

As a git submodule of your project (the demo and the tests are left out, and nothing is downloaded):

```cmake
add_subdirectory(p3dsr)
target_link_libraries(my_game PRIVATE p3dsr::p3dsr)
```

| Files | What they are |
|---|---|
| `p3dsr.h` | The API: shapes, bodies, joints, vehicles, cloth, the world, contacts, ray casts |
| `p3dsr_math.h` | Vectors, quaternions and 3x3 matrices, all `static inline` |
| `p3dsr_world.c` | Bodies, the step (broad phase, solver, integration, sleeping) and ray casts |
| `p3dsr_collide.c` | The narrow phase: contact manifolds for every pair of shapes |
| `p3dsr_joint.c` | The joints: their velocity constraints and the position pass |
| `p3dsr_vehicle.c` | The vehicles: the wheels' rays, suspension, tyres, drive and brakes |
| `p3dsr_cloth.c` | Cloth: threads, folds, wind, contacts with bodies and with itself |
| `p3dsr_mesh.c` | Triangle meshes and their bounding volume hierarchy (`p3dsr_internal.h` is private to the engine) |
| `demo/main.c` | The Windows demo in the pictures, drawn with R3DSR |
| `tests/test_p3dsr.c` | The tests, run by `ctest` |

## Simulating

```c
p3_world_def wd = p3_world_def_default();          /* gravity -9.81 Y, 2 substeps, 8 + 3 iterations */
p3_world *world = p3_world_create(&wd);

p3_body_def bd = p3_body_def_default();            /* dynamic, density 1000, friction 0.6 */
bd.type = P3_STATIC;
bd.shape = p3_box(p3_v3(20, 0.5f, 20));            /* half extents */
bd.position = p3_v3(0, -0.5f, 0);
p3_world_create_body(world, &bd);

bd.type = P3_DYNAMIC;
bd.shape = p3_capsule(0.3f, 0.5f);                 /* radius, half the length of the core */
bd.position = p3_v3(0, 5, 0);
bd.orientation = p3_q_axis_angle(p3_v3(0, 0, 1), 1.0f);
p3_body *body = p3_world_create_body(world, &bd);

/* each frame, in fixed steps */
p3_world_step(world, 1.0f / 60.0f);
draw_capsule(body->position, body->orientation);
```

Units are metres, kilograms and seconds, Y is up, and the world is right-handed. A body's fields can be read at
any time; change them through `p3_body_set_transform`, `p3_body_set_velocity`, `p3_body_apply_force` and
`p3_body_apply_impulse`, which also wake it up. `p3_world_set_gravity` changes the gravity later on and wakes
every body to feel it.

## Shapes and bodies

| Shape | Made with | Notes |
|---|---|---|
| Sphere | `p3_sphere(radius)` | |
| Capsule | `p3_capsule(radius, half_height)` | The core segment runs along local Y, the caps add the radius at each end |
| Box | `p3_box(half_extents)` | |
| Cylinder | `p3_cylinder(radius, half_height)` | Its axis is local Y; flat ends to stand on, a round side to roll on |
| Mesh | `p3_mesh_shape(mesh)` | Static or kinematic bodies only; the mesh is shared and must outlive them |

| Body type | Moves | Pushed by contacts |
|---|---|---|
| `P3_STATIC` | Never | No |
| `P3_KINEMATIC` | By its velocity, which you set | No: it pushes dynamic bodies and carries them on top by friction |
| `P3_DYNAMIC` | By gravity, forces and contacts | Yes |

Mass and inertia come from the shape and `density`. Two bodies in contact use the geometric mean of their
frictions and the larger of their restitutions and rolling resistances. Bodies are kept in an array of
`max_bodies` made with the world, so a body's address stays the same until it is destroyed.

A body's position is its centre of mass, the point it turns about, and the shape is centred there unless
`shape.center` moves it. `p3_world_set_center_of_mass(world, body, com)` moves the centre of mass of a dynamic body
to `com`, given from the shape's centre in the shape's axes: the shape, its joints' anchors and its wheels stay where
they are, the mass and the moments stay as they were. `p3_body_shape_position` says where the shape is, for drawing
it. A tall box with its centre of mass near its bottom stands up again when it is tipped; a small car with its centre
low stays on its wheels.

## Layers and sensors

Every body is on a `layer` (bits, 1 by default) and has a `mask` of the layers it collides with (`P3_ALL_LAYERS`
by default); two bodies collide when each one's layer is in the other's mask. `p3_body_set_filter` changes them
later, and whatever rested on the body wakes up, in case it now falls through. `p3_world_raycast_mask` looks only at
the bodies on a layer its mask lets through: a camera that stops at walls but not at the player or the things on the
floor. A vehicle's wheels touch what its chassis collides with.

A `sensor` (in the body's definition, or `p3_body_set_sensor`) pushes nothing and nothing pushes it, and rays go
through it; it still finds what overlaps it, and `p3_world_manifolds` gives those as manifolds with `sensor` set: a
trap, an item to pick up, the edge of a room. A sensor looks at kinematic and awake dynamic bodies, so a body that
falls asleep in it drops out of its manifolds until it moves again.

## Locking rotation

`lock_rotation` stops a dynamic body from turning about the world axes it names (`P3_LOCK_ROTATION_X`, `_Y`,
`_Z`, or `P3_LOCK_ROTATION` for all three). Its angular velocity keeps no component along a locked axis, and
contacts, forces and impulses cannot give it one; moving is not affected. About the free axes it turns with the
moment of inertia it really has there, also when it is tilted. A character is a capsule that stays upright:

```c
p3_body_def bd = p3_body_def_default();
bd.shape = p3_capsule(0.4f, 0.5f);
bd.position = p3_v3(0, 0.9f, 0);
bd.friction = 0.0f;                                /* slides along walls instead of sticking to them */
bd.lock_rotation = P3_LOCK_ROTATION;               /* or _X | _Z to let it still turn about Y */
bd.can_sleep = 0;
p3_body *player = p3_world_create_body(world, &bd);

/* each step: walk where the input says, keep the fall */
p3_vec3 v = player->linear_velocity;
v.x = walk.x; v.z = walk.z;
p3_body_set_velocity(player, v, p3_v3_zero());
```

`p3_body_set_rotation_lock(body, 0)` frees it again, for a character that falls over when it is hit.

## Joints

| The wrecking ball: 8 capsules and a ball on ball joints, swung into the pyramid | Bodies dropped on a bridge of 12 planks on hinges |
|---|---|
| ![A heavy ball on a chain breaking into a pyramid of boxes](docs/images/wrecking.png) | ![A sagging bridge of planks between two posts with boxes and spheres on it](docs/images/bridge.png) |

A joint holds two bodies together, or a body to the world. It is made from where the bodies are now: the anchor
and the axis are given in world space, and the joint keeps the bodies as they were at that moment.

```c
p3_joint_def jd = p3_joint_def_default();
jd.type = P3_JOINT_HINGE;
jd.a = frame;                                      /* the parent; NULL joins b to the world */
jd.b = door;
jd.anchor = p3_v3(0.05f, 1.0f, 0.0f);              /* world space, at the bodies' present poses */
jd.axis = p3_v3(0, 1, 0);
jd.enable_limit = 1;
jd.lower = 0.0f;                                   /* radians, from the pose at creation */
jd.upper = 1.8f;
p3_joint *hinge = p3_world_create_joint(world, &jd);

float angle = p3_joint_value(hinge);               /* how far the door is open */
p3_joint_set_motor(hinge, 1, -1.0f, 50.0f);        /* close it at 1 rad/s, with at most 50 N m */
```

| Joint | Keeps | Limits, motor | Example |
|---|---|---|---|
| `P3_JOINT_BALL` | The anchor a single point on both bodies; turning is free | Friction: `enable_motor`, up to `max_motor_force` N m | Chain links, shoulders |
| `P3_JOINT_HINGE` | The anchor, and turning only about `axis` | Angle in radians; motor in rad/s and N m | Doors, wheels, elbows |
| `P3_JOINT_SLIDER` | No turning, moving only along `axis` | Travel in metres; motor in m/s and N | Pistons, drawers, lifts |
| `P3_JOINT_FIXED` | Everything: the two move as one | | Welding bodies into one shape |
| `P3_JOINT_DISTANCE` | `anchor` (on a) and `anchor_b` (on b) at `length` apart | A rope between `lower` and `upper`; `spring_hz` and `spring_damping` for a spring | Rods, ropes, suspension |

`a` is the parent and `b` the child: `p3_joint_value` (the hinge angle, the slider's travel or the distance), the
motor speed and the `force` and `torque` the joint put on its body in the last substep are all b's, relative to a.
A hinge's limits are angles within -π..π. A motor with speed 0 and a small `max_motor_force` is friction in the
joint. A spring's `spring_hz` is its frequency with the mass it moves, so a body hanging from one bounces at that
frequency whatever it weighs. Two bodies on a joint do not collide with each other unless `collide_connected` is
set. Bodies on joints sleep and wake up together, and destroying a body destroys its joints.

**How joints are solved.** Joints are velocity constraints in the same sequential impulse passes as the contacts,
warm started from the last step; the anchor point, the turning of a fixed joint or a slider and a hinge's two
alignment rows are each solved as one 3 x 3 or 2 x 2 block. Unlike contacts they get no Baumgarte bias: after the
bodies have moved, `joint_iterations` passes of non-linear Gauss-Seidel move and turn the bodies to take out what
is left of each error, without touching their velocities. A joint therefore never turns its error into speed,
and a 2800 kg ball swinging on a chain of 9 kg links (300 : 1) only opens its joints by about 4 cm instead of
throwing the chain around. Limits are speculative, like contacts: a joint may reach its limit in a substep and no further.

## Vehicles

![A red car with a grey cabin in the air over the end of a ramp, its wheels hanging down on their springs](docs/images/car.png)

*The demo's car at full throttle off the end of the ramp, its wheels hanging at the full length of their springs.*

A vehicle is a dynamic chassis body with wheels that are not bodies. Each wheel casts a ray down the chassis' up
axis from where its suspension is mounted; where the ray finds ground, a spring and damper push the chassis up and
the tyre grips the ground. The ground can be anything: a mesh, a box, a kinematic platform, or a dynamic body,
which gets the opposite push.

```c
p3_vehicle_def vd = p3_vehicle_def_default();      /* chassis-local up +Y, forward +Z (axles along +X) */
vd.chassis = chassis;                              /* a dynamic body, here a 1000 kg box */
vd.wheel_count = 4;
for (int i = 0; i < 4; i++)                        /* where each suspension is mounted, chassis-local */
    vd.wheels[i].position = p3_v3(i & 1 ? -0.8f : 0.8f, -0.2f, i < 2 ? 1.4f : -1.4f);
p3_vehicle *car = p3_world_create_vehicle(world, &vd);

/* before each step, from the input */
car->wheels[0].steering = car->wheels[1].steering = 0.4f * steer;  /* radians, positive turns left */
car->wheels[2].drive_torque = car->wheels[3].drive_torque = 800.0f * throttle;  /* N m, rear-wheel drive */
for (int i = 0; i < 4; i++) car->wheels[i].brake_torque = 3000.0f * brake;     /* the most the brake holds */

/* drawing a wheel modelled around its centre in chassis-local axes: steered and turned as it rolls */
p3_vehicle_wheel_transform(car, i, &position, &orientation);
float kmh = p3_vehicle_speed(car) * 3.6f;
```

| `p3_wheel_def` | Default | |
|---|---|---|
| `position` | | Chassis-local: the top of the wheel centre's travel |
| `radius`, `rest_length` | 0.4, 0.3 | The wheel, and how far its centre hangs below `position` with nothing under it |
| `stiffness`, `damping` | 30000, 2500 | The spring (N/m) and damper (N s/m): 8 cm of sag and about 1.7 Hz for 1000 kg on 4 wheels |
| `friction` | 1 | The tyre's, combined with the ground's like two bodies' frictions |
| `cornering_stiffness` | 12 | Sideways grip per radian of slip angle, per newton of load: full grip at about 5° |
| `inertia` | 1.6 | kg m² about the axle (a 20 kg disc) |

The settings can be changed on `car->wheels[i]` at any time, as can the inputs: `steering`, `drive_torque` and
`brake_torque`. A vehicle wakes up when its inputs change and stays awake while a wheel is driven. Each wheel
reports its `spin` (rad/s) and `rotation`, its `suspension_length`, whether it has `contact` and with which
`ground` body, `contact_point` and `contact_normal`, the `suspension_force`, the tyre's `longitudinal_force` and
`lateral_force`, and how fast it slips: `longitudinal_slip` (its surface faster than the ground: spinning) and
`lateral_slip` (sliding sideways). Destroying the chassis destroys the vehicle; a car whose ground is destroyed falls.

**How vehicles are solved.** Each substep every wheel casts its ray, then three rows between the chassis and the
ground at the contact point join the contacts and joints in the sequential impulse passes, warm started from the
last substep. The suspension is a soft constraint along the ground's normal (the implicit spring of
`stiffness` and `damping`, so a stiff spring under a light chassis cannot blow up) that only pushes, with a rigid
bump stop past the top of its travel. Along the wheel the tyre's surface moves at spin × radius, so that row takes
the wheel's spin too: drive torque spins the wheel, the ground's impulse slows it and pushes the car, a free wheel
is spun up by the ground, and a brake (a row on the spin, up to `brake_torque`) holds it. Across the wheel the row is
soft: the tyre pushes back in proportion to its slip angle, like a real one, which also keeps four wheels that do
not point exactly the same way from fighting each other. Both tyre rows together stay inside the friction circle of
friction × the suspension force, so a wheel driven too hard spins, one braked too hard locks and skids, and a car
cornering too fast slides.

## Cloth

![A red flag flying from a pole, a figure walking in a red cape, and a red sheet hanging over a ball](docs/images/cloth.png)

*A flag in gusts of wind, a cape on a wearer who walks in a circle, and a sheet that fell on a ball. Rendered by
`p3dsr_demo --cloth`.*

A cloth is a triangle mesh whose edges hold their length and whose folds give way. A cape:

```c
enum { COLUMNS = 14, ROWS = 22, VERTICES = (COLUMNS + 1) * (ROWS + 1), TRIANGLES = COLUMNS * ROWS * 2 };
p3_vec3 positions[VERTICES];
uint32_t indices[TRIANGLES * 3];
p3_cloth_grid(COLUMNS, ROWS, 0.7f, 1.1f, positions, indices);  /* flat, facing up; row 0 at -z */

p3_cloth_def cd = p3_cloth_def_default();
cd.positions = &positions[0].x;                    /* or a renderer's vertices, with a stride */
cd.vertex_count = VERTICES;
cd.indices = indices;
cd.triangle_count = TRIANGLES;
cd.position = p3_v3(0.0f, 1.0f, -0.25f);           /* behind the wearer, hanging down */
cd.orientation = p3_q_axis_angle(p3_v3(1, 0, 0), 1.5708f);
cd.density = 0.35f;
p3_cloth *cape = p3_world_create_cloth(world, &cd);
for (int i = 4; i <= 10; i++) p3_cloth_attach(cape, i, wearer);  /* the middle of row 0, at the shoulders */

/* each frame */
p3_cloth_set_wind(cape, p3_v3(3.0f, 0.0f, 1.0f));
p3_world_step(world, 1.0f / 60.0f);
p3_cloth_write(cape, &vertices[0].position.x, sizeof(r3_vertex), &vertices[0].normal.x, sizeof(r3_vertex));
```

| What holds it | With | For |
|---|---|---|
| A body | `p3_cloth_attach(cloth, vertex, body)`: where the vertex now is on the body | Capes, flags, a load on a cloth |
| The world | `p3_cloth_attach(cloth, vertex, NULL)` | Curtains, washing on a line |
| A point you move | `p3_cloth_set_target(cloth, vertex, point, max_distance)` | A hand that pulls it |
| An animated mesh | `p3_cloth_set_targets(cloth, positions, stride, max_distances)` | Clothes |

**Clothes** follow a skinned character. Before each step give the cloth the skinned positions of all its vertices, each
with the distance it may leave its own by: 0 at the collar and the belt, a centimetre or two where the cloth lies close,
more towards the hem. Put kinematic capsules on the limbs and move them with `p3_body_set_transform`, so the cloth
stays outside them. A wearer that jumps to another place takes the cloth along with `p3_cloth_teleport`; otherwise it is
dragged there. `p3_cloth_release` lets a vertex go: a cape torn off, a rag dropped.

| `p3_cloth_def` | Default | |
|---|---|---|
| `density` | 0.2 | kg/m²: silk 0.08, cotton 0.2, denim 0.4, leather 1 |
| `stretch_stiffness` | 5000 | N/m: the pull per metre of width that would double its length |
| `bend_stiffness` | 2e-5 | N m: silk 1e-6, cotton 2e-5, leather 1e-3 |
| `damping`, `viscosity` | 0.1, 0.05 | How soon it slows down as a whole, and stops swaying in itself |
| `drag`, `wind` | 1.2, 0 | How much it feels the air, and how fast the air moves (m/s) |
| `thickness`, `friction` | 0.01, 0.5 | How far it stays off what it lies on, and how it grips there |
| `self_distance` | 0 (off) | Keeps its vertices this far apart, about an edge's length, so folds do not go through each other |
| `substeps` | 4 | Per substep of the world: more stretch less, and carry more |
| `push_bodies` | 1 | 0: dynamic bodies move the cloth and do not feel it |

`gravity_scale`, `can_sleep`, `layer` and `mask` work as on a body. The settings can be changed on the `p3_cloth`
later, then call `p3_cloth_wake`. Vertices at exactly the same place are one particle, so a renderer's mesh does not
come apart along its texture's seams.

**How cloth is solved.** Extended position based dynamics (XPBD) in small steps: the cloth takes `substeps` steps in each
of the world's, and in each one goes over its constraints once, along the edges and back. An edge is a spring as stiff as
the cloth it stands for, a pair of triangles resists folding by the angle between them, and the stiffness is the
material's, not a matter of how many passes are made. The air pushes each triangle by its area and its speed through
the air. Vertices are kept outside spheres, capsules, boxes, cylinders and meshes with Coulomb friction, and the
impulses go back to dynamic bodies. A cloth sleeps by itself when it has come to rest, and wakes when a body
moves near it, its holder moves or the wind changes.

**What it costs.** An awake cloth of 961 vertices takes about 2.2 ms per 1/60 s step on one core of a desktop CPU, 3 ms with
`self_distance`; the time grows with the vertices and with `substeps`. A sleeping cloth costs next to nothing.

## Meshes

```c
/* straight out of an R3DSR mesh: positions every sizeof(r3_vertex) bytes, 16-bit indices */
p3_mesh *mesh = p3_mesh_create(&vertices[0].position.x, sizeof(r3_vertex), vertex_count,
                               indices, 2, triangle_count);
p3_body_def bd = p3_body_def_default();
bd.type = P3_STATIC;
bd.shape = p3_mesh_shape(mesh);
p3_world_create_body(world, &bd);
/* ... */
p3_mesh_destroy(mesh);                              /* after the bodies that use it */
```

The triangles are copied and sorted into a bounding volume hierarchy (median splits, up to 4 triangles a leaf).
Front faces are counter-clockwise, and a triangle only pushes towards its front: a body that ends up behind it is
let through instead of being shot out of the far side. Cloth stays on the side of a mesh it is on, so a thin plate
or a sheet with triangles both ways holds it from either side; a single layer of triangles still lets it through from
behind. Points shared by neighbouring triangles (the same contact
found on both sides of an edge) are kept once.

## How contacts are found

- **Sphere and capsule** are a core segment (a point, for a sphere) with a radius. Two of them touch where their
  cores come closest; two capsules side by side touch at both ends of their overlap.
- **A sphere or capsule against a box or a triangle**: the distance from a point of the core to a convex shape is
  a convex function along the core, so a golden-section search finds the closest points. A capsule's two ends are
  added as points of their own when they touch too, so it lies flat. A core already inside a box comes out along
  the axis of least penetration.
- **A cylinder against a sphere or a capsule** is the round shape against a convex one, as above.
- **A cylinder against a box, a triangle or a cylinder**: the separating axis test over the faces' normals, the
  cylinders' axes, the cross products of the axes and the edges, the directions from the axis to the vertices, and,
  when that finds no gap, the closest points between each edge and the cylinder (a rim against an edge). Along the
  axis it chooses, each side gives the part that faces the other: a face, a cylinder's cap (an octagon with a corner
  where it reaches furthest), its side line or one point of its rim, an edge or a vertex. The one with more points
  is clipped against the other, as below; a single point is the contact by itself.
- **A box against a box or a triangle**: the separating axis test over the face normals and the cross products of
  the edges. Faces are preferred over edges unless an edge is clearly better, so resting contacts do not flicker.
  The most anti-parallel face of the other shape is clipped against the side planes of the reference face, and
  more than 4 points are cut down to the 4 that span the largest area, the deepest first.
- Contacts are looked for `contact_margin` (2 cm) further out than touching, plus as far as the bodies can move in
  one substep. Such a speculative contact lets the bodies close the gap and no more, so a ball at 150 m/s stops on
  a 10 cm thick box.

`p3_world_manifolds` gives the contacts of the last step: the bodies, the normal (from the first body to the
second), the points, their depth and the impulses the solver found.

## The solver

Each substep integrates gravity and forces, finds the contacts, matches them to the last step's (by their
position on each body) and starts from the impulses found then, solves the velocities (`velocity_iterations`
passes, with the push-out bias), moves the bodies, and runs `relax_iterations` more passes without the bias. The
bias pushes overlapping bodies apart; the relax passes take that speed back out again, so a stack does not jitter
from its own corrections. Bounces happen above `restitution_threshold` (1 m/s) only.

| `p3_world_def` | Default | |
|---|---|---|
| `substeps` | 2 | Steps of `dt / substeps` per `p3_world_step` |
| `velocity_iterations`, `relax_iterations` | 8, 3 | Solver passes per substep |
| `joint_iterations` | 4 | Position passes per substep that take the joints' errors out |
| `max_bodies`, `max_joints`, `max_vehicles`, `max_cloths` | 1024, 1024, 16, 64 | Made with the world; their addresses stay the same |
| `contact_margin` | 0.02 | Speculative distance, metres |
| `baumgarte`, `linear_slop`, `max_correction_velocity` | 0.2, 0.005, 3 | Push-out: fraction per step, allowed overlap, top speed |
| `sleep_linear`, `sleep_angular`, `time_to_sleep` | 0.05, 0.08, 0.5 | Slower than this for this long and an island sleeps |

## Sleeping

Bodies in contact or on a joint form islands, and so do a car and the dynamic body its wheels stand on. An island falls asleep when every body in it has been slower than the sleep
thresholds for `time_to_sleep` seconds; a sleeping body costs nothing until something awake touches it, a moving
kinematic body carries it, or its support is destroyed, and then its whole island wakes up. `can_sleep = 0` keeps
a body (and its island) awake.

## Ray casts

```c
p3_raycast_hit hit;
if (p3_world_raycast(world, eye, direction, 100.0f, NULL, &hit))
    pick(hit.body, hit.point, hit.normal, hit.distance);   /* hit.triangle for a mesh */
```

Rays test the bodies' bounds first, then the shape: spheres, capsules (cylinder and caps), boxes and cylinders
exactly, meshes through their hierarchy. They go through sensors. `p3_body_raycast` tests a single body. The demo picks bodies up this way.

## Demo

`p3dsr_demo` is a Win32 program drawn with R3DSR: a 64 x 64 terrain mesh with hills, walls, a ramp, steps, a pyramid,
a tower of planks, capsules and a kinematic paddle sweeping through the middle, and joints: a wrecking ball on a
chain beside the pyramid (drag it back and let go), a bridge of planks on hinges and a windmill whose two welded
blades a hinge motor turns. A car with a cabin welded on stands in front of the ramp: it has four-wheel drive,
brakes that reverse once it has stopped, Ackermann steering that turns less at speed, and a handbrake on the rear
wheels. Beside the pyramid a flag flies in the wind, someone walks in a cape, and a sheet lies over a ball.

It opens with a tour of about a minute: a camera flies through the scene, and things happen in it. First the
car jumps off the ramp. Then come a rain of bodies, the wrecking ball through the pyramid, a heavy ball through the
tower, bodies on the bridge and on the windmill, and the cloths. It ends rising over the scene as it falls asleep. It has captions
and black bars, and is made to be recorded as a video. Any key or mouse button takes the scene over from where the
tour has got to; T plays it again.

| Key | Action |
|---|---|
| T | Play the tour again |
| Arrows, B | Drive the car, handbrake |
| F | Follow the car with the camera |
| Left mouse | Pick up and drag a body (the wheel moves it nearer or further) |
| Right mouse + W A S D, Q E | Fly (hold Shift to go faster) |
| Space | Shoot a heavy ball |
| 1 / 2 / 3 | Drop a sphere / box / capsule |
| 4 / 5 / 6 | A rain of 40 bodies / a pyramid / a cloth |
| R / P | Reset / pause |
| C / J / Z / H | Contact points / joint anchors / sleeping bodies darker / shadows |
| F1, Esc | Panel, quit |

`p3dsr_demo --capture` steps the scene without a window and writes the physics timings to `capture.txt`;
`p3dsr_demo --readme` renders the pictures above, and `p3dsr_demo --cloth` the one of the cloths.
`p3dsr_demo --frames [--fps N]` plays the tour without a window and saves it frame by frame, N a second (60 unless given), at 1280 x 720 to `frames\frame_<n>.bmp` next to the exe.
A video made from them is smooth however fast the computer is, for example with
`ffmpeg -framerate 60 -i frames/frame_%05d.bmp -pix_fmt yuv420p tour.mp4`. `--small` makes them 480 x 270.

## Tests

`ctest` runs one program of 73 tests; `p3dsr_tests cloth` runs those with "cloth" in their names, and
`p3dsr_tests 0/4` to `3/4` a quarter of them each, to run side by side. Where physics has a formula, the engine is held to it: a sphere rolls
down a mesh ramp at 5/7 g sin θ, a box slides at g (sin θ - μ cos θ) and stays put when μ > tan θ, a ball bounces
back to e² of its height, equal masses swap velocities in an elastic collision with the momentum kept, rolling
resistance stops a ball where it should. The others check resting heights on boxes and across the seams of a
mesh, a stack of 8 boxes that stands and sleeps, capsules across capsules and on boxes, a tilted box landing on a
face, 60 mixed bodies on a terrain mesh, bodies at 150 m/s against a thin box and a mesh, ray casts on every
shape, that rays and contacts number a mesh's triangles as its index array does, a body over more than 4096
triangles, sleeping and waking (also when a static shelf is moved away), that destroying a body keeps the other
bodies' contacts, a kinematic platform, that two runs of the same scene give the same bits, and that a
locked body does not turn: a capsule character stays upright against a wall and a push, a sphere that cannot roll
slides down a ramp at g (sin θ - μ cos θ), and a tilted body turns about its one free axis with the moment it has there.

The joints are held to formulas too: a ball on a ball joint swings with the period of a physical pendulum,
2π √(I / m g L), a door on a hinge turns at the rate its moment about the hinge gives an impulse, a hinge motor
holds a lever against gravity with 1.2 times the torque that takes and lets it drop with 0.8 times, and the
torque and force it reports are the lever's moment and weight, a box on a sloping slider moves at g sin θ, a ball
on a spring bounces at the spring's frequency about a sag of g / (2π f)², and ball joint friction slows a spinning
ball by torque / I. The others check hinge and slider limits and motors, a chain of 12 links swinging onto the
ground and falling asleep, two boxes welded into an L that land as one, a rope that is slack and then taut and a
rod that keeps its length, limits given the wrong way round, that bodies on a joint do not collide unless asked to, and that a chain sleeps and
wakes as one island and loses only the joints of a link that is destroyed.

So are the vehicles: a 1000 kg car bounces on its four springs at 2π √(m / 4k) and settles at its sag with the
springs carrying its weight, rear-wheel drive accelerates it at 2T / r / (m + 4I / r²) with every wheel rolling and
a free wheel taking I a / r² to spin up, locked wheels skid it to a stop in v² / (2μg), and on a 20° slope its
brakes hold it and, released, it rolls down at g sin θ / (1 + 4I / (m r²)). The others check wheelspin, that
Ackermann steering turns it at speed / R, that at 20 m/s no tyre turns it harder than its grip allows, a drive over
a bumpy terrain mesh, that it sleeps and wakes (with the platform it is parked on, too), and that it falls when
the platform is destroyed. Changing the gravity wakes a ball asleep on the ground, and it rises at the new g.

A test holds P3DSR's own sine, cosine and arctangent to the C library's, in double precision and rounded to
float: within one unit in the last place over 23 turns each way and every direction of a circle, exact at 0, π/2,
π/4 and π.

Cylinders: one lying on a mesh ramp rolls down at 2/3 g sin θ, standing and lying ones rest at their height and
sleep, a tall one tipped by 25° falls on its side, and they stack on cylinders, boxes and a mesh, with a sphere and a
capsule on them; rays hit their sides, ends and rims exactly. Layers and masks let bodies through the ground and
rays through it, a sphere asleep on the ground falls when its mask drops the ground, and a car's wheels stop
touching it. A sensor sees a ball while the ball falls through it, without changing its fall by a bit, and a box
asleep on a shelf falls through when the shelf becomes a sensor. A tall box tipped by 25° falls over, and stands up
again with its centre of mass moved near its bottom; moving the centre leaves the wheels and a joint's anchor where
they were.

Cloth is held to formulas where there are some: a sheet falls no faster than its weight and the air allow, a hanging
one stretches under its own weight as its stiffness says, a clamped strip bends down by w L⁴ / 8 D, and one on a slope
slides at g (sin θ - μ cos θ) or stays put. The others drape a sheet over each shape and a terrain until it sleeps, drop
one on plates and double-sided sheets of a mesh, 0 to 10 cm thick, from above at up to 40 m/s and from below, and check a ball in a hammock, a weight hung on a cloth, a cape on a moving wearer, a flag in the wind, the targets of a
skinned mesh, a sheet folded on itself, a folded rest shape, what wakes a cloth, welded seams, a cloth far from the
world's origin, and that two runs give the same bits.

## Limits

No mesh against mesh (meshes are static or kinematic), one shape per body (no compounds; moving the centre
of mass keeps the moments of inertia as they were), a cylinder's rim against an edge only as close as the
axes tried find it, joints only between
pairs of bodies (no motors on a ball joint, no cone or twist limits), and nothing continuous for fast rotation
beyond the speculative margin. A vehicle's wheels are rays: they touch the ground under their centres only, so
they go through walls and miss a kerb until it is under them; keep the chassis' shape around them.

Only a cloth's vertices collide, with bodies and with itself: a sharp corner, or anything thinner than its triangles,
can poke through between them, so make the triangles smaller than what they lie on. Cloths do not collide with each
other, do not tear, and rays go through them. A heavy load stretches a light cloth: give it more `density` or `substeps`. A
stiff cloth of small triangles needs more `substeps` too, or it bends more than its stiffness says.

## License

P3DSR is free for noncommercial use under the [PolyForm Noncommercial License 1.0.0](LICENSE): personal projects,
study, research, hobby and amateur work, and use by charities, schools, public research and government
institutions. Any commercial use, such as a game or app that is sold or earns money, the firmware of a device that
is sold, or paid work for a client, needs a commercial license: see [COMMERCIAL.md](COMMERCIAL.md).

With every copy you pass on, keep the copyright notice in the sources, and include the license (or its URL) and
this line:

```
Required Notice: Copyright (c) 2026 PapaiArt (https://github.com/Papaiart)
```

Earlier versions were released under the BSD 2-Clause License: everything up to and including commit `8704b4b`.
Copies received under that license keep it; everything after that commit is under the terms above.
