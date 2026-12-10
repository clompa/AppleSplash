#include "output.h"
#include "bullet_rigid_world.h"
#include <algorithm>
#include <cmath>
#include <chrono>
#include <iostream>
#include <stdexcept>

using namespace apple;
namespace {
void check(bool value, const char *message) {
    if (!value) throw std::runtime_error(message);
}
void near(double a, double b, const char *message) {
    check(std::abs(a-b) < 2e-8*std::max(1.0, std::abs(b)), message);
}
const Box2 tank{{0, 0}, {1, 1}};

/** A dry Bullet fixture isolates engine mechanics from all SPH operators. */
Config<2> dry_config() {
    Config<2> c;
    c.tank = tank;
    c.gravity = Vec2::Zero();
    c.spacing = 0.02;
    return c;
}
RigidBody2D body(BodyShape shape) {
    RigidBody2D b;
    b.id = "body";
    b.shape = shape;
    b.motion = BodyMotion::Dynamic;
    b.position = {0.5, 0.5};
    b.radius = 0.1;
    b.size = {0.3, 0.2};
    b.mass = 2;
    b.inertia = shape == BodyShape::Circle ? 0.5*b.mass*b.radius*b.radius :
                b.mass*b.size.squaredNorm()/12;
    return b;
}

/** Check ordinary impacts and actual manifold impulse bookkeeping. Contact
 * tolerance belongs to Bullet; do not require our retired analytic TOI values.
 */
void dry_impacts() {
    for (auto shape : {BodyShape::Circle, BodyShape::Rectangle}) {
        auto c = dry_config();
        auto b = body(shape);
        b.linear_velocity = {0, -2};
        BulletRigidWorld world(c, {RigidBody2D{}, b});
        RigidContactStats<2> contacts;
        for (int step = 0; step < 400; ++step) {
            RigidContactStats<2> current;
            const auto before = world.snapshot()[1];
            world.step(0.001, current);
            const auto after = world.snapshot()[1];
            near((b.mass*(after.linear_velocity-before.linear_velocity)-current.impulse).norm(),
                 0, "Bullet normal impulse matches velocity change");
            contacts.events.insert(contacts.events.end(), current.events.begin(), current.events.end());
        }
        const auto end = world.snapshot()[1];
        check(!contacts.events.empty(), "Bullet floor impact recorded");
        check(std::abs(end.position.y()-0.1) < 0.003, "body rests near physical floor");
        check(std::abs(end.linear_velocity.y()) < 0.01, "resting normal speed");
    }

    // A configured restitution must reach the object/wall pair unchanged by
    // Bullet's material-product convention. Zero friction preserves tangential speed.
    auto c = dry_config();
    c.rigid_contact.restitution = 0.5;
    auto b = body(BodyShape::Circle);
    b.linear_velocity = {0.1, -2};
    BulletRigidWorld bounce(c, {RigidBody2D{}, b});
    for (int step = 0; step < 300; ++step) {
        RigidContactStats<2> contacts;
        bounce.step(0.001, contacts);
    }
    check(std::abs(bounce.snapshot()[1].linear_velocity.y()-1) < 0.01, "configured restitution");
    check(std::abs(bounce.snapshot()[1].linear_velocity.x()-0.1) < 1e-5, "frictionless tangential motion");
}

/** An angled, gravity-loaded rectangle exercises persistent manifolds where a
 * cached point can separate. Only impulses actually solved may enter the ledger.
 */
void persistent_contact_ledger() {
    auto c = dry_config();
    c.gravity = {0, -9.81};
    auto b = body(BodyShape::Rectangle);
    b.position.y() = 0.15;
    b.angle = 0.2;
    b.angular_velocity = 0.8;
    BulletRigidWorld world(c, {RigidBody2D{}, b});
    for (int step = 0; step < 400; ++step) {
        const auto before = world.snapshot()[1];
        RigidContactStats<2> contact;
        world.step(0.001, contact);
        const auto after = world.snapshot()[1];
        near((b.mass*(after.linear_velocity-before.linear_velocity-0.001*c.gravity)-contact.impulse).norm(),
             0, "persistent contact ledger excludes unsolved cached impulses");
    }
}

/** Pure rotation needs solid substeps even with no center translation. */
void rotation_and_open_top() {
    auto c = dry_config();
    auto b = body(BodyShape::Rectangle);
    b.size = {0.4, 0.06};
    b.inertia = b.mass*b.size.squaredNorm()/12;
    b.position.y() = 0.12;
    b.angular_velocity = std::acos(-1.0)/0.1;
    BulletRigidWorld spinning(c, {RigidBody2D{}, b});
    RigidContactStats<2> contacts;
    spinning.step(0.1, contacts);
    check(contacts.substeps > 1, "rotation selects explicit substeps");
    check(!contacts.events.empty(), "rotating corner reaches floor");
    check(std::abs(spinning.snapshot()[1].angular_velocity-b.angular_velocity) > 0.1,
          "rotating contact changes spin");

    // Tank walls have finite height and outward thickness; the top stays open.
    b = body(BodyShape::Circle);
    b.position = {0.5, 1.3};
    b.linear_velocity = {-3, 0};
    BulletRigidWorld spill(c, {RigidBody2D{}, b});
    contacts = {};
    spill.step(0.3, contacts);
    check(contacts.events.empty(), "open top permits motion above rim");
    near(spill.snapshot()[1].position.x(), -0.4, "no infinite wall clamp");
}

/** Canonical settings round-trip; exhausted solid budgets fail explicitly. */
void configuration_and_limits() {
    auto c = dry_config();
    auto j = c.json();
    check(Config<2>::parse(j).json() == j, "Bullet contact configuration round trip");
    j["rigid_contact"]["max_substeps"] = 12;
    check(Config<2>::parse(j).rigid_contact.max_substeps == 12, "solid substep budget");
    bool rejected = false;
    auto obsolete = j;
    obsolete["rigid_contact"]["max_ccd_iterations"] = 12;
    try { Config<2>::parse(obsolete); } catch (const std::exception &) { rejected = true; }
    check(rejected, "obsolete rigid solver settings rejected");
    rejected = false;
    j["rigid_contact"]["collision_margin"] = 0.1;
    try { Config<2>::parse(j); } catch (const std::exception &) { rejected = true; }
    check(rejected, "oversized contact margin rejected");

    c.rigid_contact.max_substeps = 1;
    auto b = body(BodyShape::Circle);
    b.linear_velocity = {0, -2};
    BulletRigidWorld limited(c, {RigidBody2D{}, b});
    RigidContactStats<2> contacts;
    rejected = false;
    try { limited.step(0.4, contacts); } catch (const std::exception &) { rejected = true; }
    check(rejected && !contacts.step_completed, "solid substep cap is explicit failure");

    // Disabling rigid contact remains an experimental control; it leaves body
    // velocity unchanged and never creates a fabricated contact impulse.
    c.rigid_contact.max_substeps = 4096;
    c.rigid_contact.enabled = false;
    BulletRigidWorld free(c, {RigidBody2D{}, b});
    contacts = {};
    free.step(0.3, contacts);
    near(free.snapshot()[1].linear_velocity.y(), -2, "disabled contact preserves free velocity");
    check(contacts.events.empty(), "disabled contact has no pressure/contact double counting");
}

void contact_records_and_containment() {
    Config<2> c;
    c.tank = tank;
    c.block = {{0.05, 0.05}, {0.09, 0.09}};
    c.spacing = c.boundary_spacing = 0.02;
    c.support_radius = 0.08;
    c.duration = 0.35;
    c.initial_dt = c.max_dt = 0.001;
    c.frame_interval = 0.02;
    ObjectConfig<2> object;
    object.id = "drop";
    object.motion = BodyMotion::Dynamic;
    object.position = {0.7, 0.3};
    object.radius = 0.06;
    object.density = 1000;
    c.objects.push_back(object);
    Simulation<2> sim(c);
    const auto path = std::filesystem::temp_directory_path() /
        ("apple_contact_record_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::size_t expected_events = 0;
    {
        Recorder<2> recorder(path, sim);
        recorder.record(sim);
        while (!sim.finished()) {
            sim.step();
            expected_events += sim.stats().rigid_contact.events.size();
            recorder.record(sim);
        }
        check(recorder.finish(sim).at("rigid_contact_events") == expected_events, "contact summary total");
    }

    // Coarse fluid-frame cadence must NOT discard impacts. Event times/points in
    // companion frames span the whole interval since the previous saved frame.
    std::ifstream index(path / "frames.csv");
    std::string line;
    std::getline(index, line);
    std::size_t replay_events = 0;
    double previous_time = 0;
    while (std::getline(index, line)) {
        const auto comma = line.find(',');
        const double time = std::stod(line.substr(0, comma));
        const auto frame = read_frame<2>(path / line.substr(comma+1), time);
        for (const auto &event : frame.contacts) {
            check(event.time >= previous_time-1e-12 && event.time <= time+1e-12, "replay contact timing");
            near(event.impulse.dot(event.normal), event.impulse.norm(), "recorded normal impulse");
        }
        replay_events += frame.contacts.size();
        previous_time = time;
    }
    check(replay_events == expected_events && expected_events > 0, "all contact events survive replay");

    // The external tank receives the opposite impulse and world angular impulse.
    std::ifstream contacts(path / "rigid_contacts.jsonl");
    std::size_t records = 0, event_count = 0;
    while (std::getline(contacts, line)) {
        const auto row = Json::parse(line);
        for (const auto &event : row.at("events")) {
            const Vec2 body_j(event.at("body_impulse").at(0).get<double>(), event.at("body_impulse").at(1).get<double>());
            const Vec2 tank_j(event.at("tank_impulse").at(0).get<double>(), event.at("tank_impulse").at(1).get<double>());
            const Vec2 origin(event.at("body_origin").at(0).get<double>(), event.at("body_origin").at(1).get<double>());
            near((body_j+tank_j).norm(), 0, "opposite recorded tank impulse");
            near(event.at("body_spin_impulse").get<double>()+cross2(origin, body_j)+
                 event.at("tank_angular_impulse").get<double>(), 0, "recorded angular reaction");
            ++event_count;
        }
        ++records;
    }
    check(records == sim.step_count()+1 && event_count == expected_events, "per-step contact record cadence");
    std::filesystem::remove_all(path);

    // Diagnostic geometry detects an inside center without moving it. This is
    // intentionally NOT a new fluid-object constraint or a particle deletion.
    c.objects[0].motion = BodyMotion::Static;
    Simulation<2> observed(c);
    observed.particles().position[0] = object.position;
    observed.refresh_geometry();
    const auto before = observed.particles().position;
    const auto values = diagnostics(observed, 0);
    check(values.at("fluid_object_inside_count").get<int>() > 0, "physical inside count");
    near(values.at("fluid_object_penetration_max"), object.radius, "physical inside depth");
    check(before == observed.particles().position, "containment measurement does not project fluid");
}
} // namespace

int main() {
    try {
        dry_impacts();
        persistent_contact_ledger();
        rotation_and_open_top();
        configuration_and_limits();
        contact_records_and_containment();
        std::cout << "Bullet planar contacts, impulse bookkeeping, configuration and replay passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
