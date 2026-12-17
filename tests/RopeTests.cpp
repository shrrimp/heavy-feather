#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

#include <doctest/doctest.h>

#include "Builders.hpp"
#include "hf/World.hpp"
#include "host/Host.hpp"
#include "world/Routes.hpp"
#include "world/TestHooks.hpp"
#include "world/WorldImpl.hpp"

using namespace hf;
using namespace build;

namespace {

    constexpr double kG = 9.81;
    constexpr double kPi = std::numbers::pi;
    const Vec3 kZ{0, 0, 1};

    WorldSettings weightless() {
        WorldSettings s;
        s.gravity = Vec3{};
        return s;
    }

    BodyId ball(World &w, const Vec3 &at, double mass, double radius = 0.1) {
        BodyDesc d;
        d.position = at;
        d.mass = mass;
        d.inertia = Mat3(0.4 * mass * radius * radius);
        return w.addBody(d);
    }

    BodyId box(World &w, const Vec3 &at, double mass, const Vec3 &half) {
        BodyDesc d;
        d.position = at;
        d.mass = mass;
        d.inertia = boxInertia(mass, half);
        return w.addBody(d);
    }

    // A route point on a body, at a world point where the body is now.
    RopePoint on(World &w, BodyId b, const Vec3 &at) {
        RopePoint p;
        p.body = b;
        p.position = conjugate(w.orientation(b)) * (at - w.position(b));
        return p;
    }

    RopePoint fixedAt(const Vec3 &at) {
        RopePoint p;
        p.position = at;
        return p;
    }

    RopePoint sheaveAt(const Vec3 &at, double radius, const Vec3 &axis = kZ, int side = 0) {
        RopePoint p = fixedAt(at);
        p.radius = radius;
        p.axis = axis;
        p.side = side;
        return p;
    }

    RopeDesc rigid(double length) {
        RopeDesc d;
        d.length = length;
        return d;
    }

    RopeId rope(World &w, const RopeDesc &d, std::vector<RopePoint> route) { return w.addRope(d, route); }

} // namespace

TEST_CASE("a rope holds a hanging load at its length, pulling with its weight") {
    World w;
    const BodyId load = ball(w, Vec3{0, -2, 0}, 50.0);
    const RopeId r = rope(w, rigid(2.0), {fixedAt(Vec3{}), on(w, load, Vec3{0, -2, 0})});
    REQUIRE(r.valid());
    run(w, 10.0);
    CHECK_MESSAGE(std::fabs(w.ropeTension(r) / (50.0 * kG) - 1.0) < 1e-6, "its tension is the load's weight");
    CHECK_MESSAGE(std::fabs(w.position(load).y + 2.0) < 1e-5, "it hangs at the rope's length, not below");
    CHECK_MESSAGE(std::fabs(w.ropeSpan(r) - 2.0) < 1e-5, "the rope doesn't stretch");
    CHECK(w.ropeInfo(r).taut);
    CHECK_MESSAGE(w.asleep(load), "still, it sleeps, and keeps its tension");
}

TEST_CASE("a rope never pushes") {
    World w(weightless());
    const BodyId a = ball(w, Vec3{0, 0, 0}, 1.0), b = ball(w, Vec3{2, 0, 0}, 1.0);
    const RopeId r = rope(w, rigid(2.0), {on(w, a, Vec3{0, 0, 0}), on(w, b, Vec3{2, 0, 0})});
    w.setVelocity(a, Vec3{1, 0, 0}, Vec3{});
    w.setVelocity(b, Vec3{-1, 0, 0}, Vec3{});
    run(w, 0.5);
    CHECK_MESSAGE(w.ropeTension(r) == 0.0, "taut at first, then slack: it pulls nothing as its ends close");
    CHECK_MESSAGE(length(w.velocity(a) - Vec3{1, 0, 0}) < 1e-12, "nor slows them");
    CHECK(length(w.velocity(b) - Vec3{-1, 0, 0}) < 1e-12);
    CHECK_MESSAGE(!w.ropeInfo(r).taut, "slack");
}

TEST_CASE("a slack rope lets its load fall freely until it is taut, then catches it dead") {
    World w;
    const BodyId load = ball(w, Vec3{0, -1, 0}, 10.0);
    const RopeId r = rope(w, rigid(2.0), {fixedAt(Vec3{}), on(w, load, Vec3{0, -1, 0})});
    // 0.4 s of free fall: well before it has fallen the metre of slack. The world integrates gravity sub-step by
    // sub-step, v first: after n of them it has fallen g h² n(n+1)/2.
    run(w, 0.4);
    const double h = kDt / w.settings().substeps;
    const double n = std::round(0.4 / kDt) * w.settings().substeps;
    CHECK_MESSAGE(std::fabs(w.position(load).y - (-1.0 - kG * h * h * n * (n + 1) / 2.0)) < 1e-9,
                  "until taut it falls as if there were no rope");
    CHECK(w.ropeTension(r) == 0.0);
    double furthest = 0.0, after = 0.0;
    for (int s = 0; s < 120; ++s) {
        w.step(kDt);
        furthest = std::max(furthest, -w.position(load).y);
        if (s > 30) after = std::max(after, std::fabs(w.velocity(load).y));
    }
    CHECK_MESSAGE(furthest < 2.0 + 1e-4, "the rope stops it at its length, with nothing past it");
    CHECK_MESSAGE(after < 1e-3, "and it stays there: no bounce back up the rope");
}

TEST_CASE("a load on a rope swings as a pendulum, keeping its energy") {
    World w;
    const double L = 2.0, a0 = 5.0 * kPi / 180.0;
    const Vec3 at{L * std::sin(a0), -L * std::cos(a0), 0};
    const BodyId bob = ball(w, at, 5.0, 0.01);
    rope(w, rigid(L), {fixedAt(Vec3{}), on(w, bob, at)});
    const auto energy = [&] {
        const Vec3 v = w.velocity(bob);
        return 0.5 * 5.0 * dot(v, v) + 5.0 * kG * w.position(bob).y;
    };
    const double e0 = energy();
    // Times the bob crosses the bottom going one way: a period apart.
    std::vector<double> crossings;
    double prev = w.position(bob).x;
    for (int s = 1; s <= 20 * 60; ++s) {
        w.step(kDt);
        const double x = w.position(bob).x;
        if (prev > 0.0 && x <= 0.0) crossings.push_back(s * kDt - kDt * x / (x - prev));
        prev = x;
    }
    REQUIRE(crossings.size() >= 6);
    const double period = (crossings.back() - crossings.front()) / double(crossings.size() - 1);
    // Small swings: 2π√(L/g), and (1 + a0²/16) for the 5° amplitude.
    const double expected = 2.0 * kPi * std::sqrt(L / kG) * (1.0 + a0 * a0 / 16.0);
    CHECK_MESSAGE(std::fabs(period / expected - 1.0) < 1e-2, "its period is a pendulum's");
    CHECK_MESSAGE(std::fabs(energy() - e0) < 1e-2 * 5.0 * kG * L * (1.0 - std::cos(a0)),
                  "over 20 s it keeps its swing's energy to a percent");
}

TEST_CASE("an Atwood machine over two pulley points accelerates as (m1 - m2) g / (m1 + m2)") {
    World w;
    const BodyId heavy = ball(w, Vec3{-0.5, -1, 0}, 3.0), light = ball(w, Vec3{0.5, -1, 0}, 1.0);
    const RopeId r = rope(w, rigid(3.0),
                          {on(w, heavy, Vec3{-0.5, -1, 0}), fixedAt(Vec3{-0.5, 0, 0}), fixedAt(Vec3{0.5, 0, 0}),
                           on(w, light, Vec3{0.5, -1, 0})});
    run(w, 0.2);
    const double v0 = w.velocity(heavy).y;
    run(w, 0.3);
    const double a = -(w.velocity(heavy).y - v0) / 0.3;
    CHECK_MESSAGE(std::fabs(a / (0.5 * kG) - 1.0) < 1e-3, "the heavy side falls at half of g");
    CHECK_MESSAGE(std::fabs(w.velocity(light).y + w.velocity(heavy).y) < 1e-6, "the light side rises as fast");
    CHECK_MESSAGE(std::fabs(w.ropeTension(r) / (1.5 * kG) - 1.0) < 1e-3, "its tension is 2 m1 m2 g / (m1 + m2)");
    CHECK_MESSAGE(std::fabs(w.ropeSpan(r) - 3.0) < 1e-5, "the rope keeps its length round both pulleys");
}

namespace {

    // A 400 kg block hung on four strands of one rope, eyes on the block and on a beam above it, the rope's free end
    // over a last pulley to a counterweight. The block's eyes are spread along z about its centre, so the four strands
    // lift it without turning it.
    struct Tackle {
        BodyId block, weight;
        RopeId rope;
    };

    Tackle tackle(World &w, double counterweight) {
        Tackle t;
        t.block = box(w, Vec3{0, -2, 0.15}, 400.0, Vec3{0.1, 0.1, 0.2});
        t.weight = ball(w, Vec3{1, -1, 0.3}, counterweight);
        const auto eye = [&](double z) { return on(w, t.block, Vec3{0, -2, z}); };
        t.rope = rope(w, rigid(8.0 + 0.3 + 1.0 + 1.0),
                      {fixedAt(Vec3{0, 0, 0}), eye(0.0), eye(0.1), fixedAt(Vec3{0, 0, 0.1}), fixedAt(Vec3{0, 0, 0.2}),
                       eye(0.2), eye(0.3), fixedAt(Vec3{0, 0, 0.3}), fixedAt(Vec3{1, 0, 0.3}),
                       on(w, t.weight, Vec3{1, -1, 0.3})});
        return t;
    }

} // namespace

TEST_CASE("four strands give four times the pull: a quarter of the load balances it") {
    World w;
    const Tackle t = tackle(w, 100.0);
    run(w, 5.0);
    CHECK_MESSAGE(length(w.velocity(t.block)) < 1e-6, "100 kg holds 400 kg still");
    CHECK(length(w.velocity(t.weight)) < 1e-6);
    CHECK_MESSAGE(std::fabs(w.ropeTension(t.rope) / (100.0 * kG) - 1.0) < 1e-6,
                  "the rope pulls with the counterweight's weight, and the block hangs on four of it");

    World moving;
    const Tackle m = tackle(moving, 120.0);
    run(moving, 0.2);
    const Vec3 b0 = moving.position(m.block), c0 = moving.position(m.weight);
    const double vb0 = moving.velocity(m.block).y;
    run(moving, 0.5);
    const double rise = moving.position(m.block).y - b0.y, fall = c0.y - moving.position(m.weight).y;
    CHECK_MESSAGE(std::fabs(fall / rise - 4.0) < 1e-3, "the block rises a quarter of what the weight falls");
    // Block up x, weight down 4x: (M + 16 m) x'' = (4 m - M) g.
    const double a = (moving.velocity(m.block).y - vb0) / 0.5;
    CHECK_MESSAGE(std::fabs(a / ((4.0 * 120.0 - 400.0) * kG / (400.0 + 16.0 * 120.0)) - 1.0) < 1e-3,
                  "at the acceleration the lever of four strands gives");
}

TEST_CASE("a rope between two machines leaves them two machines, solved in one island") {
    World w;
    const BodyId a = rodBetween(w, Vec3{0, 0, 0}, Vec3{2, 0, 0}, 10.0);
    const BodyId b = rodBetween(w, Vec3{3, 0, 0}, Vec3{5, 0, 0}, 10.0);
    const JointId ha = w.addJoint(jointAt(w, JointType::Hinge, BodyId{}, a, Vec3{0, 0, 0}, kZ));
    const JointId hb = w.addJoint(jointAt(w, JointType::Hinge, BodyId{}, b, Vec3{5, 0, 0}, kZ));
    const RopeId r = rope(w, rigid(1.0), {on(w, a, Vec3{2, 0, 0}), on(w, b, Vec3{3, 0, 0})});
    // Both swing down about their hinges: the rope between their tips holds them together.
    double widest = 0.0;
    for (int s = 0; s < 180; ++s) {
        w.step(kDt);
        const Vec3 tipA = w.position(a) + w.orientation(a) * Vec3{1, 0, 0};
        const Vec3 tipB = w.position(b) - w.orientation(b) * Vec3{1, 0, 0};
        widest = std::max(widest, length(tipA - tipB));
    }
    CHECK_MESSAGE(w.jointInfo(ha).machine != w.jointInfo(hb).machine, "each arm is still its own machine");
    CHECK(w.stats().machines == 2);
    CHECK_MESSAGE(w.ropeInfo(r).machine == -1, "the rope is swept between them");
    CHECK_MESSAGE(widest < 1.0 + 1e-4, "and it holds their tips together all the same");
}

TEST_CASE("a rope inside one machine is held with its joints: an arm held level by a rope at its tip") {
    World w;
    const BodyId arm = rodBetween(w, Vec3{0, 0, 0}, Vec3{2, 0, 0}, 10.0);
    w.addJoint(jointAt(w, JointType::Hinge, BodyId{}, arm, Vec3{0, 0, 0}, kZ));
    const RopeId r = rope(w, rigid(1.0), {fixedAt(Vec3{2, 1, 0}), on(w, arm, Vec3{2, 0, 0})});
    run(w, 3.0);
    CHECK_MESSAGE(w.ropeInfo(r).machine >= 0, "the rope is the machine's");
    CHECK_MESSAGE(std::fabs(w.ropeTension(r) / (10.0 * kG / 2.0) - 1.0) < 1e-6,
                  "it carries half the arm's weight: the hinge the other half");
    const Vec3 tip = w.position(arm) + w.orientation(arm) * Vec3{1, 0, 0};
    CHECK_MESSAGE(std::fabs(tip.y) < 1e-5, "and holds it level");

    // The same arm unhinged, on two ropes, one at each end: each takes half its weight. Swept, not held.
    World free;
    const BodyId rod = rodBetween(free, Vec3{0, 0, 0}, Vec3{2, 0, 0}, 10.0);
    const RopeId left = rope(free, rigid(1.0), {fixedAt(Vec3{0, 1, 0}), on(free, rod, Vec3{0, 0, 0})});
    const RopeId right = rope(free, rigid(1.0), {fixedAt(Vec3{2, 1, 0}), on(free, rod, Vec3{2, 0, 0})});
    run(free, 3.0);
    CHECK(free.ropeInfo(left).machine == -1);
    CHECK_MESSAGE(std::fabs(free.ropeTension(left) / (10.0 * kG / 2.0) - 1.0) < 1e-6, "swept, the same half");
    CHECK(std::fabs(free.ropeTension(right) / (10.0 * kG / 2.0) - 1.0) < 1e-6);
}

TEST_CASE("a 20 t load on a 10 kg hook: the ropes neither stretch nor jitter") {
    World w;
    const BodyId hook = ball(w, Vec3{0, -2, 0}, 10.0);
    const BodyId load = box(w, Vec3{0, -3.5, 0}, 20000.0, Vec3{0.5, 0.5, 0.5});
    const RopeId crane = rope(w, rigid(2.0), {fixedAt(Vec3{}), on(w, hook, Vec3{0, -2, 0})});
    const RopeId sling = rope(w, rigid(1.0), {on(w, hook, Vec3{0, -2, 0}), on(w, load, Vec3{0, -3, 0})});
    double stretch = 0.0, jitter = 0.0;
    for (int s = 0; s < 600; ++s) {
        w.step(kDt);
        stretch = std::max({stretch, w.ropeSpan(crane) - 2.0, w.ropeSpan(sling) - 1.0});
        if (s > 60) jitter = std::max(jitter, length(w.velocity(hook)));
    }
    CHECK_MESSAGE(stretch < 1e-4, "neither rope stretches by a tenth of a millimetre");
    CHECK_MESSAGE(jitter < 1e-4, "and the light hook between them stays still");
    CHECK_MESSAGE(std::fabs(w.ropeTension(crane) / (20010.0 * kG) - 1.0) < 1e-4, "the crane holds hook and load");
    CHECK(std::fabs(w.ropeTension(sling) / (20000.0 * kG) - 1.0) < 1e-4);
}

TEST_CASE("four slings from a light hook share a 20 t load exactly") {
    World w;
    const BodyId hook = ball(w, Vec3{0, -2, 0}, 10.0);
    const BodyId load = box(w, Vec3{0, -3.25, 0}, 20000.0, Vec3{0.5, 0.25, 0.5});
    const RopeId crane = rope(w, rigid(2.0), {fixedAt(Vec3{}), on(w, hook, Vec3{0, -2, 0})});
    std::vector<RopeId> slings;
    const double len = std::sqrt(1.5);
    for (const Vec3 corner : {Vec3{0.5, -3, 0.5}, Vec3{-0.5, -3, 0.5}, Vec3{0.5, -3, -0.5}, Vec3{-0.5, -3, -0.5}})
        slings.push_back(rope(w, rigid(len), {on(w, hook, Vec3{0, -2, 0}), on(w, load, corner)}));
    double stretch = 0.0;
    for (int s = 0; s < 600; ++s) {
        w.step(kDt);
        for (RopeId r : slings) stretch = std::max(stretch, w.ropeSpan(r) - len);
    }
    // Each takes a quarter of the weight along its slant: 1 m down in √1.5 of sling.
    const double each = 20000.0 * kG / 4.0 * len;
    for (RopeId r : slings) CHECK_MESSAGE(std::fabs(w.ropeTension(r) / each - 1.0) < 1e-3, "a quarter each");
    CHECK_MESSAGE(stretch < 1e-4, "none stretches");
    CHECK(std::fabs(w.ropeTension(crane) / (20010.0 * kG) - 1.0) < 1e-4);
}

namespace {

    // How the island's swept ropes were last solved: the islands with any, the sets they were split into, the largest.
    int ropeIslands = 0, ropeSets = 0, largestSet = 0;

    void countRopeSets(World::Impl &I, int, FaultPhase phase) {
        if (phase != FaultPhase::Contacts) return;
        ropeIslands = ropeSets = largestSet = 0;
        for (const IslandRows &rows : I.islandRows) {
            if (rows.ropes.empty()) continue;
            ++ropeIslands;
            for (std::size_t c = 0; c + 1 < rows.ropeParts.size(); ++c) {
                ++ropeSets;
                largestSet = std::max(largestSet, rows.ropeParts[c + 1] - rows.ropeParts[c]);
            }
        }
    }

} // namespace

TEST_CASE("ropes in one island that move nothing in common are solved apart, a rope between them joins them") {
    host::Host h;
    const Vec3 half{0.25, 0.25, 0.25};
    // Side by side, touching: one island. Each hangs plumb on its own rope, which takes all of its weight.
    const BodyId a = h.addBox(Vec3{0, 2, 0}, Quat{}, half, 30.0);
    const BodyId b = h.addBox(Vec3{0.5, 2, 0}, Quat{}, half, 50.0);
    const RopeId ra = rope(h.world, rigid(1.75), {fixedAt(Vec3{0, 4, 0}), on(h.world, a, Vec3{0, 2.25, 0})});
    const RopeId rb = rope(h.world, rigid(1.75), {fixedAt(Vec3{0.5, 4, 0}), on(h.world, b, Vec3{0.5, 2.25, 0})});
    testing::phaseHook = countRopeSets;
    h.step(kDt);
    testing::phaseHook = nullptr;
    CHECK_MESSAGE((ropeIslands == 1 && ropeSets == 2 && largestSet == 1),
                  "one island, its two ropes solved one by one");
    for (int s = 0; s < 120; ++s) h.step(kDt);
    CHECK_MESSAGE(std::fabs(h.world.ropeTension(ra) / (30.0 * kG) - 1.0) < 1e-4, "each on its own crate's weight");
    CHECK(std::fabs(h.world.ropeTension(rb) / (50.0 * kG) - 1.0) < 1e-4);
    rope(h.world, rigid(0.5), {on(h.world, a, Vec3{0, 2.25, 0}), on(h.world, b, Vec3{0.5, 2.25, 0})});
    h.step(kDt);
    testing::phaseHook = countRopeSets;
    h.step(kDt);
    testing::phaseHook = nullptr;
    CHECK_MESSAGE((ropeIslands == 1 && ropeSets == 1 && largestSet == 3), "tied together, the three are one set");
}

TEST_CASE("a plank on a stack hung by its far end leaves the heap on its lean rows, the rope taking its share") {
    WorldSettings awake;
    awake.sleeping = false;
    host::Host h(awake);
    // Four crates stacked on the floor; a plank tilted 30 degrees about z rests its near bottom edge across the top
    // one's middle, its far end's centre hung plumb on 2 m of rope. Over sixteen contacts: a heap.
    const double theta = kPi / 6.0, m = 40.0;
    for (int k = 0; k < 4; ++k) h.addBox(Vec3{0, 0.25 + 0.5 * k, 0}, Quat{}, Vec3{0.25, 0.25, 0.25}, 50.0);
    const Vec3 c{std::cos(theta) - 0.1 * std::sin(theta), 2.0 + std::sin(theta) + 0.1 * std::cos(theta), 0};
    const Quat q{std::cos(0.5 * theta), Vec3{0, 0, std::sin(0.5 * theta)}};
    const BodyId plank = h.addBox(c, q, Vec3{1.0, 0.1, 0.25}, m);
    const Vec3 tip = c + q * Vec3{1, 0, 0};
    const RopeId r = rope(h.world, rigid(2.0), {fixedAt(tip + Vec3{0, 2, 0}), on(h.world, plank, tip)});
    h.step(kDt);
    const WorldStats st = h.world.stats();
    CHECK_MESSAGE((st.sweptRopes == 1 && st.machineRows == 0 && st.rigidRows >= 16),
                  "its rope is swept on the heap's lean rows, the island no machine island");
    // Kept awake: asleep, it keeps the tension of the moment it fell asleep.
    for (int s = 0; s < 240; ++s) h.step(kDt);
    // Moments about the edge on the stack, every force upright: T (2 cos - 0.1 sin) = m g (cos - 0.1 sin).
    const double share = (std::cos(theta) - 0.1 * std::sin(theta)) / (2.0 * std::cos(theta) - 0.1 * std::sin(theta));
    CHECK_MESSAGE(std::fabs(h.world.ropeTension(r) / (share * m * kG) - 1.0) < 1e-3,
                  "the rope holds the share of the plank's weight the stack doesn't");
    CHECK_MESSAGE(length(h.world.position(plank) - c) < 5e-3, "and the plank stays where it was hung");
}

TEST_CASE("a stretchy rope stretches mgL/EA and bounces at its spring's frequency") {
    World w;
    RopeDesc d = rigid(2.0);
    d.stiffness = 1e5;
    d.damping = 0.0;
    const BodyId load = ball(w, Vec3{0, -2, 0}, 100.0);
    const RopeId r = rope(w, d, {fixedAt(Vec3{}), on(w, load, Vec3{0, -2, 0})});
    std::vector<double> peaks; // the bottom of each bounce
    double prevV = 0.0;
    for (int s = 1; s <= 120; ++s) {
        w.step(kDt);
        const double v = w.velocity(load).y;
        if (prevV < 0.0 && v >= 0.0) peaks.push_back(s * kDt);
        prevV = v;
    }
    REQUIRE(peaks.size() >= 4);
    const double period = (peaks.back() - peaks.front()) / double(peaks.size() - 1);
    const double expected = 2.0 * kPi / std::sqrt(1e5 / 2.0 / 100.0);
    CHECK_MESSAGE(std::fabs(period / expected - 1.0) < 2e-2, "a spring of EA / L on its load");

    d.damping = 1.0;
    w.setRope(r, d);
    run(w, 5.0);
    CHECK_MESSAGE(std::fabs((w.ropeSpan(r) - 2.0) / (100.0 * kG * 2.0 / 1e5) - 1.0) < 1e-2,
                  "damped, it settles stretched by mgL/EA");
}

TEST_CASE("ropes the world can't use are refused, and a rope goes with a body removed") {
    World w;
    const BodyId b = ball(w, Vec3{0, -1, 0}, 1.0);
    const RopePoint top = fixedAt(Vec3{}), end = on(w, b, Vec3{0, -1, 0});
    RopeDesc bad = rigid(1.0);
    bad.length = std::nan("");
    CHECK(!w.addRope(bad, std::vector<RopePoint>{top, end}).valid());
    bad = rigid(-1.0);
    CHECK(!w.addRope(bad, std::vector<RopePoint>{top, end}).valid());
    bad = rigid(1.0);
    bad.minLength = 2.0;
    bad.maxLength = 1.0;
    CHECK(!w.addRope(bad, std::vector<RopePoint>{top, end}).valid());
    CHECK(!w.addRope(rigid(1.0), std::vector<RopePoint>{top}).valid());
    RopePoint flat = sheaveAt(Vec3{}, 0.1, Vec3{});
    CHECK(!w.addRope(rigid(1.0), std::vector<RopePoint>{flat, end}).valid());
    w.step(kDt);
    CHECK(w.stats().rejected == 5);

    const RopeId r = rope(w, rigid(1.0), {top, end});
    REQUIRE(w.contains(r));
    CHECK(!w.setSpoolLever(r, std::nan("")));
    run(w, 3.0);
    CHECK_MESSAGE(w.asleep(b), "a load still on its rope sleeps");
    w.removeBody(b);
    CHECK_MESSAGE(!w.contains(r), "removed with the body it held");
}

TEST_CASE("a hook hangs under a sheave's tangent, not its centre") {
    World w;
    const double r = 0.2;
    // In from the left along the sheave's top, round a quarter turn clockwise, and down its right side.
    const BodyId hook = ball(w, Vec3{r, -2, 0}, 20.0);
    const RopeId rp = rope(w, rigid(3.0 + 2.0 + 0.5 * kPi * r),
                           {fixedAt(Vec3{-3, r, 0}), sheaveAt(Vec3{}, r), on(w, hook, Vec3{r, -2, 0})});
    run(w, 5.0);
    CHECK_MESSAGE(std::fabs(w.position(hook).x - r) < 1e-6, "it hangs straight down from where the rope leaves");
    CHECK_MESSAGE(std::fabs(w.position(hook).y + 2.0) < 1e-5, "with the quarter turn round the sheave in the rope");
    RopeBend bends[3];
    REQUIRE(w.ropePath(rp, bends) == 3);
    CHECK(length(bends[1].in - Vec3{0, r, 0}) < 1e-6);
    CHECK(length(bends[1].out - Vec3{r, 0, 0}) < 1e-6);
    CHECK(bends[1].touching);
}

TEST_CASE("a route's span lays where it runs as a step would, and follows a body moved by hand at once") {
    World w;
    const double r = 0.2;
    const BodyId hook = ball(w, Vec3{r, -2, 0}, 20.0);
    const std::vector<RopePoint> route{fixedAt(Vec3{-3, r, 0}), sheaveAt(Vec3{}, r), on(w, hook, Vec3{r, -2, 0})};
    const RopeId rp = rope(w, rigid(3.0 + 2.0 + 0.5 * kPi * r), route);
    run(w, 2.0);
    RopeBend stepped[3], laid[3];
    REQUIRE(w.ropePath(rp, stepped) == 3);
    CHECK(std::fabs(w.routeSpan(route, laid) - w.ropeSpan(rp)) < 1e-6);
    for (int k = 0; k < 3; ++k) {
        CHECK(length(laid[k].in - stepped[k].in) < 1e-6);
        CHECK(length(laid[k].out - stepped[k].out) < 1e-6);
        CHECK(laid[k].touching == stepped[k].touching);
    }
    // Put a metre to the right, nothing stepped: the rope leaves the sheave toward it, on a tangent.
    const Vec3 to = w.position(hook) + Vec3{1, 0, 0};
    REQUIRE(w.setPose(hook, to, w.orientation(hook)));
    const double span = w.routeSpan(route, laid);
    CHECK(length(laid[2].in - to) < 1e-9);
    CHECK(std::fabs(length(laid[1].out) - r) < 1e-9);
    CHECK(std::fabs(dot(laid[1].out, to - laid[1].out)) < 1e-9);
    CHECK(std::fabs(span - (3.0 + length(to - laid[1].out) + r * std::acos(dot(laid[1].in, laid[1].out) / (r * r)))) <
          1e-9);
}

TEST_CASE("an Atwood machine over a sheave: half a turn of rope round it, the same motion") {
    World w;
    const double r = 0.5;
    const BodyId heavy = ball(w, Vec3{-r, -1, 0}, 3.0), light = ball(w, Vec3{r, -1, 0}, 1.0);
    const RopeId rp = rope(w, rigid(2.0 + kPi * r),
                           {on(w, heavy, Vec3{-r, -1, 0}), sheaveAt(Vec3{}, r), on(w, light, Vec3{r, -1, 0})});
    w.step(kDt);
    CHECK_MESSAGE(std::fabs(w.ropeSpan(rp) - (2.0 + kPi * r)) < 1e-6, "two straight metres and half a turn");
    run(w, 0.2);
    const double v0 = w.velocity(heavy).y;
    run(w, 0.3);
    CHECK(std::fabs(-(w.velocity(heavy).y - v0) / 0.3 / (0.5 * kG) - 1.0) < 1e-3);
    CHECK(std::fabs(w.ropeTension(rp) / (1.5 * kG) - 1.0) < 1e-3);
    CHECK_MESSAGE(std::fabs(w.position(heavy).x + r) < 1e-6, "each side hangs straight down from its tangent");
}

namespace {

    // A 100 kg load 3 m under a spool on the beam above it.
    struct Winch {
        World w;
        BodyId load;
        RopeId rope;
    };

    void winch(Winch &k, double mass, RopeDesc d) {
        k.load = ball(k.w, Vec3{0, -3, 0}, mass);
        d.spool = RopeSpool::Start;
        k.rope = rope(k.w, d, {fixedAt(Vec3{}), on(k.w, k.load, Vec3{0, -3, 0})});
    }

} // namespace

TEST_CASE("a spool winds its load up at its speed") {
    Winch k;
    RopeDesc d = rigid(3.0);
    d.speed = 0.5;
    d.maxForce = 5000.0;
    winch(k, 100.0, d);
    run(k.w, 1.0);
    k.w.setSpoolLever(k.rope, -1.0);
    run(k.w, 1.0);
    CHECK_MESSAGE(std::fabs(k.w.velocity(k.load).y - 0.5) < 5e-3, "it rises at the spool's speed");
    CHECK_MESSAGE(std::fabs(k.w.ropeLength(k.rope) - 2.5) < 1e-2, "with half a metre less rope paid out");
    CHECK_MESSAGE(std::fabs(k.w.position(k.load).y + k.w.ropeLength(k.rope)) < 1e-4, "hanging on what is out");
}

TEST_CASE("a spool too weak for its load lets it down instead of stretching") {
    Winch k;
    RopeDesc d = rigid(3.0);
    d.maxForce = 500.0;
    d.brakeForce = 5000.0;
    winch(k, 100.0, d);
    run(k.w, 0.5);
    k.w.setSpoolLever(k.rope, -1.0);
    run(k.w, 0.3);
    const double v0 = k.w.velocity(k.load).y;
    run(k.w, 0.3);
    CHECK_MESSAGE(std::fabs(k.w.ropeTension(k.rope) / 500.0 - 1.0) < 1e-2, "the motor pulls its cap");
    CHECK_MESSAGE(std::fabs((k.w.velocity(k.load).y - v0) / 0.3 / -((981.0 - 500.0) / 100.0) - 1.0) < 2e-2,
                  "and the load comes down at what the rest of its weight gives");
    CHECK(k.w.ropeInfo(k.rope).slipping);
    CHECK_MESSAGE(std::fabs(k.w.ropeSpan(k.rope) - k.w.ropeLength(k.rope)) < 1e-3, "paying out, not stretching");
}

TEST_CASE("an idle spool's brake holds what it can and slips under more") {
    Winch held;
    RopeDesc d = rigid(3.0);
    d.brakeForce = 1500.0;
    winch(held, 100.0, d);
    run(held.w, 1.0);
    const double y = held.w.position(held.load).y;
    run(held.w, 5.0);
    CHECK_MESSAGE(std::fabs(held.w.position(held.load).y - y) < 1e-5, "981 N under a 1500 N brake: it holds");

    Winch slips;
    winch(slips, 200.0, d);
    run(slips.w, 0.3);
    const double v0 = slips.w.velocity(slips.load).y;
    run(slips.w, 0.3);
    CHECK_MESSAGE(std::fabs((slips.w.velocity(slips.load).y - v0) / 0.3 / -((1962.0 - 1500.0) / 200.0) - 1.0) < 2e-2,
                  "1962 N: the brake slips, and the load comes down against it");
}

TEST_CASE("a spool stops at the ends of its rope") {
    Winch in;
    RopeDesc d = rigid(3.0);
    d.speed = 1.0;
    d.minLength = 1.0;
    winch(in, 100.0, d);
    in.w.setSpoolLever(in.rope, -1.0);
    run(in.w, 4.0);
    CHECK_MESSAGE(std::fabs(in.w.ropeLength(in.rope) - 1.0) < 1e-9, "wound in, it stops at its shortest");
    CHECK_MESSAGE(length(in.w.velocity(in.load)) < 1e-3, "and holds the load there");

    Winch out;
    d = rigid(3.0);
    d.speed = 1.0;
    d.maxLength = 4.0;
    d.brakeForce = 100.0; // far too weak for the load: only the knot on the drum holds it
    winch(out, 100.0, d);
    out.w.setSpoolLever(out.rope, 1.0);
    run(out.w, 4.0);
    CHECK_MESSAGE(std::fabs(out.w.ropeLength(out.rope) - 4.0) < 1e-9, "paid out to its end, it is tied there");
    CHECK_MESSAGE(std::fabs(out.w.position(out.load).y + 4.0) < 1e-3, "and holds the load at full length");
}

TEST_CASE("a spool at work keeps its load awake; braked and still, it sleeps") {
    Winch k;
    RopeDesc d = rigid(3.0);
    d.speed = 0.1;
    winch(k, 10.0, d);
    k.w.setSpoolLever(k.rope, -1.0);
    run(k.w, 3.0);
    CHECK_MESSAGE(!k.w.asleep(k.load), "winding, it is awake");
    k.w.setSpoolLever(k.rope, 0.0);
    run(k.w, 3.0);
    CHECK_MESSAGE(k.w.asleep(k.load), "braked, it falls asleep");
    k.w.setSpoolLever(k.rope, 1.0);
    CHECK_MESSAGE(!k.w.asleep(k.load), "the lever wakes it");
}

TEST_CASE("two boxes on a slack rope sleep apart; pulled taut, it wakes the sleeper and drags it") {
    host::Host h;
    const Vec3 half{0.25, 0.25, 0.25};
    const BodyId a = h.addBox(Vec3{0, 0.25, 0}, Quat{}, half, 50.0);
    const BodyId b = h.addBox(Vec3{3, 0.25, 0}, Quat{}, half, 5.0);
    const RopeId r =
        rope(h.world, rigid(3.0), {on(h.world, a, Vec3{0.25, 0.25, 0}), on(h.world, b, Vec3{2.75, 0.25, 0})});
    // The first slid to and fro across the rope's half metre of slack, never taking it up.
    for (int s = 0; s < 180; ++s) {
        h.world.setVelocity(a, Vec3{0, 0, (s / 30) % 2 ? -0.5 : 0.5}, Vec3{});
        h.step(kDt);
    }
    CHECK_MESSAGE(!h.world.asleep(a), "the one moved is awake");
    CHECK_MESSAGE(h.world.asleep(b), "the other, a slack rope away, sleeps");
    CHECK(h.world.ropeTension(r) == 0.0);
    const Vec3 was = h.world.position(b);
    double most = 0.0;
    for (int s = 0; s < 90; ++s) {
        h.world.setVelocity(a, Vec3{-1, 0, 0}, Vec3{});
        h.step(kDt);
        most = std::max(most, h.world.ropeSpan(r) - 3.0);
    }
    CHECK_MESSAGE(!h.world.asleep(b), "pulled taut, it wakes");
    CHECK_MESSAGE(h.world.position(b).x < was.x - 0.5, "and is dragged after the first");
    CHECK_MESSAGE(most < 2e-3, "the rope taut at once, never stretched past its length: " << most);
}

TEST_CASE("a rope pulled harder than it is strong breaks, and is mended by setRope") {
    World w;
    const BodyId load = ball(w, Vec3{0, -1, 0}, 100.0);
    RopeDesc d = rigid(1.0);
    d.strength = 500.0;
    const RopeId r = rope(w, d, {fixedAt(Vec3{}), on(w, load, Vec3{0, -1, 0})});
    w.step(kDt);
    REQUIRE(w.brokenRopes().size() == 1);
    CHECK(w.brokenRopes()[0] == r);
    CHECK(w.ropeInfo(r).broken);
    run(w, 0.5);
    CHECK_MESSAGE(w.position(load).y < -1.5, "broken, it lets go");
    CHECK(w.brokenRopes().empty());
    CHECK(w.ropeTension(r) == 0.0);
    d.strength = 2000.0;
    w.setPose(load, Vec3{0, -1, 0}, Quat{});
    w.setVelocity(load, Vec3{}, Vec3{});
    REQUIRE(w.setRope(r, d));
    run(w, 1.0);
    CHECK_MESSAGE(!w.ropeInfo(r).broken, "mended, it holds again");
    CHECK(std::fabs(w.position(load).y + 1.0) < 1e-4);
}

TEST_CASE("a spool lifts a crate off the floor: the floor lets go of it as the rope takes its weight") {
    host::Host h;
    const BodyId crate = h.addBox(Vec3{0, 0.5, 0}, Quat{}, Vec3{0.5, 0.5, 0.5}, 500.0);
    RopeDesc d = rigid(4.4);
    d.spool = RopeSpool::Start;
    d.speed = 0.25;
    d.maxForce = 2e4;
    const RopeId r =
        h.world.addRope(d, std::vector<RopePoint>{fixedAt(Vec3{0, 5, 0}), on(h.world, crate, Vec3{0, 1, 0})});
    for (int s = 0; s < 60; ++s) h.step(kDt);
    CHECK_MESSAGE(h.world.ropeTension(r) == 0.0, "slack, the crate stands on the floor");
    h.world.setSpoolLever(r, -1.0);
    double maxTension = 0.0;
    for (int s = 0; s < 240; ++s) {
        h.step(kDt);
        maxTension = std::max(maxTension, h.world.ropeTension(r));
    }
    // 4.4 m out, 4 m to the crate's top: 0.4 m of slack at 0.25 m/s, then two and a half seconds of lifting.
    CHECK_MESSAGE(std::fabs(h.world.velocity(crate).y - 0.25) < 5e-3, "off the floor, it rises at the spool's speed");
    CHECK_MESSAGE(h.world.position(crate).y > 0.5 + 0.25, "well clear of it");
    CHECK_MESSAGE(std::fabs(h.world.ropeTension(r) / (500.0 * kG) - 1.0) < 1e-2, "on the rope alone");
    CHECK_MESSAGE(maxTension < 1.5 * 500.0 * kG, "taking the weight with no snatch worth the name");
    CHECK(std::fabs(h.world.ropeSpan(r) - h.world.ropeLength(r)) < 1e-4);
}

TEST_CASE("a crane jib on a capped cylinder hoists a load from its tip over a sheave") {
    host::Host h;
    const BodyId mast = h.addBox(Vec3{0, 2.5, 0}, Quat{}, Vec3{0.2, 2.5, 0.2}, 0.0);
    const BodyId jib = h.addBox(Vec3{3, 5, 0}, Quat{}, Vec3{3.0, 0.15, 0.15}, 300.0);
    h.addJoint(h.jointAt(JointType::Hinge, mast, jib, Vec3{0, 5, 0}, kZ));
    // The luffing cylinder: a capped piston from the mast to the jib's underside.
    const BodyId barrel = h.addBox(Vec3{0.5, 3.75, 0}, xTo(Vec3{1, 0.6, 0}), Vec3{0.6, 0.08, 0.08}, 40.0);
    const BodyId rod = h.addBox(Vec3{1.5, 4.35, 0}, xTo(Vec3{1, 0.6, 0}), Vec3{0.6, 0.04, 0.04}, 20.0);
    h.addJoint(h.jointAt(JointType::Hinge, barrel, mast, Vec3{0, 3.45, 0}, kZ));
    h.addJoint(h.jointAt(JointType::Hinge, rod, jib, Vec3{2.0, 4.65, 0}, kZ));
    JointDesc p = h.jointAt(JointType::Piston, barrel, rod, Vec3{1.0, 4.05, 0}, Vec3{1, 0.6, 0});
    p.maxForce = 2e5;
    p.min = -0.3;
    p.max = 0.3;
    const JointId luff = h.addJoint(p);
    h.ignore(barrel, rod);
    h.ignore(barrel, jib);
    h.ignore(rod, mast);
    const BodyId load = h.addBox(Vec3{6, 0.5, 0}, Quat{}, Vec3{0.5, 0.5, 0.5}, 800.0);
    RopeDesc d = rigid(5.0);
    d.spool = RopeSpool::Start;
    d.speed = 0.5;
    d.maxForce = 5e4;
    // From a winch at the mast's foot, up to a sheave at the jib's tip, down to the load.
    RopePoint tip = on(h.world, jib, Vec3{6, 5, 0});
    tip.radius = 0.2;
    tip.axis = conjugate(h.world.orientation(jib)) * kZ;
    const RopeId r =
        h.world.addRope(d, std::vector<RopePoint>{fixedAt(Vec3{0.3, 0.2, 0}), tip, on(h.world, load, Vec3{6, 1, 0})});
    h.world.setSpoolLever(r, -1.0);
    double stretch = 0.0;
    for (int s = 0; s < 360; ++s) {
        h.step(kDt);
        stretch = std::max(stretch, h.world.ropeSpan(r) - h.world.ropeLength(r));
        REQUIRE(h.world.faults().empty());
    }
    CHECK_MESSAGE(h.world.ropeInfo(r).machine == -1, "swept between the crane and the load");
    CHECK_MESSAGE(h.world.position(load).y > 1.0, "the load is up off the ground");
    CHECK_MESSAGE(stretch < 1e-3, "the hoist rope never stretches a millimetre");
    CHECK_MESSAGE(std::fabs(h.world.jointPosition(luff)) < 0.05, "and the cylinder holds the jib where it was");
    CHECK_MESSAGE(std::fabs(h.world.ropeTension(r) / (800.0 * kG) - 1.0) < 2e-2, "the rope carries the load");
}

TEST_CASE("a trolley moved by the host carries its load on a rope, which swings and never stretches") {
    World w;
    BodyDesc t;
    t.position = Vec3{0, 0, 0};
    const BodyId trolley = w.addBody(t);
    w.setKinematic(trolley, true);
    const BodyId load = ball(w, Vec3{0, -3, 0}, 200.0);
    const RopeId r = rope(w, rigid(3.0), {on(w, trolley, Vec3{}), on(w, load, Vec3{0, -3, 0})});
    double stretch = 0.0;
    for (int s = 1; s <= 180; ++s) {
        w.setPose(trolley, Vec3{std::min(1.0, s * kDt), 0, 0}, Quat{});
        w.step(kDt);
        stretch = std::max(stretch, w.ropeSpan(r) - 3.0);
    }
    CHECK_MESSAGE(stretch < 1e-4, "the rope holds its length with the trolley driving it");
    CHECK_MESSAGE(w.position(load).x > 0.3, "the load follows");
    CHECK_MESSAGE(w.ropeTension(r) > 0.5 * 200.0 * kG, "swinging under it");
}

TEST_CASE("a movable pulley: a sheave on a free block halves the pull and moves at half the rope's speed") {
    World w;
    const double r = 0.25;
    const BodyId block = box(w, Vec3{0, -2, 0}, 200.0, Vec3{0.1, 0.1, 0.1});
    const BodyId weight = ball(w, Vec3{2, -1, 0}, 100.0);
    RopePoint wheel = on(w, block, Vec3{0, -2, 0});
    wheel.radius = r;
    wheel.axis = kZ;
    // Down from the beam on the left of the wheel, round under it, up on the right over a beam pulley, down to 100 kg.
    const RopeId rp = rope(w, rigid(2.0 + kPi * r + 2.0 + (2.0 - r) + 1.0),
                           {fixedAt(Vec3{-r, 0, 0}), wheel, fixedAt(Vec3{r, 0, 0}), fixedAt(Vec3{2, 0, 0}),
                            on(w, weight, Vec3{2, -1, 0})});
    run(w, 3.0);
    CHECK_MESSAGE(length(w.velocity(block)) < 1e-6, "100 kg holds 200 kg on two strands");
    CHECK(length(w.velocity(weight)) < 1e-6);
    CHECK_MESSAGE(std::fabs(w.ropeTension(rp) / (100.0 * kG) - 1.0) < 1e-6, "with the rope pulling 100 kg's weight");
    CHECK_MESSAGE(std::fabs(w.position(block).x) < 1e-6, "and the block hangs centred under its two strands");
    w.applyForce(weight, Vec3{0, -500, 0}, w.centerOfMass(weight));
    w.step(kDt);
    const Vec3 b0 = w.position(block), c0 = w.position(weight);
    for (int s = 0; s < 30; ++s) {
        w.applyForce(weight, Vec3{0, -500, 0}, w.centerOfMass(weight));
        w.step(kDt);
    }
    CHECK_MESSAGE(std::fabs((c0.y - w.position(weight).y) / (w.position(block).y - b0.y) - 2.0) < 1e-3,
                  "pulled down, the weight goes twice as far as the block rises");
}

TEST_CASE("a rope re-routed through a new eye keeps what is paid out, and swings from the eye") {
    World w;
    const BodyId load = ball(w, Vec3{0, -3, 0}, 30.0);
    const RopeId r = rope(w, rigid(3.0), {fixedAt(Vec3{0, 0, 0}), on(w, load, Vec3{0, -3, 0})});
    run(w, 1.0);
    // An eye a metre down the rope, where it already runs: nothing moves, but the load now hangs 2 m below it.
    const std::vector<RopePoint> through{fixedAt(Vec3{0, 0, 0}), fixedAt(Vec3{0, -1, 0}), on(w, load, Vec3{0, -3, 0})};
    REQUIRE(w.setRopeRoute(r, through));
    CHECK(w.ropeLength(r) == 3.0);
    w.setVelocity(load, Vec3{2, 0, 0}, Vec3{});
    double furthest = 0.0;
    for (int s = 0; s < 120; ++s) {
        w.step(kDt);
        furthest = std::max(furthest, length(w.position(load) - Vec3{0, -1, 0}));
    }
    RopeBend bends[3];
    CHECK(w.ropePath(r, bends) == 3);
    CHECK_MESSAGE(w.position(load).x != 0.0, "pushed, it swings");
    CHECK_MESSAGE(furthest < 2.0 + 1e-4, "on a circle of 2 m about the eye, not 3 m about the top");
    CHECK_MESSAGE(std::fabs(w.ropeSpan(r) - 3.0) < 1e-4, "its span through the eye is still what is paid out");
}

namespace {

    // A rope from a fixed point in at the top of a sheave at the origin, clockwise round it, out to an end a kinematic
    // body carries: from below the sheave up its left side, then over to the right, so the rope winds on round it past
    // three quarters of a turn.
    struct Wound {
        World w{weightless()};
        BodyId end;
        RopeId rope;
        static constexpr double r = 0.1;
        const Vec3 a{-2, r, 0};

        Wound() {
            BodyDesc d;
            d.position = Vec3{-2, -r, 0};
            d.mass = 1.0;
            d.inertia = Mat3(0.1);
            end = w.addBody(d);
            w.setKinematic(end, true);
            rope = w.addRope(rigid(10.0), std::vector<RopePoint>{fixedAt(a), sheaveAt(Vec3{}, r, kZ, -1),
                                                                 on(w, end, Vec3{-2, -r, 0})});
            carry(Vec3{0, 2.1, 0});
            carry(Vec3{4.0, 0, 0});
        }

        void carry(const Vec3 &v) {
            for (int s = 0; s < 60; ++s) {
                w.setVelocity(end, v, Vec3{});
                w.step(kDt);
            }
        }

        // Its span by hand, the sheave shifted dz along its axle: 2 m in, the arc from the top clockwise round to where
        // the tangent from the end leaves, and that tangent.
        double span(double dz) const {
            const Vec3 b = w.position(end);
            const double D = std::hypot(b.x, b.y);
            const double leave = std::atan2(b.y, b.x) + std::acos(r / D);
            const double turn = 0.5 * kPi + 2.0 * kPi - leave;
            return std::sqrt(4.0 + dz * dz) + r * turn + std::sqrt(D * D - r * r + dz * dz);
        }
    };

} // namespace

TEST_CASE("a sheave slid along its axle keeps the turn the rope has round it") {
    Wound k;
    CHECK_MESSAGE(std::fabs(k.w.ropeSpan(k.rope) - k.span(0.0)) < 1e-9, "wound past three quarters of a turn");
    const std::vector<RopePoint> slid{fixedAt(k.a), sheaveAt(Vec3{0, 0, 5e-4}, Wound::r, kZ, -1),
                                      on(k.w, k.end, k.w.position(k.end))};
    REQUIRE(k.w.setRopeRoute(k.rope, slid));
    k.carry(Vec3{});
    CHECK_MESSAGE(std::fabs(k.w.ropeSpan(k.rope) - k.span(5e-4)) < 1e-9,
                  "slid half a millimetre along its axle, it keeps its whole turn, not a fresh one taken short");
}

TEST_CASE("a sheave added with its side given is laid alone: the others keep their turns") {
    Wound k;
    // Off the rope's way, on the side it would have to bend back round: added, it doesn't touch.
    const std::vector<RopePoint> more{fixedAt(k.a), sheaveAt(Vec3{}, Wound::r, kZ, -1),
                                      sheaveAt(Vec3{1, 1.5, 0}, 0.05, kZ, 1), on(k.w, k.end, k.w.position(k.end))};
    REQUIRE(k.w.setRopeRoute(k.rope, more));
    k.carry(Vec3{});
    RopeBend path[4];
    REQUIRE(k.w.ropePath(k.rope, path) == 4);
    CHECK_MESSAGE(!path[2].touching, "the new sheave the rope would bend back round is off it");
    CHECK_MESSAGE(std::fabs(k.w.ropeSpan(k.rope) - k.span(0.0)) < 1e-9, "and the wound one keeps its turn");
}

TEST_CASE("a guarded sheave bent back bears its rope on its rim where the straight way passes nearest") {
    World w;
    constexpr double r = 0.1;
    // Clockwise over the top of the sheave, its ends 0.4 m above the top: bent back off it. Unguarded the rope runs
    // straight between its ends, 2 m; guarded it bears on the top of the rim, two straights of sqrt(1 + 0.4²).
    std::vector<RopePoint> loose{fixedAt(Vec3{-1, 0.5, 0}), sheaveAt(Vec3{}, r, kZ, -1), fixedAt(Vec3{1, 0.5, 0})};
    std::vector<RopePoint> kept = loose;
    kept[1].guarded = true;
    RopeBend path[3];
    const double straight = w.routeSpan(loose, path);
    CHECK_MESSAGE((std::fabs(straight - 2.0) < 1e-12 && !path[1].touching), "unguarded, the rope comes off it");
    const double bent = w.routeSpan(kept, path);
    CHECK_MESSAGE(std::fabs(bent - 2.0 * std::sqrt(1.16)) < 1e-12, "guarded, it runs round the top of the rim");
    CHECK_MESSAGE(
        (path[1].touching && length(path[1].in - Vec3{0, r, 0}) < 1e-12 && length(path[1].out - Vec3{0, r, 0}) < 1e-12),
        "through that one point, as an eye there");

    // Lopsided, against a sweep of the whole rim: no point of it makes the way shorter.
    kept[0] = fixedAt(Vec3{-2, 0.5, 0});
    kept[2] = fixedAt(Vec3{1, 0.25, 0});
    const double span = w.routeSpan(kept, path);
    double least = 1e9;
    for (int i = 0; i < 200000; ++i) {
        const double phi = 2.0 * kPi * i / 200000.0;
        const Vec3 at{r * std::cos(phi), r * std::sin(phi), 0};
        least = std::min(least, length(kept[0].position - at) + length(kept[2].position - at));
    }
    CHECK_MESSAGE(std::fabs(span - least) < 1e-8, "the rim point it bears on is the one that makes the way shortest");

    // Its ends brought down through the top's height, the rope goes from the guard back onto the sheave without a jump:
    // a tenth of a micrometre either side, both 2 m to a part in a billion.
    kept[0] = fixedAt(Vec3{-1, r + 1e-7, 0});
    kept[2] = fixedAt(Vec3{1, r + 1e-7, 0});
    const double above = w.routeSpan(kept, path);
    kept[0] = fixedAt(Vec3{-1, r - 1e-7, 0});
    kept[2] = fixedAt(Vec3{1, r - 1e-7, 0});
    const double below = w.routeSpan(kept, path);
    CHECK_MESSAGE((std::fabs(above - 2.0) < 1e-9 && std::fabs(below - 2.0) < 1e-9 && path[1].touching),
                  "on either side of straight, the same length");
}

TEST_CASE("a block thrown up through its rope's line is caught by its guarded sheave, and never comes off") {
    // Weightless: a 20 kg block hung in a bight between two points a metre either side, its sheave under the rope,
    // flung up at 2 m/s. Past the line the rope bends back over the sheave. Guarded, it bears on the bottom of the rim
    // and the block stops where the rope's length runs out: L = 2 sqrt(1 + (y - r)²), so y = r + sqrt(L²/4 - 1).
    constexpr double r = 0.1;
    const auto thrown = [&](bool guarded, double &top, bool &touching) {
        World w(weightless());
        const BodyId block = box(w, Vec3{0, -0.5, 0}, 20.0, Vec3{0.15, 0.15, 0.15});
        RopePoint sheave = sheaveAt(Vec3{}, r, kZ, 1);
        sheave.body = block;
        sheave.guarded = guarded;
        const std::vector<RopePoint> route{fixedAt(Vec3{-1, 0, 0}), sheave, fixedAt(Vec3{1, 0, 0})};
        const double length = w.routeSpan(route);
        const RopeId rp = rope(w, rigid(length), route);
        REQUIRE(w.setVelocity(block, Vec3{0, 2, 0}, Vec3{}));
        top = -1e9;
        for (int i = 0; i < int(std::lround(2.0 / kDt)); ++i) {
            w.step(kDt);
            top = std::max(top, w.position(block).y);
        }
        RopeBend path[3];
        REQUIRE(w.ropePath(rp, path) == 3);
        touching = path[1].touching;
        return length;
    };
    double top = 0.0, flown = 0.0;
    bool on = false, off = true;
    const double length = thrown(true, top, on);
    thrown(false, flown, off);
    const double reach = r + std::sqrt(length * length / 4.0 - 1.0);
    CHECK_MESSAGE((top < reach + 1e-3 && top > 0.0 && on),
                  "guarded, the rope catches it past the line, and is on its sheave");
    CHECK_MESSAGE((flown > 3.0 && !off), "unguarded, the rope lets it fly on, off its sheave");
}

TEST_CASE("a point slid less than a millimetre along a sleeping load leaves it asleep") {
    World w;
    const BodyId load = ball(w, Vec3{0, -2, 0}, 50.0);
    const RopeId r = rope(w, rigid(2.0), {fixedAt(Vec3{}), on(w, load, Vec3{0, -2, 0})});
    run(w, 10.0);
    REQUIRE(w.asleep(load));
    const Vec3 at = w.position(load);
    REQUIRE(w.setRopeRoute(r, std::vector<RopePoint>{fixedAt(Vec3{}), on(w, load, at + Vec3{5e-4, 0, 0})}));
    CHECK_MESSAGE(w.asleep(load), "half a millimetre along it, it sleeps on");
    REQUIRE(w.setRopeRoute(r, std::vector<RopePoint>{fixedAt(Vec3{}), on(w, load, at + Vec3{5e-3, 0, 0})}));
    CHECK_MESSAGE(!w.asleep(load), "five millimetres, it wakes");
}

TEST_CASE("a sliding sheave lies where the rope crosses its axle, the straights either side unfolded flat") {
    World w;
    // In from (-2, r) at the top of the sheave, clockwise a quarter turn, out at (r, 0) toward (r, -2): 2 m each side
    // in the plane square to the axle, the ends at -1 and 3 along it. Unfolded, the shortest way crosses the axle at 1.
    constexpr double r = 0.1;
    RopePoint sheave = sheaveAt(Vec3{}, r, kZ, -1);
    sheave.slideMin = -5.0;
    sheave.slideMax = 5.0;
    const std::vector<RopePoint> route{fixedAt(Vec3{-2, r, -1}), sheave, fixedAt(Vec3{r, -2, 3})};
    CHECK_MESSAGE(std::fabs(w.routeSpan(route) - (2.0 * std::sqrt(8.0) + r * kPi / 2.0)) < 1e-12, "it slides to 1");
    std::vector<RopePoint> stopped = route;
    stopped[1].slideMax = 0.5;
    const double held = std::sqrt(4.0 + 2.25) + std::sqrt(4.0 + 6.25) + r * kPi / 2.0;
    CHECK_MESSAGE(std::fabs(w.routeSpan(stopped) - held) < 1e-12, "and no further than it may");
}

TEST_CASE("a rope over a sliding sheave pulls its body square to the axle, never along it") {
    // Weightless, and kept from turning: the sheave's body flung away from two fixed points either side of it, at -1
    // and 3 along the axle, and stopped by a taut rope between them. Sliding, the two straights' pulls along the axle
    // cancel; fixed at 0, the longer one wins.
    const auto alongAxle = [](double slide) {
        World w(weightless());
        const BodyId body = ball(w, Vec3{}, 10.0);
        w.setFixedRotation(body, true);
        RopePoint sheave = on(w, body, Vec3{});
        sheave.radius = 0.1;
        sheave.axis = kZ;
        sheave.side = -1;
        sheave.slideMin = -slide;
        sheave.slideMax = slide;
        const std::vector<RopePoint> route{fixedAt(Vec3{-2, 0.1, -1}), sheave, fixedAt(Vec3{0.1, -2, 3})};
        w.addRope(rigid(w.routeSpan(route)), route);
        w.setVelocity(body, Vec3{1, 1, 0}, Vec3{});
        w.step(kDt);
        const Vec3 v = w.velocity(body);
        REQUIRE_MESSAGE(v.x + v.y < 1.0, "the rope stops it");
        return v.z;
    };
    CHECK_MESSAGE(std::fabs(alongAxle(5.0)) < 1e-9, "sliding, it is pulled square to its axle");
    CHECK_MESSAGE(std::fabs(alongAxle(0.0)) > 1e-3, "fixed, along it too");
}

TEST_CASE("spools at both ends wind in twice as fast") {
    Winch k;
    RopeDesc d = rigid(3.0);
    d.speed = 0.25;
    d.spool = RopeSpool::Both;
    k.load = ball(k.w, Vec3{0, -3, 0}, 50.0);
    k.rope = rope(k.w, d, {fixedAt(Vec3{}), on(k.w, k.load, Vec3{0, -3, 0})});
    k.w.setSpoolLever(k.rope, -1.0);
    run(k.w, 1.0);
    CHECK(std::fabs(k.w.velocity(k.load).y - 0.5) < 5e-3);
}

namespace {

    // A NaN in a swept rope's impulse, once its sweeps are done.
    void poisonRope(World::Impl &I, int substep, FaultPhase phase) {
        if (phase != FaultPhase::Contacts || substep != 4) return;
        for (std::size_t island = 0; island < std::size_t(I.islands); ++island) {
            Slice<RopePrep> &ropes = I.islandRows[island].ropes;
            if (ropes.empty()) continue;
            ropes[0].lambda = std::numeric_limits<double>::quiet_NaN();
            return;
        }
    }

} // namespace

TEST_CASE("a rope gone wrong is put back with its island, and its spool's length with it") {
    Winch k;
    RopeDesc d = rigid(3.0);
    d.speed = 1.0;
    winch(k, 100.0, d);
    run(k.w, 1.0);
    k.w.setSpoolLever(k.rope, -1.0);
    const double length = k.w.ropeLength(k.rope);
    const Vec3 at = k.w.position(k.load);
    testing::phaseHook = poisonRope;
    k.w.step(kDt);
    testing::phaseHook = nullptr;
    REQUIRE(k.w.faults().size() == 1);
    CHECK(k.w.ropeLength(k.rope) == length);
    CHECK((k.w.position(k.load) == at));
    run(k.w, 1.0);
    CHECK_MESSAGE(k.w.faults().empty(), "and it carries on winding");
    CHECK(std::fabs(k.w.velocity(k.load).y - 1.0) < 1e-2);
}

TEST_CASE("a winch raises a hinged boom by a rope at its tip: a spool held in the boom's own solve") {
    World w;
    const BodyId boom = rodBetween(w, Vec3{0, 0, 0}, Vec3{2, 0, 0}, 50.0);
    w.addJoint(jointAt(w, JointType::Hinge, BodyId{}, boom, Vec3{0, 0, 0}, kZ));
    RopeDesc d = rigid(std::sqrt(8.0));
    d.spool = RopeSpool::Start;
    d.speed = 0.2;
    d.maxForce = 2000.0;
    const RopeId r = rope(w, d, {fixedAt(Vec3{0, 2, 0}), on(w, boom, Vec3{2, 0, 0})});
    run(w, 0.5);
    w.setSpoolLever(r, -1.0);
    const auto tip = [&] { return w.position(boom) + w.orientation(boom) * Vec3{1, 0, 0}; };
    const double before = tip().y;
    double stretch = 0.0;
    for (int s = 0; s < 120; ++s) {
        w.step(kDt);
        stretch = std::max(stretch, w.ropeSpan(r) - w.ropeLength(r));
    }
    CHECK_MESSAGE(w.ropeInfo(r).machine >= 0, "the boom's solve holds the rope, spool and all");
    CHECK_MESSAGE(tip().y > before + 0.2, "winding in raises the boom");
    CHECK_MESSAGE(std::fabs(length(tip() - Vec3{0, 2, 0}) - w.ropeLength(r)) < 1e-4, "on the rope that is out");
    CHECK_MESSAGE(stretch < 1e-4, "which never stretches");

    // Too weak: 100 N at the tip can't hold 490 N·m about the hinge. It lets the boom down, slipping.
    World weak;
    const BodyId b2 = rodBetween(weak, Vec3{0, 0, 0}, Vec3{2, 0, 0}, 50.0);
    weak.addJoint(jointAt(weak, JointType::Hinge, BodyId{}, b2, Vec3{0, 0, 0}, kZ));
    d.maxForce = 100.0;
    d.brakeForce = 100.0;
    const RopeId r2 = rope(weak, d, {fixedAt(Vec3{0, 2, 0}), on(weak, b2, Vec3{2, 0, 0})});
    run(weak, 0.5);
    CHECK_MESSAGE(weak.ropeInfo(r2).slipping, "the brake slips");
    CHECK_MESSAGE(std::fabs(weak.ropeTension(r2) / 100.0 - 1.0) < 1e-2, "holding back with all it has");
    CHECK(weak.ropeLength(r2) > std::sqrt(8.0) + 0.1);
}

TEST_CASE("a winch wound tight inside one machine turns it nowhere: the drum pulls where the rope leaves it") {
    // Weightless, and nothing but the machine: a frame with a drum at one end, a block on a slide along it, the winch
    // winding the block against the slide's end at 1 MN. Its parts only pull on each other, so it keeps still. Pulled
    // at the drum's centre instead, the drum and the block would be pulled along two lines the drum's radius apart: a
    // couple of 1 MN × 0.2 m turning the frame by itself.
    World w(weightless());
    const BodyId frame = box(w, Vec3{0, 0, 0}, 100.0, Vec3{1.0, 0.2, 0.2});
    const BodyId block = box(w, Vec3{0.5, 0, 0}, 10.0, Vec3{0.1, 0.1, 0.1});
    JointDesc slide = jointAt(w, JointType::Slider, frame, block, Vec3{0.5, 0, 0}, Vec3{1, 0, 0});
    slide.min = -0.3;
    slide.max = 0.3;
    w.addJoint(slide);
    RopeDesc d = rigid(2.0);
    d.spool = RopeSpool::Start;
    d.speed = 1.0;
    d.maxForce = 1.0e6;
    RopePoint drum = on(w, frame, Vec3{-0.9, 0.0, 0});
    drum.radius = 0.2;
    drum.axis = kZ;
    const RopeId r = rope(w, d, {drum, on(w, block, Vec3{0.5, 0, 0})});
    w.setSpoolLever(r, -1.0);
    run(w, 3.0);
    CHECK_MESSAGE(w.ropeInfo(r).machine >= 0, "held in the machine's own solve");
    CHECK_MESSAGE(std::fabs(w.ropeTension(r) / 1.0e6 - 1.0) < 1e-3,
                  "stalled against the slide's end, it pulls with all it has");
    const Vec3 along = conjugate(w.orientation(frame)) * (w.position(block) - w.position(frame));
    CHECK_MESSAGE(std::fabs(along.x - 0.2) < 1e-3, "the block is at the slide's end, 0.3 m in");
    CHECK_MESSAGE(length(w.angularVelocity(frame)) < 1e-6, "the frame doesn't turn");
    CHECK_MESSAGE(length(w.velocity(frame)) < 1e-6, "nor move");
    CHECK_MESSAGE(length(w.velocity(block)) < 1e-6, "nor does the block");
}

TEST_CASE("a winch on a hinged frame pulls a free block from where its rope leaves the drum") {
    // Weightless: a frame hinged to the world at its centre, its drum 0.2 m below the hinge, the rope off the drum's
    // top -- the hinge's own height -- to a free block level with it. The rope's line runs through the hinge, so
    // however hard it pulls it turns the frame not at all. From the drum's centre it would, by 0.2 m × the pull.
    World w(weightless());
    const BodyId frame = box(w, Vec3{0, 0, 0}, 100.0, Vec3{0.5, 0.5, 0.2});
    w.addJoint(jointAt(w, JointType::Hinge, BodyId{}, frame, Vec3{0, 0, 0}, kZ));
    const BodyId block = box(w, Vec3{3, 0, 0}, 10.0, Vec3{0.1, 0.1, 0.1});
    RopeDesc d = rigid(3.0);
    d.spool = RopeSpool::Start;
    d.speed = 1.0;
    d.maxForce = 1.0e4;
    RopePoint drum = on(w, frame, Vec3{0, -0.2, 0});
    drum.radius = 0.2;
    drum.axis = kZ;
    drum.side = -1;
    const RopeId r = rope(w, d, {drum, on(w, block, Vec3{3, 0, 0})});
    w.setSpoolLever(r, -1.0);
    double turned = 0.0;
    for (int s = 0; s < 60; ++s) {
        w.step(kDt);
        turned = std::max(turned, length(w.angularVelocity(frame)));
    }
    RopeBend bends[2];
    REQUIRE(w.ropePath(r, bends) == 2);
    CHECK_MESSAGE(length(bends[0].out - Vec3{0, 0, 0}) < 1e-6,
                  "the rope leaves the drum at its top, level with the hinge");
    CHECK_MESSAGE(w.ropeInfo(r).machine < 0, "between the frame's machine and a free body");
    CHECK_MESSAGE(w.velocity(block).x < -0.5, "the rope pulls the block in");
    CHECK_MESSAGE(turned < 1e-9, "and the frame doesn't turn");
}

TEST_CASE("a rope between two links of one machine is held inside it: it keeps an elbow from opening") {
    World w;
    const BodyId upper = rodBetween(w, Vec3{0, 0, 0}, Vec3{2, 0, 0}, 20.0);
    const BodyId lower = rodBetween(w, Vec3{2, 0, 0}, Vec3{2, -2, 0}, 20.0);
    w.addJoint(jointAt(w, JointType::Hinge, BodyId{}, upper, Vec3{0, 0, 0}, kZ));
    w.addJoint(jointAt(w, JointType::Hinge, upper, lower, Vec3{2, 0, 0}, kZ));
    // Between the links' middles across the elbow's right angle: it may close, never open.
    const RopeId r = rope(w, rigid(std::sqrt(2.0)), {on(w, upper, Vec3{1, 0, 0}), on(w, lower, Vec3{2, -1, 0})});
    double stretch = 0.0, pulled = 0.0;
    for (int s = 0; s < 300; ++s) {
        const Vec3 tip = w.position(lower) + w.orientation(lower) * Vec3{1, 0, 0};
        w.applyForce(lower, w.orientation(lower) * Vec3{0, 300, 0}, tip);
        w.step(kDt);
        stretch = std::max(stretch, w.ropeSpan(r) - std::sqrt(2.0));
        pulled = std::max(pulled, w.ropeTension(r));
    }
    CHECK_MESSAGE(w.ropeInfo(r).machine >= 0, "held in the machine's solve");
    CHECK_MESSAGE(w.stats().machines == 1, "one machine");
    CHECK_MESSAGE(pulled > 100.0, "pushed open, the rope takes the push");
    CHECK_MESSAGE(stretch < 1e-4, "and never stretches");
}

TEST_CASE("a closed route has no ends: round two sheaves it is two straights and a whole turn") {
    // Two sheaves 2 m apart, radii 0.5 and 0.3, the cord round the outside of both.
    std::vector<RopePoint> route(2);
    route[0].radius = 0.5;
    route[0].side = 1;
    route[1].radius = 0.3;
    route[1].side = 1;
    std::vector<RopeBendState> bends(2);
    bends[0].p = Vec3{0, 0, 0};
    bends[1].p = Vec3{2, 0, 0};
    bends[0].n = bends[1].n = kZ;
    const double d = 2.0, dr = 0.5 - 0.3;
    const double straight = std::sqrt(d * d - dr * dr), tilt = std::asin(dr / d);
    const double expected = 2.0 * straight + 0.5 * (kPi + 2.0 * tilt) + 0.3 * (kPi - 2.0 * tilt);
    CHECK(std::fabs(laySpan(route, bends, true, true) - expected) < 1e-12);
    CHECK_MESSAGE((bends[0].touching && bends[1].touching), "both sheaves carry it");
    // Each sheave's tangent points come from the other's last ones, so a first lay leaves a trace in the angles.
    CHECK_MESSAGE(std::fabs(bends[0].theta + bends[1].theta - 2.0 * kPi) < 1e-5, "and between them it turns once");
}
