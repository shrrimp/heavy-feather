#include <cmath>
#include <cstring>
#include <functional>
#include <memory>
#include <thread>
#include <vector>

#include <doctest/doctest.h>

#include "Builders.hpp"
#include "hf/World.hpp"
#include "host/Host.hpp"

using namespace hf;
using namespace build;

namespace {

    const Vec3 kHalf{0.5, 0.5, 0.5};

    bool allAsleep(host::Host &h, const std::vector<BodyId> &bodies) {
        for (BodyId b : bodies)
            if (!h.world.asleep(b)) return false;
        return true;
    }

    // Steps until every body sleeps, or the time is up; the seconds it took, or more than the time if it never did.
    double secondsToSleep(host::Host &h, const std::vector<BodyId> &bodies, double limit) {
        for (int i = 1; i <= int(std::lround(limit / kDt)); ++i) {
            h.step(kDt);
            if (allAsleep(h, bodies)) return i * kDt;
        }
        return 2.0 * limit;
    }

    // Every index on a thread of its own, the way a host's workers share out a loop.
    void threaded(World &w) {
        w.setParallel([](std::size_t n, const std::function<void(std::size_t)> &f) {
            std::vector<std::thread> helpers;
            for (std::size_t i = 1; i < n; ++i) helpers.emplace_back(f, i);
            if (n > 0) f(0);
            for (std::thread &t : helpers) t.join();
        });
    }

    // Two chains of three hung from a kinematic beam and from the world, a stack on a kinematic platform and one on
    // the ground: four islands, each kinematic body read by one of them. With the plank, a kinematic one between the
    // stacks just touching both, read by two.
    struct Islands {
        host::Host h;
        BodyId beam, platform, plank;
        std::vector<BodyId> bodies;

        explicit Islands(bool withPlank) {
            beam = h.addBox(Vec3{0, 4, 0}, Quat{}, Vec3{0.6, 0.1, 0.1}, 20.0);
            const auto hang = [&](BodyId from, double x) {
                BodyId above = from;
                for (int k = 0; k < 3; ++k) {
                    const double top = 3.9 - 0.8 * k;
                    const BodyId rod = h.addBox(Vec3{x + 0.35, top - 0.05, 0}, Quat{}, Vec3{0.35, 0.05, 0.05}, 5.0);
                    h.addJoint(h.jointAt(JointType::Hinge, above, rod, Vec3{x, top - 0.05, 0}, Vec3{0, 0, 1}));
                    bodies.push_back(rod);
                    above = rod;
                }
            };
            hang(beam, 0.0);
            hang(BodyId{}, 4.0);
            platform = h.addBox(Vec3{8, 0.25, 0}, Quat{}, Vec3{1.0, 0.25, 1.0}, 50.0);
            for (int k = 0; k < 3; ++k) {
                bodies.push_back(h.addBox(Vec3{8, 1.0 + 1.0 * k, 0}, Quat{}, kHalf, 10.0));
                bodies.push_back(h.addBox(Vec3{12, 0.5 + 1.0 * k, 0}, Quat{}, kHalf, 10.0));
            }
            if (withPlank) plank = h.addBox(Vec3{10, 1.5, 0}, Quat{}, Vec3{1.48, 0.1, 0.4}, 30.0);
            for (BodyId b : {beam, platform, plank})
                if (b.valid()) h.world.setKinematic(b, true);
        }

        // The beam swings round and the platform rises; the plank nudges the stacks.
        void step(int i) {
            const double t = i * kDt;
            h.world.setPose(beam, Vec3{0.3 * std::sin(2.0 * t), 4, 0},
                            angleAxis(0.4 * std::sin(1.5 * t), Vec3{0, 0, 1}));
            h.world.setPose(platform, Vec3{8, 0.25 + 0.2 * std::sin(t), 0}, Quat{});
            if (plank.valid()) h.world.setPose(plank, Vec3{10 + 0.03 * std::sin(3.0 * t), 1.5, 0}, Quat{});
            h.step(kDt);
        }

        std::vector<double> state() const {
            std::vector<double> s;
            for (BodyId b : bodies) {
                const Vec3 p = h.world.position(b), v = h.world.velocity(b), w = h.world.angularVelocity(b);
                const Quat q = h.world.orientation(b);
                s.insert(s.end(), {p.x, p.y, p.z, q.w, q.x, q.y, q.z, v.x, v.y, v.z, w.x, w.y, w.z});
            }
            return s;
        }
    };

    bool sameBits(const std::vector<double> &a, const std::vector<double> &b) {
        return a.size() == b.size() && std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0;
    }

} // namespace

TEST_CASE("a stack of ten boxes on the rigid budget settles and sleeps within three seconds") {
    host::Host h;
    std::vector<BodyId> boxes;
    for (int i = 0; i < 10; ++i) boxes.push_back(h.addBox(Vec3{0, 0.5 + 1.0 * i, 0}, Quat{}, kHalf, 10.0));
    const double t = secondsToSleep(h, boxes, 3.0);
    CHECK_MESSAGE(t <= 3.0, "asleep within three seconds");
    const Vec3 top = h.world.position(boxes.back());
    CHECK_MESSAGE((std::fabs(top.x) < 0.01 && std::fabs(top.z) < 0.01), "standing straight");
    CHECK_MESSAGE(std::fabs(top.y - 9.5) < 0.05, "and as tall as it was built");
}

TEST_CASE("a pyramid of fifty-five boxes on the rigid budget settles and sleeps within three seconds") {
    host::Host h;
    std::vector<BodyId> boxes;
    for (int row = 0; row < 10; ++row)
        for (int i = 0; i < 10 - row; ++i)
            boxes.push_back(h.addBox(Vec3{1.05 * (i - 0.5 * (9 - row)), 0.5 + 1.0 * row, 0}, Quat{}, kHalf, 10.0));
    REQUIRE(boxes.size() == 55);
    const double t = secondsToSleep(h, boxes, 3.0);
    CHECK_MESSAGE(t <= 3.0, "asleep within three seconds");
    CHECK_MESSAGE(std::fabs(h.world.position(boxes.back()).y - 9.5) < 0.1, "with its top box still on top");
}

TEST_CASE("an island holding a machine keeps the machine budget, and the rows say which is which") {
    host::Host h;
    // A pendulum hanging onto a box, and a pile of boxes well away: one island of each kind.
    const BodyId arm = h.addBox(Vec3{0, 2.0, 0}, Quat{}, Vec3{0.1, 1.0, 0.1}, 5.0);
    h.addJoint(h.jointAt(JointType::Hinge, BodyId{}, arm, Vec3{0, 3.0, 0}, Vec3{0, 0, 1}));
    h.addBox(Vec3{0, 0.5, 0}, Quat{}, kHalf, 10.0);
    for (int i = 0; i < 3; ++i) h.addBox(Vec3{8, 0.5 + 1.0 * i, 0}, Quat{}, kHalf, 10.0);
    h.step(kDt);
    const WorldStats s = h.world.stats();
    CHECK_MESSAGE(s.islands == 2, "two islands");
    CHECK_MESSAGE(s.machineRows > 0, "the machine's swept rows");
    CHECK_MESSAGE(s.rigidRows > 0, "and the pile's");
}

TEST_CASE("a step's profile is off unless asked for, and adds up when it is") {
    host::Host h;
    for (int i = 0; i < 5; ++i) h.addBox(Vec3{0, 0.5 + 1.0 * i, 0}, Quat{}, kHalf, 10.0);
    h.step(kDt);
    CHECK_MESSAGE(h.world.stats().profile.total == 0.0, "nothing timed by default");
    WorldSettings settings = h.world.settings();
    settings.profile = true;
    h.world.setSettings(settings);
    h.step(kDt);
    const StepProfile p = h.world.stats().profile;
    CHECK_MESSAGE(p.total > 0.0, "a step takes some time");
    CHECK_MESSAGE(std::fabs(p.begin + p.machines + p.contacts + p.positions + p.integrate + p.relax + p.end - p.total) <
                      1e-9,
                  "and its phases add up to it");
}

TEST_CASE("rigid islands can take fewer sub-steps than the machines beside them") {
    const auto build = [](int rigidSubsteps, BodyId &box, BodyId &bob) {
        WorldSettings s;
        s.rigidSubsteps = rigidSubsteps;
        auto w = std::make_unique<World>(s);
        BodyDesc d;
        d.position = Vec3{5, 10, 0};
        box = w->addBody(d);
        bob = rodBetween(*w, Vec3{0, 3, 0}, Vec3{1, 3, 0}, 2.0);
        w->addJoint(jointAt(*w, JointType::Hinge, BodyId{}, bob, Vec3{0, 3, 0}, Vec3{0, 0, 1}));
        return w;
    };
    BodyId box4, bob4, box16, bob16;
    auto four = build(4, box4, bob4), sixteen = build(0, box16, bob16);
    const int steps = 30;
    for (int i = 0; i < steps; ++i) {
        four->step(kDt);
        sixteen->step(kDt);
    }
    // Semi-implicit Euler at a quarter step: after N sub-steps of h, y drops g h² N (N + 1) / 2.
    const double h = kDt / 4, N = 4.0 * steps;
    CHECK_MESSAGE(std::fabs(four->position(box4).y - (10.0 - 9.81 * h * h * N * (N + 1) / 2)) < 1e-9,
                  "the free box falls on four sub-steps a step");
    CHECK_MESSAGE((four->position(bob4) == sixteen->position(bob16)), "the pendulum beside it on sixteen, bit for bit");
}

TEST_CASE("islands on the host's threads see their kinematic bodies move as they do one after another") {
    for (bool withPlank : {false, true}) {
        CAPTURE(withPlank);
        Islands serial(withPlank), shared(withPlank);
        threaded(shared.h.world);
        bool same = true;
        int firstDiff = -1, islands = 0;
        for (int i = 0; i < 120 && same; ++i) {
            serial.step(i);
            shared.step(i);
            if (i == 0) islands = serial.h.world.stats().islands;
            same = sameBits(serial.state(), shared.state());
            if (!same) firstDiff = i;
        }
        CAPTURE(firstDiff);
        CHECK_MESSAGE(islands == 4, "four islands, the kinematic bodies in none");
        CHECK_MESSAGE(same, "every body to the last bit, every step");
        CHECK_MESSAGE(serial.h.world.position(serial.bodies[0]).x != 0.35, "the beam swung its chain");
    }
}
