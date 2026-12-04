#include <cmath>
#include <numbers>
#include <random>

#include <doctest/doctest.h>

#include "host/Host.hpp"
#include "math/Spatial.hpp"
#include "world/Settle.hpp"
#include "world/TestHooks.hpp"
#include "world/WorldImpl.hpp"

using namespace hf;

namespace {

    constexpr double kDt = 1.0 / 60.0;
    constexpr double kTau = 2.0 * std::numbers::pi;
    const Vec3 kAt{0.3, 1.0, -0.2};

    // A record fed a pose that moves as `at` says, for `seconds`: the first time it is settled, or -1.
    template <typename At>
    double settleTime(Settle &s, At at, double seconds, double radius = 0.5) {
        double t = 0.0;
        while (t < seconds) {
            Vec3 c;
            Quat q;
            at(t, c, q);
            if (settleSample(s, c, q, radius, kDt, WorldSettings{})) return t;
            t += kDt;
        }
        return -1.0;
    }

    template <typename X>
    auto along(X x) {
        return [x](double t, Vec3 &c, Quat &q) {
            c = kAt + x(t);
            q = Quat{};
        };
    }

    void run(host::Host &h, double seconds) {
        for (int i = 0; i < int(std::lround(seconds / kDt)); ++i) h.step(kDt);
    }

    // The test's buzz: the solver's own jitter, played into one body's group at the end of each step it is stepped.
    BodyId gBuzzed;
    Vec3 gBuzzAbout;
    double gBuzzAmp = 0.0, gBuzzHertz = 0.0, gBuzzTime = 0.0, gDrift = 0.0;

    void buzz(World::Impl &I, int, FaultPhase phase) {
        if (phase != FaultPhase::EndOfStep) return;
        const BodySlot *b = I.body(gBuzzed);
        if (!b || b->group < 0) return;
        Group &g = I.groups[std::size_t(b->group)];
        if (g.frozen) return;
        gBuzzTime += I.stepDt;
        if (gDrift != 0.0) {
            g.c.y += gDrift * I.stepDt;
            g.v = Vec3{};
            return;
        }
        const double w = kTau * gBuzzHertz;
        g.c = gBuzzAbout + Vec3{gBuzzAmp * std::sin(w * gBuzzTime), 0.0, 0.0};
        g.v = Vec3{gBuzzAmp * w * std::cos(w * gBuzzTime), 0.0, 0.0};
    }

    struct Buzz {
        Buzz(BodyId body, const Vec3 &about, double amp, double hertz) {
            gBuzzed = body;
            gBuzzAbout = about;
            gBuzzAmp = amp;
            gBuzzHertz = hertz;
            gBuzzTime = gDrift = 0.0;
            testing::phaseHook = buzz;
        }
        ~Buzz() { testing::phaseHook = nullptr; }
    };

    // A box in the air, gravity off: nothing but the buzz moves it.
    BodyId floating(host::Host &h) { return h.addBox(kAt, Quat{}, Vec3{0.25, 0.25, 0.25}, 5.0); }

    WorldSettings weightless() {
        WorldSettings s;
        s.gravity = Vec3{};
        return s;
    }

} // namespace

TEST_CASE("a buzz settles at its midpoint") {
    Settle s;
    const double when =
        settleTime(s, along([](double t) { return Vec3{1.4e-3 * std::sin(kTau * 5.0 * t), 0, 0}; }), 5.0);
    CHECK_MESSAGE(when > 0.0, "1.4 mm at 5 Hz is a buzz");
    CHECK_MESSAGE(when < 3.0, "settled in " << when << " s");
    CHECK_MESSAGE(length(settleCentre(s) - kAt) < 5e-5, "at the middle of its swing");
    CHECK(std::fabs(settleHertz(s) - 5.0) < 1.0);
}

TEST_CASE("two buzzes at once, of no common frequency, settle") {
    Settle s;
    const double when =
        settleTime(s, along([](double t) {
                       return Vec3{1e-3 * std::sin(kTau * 4.1 * t) + 0.8e-3 * std::sin(kTau * 6.7 * t + 1.0),
                                   0.5e-3 * std::sin(kTau * 9.0 * t), 0};
                   }),
                   5.0);
    CHECK_MESSAGE(when > 0.0, "a buzz and another");
    CHECK(length(settleCentre(s) - kAt) < 5e-5);
}

TEST_CASE("a swing slower than a buzz never settles, however small") {
    for (const double hertz : {0.25, 0.5, 1.0, 1.5}) {
        for (const double amp : {0.03, 3e-3, 1e-3}) {
            Settle s;
            const double when =
                settleTime(s, along([&](double t) { return Vec3{amp * std::sin(kTau * hertz * t), 0, 0}; }), 20.0);
            CHECK_MESSAGE(when < 0.0, amp * 1000.0 << " mm at " << hertz << " Hz settled at " << when << " s");
        }
    }
}

TEST_CASE("a slow swing with a buzz on it never settles") {
    Settle s;
    const double when = settleTime(
        s,
        along([](double t) { return Vec3{3e-3 * std::sin(kTau * 0.5 * t) + 1e-3 * std::sin(kTau * 7.0 * t), 0, 0}; }),
        20.0);
    CHECK(when < 0.0);
}

TEST_CASE("a creep never settles, buzzing or not") {
    for (const double speed : {0.01, 4e-3, 1e-3})
        for (const double amp : {0.0, 1e-3}) {
            Settle s;
            const double when = settleTime(
                s, along([&](double t) { return Vec3{0, -speed * t + amp * std::sin(kTau * 5.0 * t), 0}; }), 20.0);
            CHECK_MESSAGE(when < 0.0, speed * 1000.0 << " mm/s under a " << amp * 1000.0 << " mm buzz settled");
        }
}

TEST_CASE("a creep too slow to see, a voxel in ten minutes, settles") {
    Settle s;
    CHECK(settleTime(s, along([](double t) { return Vec3{0, -8e-5 * t + 1e-3 * std::sin(kTau * 5.0 * t), 0}; }), 10.0) >
          0.0);
}

TEST_CASE("a buzz too big is motion") {
    Settle s;
    CHECK(settleTime(s, along([](double t) { return Vec3{0.01 * std::sin(kTau * 5.0 * t), 0, 0}; }), 10.0) < 0.0);
}

TEST_CASE("a growing buzz settles only once it stops growing") {
    Settle s;
    const auto amp = [](double t) { return std::min(2e-5 * std::pow(9.0, t), 4e-3); };
    const double grown = std::log(4e-3 / 2e-5) / std::log(9.0);
    const double when =
        settleTime(s, along([&](double t) { return Vec3{amp(t) * std::sin(kTau * 6.0 * t), 0, 0}; }), 10.0);
    CHECK_MESSAGE(when > grown, "settled at " << when << " s, still growing until " << grown);
}

TEST_CASE("a turn buzz settles at its middle orientation") {
    const Quat q0 = normalize(Quat{0.9, 0.1, 0.3, -0.2});
    Settle s;
    const double when = settleTime(
        s,
        [&](double t, Vec3 &c, Quat &q) {
            c = kAt;
            q = normalize(rotationVector(Vec3{0, 0.004 * std::sin(kTau * 6.0 * t), 0}) * q0);
        },
        5.0);
    CHECK(when > 0.0);
    CHECK(length(rotationVectorOf(settleOrientation(s) * conjugate(q0))) < 1e-4);
}

TEST_CASE("a steady turn never settles") {
    Settle s;
    CHECK(settleTime(
              s,
              [](double t, Vec3 &c, Quat &q) {
                  c = kAt;
                  q = rotationVector(Vec3{0, 0.02 * t, 0});
              },
              20.0) < 0.0);
}

TEST_CASE("a buzz settles at uneven steps") {
    Settle s;
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> step(1.0 / 60.0, 1.0 / 30.0);
    double t = 0.0, at = -1.0;
    while (t < 5.0 && at < 0.0) {
        const double dt = step(rng);
        t += dt;
        if (settleSample(s, kAt + Vec3{0, 0, 2e-3 * std::sin(kTau * 3.0 * t)}, Quat{}, 0.5, dt, WorldSettings{}))
            at = t;
    }
    CHECK(at > 0.0);
    CHECK(length(settleCentre(s) - kAt) < 1e-4);
}

TEST_CASE("a body buzzing in place falls asleep at its midpoint, and a push wakes it") {
    host::Host h(weightless());
    const BodyId b = floating(h);
    {
        Buzz z(b, kAt, 1.5e-3, 5.0);
        double slept = -1.0;
        for (int i = 0; i < 300 && slept < 0.0; ++i) {
            h.step(kDt);
            if (h.world.asleep(b)) slept = i * kDt;
        }
        CHECK_MESSAGE(slept > 0.0, "a buzz forever, never still, sleeps");
        CHECK(slept < 4.0);
        CHECK_MESSAGE(length(h.world.centerOfMass(b) - kAt) < 5e-5, "where it buzzed about");
        CHECK(h.world.velocity(b) == Vec3{});
        run(h, 1.0);
        CHECK(h.world.asleep(b));
    }
    h.world.applyForce(b, Vec3{100, 0, 0}, h.world.centerOfMass(b));
    h.step(kDt);
    CHECK(!h.world.asleep(b));
}

TEST_CASE("with settling off, a buzz keeps it awake") {
    WorldSettings s = weightless();
    s.settling = false;
    host::Host h(s);
    const BodyId b = floating(h);
    Buzz z(b, kAt, 1.5e-3, 5.0);
    run(h, 6.0);
    CHECK(!h.world.asleep(b));
}

TEST_CASE("a buzz held by the hand stays awake") {
    host::Host h(weightless());
    const BodyId b = floating(h);
    GrabDesc d;
    d.maxForce = 1.0;
    const GrabId g = h.world.grab(b, Vec3{}, d);
    REQUIRE(g.valid());
    h.world.setGrabTarget(g, kAt);
    Buzz z(b, kAt, 1.5e-3, 5.0);
    run(h, 6.0);
    CHECK(!h.world.asleep(b));
}

TEST_CASE("a slow pendulum keeps swinging, a hinged buzz sleeps") {
    host::Host h;
    const Vec3 pivot{0, 2.0, 0};
    const BodyId bob = h.addSphere(pivot + Vec3{std::sin(0.3), -std::cos(0.3), 0}, 0.1, 2.0);
    h.addJoint(h.jointAt(JointType::Hinge, BodyId{}, bob, pivot, Vec3{0, 0, 1}));
    double low = 1.0, high = -1.0;
    for (int i = 0; i < 20 * 60; ++i) {
        h.step(kDt);
        REQUIRE_MESSAGE(!h.world.asleep(bob), "asleep mid-swing at " << i * kDt << " s");
        if (i > 15 * 60) {
            low = std::min(low, h.world.centerOfMass(bob).x);
            high = std::max(high, h.world.centerOfMass(bob).x);
        }
    }
    CHECK_MESSAGE(high - low > 0.3, "still swinging after 20 s: " << high - low << " m");
}

TEST_CASE("a body put to sleep settled is counted once, and read the step before") {
    host::Host h(weightless());
    const BodyId b = floating(h);
    Buzz z(b, kAt, 1.5e-3, 5.0);
    int settled = 0;
    Settling r;
    for (int i = 0; i < 300; ++i) {
        const Settling before = h.world.settling(b);
        h.step(kDt);
        if (h.world.stats().settled > 0) r = before;
        settled += h.world.stats().settled;
    }
    CHECK(h.world.asleep(b));
    CHECK(settled == 1);
    CHECK_MESSAGE(r.seconds >= kSettleBlock * kSettleBlocks, "its run had held: " << r.seconds);
    CHECK(r.amplitude > 1e-3);
    CHECK(r.amplitude < 2e-3);
    CHECK(std::fabs(r.hertz - 5.0) < 1.0);
    CHECK(h.world.settling(b).amplitude == 0.0);
}

TEST_CASE("put to sleep at its midpoint, stepped beside something awake, it wakes once it moves off it") {
    host::Host h(weightless());
    const BodyId b = floating(h);
    Buzz z(b, kAt, 1.5e-3, 5.0);
    for (int i = 0; i < 300 && !h.world.asleep(b); ++i) h.step(kDt);
    REQUIRE(h.world.asleep(b));
    gBuzzAmp = 0.0; // stepped again, the buzz would wake it: here it holds still, about where it was put
    // Something awake gliding past a centimetre off it: the sleeper is stepped with it every step.
    const BodyId other = h.addBox(kAt + Vec3{0.51, 0, -0.2}, Quat{}, Vec3{0.25, 0.25, 0.25}, 5.0);
    h.world.setVelocity(other, Vec3{0, 0, 0.05}, Vec3{});
    run(h, 0.5);
    REQUIRE(!h.world.asleep(other));
    CHECK_MESSAGE(h.world.asleep(b), "still where it was put, it sleeps on");
    // Then it creeps, never fast enough to look awake.
    gDrift = 8e-3;
    int woke = -1;
    for (int i = 0; i < 60 && woke < 0; ++i) {
        h.step(kDt);
        if (!h.world.asleep(b)) woke = i;
    }
    CHECK_MESSAGE(woke >= 0, "it wakes");
    CHECK_MESSAGE(woke < 6, "within half a millimetre: " << woke << " steps");
}

TEST_CASE("a drive stalled against something short of its target lets its machine sleep") {
    host::Host h;
    const Vec3 pivot{0, 1.0, 0};
    const BodyId arm = h.addBox(pivot + Vec3{1.0, 0, 0}, Quat{}, Vec3{1.0, 0.05, 0.05}, 50.0);
    h.addBox(Vec3{1.6, 1.4, 0}, Quat{}, Vec3{0.2, 0.05, 0.3}, 0.0);
    JointDesc servo = h.jointAt(JointType::Servo, BodyId{}, arm, pivot, Vec3{0, 0, 1});
    servo.speed = 0.5;
    servo.target = 0.6;
    const JointId drive = h.addJoint(servo);
    run(h, 6.0);
    CHECK_MESSAGE(h.world.jointPosition(drive) < 0.4, "the block stops it short");
    CHECK_MESSAGE(h.world.asleep(arm), "and pressed there, still, it sleeps");
}

TEST_CASE("with rest damping, a slow pendulum dies away and then sleeps") {
    WorldSettings s;
    s.restDamping = 0.5;
    s.settleStill = 2e-3;
    s.settleDrift = 1e-3;
    s.settleCreep = 1e-3;
    host::Host h(s);
    const Vec3 pivot{0, 2.0, 0};
    const BodyId bob = h.addSphere(pivot + Vec3{std::sin(0.04), -std::cos(0.04), 0}, 0.1, 2.0);
    h.addJoint(h.jointAt(JointType::Hinge, BodyId{}, bob, pivot, Vec3{0, 0, 1}));
    run(h, 2.0);
    CHECK_MESSAGE(!h.world.asleep(bob), "still swinging at 2 s");
    run(h, 28.0);
    CHECK_MESSAGE(h.world.asleep(bob), "asleep by 30 s");
}

TEST_CASE("rest damping leaves a fall from rest alone") {
    const auto fallen = [](double damping) {
        WorldSettings s;
        s.restDamping = damping;
        host::Host h(s);
        const BodyId box = h.addBox(Vec3{0, 5.0, 0}, Quat{}, Vec3{0.2, 0.2, 0.2}, 5.0);
        run(h, 0.5);
        return h.world.centerOfMass(box).y;
    };
    CHECK(fallen(0.5) == fallen(0.0));
}
