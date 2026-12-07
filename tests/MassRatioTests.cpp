#include <cmath>
#include <numbers>
#include <vector>

#include <doctest/doctest.h>

#include "Builders.hpp"
#include "hf/World.hpp"
#include "host/Host.hpp"
#include "world/TestHooks.hpp"
#include "world/WorldImpl.hpp"

using namespace hf;
using namespace build;

namespace {

    constexpr double kG = 9.81;
    const Vec3 kCrate{0.4, 0.4, 0.4};
    const Vec3 kPallet{0.6, 0.072, 0.4}; // a euro pallet's footprint
    const Vec3 kBag{0.55, 0.5, 0.4};

    // How far the body's up axis leans off vertical, in degrees.
    double tilt(const World &w, BodyId b) {
        const Vec3 up = w.orientation(b) * Vec3{0, 1, 0};
        return std::acos(std::min(1.0, up.y)) * 180.0 / std::numbers::pi;
    }

    double sideways(const World &w, BodyId b, const Vec3 &from) {
        const Vec3 d = w.position(b) - from;
        return std::hypot(d.x, d.z);
    }

    // Steps until every body sleeps, at most the given time; the worst lean along the way.
    double settle(host::Host &h, const std::vector<BodyId> &bodies, double seconds) {
        double worst = 0.0;
        for (int i = 0; i < int(seconds / kDt); ++i) {
            h.step(kDt);
            bool asleep = true;
            for (BodyId b : bodies) {
                worst = std::max(worst, tilt(h.world, b));
                asleep = asleep && h.world.asleep(b);
            }
            if (asleep) break;
        }
        return worst;
    }

    bool wentExact = false;
    void watchExact(World::Impl &I, int, FaultPhase) {
        for (std::uint8_t heavy : I.heavyIsland) wentExact = wentExact || heavy;
    }

} // namespace

TEST_CASE("a heavy load set down on a light pallet stays level and sleeps") {
    for (const double ratio : {12.0, 56.0, 100.0}) {
        CAPTURE(ratio);
        wentExact = false;
        testing::phaseHook = watchExact;
        host::Host h;
        const BodyId pallet = h.addBox(Vec3{0, kPallet.y, 0}, Quat{}, kPallet, 25.0);
        const Vec3 at{0, 2 * kPallet.y + kBag.y + 0.05, 0};
        const BodyId bag = h.addBox(at, Quat{}, kBag, 25.0 * ratio);
        const double worst = settle(h, {pallet, bag}, 5.0);
        CHECK(worst < 0.5);
        CHECK(sideways(h.world, bag, at) < 0.01);
        CHECK(h.world.asleep(bag));
        CHECK(h.world.asleep(pallet));
        testing::phaseHook = nullptr;
        CHECK(wentExact);
    }
}

TEST_CASE("a pallet and its load dropped together land level") {
    host::Host h;
    const BodyId pallet = h.addBox(Vec3{0, kPallet.y + 0.1, 0}, Quat{}, kPallet, 25.0);
    const Vec3 at{0, 2 * kPallet.y + kBag.y + 0.1, 0};
    const BodyId bag = h.addBox(at, Quat{}, kBag, 1400.0);
    CHECK(settle(h, {pallet, bag}, 5.0) < 0.5);
    CHECK(sideways(h.world, bag, at) < 0.01);
    CHECK(h.world.asleep(bag));
}

TEST_CASE("a tower of crates ten times apart in mass stands") {
    host::Host h;
    std::vector<BodyId> crates;
    for (int i = 0; i < 6; ++i) {
        const double mass = i % 2 == 0 ? 20.0 : 200.0;
        crates.push_back(h.addBox(Vec3{0, kCrate.y + i * (2 * kCrate.y + 0.05), 0}, Quat{}, kCrate, mass));
    }
    const Vec3 top = h.world.position(crates.back());
    CHECK(settle(h, crates, 6.0) < 0.5);
    CHECK(sideways(h.world, crates.back(), top) < 0.01);
    for (BodyId c : crates) CHECK(h.world.asleep(c));
}

TEST_CASE("a light box on a heavy one is swept as it always was") {
    wentExact = false;
    testing::phaseHook = watchExact;
    host::Host h;
    const BodyId heavy = h.addBox(Vec3{0, kCrate.y, 0}, Quat{}, kCrate, 500.0);
    const Vec3 at{0, 3 * kCrate.y + 0.05, 0};
    const BodyId light = h.addBox(at, Quat{}, kCrate, 10.0);
    CHECK(settle(h, {heavy, light}, 3.0) < 0.1);
    CHECK(sideways(h.world, light, at) < 0.001);
    CHECK(h.world.position(light).y == doctest::Approx(3 * kCrate.y).epsilon(0.01));
    CHECK(h.world.asleep(light));
    testing::phaseHook = nullptr;
    CHECK_FALSE(wentExact);
}

TEST_CASE("a heavy box slides on a light plank as far as its friction lets it, whichever way it goes") {
    // sqrt(0.09 × 1.0) = 0.3 between box and plank; the plank grips the ground at 0.89 and stays put.
    constexpr double kSpeed = 2.0, kMu = 0.3;
    for (const Vec3 way : {Vec3{1, 0, 0}, normalize(Vec3{1, 0, 1})}) {
        CAPTURE(way.z);
        host::Host h;
        const BodyId plank = h.addBox(Vec3{0, 0.05, 0}, Quat{}, Vec3{2.0, 0.05, 2.0}, 10.0, 1.0);
        const BodyId box = h.addBox(Vec3{0, 0.1 + kCrate.y, 0} - 0.6 * way, Quat{}, kCrate, 500.0, 0.09);
        for (int i = 0; i < 20; ++i) h.step(kDt);
        h.world.setVelocity(box, kSpeed * way, Vec3{});
        const Vec3 from = h.world.position(box);
        for (int i = 0; i < 120; ++i) h.step(kDt);
        // v² / 2 mu g along the way it was pushed, and nothing across it.
        const Vec3 d = h.world.position(box) - from;
        CHECK(dot(d, way) == doctest::Approx(kSpeed * kSpeed / (2 * kMu * kG)).epsilon(0.05));
        CHECK(length(d - dot(d, way) * way) < 0.01);
        CHECK(length(h.world.velocity(box)) < 1e-3);
        CHECK(sideways(h.world, plank, Vec3{}) < 0.01);
        CHECK(tilt(h.world, box) < 0.5);
    }
}

TEST_CASE("a heavy box on debris is swept as it always was") {
    wentExact = false;
    testing::phaseHook = watchExact;
    host::Host h;
    const Vec3 chip{0.025, 0.025, 0.025};
    for (const double x : {-0.3, 0.3})
        for (const double z : {-0.3, 0.3}) h.addBox(Vec3{x, chip.y, z}, Quat{}, chip, 0.3);
    h.addBox(Vec3{0, 2 * chip.y + kCrate.y + 0.01, 0}, Quat{}, kCrate, 500.0);
    for (int i = 0; i < 60; ++i) h.step(kDt);
    testing::phaseHook = nullptr;
    CHECK_FALSE(wentExact);
}

namespace {

    double peakWork = 0.0;
    void watchWork(World::Impl &I, int, FaultPhase phase) {
        if (phase != FaultPhase::EndOfStep) return;
        for (double w : I.exactWork) peakWork = std::max(peakWork, w);
    }

} // namespace

TEST_CASE("a heavy pile kept stirred costs no more than its budget a step, and still stands") {
    peakWork = 0.0;
    testing::phaseHook = watchWork;
    host::Host h;
    std::vector<BodyId> loads;
    for (int i = 0; i < 4; ++i) {
        const double x = i * (2 * kPallet.x + 0.01);
        h.addBox(Vec3{x, kPallet.y, 0}, Quat{}, kPallet, 25.0);
        loads.push_back(h.addBox(Vec3{x, 2 * kPallet.y + kBag.y + 0.01, 0}, Quat{}, kBag, 450.0));
    }
    const double top = 2 * kPallet.y + 2 * kBag.y;
    const BodyId walker = h.addBox(Vec3{-0.3, top + 0.15, 0}, Quat{}, Vec3{0.15, 0.15, 0.15}, 80.0);
    std::vector<Vec3> from;
    for (BodyId b : loads) from.push_back(h.world.position(b));
    for (int i = 0; i < int(3.0 / kDt); ++i) {
        const Vec3 v = h.world.velocity(walker);
        h.world.applyForce(walker, Vec3{80.0 * (1.5 - v.x) / kDt, 0.0, 0.0}, h.world.centerOfMass(walker));
        h.step(kDt);
    }
    testing::phaseHook = nullptr;
    MESSAGE("peak exact work a step: " << peakWork);
    CHECK(peakWork > 0.0);
    CHECK(peakWork < 100.0);
    for (std::size_t i = 0; i < loads.size(); ++i) {
        CHECK(tilt(h.world, loads[i]) < 2.0);
        CHECK(sideways(h.world, loads[i], from[i]) < 0.05);
    }
}
