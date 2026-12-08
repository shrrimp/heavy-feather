#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

#include <doctest/doctest.h>

#include "Builders.hpp"
#include "Random.hpp"
#include "hf/World.hpp"

using namespace hf;
using namespace build;

namespace {

    constexpr double kPi = std::numbers::pi;

    WorldSettings weightless() {
        WorldSettings s;
        s.gravity = Vec3{};
        return s;
    }

    BodyId box(World &w, const Vec3 &at, double mass, const Vec3 &half) {
        BodyDesc b;
        b.position = at;
        b.mass = mass;
        b.inertia = boxInertia(mass, half);
        return w.addBody(b);
    }

    // The axis turned by `angle` about z: two sliders this far off parallel.
    Vec3 tilted(double angle) { return Vec3{std::cos(angle), std::sin(angle), 0.0}; }

    // A carriage on a frame by sliders along x at z = ±0.4, the second `skew` rad off the first (none when `skew` < 0),
    // and springs pushing it along x, `push` m from rest, each at `hertz` against the pair's reduced mass. Nothing else in
    // the world.
    struct Carriage {
        World w{weightless()};
        BodyId frame, carriage;
        std::vector<JointId> slides;
        double mFrame, mCarriage;

        Carriage(double frameMass, double carriageMass, double skew, int springs, double hertz, double push)
            : mFrame(frameMass), mCarriage(carriageMass) {
            frame = box(w, Vec3{0, 0, 0}, frameMass, Vec3{1.0, 0.1, 0.5});
            carriage = box(w, Vec3{0, 0.3, 0}, carriageMass, Vec3{0.2, 0.1, 0.5});
            slides.push_back(w.addJoint(jointAt(w, JointType::Slider, frame, carriage, Vec3{0, 0.2, 0.4}, tilted(0.0))));
            if (skew >= 0.0)
                slides.push_back(
                    w.addJoint(jointAt(w, JointType::Slider, frame, carriage, Vec3{0, 0.2, -0.4}, tilted(skew))));
            for (int s = 0; s < springs; ++s) {
                const double z = springs == 1 ? 0.4 : (s == 0 ? 0.4 : -0.4);
                JointDesc spring = jointAt(w, JointType::Spring, frame, carriage, Vec3{-0.5, 0.2, z}, Vec3{1, 0, 0});
                spring.frameB.position = conjugate(w.orientation(carriage)) * (Vec3{0, 0.2, z} - w.position(carriage));
                spring.hertz = hertz;
                spring.damping = 0.0;
                spring.restLength = 0.5 + push;
                w.addJoint(spring);
            }
        }

        double travel() const { return w.jointPosition(slides[0]); }
        Vec3 momentum() const { return mFrame * w.velocity(frame) + mCarriage * w.velocity(carriage); }
        double kinetic() const {
            const Vec3 a = w.velocity(frame), b = w.velocity(carriage);
            return 0.5 * mFrame * dot(a, a) + 0.5 * mCarriage * dot(b, b);
        }
    };

    // The most kinetic energy over `seconds`: a swing's whole energy, once a period.
    double peakEnergy(Carriage &c, double seconds) {
        double most = 0.0;
        for (int s = 0; s < int(std::lround(seconds / kDt)); ++s) {
            c.w.step(kDt);
            most = std::max(most, c.kinetic());
        }
        return most;
    }

    // Seconds to the first turn of the travel, from rest pushed off it: half a period.
    double halfPeriod(Carriage &c, double seconds) {
        double last = c.travel(), t = 0.0;
        bool rising = false;
        for (int s = 0; s < int(std::lround(seconds / kDt)); ++s) {
            c.w.step(kDt);
            t += kDt;
            const double now = c.travel();
            if (now > last + 1e-9) rising = true;
            if (rising && now < last) return t - 0.5 * kDt;
            last = now;
        }
        return -1.0;
    }

} // namespace

TEST_CASE("a carriage on two sliders a hair off parallel moves as on one, at its spring's frequency") {
    // Undamped, pushed from rest, it turns back after half a period: 1 s at 0.5 Hz; and it swings twice the push.
    for (const double skew : {1e-12, 1e-9, 1e-7}) {
        CAPTURE(skew);
        Carriage c(120.0, 135.0, skew, 1, 0.5, 0.1);
        const double start = c.travel();
        const double half = halfPeriod(c, 3.0);
        CHECK_MESSAGE(std::fabs(half - 1.0) < 0.04, "it turns back after half the spring's period");
        CHECK_MESSAGE(std::fabs((c.travel() - start) - 0.2) < 0.02, "it swings twice how far it was pushed off rest");
    }
}

TEST_CASE("two springs on two redundant sliders add, as two springs on one slider do") {
    // Each at 0.5 Hz against the same mass: together √2 × 0.5 Hz, half a period 1 / √2 s.
    Carriage c(120.0, 135.0, 1e-9, 2, 0.5, 0.1);
    CHECK_MESSAGE(std::fabs(halfPeriod(c, 3.0) - 1.0 / std::sqrt(2.0)) < 0.04, "the stiffnesses add");
}

TEST_CASE("a redundant loop's spring moves no machine as a whole") {
    // Nothing outside acts on frame and carriage: their momentum stays zero, and an undamped swing keeps its energy.
    Carriage c(120.0, 135.0, 1e-9, 1, 0.5, 0.1);
    const double first = peakEnergy(c, 2.0);
    double worstMomentum = 0.0, later = 0.0;
    for (int s = 0; s < 480; ++s) {
        c.w.step(kDt);
        worstMomentum = std::max(worstMomentum, length(c.momentum()));
        later = std::max(later, c.kinetic());
    }
    CHECK_MESSAGE(worstMomentum < (120.0 + 135.0) * 1e-6, "no net momentum from inside the machine");
    CHECK_MESSAGE(first > 0.0, "it swings");
    CHECK_MESSAGE(later < 1.02 * first, "no energy from nowhere");
}

TEST_CASE("a second slider a degree off the first binds the slide: held, and no energy from it") {
    // A degree is a real misalignment: sliding would pull the rails apart, so it doesn't slide.
    Carriage c(120.0, 135.0, kPi / 180.0, 1, 0.5, 0.1);
    const double start = c.travel();
    double mostEnergy = 0.0, worstMomentum = 0.0;
    for (int s = 0; s < 300; ++s) {
        c.w.step(kDt);
        mostEnergy = std::max(mostEnergy, c.kinetic());
        worstMomentum = std::max(worstMomentum, length(c.momentum()));
    }
    CHECK_MESSAGE(std::fabs(c.travel() - start) < 1e-3, "the slide stays bound");
    CHECK_MESSAGE(mostEnergy < 1e-6, "nothing moves");
    CHECK_MESSAGE(worstMomentum < (120.0 + 135.0) * 1e-6, "nor does the pair as a whole");
}

TEST_CASE("a loop through a part that slides across keeps that part held, and the slide free") {
    // The carriage slides along x on the frame; a block slides along y on the frame and carries the second x slider to
    // the carriage. The carriage can't move along y, so neither can the block: its slider's rows hold that, not noise.
    World w(weightless());
    const BodyId frame = box(w, Vec3{0, 0, 0}, 120.0, Vec3{1.0, 0.1, 0.5});
    const BodyId carriage = box(w, Vec3{0, 0.3, 0}, 135.0, Vec3{0.2, 0.1, 0.5});
    const BodyId block = box(w, Vec3{0, 0.3, -0.8}, 20.0, Vec3{0.1, 0.1, 0.1});
    const JointId slide = w.addJoint(jointAt(w, JointType::Slider, frame, carriage, Vec3{0, 0.2, 0.4}, Vec3{1, 0, 0}));
    const JointId across = w.addJoint(jointAt(w, JointType::Slider, frame, block, Vec3{0, 0.3, -0.8}, Vec3{0, 1, 0}));
    w.addJoint(jointAt(w, JointType::Slider, block, carriage, Vec3{0, 0.3, -0.4}, tilted(1e-9)));
    JointDesc spring = jointAt(w, JointType::Spring, frame, carriage, Vec3{-0.5, 0.2, 0.4}, Vec3{1, 0, 0});
    spring.frameB.position = conjugate(w.orientation(carriage)) * (Vec3{0, 0.2, 0.4} - w.position(carriage));
    spring.hertz = 0.5;
    spring.damping = 0.0;
    spring.restLength = 0.6;
    w.addJoint(spring);
    // The block shoved along y: held.
    w.setVelocity(block, Vec3{0, 2.0, 0}, Vec3{});
    const double start = w.jointPosition(slide), acrossStart = w.jointPosition(across);
    double widest = 0.0, drift = 0.0;
    for (int s = 0; s < 120; ++s) {
        w.step(kDt);
        widest = std::max(widest, w.jointPosition(slide) - start);
        drift = std::max(drift, std::fabs(w.jointPosition(across) - acrossStart));
    }
    CHECK_MESSAGE(drift < 1e-3, "the block can't slide across: the loop holds it");
    CHECK_MESSAGE(widest > 0.15, "the carriage still slides along, pushed by its spring");
}

TEST_CASE("the same loop with the block welded to the frame is redundant again, and slides as one slider") {
    World w(weightless());
    const BodyId frame = box(w, Vec3{0, 0, 0}, 120.0, Vec3{1.0, 0.1, 0.5});
    const BodyId carriage = box(w, Vec3{0, 0.3, 0}, 135.0, Vec3{0.2, 0.1, 0.5});
    const BodyId block = box(w, Vec3{0, 0.3, -0.8}, 20.0, Vec3{0.1, 0.1, 0.1});
    const JointId slide = w.addJoint(jointAt(w, JointType::Slider, frame, carriage, Vec3{0, 0.2, 0.4}, Vec3{1, 0, 0}));
    w.addJoint(jointAt(w, JointType::Fixed, frame, block, Vec3{0, 0.3, -0.8}, Vec3{1, 0, 0}));
    w.addJoint(jointAt(w, JointType::Slider, block, carriage, Vec3{0, 0.3, -0.4}, tilted(1e-9)));
    JointDesc spring = jointAt(w, JointType::Spring, frame, carriage, Vec3{-0.5, 0.2, 0.4}, Vec3{1, 0, 0});
    spring.frameB.position = conjugate(w.orientation(carriage)) * (Vec3{0, 0.2, 0.4} - w.position(carriage));
    spring.hertz = 0.5;
    spring.damping = 0.0;
    spring.restLength = 0.6;
    w.addJoint(spring);
    const double start = w.jointPosition(slide);
    double widest = 0.0;
    for (int s = 0; s < 120; ++s) {
        w.step(kDt);
        widest = std::max(widest, w.jointPosition(slide) - start);
    }
    // The block's mass rides with the frame: the reduced mass changes, the swing's reach doesn't.
    CHECK_MESSAGE(std::fabs(widest - 0.2) < 0.02, "it swings twice the push, as on one slider");
}

TEST_CASE("a parallelogram turned through its dead points keeps its coupler level and smooth") {
    // Two 0.3 m cranks 1 m apart on the world, a coupler across their tips, the first driven at 2 rad/s: the coupler
    // never turns, and every point of it moves on a circle at 0.6 m/s.
    World w(weightless());
    const double r = 0.3, omega = 2.0;
    const BodyId crankA = rodBetween(w, Vec3{0, 0, 0}, Vec3{r, 0, 0}, 2.0);
    const BodyId crankB = rodBetween(w, Vec3{1, 0, 0}, Vec3{1 + r, 0, 0}, 2.0);
    const BodyId coupler = rodBetween(w, Vec3{r, 0, 0}, Vec3{1 + r, 0, 0}, 4.0);
    JointDesc motor = jointAt(w, JointType::Motor, BodyId{}, crankA, Vec3{0, 0, 0}, Vec3{0, 0, 1});
    motor.target = omega;
    motor.maxForce = 1e6;
    w.addJoint(motor);
    w.addJoint(jointAt(w, JointType::Hinge, BodyId{}, crankB, Vec3{1, 0, 0}, Vec3{0, 0, 1}));
    w.addJoint(jointAt(w, JointType::Hinge, crankA, coupler, Vec3{r, 0, 0}, Vec3{0, 0, 1}));
    w.addJoint(jointAt(w, JointType::Hinge, crankB, coupler, Vec3{1 + r, 0, 0}, Vec3{0, 0, 1}));
    run(w, 1.0);
    const Quat level = w.orientation(coupler);
    double worstTurn = 0.0, worstSpeed = 0.0;
    for (int s = 0; s < int(std::lround(2.0 * kPi / omega / kDt)); ++s) {
        w.step(kDt);
        const Quat d = w.orientation(coupler) * conjugate(level);
        worstTurn = std::max(worstTurn, 2.0 * std::acos(std::min(1.0, std::fabs(d.w))));
        worstSpeed = std::max(worstSpeed, std::fabs(length(w.velocity(coupler)) - r * omega));
    }
    CHECK_MESSAGE(worstTurn < kPi / 180.0, "the coupler stays level through both dead points");
    CHECK_MESSAGE(worstSpeed < 0.05 * r * omega, "its speed never jumps");
}

TEST_CASE("random redundant slider loops move exactly as one slider does, and gain no energy") {
    // A second slider the first already holds adds nothing: the same machine with one slider is the referee.
    Random rng(2026);
    for (int trial = 0; trial < 30; ++trial) {
        CAPTURE(trial);
        const double mFrame = rng.uni(1.0, 2000.0), mCarriage = rng.uni(1.0, 2000.0);
        const double skew = std::pow(10.0, rng.uni(-12.0, -8.0)), hertz = rng.uni(0.3, 3.0), push = rng.uni(0.02, 0.3);
        const int springs = 1 + int(rng.uni(0.0, 1.999));
        Carriage two(mFrame, mCarriage, skew, springs, hertz, push), one(mFrame, mCarriage, -1.0, springs, hertz, push);
        double apart = 0.0, first = 0.0, later = 0.0;
        // Its slowest swing is a period of 1 / 0.3 s: the first period's peak, then the next two periods'.
        for (int s = 0; s < int(std::lround(10.2 / kDt)); ++s) {
            two.w.step(kDt);
            one.w.step(kDt);
            apart = std::max(apart, std::fabs(two.travel() - one.travel()));
            apart = std::max(apart, length(two.w.position(two.frame) - one.w.position(one.frame)));
            double &peak = s * kDt < 3.4 ? first : later;
            peak = std::max(peak, two.kinetic());
        }
        CHECK_MESSAGE(apart < 1e-6, "it moves as the machine with one slider");
        CHECK_MESSAGE(later < 1.02 * first + 1e-9, "no energy from nowhere");
    }
}
