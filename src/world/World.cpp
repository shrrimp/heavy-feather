#include "hf/World.hpp"

#include <algorithm>
#include <cmath>

#include "world/Checks.hpp"
#include "world/WorldImpl.hpp"

namespace hf {

    namespace {

        void wakeEnds(World::Impl &I, const JointDesc &d) {
            I.wakeUp(I.body(d.a));
            I.wakeUp(I.body(d.b));
        }

        bool attachable(const World::Impl &I, const JointDesc &d) {
            const bool aOk = d.a.valid() ? I.body(d.a) != nullptr : d.b.valid();
            const bool bOk = d.b.valid() ? I.body(d.b) != nullptr : d.a.valid();
            return aOk && bOk && d.a != d.b;
        }

        // Symmetric to rounding, and positive definite: every leading minor above zero.
        bool inertia(const Mat3 &I) {
            double size = 0.0;
            for (int c = 0; c < 3; ++c)
                for (int r = 0; r < 3; ++r) {
                    if (!std::isfinite(I[c][r])) return false;
                    size = std::max(size, std::fabs(I[c][r]));
                }
            for (int c = 0; c < 3; ++c)
                for (int r = c + 1; r < 3; ++r)
                    if (std::fabs(I[c][r] - I[r][c]) > 1e-9 * size) return false;
            return I[0][0] > 0.0 && I[0][0] * I[1][1] - I[0][1] * I[1][0] > 0.0 && determinant(I) > 0.0;
        }

        // A dynamic body moves by its mass and inertia; a static one never uses them, so they only have to be numbers.
        bool massProperties(bool isStatic, double mass, const Mat3 &I) {
            if (isStatic) {
                for (int c = 0; c < 3; ++c)
                    if (!finite(I[c])) return false;
                return std::isfinite(mass);
            }
            return std::isfinite(mass) && mass > 0.0 && inertia(I);
        }

        bool usable(const BodyDesc &d) {
            return finite(d.position) && rotation(d.orientation) && finite(d.velocity) && finite(d.angularVelocity) &&
                   finite(d.centerOfMass) && std::isfinite(d.radius) && std::isfinite(d.gravityScale) &&
                   !std::isnan(d.damping) && (d.damping >= 0.0) && massProperties(d.isStatic, d.mass, d.inertia);
        }

        // A turning window, no more than a whole turn wide; open at an end, any.
        bool withinTurn(double lo, double hi) {
            return !std::isfinite(lo) || !std::isfinite(hi) || hi - lo <= 2.0 * std::numbers::pi + 1e-9;
        }

        bool usable(const JointDesc &d) {
            return finite(d.frameA.position) && rotation(d.frameA.rotation) && finite(d.frameB.position) &&
                   rotation(d.frameB.rotation) && std::isfinite(d.target) && nonNegative(d.maxForce, true) &&
                   nonNegative(d.forceSlew, true) && nonNegative(d.speed) && nonNegative(d.hertz) &&
                   nonNegative(d.damping) && nonNegative(d.restLength) && !std::isnan(d.min) && !std::isnan(d.max) &&
                   d.min <= d.max && !std::isnan(d.lowerAngle) && !std::isnan(d.upperAngle) &&
                   d.lowerAngle <= d.upperAngle && withinTurn(d.lowerAngle, d.upperAngle) &&
                   (d.type != JointType::Servo || withinTurn(d.min, d.max)) && nonNegative(d.coneAngle, true) &&
                   finite(d.coneAxis) && length(d.coneAxis) > 1e-9 && nonNegative(d.bounce) && d.bounce <= 1.0 &&
                   nonNegative(d.friction);
        }

        bool usable(const Contact &k) {
            const double n = length(k.normal);
            return finite(k.point) && std::isfinite(k.depth) && n >= 0.5 && n <= 2.0 && nonNegative(k.friction) &&
                   nonNegative(k.rolling) && nonNegative(k.spinning) && std::isfinite(k.restitution) &&
                   nonNegative(k.stiffness) && nonNegative(k.damping) && nonNegative(k.sinkLimit) &&
                   finite(k.beltDirection);
        }

        bool sameShape(const JointDesc &x, const JointDesc &y) {
            return x.type == y.type && x.a == y.a && x.b == y.b && x.frameA == y.frameA && x.frameB == y.frameB;
        }

        // A drive as a new joint has it. A piston's or servo's setpoint starts where it is, and travels to its target
        // at the drive's speed. One born a hair off starts on its target: twin cylinders authored a fraction of a
        // millimetre apart would otherwise ask the solve for two speeds on one freedom.
        void startDrive(World::Impl &I, JointSlot &j) {
            JointSlot fresh;
            fresh.desc = j.desc;
            fresh.generation = j.generation;
            fresh.alive = true;
            fresh.targetFrom = fresh.targetTo = fresh.targetEff = j.desc.target;
            j = fresh;
            if (positionDrive(j.desc.type)) {
                j.position = j.positionPrev = I.jointPosition(j);
                const bool there = std::fabs(j.position - j.desc.target) <= kServoDeadband;
                j.targetFrom = j.targetTo = j.targetEff = there ? j.desc.target : j.position;
            }
        }

    } // namespace

    World::World(const WorldSettings &settings) : impl_(std::make_unique<Impl>()) {
        impl_->settings = settings;
        impl_->groups.emplace_back();
    }

    World::~World() = default;
    World::World(World &&) noexcept = default;
    World &World::operator=(World &&) noexcept = default;

    const WorldSettings &World::settings() const { return impl_->settings; }
    void World::setParallel(Parallel run) { impl_->parallel = std::move(run); }

    void World::setSettings(const WorldSettings &settings) {
        impl_->settings = settings;
        for (BodySlot &b : impl_->bodies)
            if (b.alive) impl_->wakeUp(b);
        impl_->everything = true;
    }

    BodySlot *World::Impl::body(BodyId id) {
        if (id.index >= bodies.size()) return nullptr;
        BodySlot &b = bodies[id.index];
        return b.alive && b.generation == id.generation ? &b : nullptr;
    }

    const BodySlot *World::Impl::body(BodyId id) const { return const_cast<Impl *>(this)->body(id); }

    JointSlot *World::Impl::joint(JointId id) {
        if (id.index >= joints.size()) return nullptr;
        JointSlot &j = joints[id.index];
        return j.alive && j.generation == id.generation ? &j : nullptr;
    }

    const JointSlot *World::Impl::joint(JointId id) const { return const_cast<Impl *>(this)->joint(id); }

    BodyId World::addBody(const BodyDesc &desc) {
        Impl &I = *impl_;
        if (!usable(desc)) return I.reject(BodyId{});
        std::uint32_t index;
        if (!I.freeBodies.empty()) {
            index = I.freeBodies.back();
            I.freeBodies.pop_back();
        } else {
            index = std::uint32_t(I.bodies.size());
            I.bodies.emplace_back();
        }
        // A slot reused starts as new: nothing of the body that had it is left, but its generation.
        BodySlot &b = I.bodies[index];
        BodySlot fresh;
        fresh.generation = b.generation;
        fresh.listed = b.listed;
        fresh.forced = b.forced;
        fresh.stirred = b.stirred;
        fresh.flipped = b.flipped;
        b = fresh;
        // Inside the world a body is placed by its centre of mass: the origin is only how the host sees it.
        b.desc = desc;
        b.desc.orientation = normalize(desc.orientation);
        if (desc.fixedRotation) b.desc.angularVelocity = Vec3{};
        b.desc.position = desc.position + b.desc.orientation * desc.centerOfMass;
        b.alive = true;
        // A body alone is a group of its own, made in place: nothing else is rebuilt for it.
        if (!I.dirty) I.addGroup(b);
        I.everything = true;
        return {index, b.generation};
    }

    void World::removeBody(BodyId id) {
        Impl &I = *impl_;
        BodySlot *b = I.body(id);
        if (!b) return;
        I.wakePartners(id);
        for (std::uint32_t k = 0; k < I.joints.size(); ++k) {
            const JointSlot &j = I.joints[k];
            if (j.alive && (j.desc.a == id || j.desc.b == id)) removeJoint({k, j.generation});
        }
        for (std::uint32_t k = 0; k < I.grabs.size(); ++k)
            if (I.grabs[k].alive && I.grabs[k].body == id) release({k, I.grabs[k].generation});
        // A belt's motion is measured on its carrier: gone, so is the belt.
        for (std::uint32_t k = 0; k < I.belts.size(); ++k)
            if (I.belts[k].alive && I.belts[k].desc.carrier == id) I.dropBelt(k);
        for (std::uint32_t k = 0; k < I.ropes.size(); ++k) {
            const RopeSlot &r = I.ropes[k];
            if (!r.alive) continue;
            for (const RopePoint &p : r.route)
                if (p.body == id) {
                    removeRope({k, r.generation});
                    break;
                }
        }
        // Alone in its group, the group goes with it; its machine, if it was one alone, is rebuilt without it.
        const int g = b->group;
        if (!I.dirty && g > 0 && I.groups[std::size_t(g)].members <= 1) {
            if (I.groups[std::size_t(g)].machine >= 0) I.touchedMachines.push_back(I.groups[std::size_t(g)].machine);
            I.freeGroup(g);
        } else {
            I.dirty = true;
        }
        if (b->asleep) --I.asleepCount;
        b->asleep = false;
        b->alive = false;
        ++b->generation;
        b->group = -1;
        I.freeBodies.push_back(id.index);
        I.removedBodies.push_back(id.index);
        I.everything = true;
    }

    bool World::contains(BodyId id) const { return impl_->body(id) != nullptr; }

    bool World::asleep(BodyId id) const {
        const BodySlot *b = impl_->body(id);
        return b && b->asleep;
    }

    std::span<const BodyId> World::sleepChanges() const { return impl_->flips; }

    Settling World::settling(BodyId id) const {
        const Impl &I = *impl_;
        const BodySlot *b = I.body(id);
        if (!b || b->group < 0 || std::size_t(b->group) >= I.settles.size()) return {};
        const Settle &s = I.settles[std::size_t(b->group)];
        if (!s.tracking) return {};
        const double radius = I.groups[std::size_t(b->group)].radius;
        return {.amplitude = settleAmplitude(s),
                .offset = s.offset,
                .hertz = settleHertz(s),
                .drift = std::max(length(s.c2 - s.anchorC), radius * length(s.r2 - s.anchorR)),
                .seconds = s.quiet,
                .settled = s.settled,
                .working = s.working,
                .waiting = s.waiting};
    }

    void World::wake(BodyId id) { impl_->wakeUp(impl_->body(id)); }

    void World::reshaped(BodyId id) {
        BodySlot *b = impl_->body(id);
        if (!b) return;
        impl_->wakeUp(b);
        impl_->wakePartners(id);
        if (!b->reshaped) impl_->reshapedBodies.push_back(id.index);
        b->reshaped = true;
    }

    Vec3 World::position(BodyId id) const {
        const BodySlot *b = impl_->body(id);
        if (!b) return {};
        Vec3 c, v, w;
        Quat q;
        impl_->bodyState(*b, c, q, v, w);
        return c - q * b->desc.centerOfMass;
    }

    Vec3 World::centerOfMass(BodyId id) const {
        const BodySlot *b = impl_->body(id);
        if (!b) return {};
        Vec3 c, v, w;
        Quat q;
        impl_->bodyState(*b, c, q, v, w);
        return c;
    }

    Quat World::orientation(BodyId id) const {
        const BodySlot *b = impl_->body(id);
        if (!b) return {};
        Vec3 c, v, w;
        Quat q;
        impl_->bodyState(*b, c, q, v, w);
        return q;
    }

    Vec3 World::velocity(BodyId id) const {
        const BodySlot *b = impl_->body(id);
        if (!b) return {};
        Vec3 c, v, w;
        Quat q;
        impl_->bodyState(*b, c, q, v, w);
        return v;
    }

    Vec3 World::angularVelocity(BodyId id) const {
        const BodySlot *b = impl_->body(id);
        if (!b) return {};
        Vec3 c, v, w;
        Quat q;
        impl_->bodyState(*b, c, q, v, w);
        return w;
    }

    bool World::setMassProperties(BodyId id, double mass, const Mat3 &inertia) {
        const BodySlot *b = impl_->body(id);
        return b && setMassProperties(id, mass, inertia, b->desc.centerOfMass);
    }

    bool World::setMassProperties(BodyId id, double mass, const Mat3 &inertia, const Vec3 &centerOfMass) {
        BodySlot *b = impl_->body(id);
        if (!b) return false;
        if (!massProperties(b->desc.isStatic, mass, inertia) || !finite(centerOfMass)) return impl_->reject(false);
        b->desc.mass = mass;
        b->desc.inertia = inertia;
        if (centerOfMass != b->desc.centerOfMass) impl_->moveCenterOfMass(*b, centerOfMass);
        impl_->bodyMassChanged(*b);
        impl_->wakeUp(b);
        impl_->wakePartners(id);
        return true;
    }

    void World::setStatic(BodyId id, bool isStatic) {
        BodySlot *b = impl_->body(id);
        if (!b || b->desc.isStatic == isStatic) return;
        b->desc.isStatic = isStatic;
        impl_->wakeUp(b);
        if (!b->kinematic) impl_->bodyMassChanged(*b);
    }

    void World::setFixedRotation(BodyId id, bool fixed) {
        BodySlot *b = impl_->body(id);
        if (!b || b->desc.fixedRotation == fixed) return;
        b->desc.fixedRotation = fixed;
        b->desc.angularVelocity = Vec3{};
        impl_->wakeUp(b);
        impl_->bodyMassChanged(*b);
    }

    bool World::setGravityScale(BodyId id, double scale) {
        BodySlot *b = impl_->body(id);
        if (!b) return false;
        if (!std::isfinite(scale)) return impl_->reject(false);
        if (b->desc.gravityScale != scale) {
            b->desc.gravityScale = scale;
            impl_->wakeUp(b);
            impl_->bodyMassChanged(*b);
        }
        return true;
    }

    bool World::setDamping(BodyId id, double rate) {
        BodySlot *b = impl_->body(id);
        if (!b) return false;
        if (std::isnan(rate) || rate < 0.0) return impl_->reject(false);
        if (b->desc.damping != rate) {
            b->desc.damping = rate;
            impl_->wakeUp(b);
            impl_->bodyMassChanged(*b);
        }
        return true;
    }

    bool World::setPose(BodyId id, const Vec3 &position, const Quat &orientation) {
        Impl &I = *impl_;
        BodySlot *b = I.body(id);
        if (!b) return false;
        if (!finite(position) || !rotation(orientation)) return I.reject(false);
        // A weld cut since the last step still holds its group: split it first, or the move carries the other half.
        if (I.dirty) I.build();
        const Quat qb = normalize(orientation);
        const Vec3 centre = position + qb * b->desc.centerOfMass;
        // A host writing back the pose it read isn't a push: only a real move wakes it.
        const bool moves =
            length(position - this->position(id)) > 1e-9 || std::fabs(dot(qb, this->orientation(id))) < 1.0 - 1e-12;
        if (moves) {
            impl_->wakeUp(b);
            I.wakePartners(id);
        }
        I.noteWritten(*b);
        if (b->kinematic) {
            b->targetPosition = centre;
            b->targetOrientation = qb;
            b->hasTarget = true;
            return true;
        }
        b->desc.position = centre;
        b->desc.orientation = qb;
        b->poseWritten = true;
        b->teleported = b->teleported || moves;
        if (b->group < 0) return true;
        Group &g = I.groups[std::size_t(b->group)];
        g.q = normalize(qb * conjugate(b->rot));
        g.c = centre - g.q * b->offset;
        if (g.isStatic && moves) I.carryAnchoredOn(b->group);
        return true;
    }

    bool World::setVelocity(BodyId id, const Vec3 &velocity, const Vec3 &angularVelocity) {
        BodySlot *b = impl_->body(id);
        if (!b) return false;
        if (!finite(velocity) || !finite(angularVelocity)) return impl_->reject(false);
        if (length(velocity - this->velocity(id)) > 1e-9 || length(angularVelocity - this->angularVelocity(id)) > 1e-9)
            impl_->wakeUp(b);
        b->desc.velocity = velocity;
        b->desc.angularVelocity = angularVelocity;
        b->velocityWritten = true;
        impl_->noteWritten(*b);
        if (b->group < 0) return true;
        Group &g = impl_->groups[std::size_t(b->group)];
        // A sleeper keeps no velocity: a host writing back what it read leaves it still.
        if (g.isStatic || b->asleep) return true;
        g.w = angularVelocity;
        g.v = velocity - cross(angularVelocity, g.q * b->offset);
        return true;
    }

    bool World::applyForce(BodyId id, const Vec3 &force, const Vec3 &point) {
        BodySlot *b = impl_->body(id);
        if (!b) return false;
        if (!finite(force) || !finite(point)) return impl_->reject(false);
        if (force != Vec3{}) impl_->wakeUp(b);
        b->force += force;
        b->torque += cross(point - centerOfMass(id), force);
        if (!b->forced) {
            b->forced = true;
            impl_->forced.push_back(id.index);
        }
        return true;
    }

    bool World::applyTorque(BodyId id, const Vec3 &torque) {
        BodySlot *b = impl_->body(id);
        if (!b) return false;
        if (!finite(torque)) return impl_->reject(false);
        if (torque != Vec3{}) impl_->wakeUp(b);
        b->torque += torque;
        if (!b->forced) {
            b->forced = true;
            impl_->forced.push_back(id.index);
        }
        return true;
    }

    JointId World::addJoint(const JointDesc &desc) {
        Impl &I = *impl_;
        if (!attachable(I, desc)) return {};
        if (!usable(desc)) return I.reject(JointId{});
        std::uint32_t index;
        if (!I.freeJoints.empty()) {
            index = I.freeJoints.back();
            I.freeJoints.pop_back();
        } else {
            index = std::uint32_t(I.joints.size());
            I.joints.emplace_back();
        }
        JointSlot &j = I.joints[index];
        j.desc = desc;
        startDrive(I, j);
        I.touchJoint(desc);
        wakeEnds(I, desc);
        return {index, j.generation};
    }

    void World::removeJoint(JointId id) {
        Impl &I = *impl_;
        JointSlot *j = I.joint(id);
        if (!j) return;
        wakeEnds(I, j->desc);
        I.touchJoint(j->desc);
        I.removeBeltsOn(id);
        j->alive = false;
        ++j->generation;
        I.freeJoints.push_back(id.index);
    }

    bool World::contains(JointId id) const { return impl_->joint(id) != nullptr; }

    bool World::setJoint(JointId id, const JointDesc &desc) {
        Impl &I = *impl_;
        JointSlot *j = I.joint(id);
        if (!j || !attachable(I, desc)) return false;
        if (!usable(desc)) return I.reject(false);
        wakeEnds(I, j->desc);
        wakeEnds(I, desc);
        const bool reshape = !sameShape(j->desc, desc);
        const double target = j->desc.target;
        // A guide's hinge on other bodies, in another place, or made one that doesn't turn: the belts round it go, to
        // be made again round it as it is.
        if (reshape && (j->desc.a != desc.a || j->desc.b != desc.b || j->desc.frameA != desc.frameA ||
                        j->desc.frameB != desc.frameB || !turns(desc.type)))
            I.removeBeltsOn(id);
        if (reshape) I.touchJoint(j->desc);
        j->desc = desc;
        if (reshape) {
            startDrive(I, *j);
            I.touchJoint(desc);
            return true;
        }
        if (positionDrive(desc.type)) {
            const auto inside = [&](double &x) { x = std::clamp(x, desc.min, desc.max); };
            for (double *x : {&j->desc.target, &j->targetFrom, &j->targetTo, &j->targetEff, &j->holdPos}) inside(*x);
        }
        if (desc.type == JointType::Motor && j->lever != 0.0) j->desc.target = j->lever * desc.speed;
        if (j->desc.target != target) j->commanded = true;
        return true;
    }

    JointDesc World::jointDesc(JointId id) const {
        const JointSlot *j = impl_->joint(id);
        return j ? j->desc : JointDesc{};
    }

    bool World::setTarget(JointId id, double target) {
        JointSlot *j = impl_->joint(id);
        if (!j) return false;
        if (!std::isfinite(target)) return impl_->reject(false);
        const double t = positionDrive(j->desc.type) ? std::clamp(target, j->desc.min, j->desc.max) : target;
        if (t != j->desc.target) wakeEnds(*impl_, j->desc);
        j->desc.target = t;
        j->commanded = true;
        return true;
    }

    bool World::setLever(JointId id, double lever) {
        JointSlot *j = impl_->joint(id);
        if (!j) return false;
        if (!std::isfinite(lever)) return impl_->reject(false);
        if (std::clamp(lever, -1.0, 1.0) != j->lever) wakeEnds(*impl_, j->desc);
        j->lever = std::clamp(lever, -1.0, 1.0);
        if (j->desc.type == JointType::Motor) j->desc.target = j->lever * j->desc.speed;
        return true;
    }

    double World::target(JointId id) const {
        const JointSlot *j = impl_->joint(id);
        return j ? j->desc.target : 0.0;
    }

    double World::jointPosition(JointId id) const {
        const JointSlot *j = impl_->joint(id);
        return j ? impl_->jointPosition(*j) : 0.0;
    }

    double World::jointVelocity(JointId id) const {
        const JointSlot *j = impl_->joint(id);
        return j ? impl_->jointVelocity(*j) : 0.0;
    }

    void World::Impl::jointFrame(BodyId id, const Frame &f, Vec3 &p, Quat &q, Vec3 &v, Vec3 &w) const {
        const BodySlot *b = body(id);
        if (!b) {
            p = f.position;
            q = f.rotation;
            v = w = Vec3{};
            return;
        }
        Vec3 c;
        Quat qb;
        bodyState(*b, c, qb, v, w);
        p = c + qb * (f.position - b->desc.centerOfMass);
        q = qb * f.rotation;
        v += cross(w, p - c);
    }

    double World::Impl::jointPosition(const JointSlot &j) const {
        Vec3 pA, pB, vA, vB, wA, wB;
        Quat qA, qB;
        jointFrame(j.desc.a, j.desc.frameA, pA, qA, vA, wA);
        jointFrame(j.desc.b, j.desc.frameB, pB, qB, vB, wB);
        switch (j.desc.type) {
            case JointType::Hinge:
            case JointType::Motor:
            case JointType::AngularSpring:
            case JointType::Servo: {
                const Vec3 yA = qA * Vec3{0, 1, 0}, zA = qA * Vec3{0, 0, 1}, yB = qB * Vec3{0, 1, 0};
                return turnedAs(j.desc, std::atan2(dot(yB, zA), dot(yB, yA)));
            }
            case JointType::Slider:
            case JointType::Piston: return dot(pB - pA, qA * Vec3{1, 0, 0});
            case JointType::Spring: return length(pA - pB);
            case JointType::Fixed:
            case JointType::Ball: return 0.0;
        }
        return 0.0;
    }

    double World::Impl::jointVelocity(const JointSlot &j) const {
        Vec3 pA, pB, vA, vB, wA, wB;
        Quat qA, qB;
        jointFrame(j.desc.a, j.desc.frameA, pA, qA, vA, wA);
        jointFrame(j.desc.b, j.desc.frameB, pB, qB, vB, wB);
        const Vec3 x = qA * Vec3{1, 0, 0};
        switch (j.desc.type) {
            case JointType::Hinge:
            case JointType::Motor:
            case JointType::AngularSpring:
            case JointType::Servo: return dot(wB - wA, x);
            // The axis turns with A: what B does along it, and what turning it does to where B is along it.
            case JointType::Slider:
            case JointType::Piston: return dot(vB - vA, x) + dot(pB - pA, cross(wA, x));
            case JointType::Spring: {
                const double l = length(pA - pB);
                return l > 0.0 ? dot(pA - pB, vA - vB) / l : 0.0;
            }
            case JointType::Fixed:
            case JointType::Ball: return 0.0;
        }
        return 0.0;
    }

    double World::driveForce(JointId id) const {
        const JointSlot *j = impl_->joint(id);
        return j && impl_->h > 0.0 ? j->lambda / impl_->h : 0.0;
    }

    double World::driveImpulse(JointId id) const {
        const JointSlot *j = impl_->joint(id);
        return j ? j->impulse : 0.0;
    }

    JointInfo World::jointInfo(JointId id) const {
        const JointSlot *j = impl_->joint(id);
        return j ? j->info : JointInfo{};
    }

    void World::clearContacts() { impl_->contacts.clear(); }

    bool World::addContact(const Contact &contact) {
        if (!impl_->body(contact.a) || !impl_->body(contact.b) || contact.a == contact.b) return false;
        if (!usable(contact)) return impl_->reject(false);
        ContactData c;
        c.in = contact;
        c.in.normal = normalize(contact.normal);
        c.in.restitution = std::clamp(contact.restitution, 0.0, 1.0);
        impl_->contacts.push_back(c);
        return true;
    }

    void World::step(double dt) { impl_->step(dt); }

    WorldStats World::stats() const {
        WorldStats s = impl_->stats;
        s.bodies = int(impl_->bodies.size() - impl_->freeBodies.size());
        s.joints = int(impl_->joints.size() - impl_->freeJoints.size());
        s.ropes = int(impl_->ropes.size() - impl_->freeRopes.size());
        s.belts = int(impl_->belts.size() - impl_->freeBelts.size());
        return s;
    }

    std::span<const Fault> World::faults() const { return impl_->faults; }

    std::span<const ContactForce> World::contactForces() const {
        if (!impl_->pushesFresh) impl_->gatherPushes();
        return impl_->pushes;
    }

} // namespace hf
