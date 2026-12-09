#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

#include "world/MachineJoints.hpp"
#include "world/WorldImpl.hpp"

namespace hf {

    namespace {

        constexpr double kInf = std::numeric_limits<double>::infinity();
        constexpr Vec3 kX{1.0, 0.0, 0.0}, kY{0.0, 1.0, 0.0}, kZ{0.0, 0.0, 1.0};

        constexpr double kJointBeta = 0.8;     // fraction of a position error corrected per sub-step
        constexpr double kMaxPosBias = 1000.0; // m/s or rad/s: a pose-only ceiling, it never becomes momentum
        constexpr double kLimitSlop = 0.05;    // m: a course limit's row exists within this of its stop
        constexpr double kGroupYield = 1e-3;   // a cut's directional yield, see Machine::regularise
        // A piston's position target is a servo command, not a pin: its row yields this much relative to its
        // diagonal, so a closure always wins against it and twin cylinders a fraction of a millimetre apart don't
        // fight.
        constexpr double kServoYield = 1e-2;
        // A drive's or a friction's row on its axis: soft by a hair, so two on one axis never make the solve singular.
        constexpr double kAxisYield = 1e-7;
        constexpr double kServoRate = 0.01;    // m/s: how fast a piston's servo corrects drift near its target
        constexpr double kDriveReached = 1e-4; // m: a valved piston this close to its target shuts
        constexpr double kDriveSatSlack = 1e-9;
        constexpr double kDriveBackstep = 1e-6; // m: how far a load must push a saturated piston back to shut it

        // Row tags: which joint and which row, stable across steps, so the active set warm-starts.
        enum Slot : std::uint64_t {
            kLin0 = 0,
            kPerp0 = 5,
            kAng0 = 7,
            kDrive = 10,
            kLimLo = 11,
            kLimHi = 12,
            kSpring = 13,
            kStopLo = 14,
            kStopHi = 15,
            kCone = 16,
            kFriction = 17, // a ball's three: 17, 18, 19
            kPosBase = 32,
        };

        // The joints that turn about one axis, and may have a window to turn in.
        bool hinged(JointType t) {
            return t == JointType::Hinge || t == JointType::Motor || t == JointType::AngularSpring;
        }

        // A stop's place among a joint's (JointSlot::stops): course, window, cone.
        int stopIndex(std::uint64_t slot) {
            switch (slot) {
                case kLimLo: return 0;
                case kLimHi: return 1;
                case kStopLo: return 2;
                case kStopHi: return 3;
                default: return 4;
            }
        }

        std::uint64_t tagOf(const JointSlot &j, std::uint32_t index, std::uint64_t slot) {
            return (std::uint64_t(j.generation & 0x3fffffu) << 40) | (std::uint64_t(index) << 8) | slot;
        }

        // A rope's rows, in a space of their own: no joint's or grab's tag has the top bit.
        std::uint64_t tagOf(const RopeSlot &r, std::size_t index, std::uint64_t slot) {
            return (std::uint64_t(1) << 63) | (std::uint64_t(r.generation & 0x3fffffu) << 40) |
                   (std::uint64_t(index) << 8) | slot;
        }

        // A belt's, a guide each: the top two bits, which a rope's generation never reaches.
        std::uint64_t tagOf(const BeltSlot &b, std::size_t index, std::size_t guide, std::uint64_t slot) {
            return (std::uint64_t(3) << 62) | (std::uint64_t(b.generation & 0x3fffffu) << 40) |
                   (std::uint64_t(index & 0xfffffu) << 20) | (std::uint64_t(guide & 0xfffu) << 8) | slot;
        }

    } // namespace

    // Adds a machine's joint rows: velocity rows, position rows, or (for the line search) only their errors.
    struct RowBuilder {
        enum class Mode { Velocity, Position, Measure };

        World::Impl &I;
        MachineData &md;
        Mode mode;

        bool position() const { return mode != Mode::Velocity; }

        double *add(const MachineRow &row, std::uint64_t tag, double C) {
            switch (mode) {
                case Mode::Velocity: md.velTags.push_back(tag); return md.m.addRow(row);
                case Mode::Position: md.posTags.push_back(tag); return md.m.addPosRow(row);
                case Mode::Measure: break;
            }
            // Scored as the solve weighs them: a servo yields to a closure there, so a correction that closes a loop
            // at a servo's expense is an improvement, not a step to refuse.
            md.errors.push_back(row.relEps >= kServoYield ? kServoYield * C : C);
            md.row.assign(std::size_t(md.m.dofs()), 0.0);
            return md.row.data();
        }

        Vec3 endPoint(const End &e, int link) const {
            if (link >= 0) {
                const Link &L = md.m.art.links[std::size_t(link)];
                return L.c + L.R * e.anchor;
            }
            const Group &g = I.groups[std::size_t(e.group)];
            return g.c + g.q * e.anchor;
        }

        Quat endFrame(const End &e, int link) const {
            return (link >= 0 ? md.m.art.links[std::size_t(link)].R : I.groups[std::size_t(e.group)].q) * e.frame;
        }

        // A slider's position: B's anchor along A's axis. Its rate row: J qdot = d(pos)/dt.
        double sliderPos(const JointRef &r) const {
            return dot(endPoint(r.B, r.linkB) - endPoint(r.A, r.linkA), endFrame(r.A, r.linkA) * kX);
        }

        void sliderRateRow(const JointRef &r, double scale, double *J) const {
            if (r.tree) {
                J[md.m.art.links[std::size_t(r.treeLink)].dof0] += scale * r.sign;
                return;
            }
            const Vec3 pB = endPoint(r.B, r.linkB);
            const Vec3 u = endFrame(r.A, r.linkA) * kX;
            md.m.art.addPointRow(r.linkB, pB, u, scale, J);
            md.m.art.addPointRow(r.linkA, pB, u, -scale, J);
        }

        // A hinge's angle, B relative to A about A's axis, and its rate row.
        double hingeAngle(const JointRef &r) const {
            const Quat qA = endFrame(r.A, r.linkA), qB = endFrame(r.B, r.linkB);
            const Vec3 yA = qA * kY, zA = qA * kZ, yB = qB * kY;
            return std::atan2(dot(yB, zA), dot(yB, yA));
        }

        void hingeRateRow(const JointRef &r, double scale, double *J) const {
            if (r.tree) {
                J[md.m.art.links[std::size_t(r.treeLink)].dof0] += scale * r.sign;
                return;
            }
            const Vec3 u = endFrame(r.A, r.linkA) * kX;
            md.m.art.addAngularRow(r.linkB, u, scale, J);
            md.m.art.addAngularRow(r.linkA, u, -scale, J);
        }

        // Stops at lo and hi on a joint coordinate `pos`, its rate row added by `rate`: within kLimitSlop of either, a
        // row that only pushes off it, arriving on it no faster than a step can take back. Each kept with the speed
        // it is coming at, what a bounce off it is measured by.
        template <class Rate>
        void stopRows(const JointRef &r, double pos, double lo, double hi, std::uint64_t slotLo, std::uint64_t slotHi,
                      Rate &&rate) {
            JointSlot &j = I.joints[r.joint];
            const double gap[2] = {pos - lo, hi - pos};
            for (int i = 0; i < 2; ++i) {
                if (gap[i] >= kLimitSlop) continue;
                MachineRow row;
                row.lo = 0.0;
                row.hi = kInf;
                const double dir = i == 0 ? 1.0 : -1.0;
                const std::uint64_t slot = i == 0 ? slotLo : slotHi;
                if (position()) {
                    if (gap[i] >= 0.0) continue; // nothing to correct until it is past
                    row.target = std::min(-(kJointBeta / I.h) * gap[i], kMaxPosBias);
                    rate(dir, add(row, tagOf(j, r.joint, kPosBase + slot), gap[i]));
                } else {
                    row.target = gap[i] > 0.0 ? -gap[i] / I.h : 0.0; // arrive on the stop, no faster
                    // Struck hard the sub-step before, it leaves at its bounce: asked here, beside every other row.
                    JointSlot::Stop &s = j.stops[stopIndex(slot)];
                    if (mode == Mode::Velocity && s.leave > 0.0) row.target = std::max(row.target, s.leave);
                    double *J = add(row, tagOf(j, r.joint, slot), 0.0);
                    rate(dir, J);
                    if (mode == Mode::Velocity) {
                        s.row = md.m.rowCount() - 1;
                        s.leave = 0.0;
                        double v = 0.0;
                        for (int k = 0; k < md.m.dofs(); ++k) v += J[k] * md.m.art.qdot[std::size_t(k)];
                        s.approach = -v;
                    }
                }
            }
        }

        // A group's link in this machine; -1 for one that doesn't move with it.
        int linkOf(int group) const {
            const Group &g = I.groups[std::size_t(group)];
            return g.machine >= 0 && !g.frozen && &I.machines[std::size_t(g.machine)] == &md ? g.link : -1;
        }

        Quat turnOf(int group) const {
            const int link = linkOf(group);
            return link >= 0 ? md.m.art.links[std::size_t(link)].R : I.groups[std::size_t(group)].q;
        }

        void closureRows(const JointRef &r);
        void actuatorRows(std::size_t ri);
        void ropeRows();
        void beltRows();
        void beltLengthRow(BeltSlot &b, std::size_t index);
    };

    // A cut joint's equalities.
    void RowBuilder::closureRows(const JointRef &r) {
        Machine &m = md.m;
        const JointSlot &j = I.joints[r.joint];
        const double h = I.h;
        const Vec3 pA = endPoint(r.A, r.linkA), pB = endPoint(r.B, r.linkB);
        const Quat qA = endFrame(r.A, r.linkA), qB = endFrame(r.B, r.linkB);

        // What each end's link would give along a unit row on its own: the size a cut's rows have before the tree's
        // shared motion cancels them.
        const auto alone = [&](int link, bool turning) {
            if (link < 0) return 0.0;
            const Link &L = m.art.links[std::size_t(link)];
            if (!turning) return 1.0 / std::max(L.mass, 1e-300);
            const double trace = L.inertiaBody.col[0].x + L.inertiaBody.col[1].y + L.inertiaBody.col[2].z;
            return 3.0 / std::max(trace, 1e-300);
        };

        // One group per cut and row family, its pin rows and its axis rows, regularised as blocks.
        const auto add = [&](double C, std::uint64_t slot) -> double * {
            MachineRow row;
            const bool pinRow = slot < kPerp0 + 2;
            row.group = int((std::uint64_t(r.joint) << 1) | (pinRow ? 0u : 1u));
            row.groupYield = kGroupYield;
            const bool turning = slot >= kAng0 && slot < kAng0 + 3;
            row.scale = alone(r.linkA, turning) + alone(r.linkB, turning);
            if (position()) row.target = std::clamp(-(kJointBeta / h) * C, -kMaxPosBias, kMaxPosBias);
            return this->add(row, tagOf(j, r.joint, (position() ? std::uint64_t(kPosBase) : std::uint64_t(0)) + slot),
                             C);
        };

        const JointType t = j.desc.type;
        if (t == JointType::Ball || t == JointType::Hinge || t == JointType::Motor || t == JointType::AngularSpring ||
            t == JointType::Servo) {
            // A cut hinge closes as a ball: its axis rows hold nothing on a planar loop and lock one that is slightly
            // out of plane, where the misaligned cut should show its tilt instead.
            for (int k = 0; k < 3; ++k) {
                Vec3 e{};
                e[k] = 1.0;
                double *J = add(dot(pA - pB, e), kLin0 + std::uint64_t(k));
                m.art.addPointRow(r.linkA, pA, e, 1.0, J);
                m.art.addPointRow(r.linkB, pB, e, -1.0, J);
            }
        }
        if (t == JointType::Slider || t == JointType::Piston) {
            for (int k = 0; k < 2; ++k) {
                const Vec3 tv = qA * (k == 0 ? kY : kZ);
                double *J = add(dot(pA - pB, tv), kPerp0 + std::uint64_t(k));
                // A's material point at B's anchor: sliding adds no lever arm.
                m.art.addPointRow(r.linkA, pB, tv, 1.0, J);
                m.art.addPointRow(r.linkB, pB, tv, -1.0, J);
            }
            Quat qe = qA * conjugate(qB);
            if (qe.w < 0.0) qe = Quat{-qe.w, -qe.x, -qe.y, -qe.z};
            const Vec3 Cang = 2.0 * Vec3{qe.x, qe.y, qe.z};
            for (int k = 0; k < 3; ++k) {
                Vec3 e{};
                e[k] = 1.0;
                double *J = add(Cang[k], kAng0 + std::uint64_t(k));
                m.art.addAngularRow(r.linkA, e, 1.0, J);
                m.art.addAngularRow(r.linkB, e, -1.0, J);
            }
        }
    }

    // Drives, course limits and springs, on a tree dof or a cut joint alike.
    void RowBuilder::actuatorRows(std::size_t ri) {
        Machine &m = md.m;
        const JointRef &r = md.joints[ri];
        JointSlot &j = I.joints[r.joint];
        const JointDesc &d = j.desc;
        const double h = I.h;
        if (mode == Mode::Velocity) {
            md.driveRow[ri] = -1;
            // A stop not reached this sub-step has no row, and nothing to leave by.
            for (JointSlot::Stop &s : j.stops) {
                if (s.row < 0) s.leave = 0.0;
                s.row = -1;
            }
        }

        if (d.type == JointType::Motor && mode == Mode::Velocity) {
            // The force cap, and a ceiling on how fast the force may grow: release stays free.
            MachineRow row;
            row.target = d.target;
            row.lo = -d.maxForce * h;
            row.hi = d.maxForce * h;
            if (std::isfinite(d.forceSlew) && d.forceSlew > 0.0) {
                const double ceiling = std::fabs(j.lambda) + d.forceSlew * h * h;
                row.lo = std::max(row.lo, -ceiling);
                row.hi = std::min(row.hi, ceiling);
            }
            row.relEps = kAxisYield;
            md.driveRow[ri] = m.rowCount();
            hingeRateRow(r, 1.0, add(row, tagOf(j, r.joint, kDrive), 0.0));
        }

        if (positionDrive(d.type) || d.type == JointType::Slider) {
            const bool turns = d.type == JointType::Servo;
            const double pos = turns ? turnedAs(d, hingeAngle(r)) : sliderPos(r);
            const auto rateRow = [&](double scale, double *J) {
                if (turns) hingeRateRow(r, scale, J);
                else sliderRateRow(r, scale, J);
            };
            bool driveUnbounded = false;
            if (positionDrive(d.type)) {
                // The valve: force-capped while the pump drives it, rigid once shut, holding where it stalled if it
                // was mid-travel.
                const bool valved = std::isfinite(d.maxForce);
                const bool hold = valved && j.locked;
                if (hold && j.latchPending && mode == Mode::Velocity) {
                    j.holdPos = pos;
                    j.latchPending = false;
                }
                const double want = driveAim(j, hold);
                MachineRow row;
                if (!hold) {
                    row.lo = -d.maxForce * h;
                    row.hi = d.maxForce * h;
                }
                driveUnbounded = !std::isfinite(row.lo) && !std::isfinite(row.hi);
                row.relEps = kAxisYield;
                if (position()) {
                    // A servo with a finite flow, not a teleport: inside the deadband it corrects at kServoRate, so
                    // twin cylinders only nudge each other; outside, at its own speed.
                    row.relEps = kServoYield;
                    // Measured inside its course, so it never turns the short way through where it may not go.
                    const double e = pos - want;
                    const double cap = std::fabs(e) > kServoDeadband ? std::max(d.speed, kServoRate) : kServoRate;
                    row.target = std::clamp(-(kJointBeta / h) * e, -cap, cap);
                    rateRow(1.0, add(row, tagOf(j, r.joint, kPosBase + kDrive), e));
                } else {
                    row.target = hold ? 0.0 : j.targetRate;
                    md.driveRow[ri] = m.rowCount();
                    rateRow(1.0, add(row, tagOf(j, r.joint, kDrive), 0.0));
                }
            }
            // Course limits. Left out while an unbounded drive owns the axis: its target is held to the course, so
            // the two would be the same row.
            if (!driveUnbounded) stopRows(r, pos, d.min, d.max, kLimLo, kLimHi, rateRow);
        }

        // A hinge's window, and a ball's cone: B's axis swinging off A's, about the line square to both.
        if (hinged(d.type) && (std::isfinite(d.lowerAngle) || std::isfinite(d.upperAngle)))
            stopRows(r, turnedAs(d, hingeAngle(r)), d.lowerAngle, d.upperAngle, kStopLo, kStopHi,
                     [&](double scale, double *J) { hingeRateRow(r, scale, J); });
        if (d.type == JointType::Ball && std::isfinite(d.coneAngle)) {
            const Vec3 xA = endFrame(r.A, r.linkA) * normalize(d.coneAxis), xB = endFrame(r.B, r.linkB) * kX;
            const Vec3 n = cross(xA, xB);
            const double s = length(n);
            if (s > 1e-9) {
                const Vec3 u = n / s;
                stopRows(r, std::atan2(s, dot(xA, xB)), -kInf, d.coneAngle, kCone, kCone, [&](double scale, double *J) {
                    m.art.addAngularRow(r.linkB, u, scale, J);
                    m.art.addAngularRow(r.linkA, u, -scale, J);
                });
            }
        }

        if (position()) return;

        if (d.friction > 0.0) {
            MachineRow row;
            row.lo = -d.friction * h;
            row.hi = d.friction * h;
            row.relEps = kAxisYield;
            if (turns(d.type)) {
                hingeRateRow(r, 1.0, add(row, tagOf(j, r.joint, kFriction), 0.0));
            } else if (d.type == JointType::Slider || d.type == JointType::Piston) {
                sliderRateRow(r, 1.0, add(row, tagOf(j, r.joint, kFriction), 0.0));
            } else if (d.type == JointType::Ball) {
                const Quat qA = endFrame(r.A, r.linkA);
                const Vec3 axes[3] = {kX, kY, kZ};
                for (int k = 0; k < 3; ++k) {
                    double *J = add(row, tagOf(j, r.joint, kFriction + std::uint64_t(k)), 0.0);
                    m.art.addAngularRow(r.linkB, qA * axes[k], 1.0, J);
                    m.art.addAngularRow(r.linkA, qA * axes[k], -1.0, J);
                }
            }
        }

        if (d.type == JointType::AngularSpring) {
            std::vector<double> &J = md.row;
            J.assign(std::size_t(m.dofs()), 0.0);
            hingeRateRow(r, 1.0, J.data());
            MachineRow row;
            springRow(m.inverseMassAlong(J.data()), d.hertz, d.damping, hingeAngle(r), h, row.compliance, row.target);
            double *dst = add(row, tagOf(j, r.joint, kSpring), 0.0);
            std::copy(J.begin(), J.end(), dst);
        }

        if (d.type == JointType::Spring) {
            const Vec3 pA = endPoint(r.A, r.linkA), pB = endPoint(r.B, r.linkB);
            const double len = length(pA - pB);
            if (len > 1e-9) {
                const Vec3 n = (pA - pB) / len;
                std::vector<double> &J = md.row;
                J.assign(std::size_t(m.dofs()), 0.0);
                m.art.addPointRow(r.linkA, pA, n, 1.0, J.data());
                m.art.addPointRow(r.linkB, pB, n, -1.0, J.data());
                MachineRow row;
                springRow(m.inverseMassAlong(J.data()), d.hertz, d.damping, len - d.restLength, h, row.compliance,
                          row.target);
                double *dst = add(row, tagOf(j, r.joint, kSpring), 0.0);
                std::copy(J.begin(), J.end(), dst);
            }
        }
    }

    // The ropes the machine holds with its joints (Ropes.cpp): one row each on the slack, pulling every point of the
    // route on its links at once. What doesn't move with the machine is read: a kinematic end's motion is part of the
    // target. A rigid rope is pulled back in the position pass when stretched, and scored by the line search.
    void RowBuilder::ropeRows() {
        Machine &m = md.m;
        const double h = I.h;
        const MachineData *self = &md;
        for (int ri : md.ropes) {
            RopeSlot &r = I.ropes[std::size_t(ri)];
            const bool rigid = !std::isfinite(r.desc.stiffness);
            if (mode == Mode::Measure) {
                const double s = r.length - I.ropeSpanIn(r, md);
                if (rigid && s < 0.0) add(MachineRow{}, 0, -s);
                continue;
            }
            if (position() && !rigid) continue;
            std::vector<double> &J = md.row;
            J.assign(std::size_t(m.dofs()), 0.0);
            double read = 0.0; // the slack's rate from what moves on its own
            for (const RopeBendState &b : r.bends) {
                if (!b.touching || b.dir == Vec3{}) continue;
                const Group &g = I.groups[std::size_t(b.group)];
                if (g.machine >= 0 && !g.frozen && &I.machines[std::size_t(g.machine)] == self)
                    m.art.addPointRow(g.link, b.pull, b.dir, -1.0, J.data());
                else if (!position()) read -= dot(b.dir, g.v + cross(g.w, b.pull - g.c));
            }
            MachineRow row;
            row.lo = 0.0;
            if (position()) {
                row.target = positionTarget(r, h);
                std::copy(J.begin(), J.end(), add(row, tagOf(r, std::size_t(ri), kPosBase), 0.0));
                continue;
            }
            row.hi = r.cap * h;
            ropeSlackRow(r, m.inverseMassAlong(J.data()), h, row.compliance, row.target);
            row.target -= read;
            // A rigid rope's row needs no compliance beyond what every row gets.
            if (rigid) row.compliance = 0.0;
            r.row = m.rowCount();
            std::copy(J.begin(), J.end(), add(row, tagOf(r, std::size_t(ri), 0), 0.0));
        }
    }

    // A meshing guide is held to its belt by velocity alone, which drifts; whole teeth are also held in step with the
    // links, or a sprocket creeps against the chain it carries.
    void RowBuilder::beltRows() {
        const Articulation &art = md.m.art;
        for (const MachineData::BeltLink &bl : md.belts) {
            BeltSlot &b = I.belts[std::size_t(bl.belt)];
            if (mode == Mode::Velocity) {
                b.row = -1;
                b.spinRows.clear();
            }
            if (b.broken) continue;
            beltLengthRow(b, std::size_t(bl.belt));
            const int carrierGroup = I.carrierGroup(b), carrier = linkOf(carrierGroup);
            const Link &own = art.links[std::size_t(bl.link)];
            const Vec3 axis = own.R * kX;
            const double run = b.position + b.radius * (art.q[std::size_t(own.coord)] - b.angle0);
            const Quat carrierTurn = turnOf(carrierGroup);
            if (mode == Mode::Velocity) {
                b.spinRows.assign(b.guides.size(), -1);
                b.spinCaps.assign(b.guides.size(), 0.0);
            }
            for (std::size_t k = 0; k < b.guides.size(); ++k) {
                const BeltGuide &g = b.guides[k];
                const int guideGroup = I.body(b.route[k].body)->group, guide = linkOf(guideGroup);
                const double side = double(g.side);
                const auto rate = [&](double *J) {
                    art.addAngularRow(guide, axis, side * g.radius, J);
                    art.addAngularRow(carrier, axis, -side * g.radius, J);
                    art.addAngularRow(bl.link, axis, -b.radius, J);
                    art.addAngularRow(carrier, axis, b.radius, J);
                };
                MachineRow row;
                if (!g.meshes) {
                    // It turns with the belt only as far as the belt presses on it: tension round its wrap, and what
                    // its contacts push it into the belt with.
                    if (mode != Mode::Velocity) continue;
                    const double wrap = b.bends[k].touching ? std::max(b.force, b.stretched()) * b.bends[k].theta : 0.0;
                    const double grip = k < b.grip.size() ? b.grip[k] : 0.0;
                    const double cap = g.friction * (wrap + grip) * I.h;
                    if (!(cap > 0.0)) continue;
                    row.lo = -cap;
                    row.hi = cap;
                    b.spinRows[k] = md.m.rowCount();
                    b.spinCaps[k] = cap;
                    rate(add(row, tagOf(b, std::size_t(bl.belt), k, 0), 0.0));
                    continue;
                }
                if (!position()) {
                    rate(add(row, tagOf(b, std::size_t(bl.belt), k, 0), 0.0));
                    continue;
                }
                if (!std::isfinite(b.phase[k])) continue;
                const double turn =
                    turnAbout(conjugate(carrierTurn) * turnOf(guideGroup), conjugate(carrierTurn) * axis);
                const double behind = wrapped(side * g.radius * turn + b.phase[k] - run, b.desc.pitch);
                row.target = std::clamp(-(kJointBeta / I.h) * behind, -kMaxPosBias, kMaxPosBias);
                rate(add(row, tagOf(b, std::size_t(bl.belt), k, kPosBase), behind));
            }
        }
    }

    // It pulls the guides' axles, never their spin: that is the meshing and spin rows' to carry, and through both the
    // drive would be counted twice.
    void RowBuilder::beltLengthRow(BeltSlot &b, std::size_t index) {
        const bool rigid = !std::isfinite(b.desc.stiffness);
        if (mode == Mode::Measure) {
            const double s = b.desc.length - I.spanIn(b.route, b.bends, true, md);
            if (rigid && s < 0.0) add(MachineRow{}, 0, -s);
            return;
        }
        if (position() && !rigid) return;
        std::vector<double> &J = md.row;
        J.assign(std::size_t(md.m.dofs()), 0.0);
        double read = 0.0; // the slack's rate from what moves on its own
        for (const RopeBendState &bend : b.bends) {
            if (!bend.touching || bend.dir == Vec3{}) continue;
            const Group &g = I.groups[std::size_t(bend.group)];
            const int link = linkOf(bend.group);
            if (link >= 0) md.m.art.addPointRow(link, bend.p, bend.dir, -1.0, J.data());
            else if (!position()) read -= dot(bend.dir, g.v + cross(g.w, bend.p - g.c));
        }
        const double slack = b.desc.length - b.span;
        MachineRow row;
        row.lo = 0.0;
        if (position()) {
            row.target = slack >= 0.0 ? -slack / I.h : std::min(kJointBeta * -slack / I.h, kMaxPosBias);
            std::copy(J.begin(), J.end(), add(row, tagOf(b, index, 0xfff, kPosBase), 0.0));
            return;
        }
        slackRow({.length = b.desc.length, .span = b.span, .stiffness = b.desc.stiffness, .damping = b.desc.damping},
                 md.m.inverseMassAlong(J.data()), I.h, row.compliance, row.target);
        row.target -= read;
        if (rigid) row.compliance = 0.0;
        b.row = md.m.rowCount();
        std::copy(J.begin(), J.end(), add(row, tagOf(b, index, 0xfff, 0), 0.0));
    }

    namespace {

        using RowStates = std::vector<std::pair<std::uint64_t, RowState>>;

        RowState lastState(const RowStates &rows, std::uint64_t tag, RowState otherwise) {
            const auto it = std::lower_bound(rows.begin(), rows.end(), std::pair{tag, RowState::Free},
                                             [](const auto &x, const auto &y) { return x.first < y.first; });
            return it != rows.end() && it->first == tag ? it->second : otherwise;
        }

        void warmRows(const World::Impl &I, const RowStates &last, std::vector<RowState> &state,
                      const std::vector<std::uint64_t> &tags) {
            state.resize(tags.size());
            for (std::size_t i = 0; i < tags.size(); ++i)
                state[i] = lastState(last, tags[i], lastState(I.carriedRows, tags[i], RowState::Free));
        }

        void keepRows(RowStates &last, const std::vector<RowState> &state, const std::vector<std::uint64_t> &tags) {
            last.clear();
            for (std::size_t i = 0; i < tags.size() && i < state.size(); ++i) last.push_back({tags[i], state[i]});
            std::sort(last.begin(), last.end(), [](const auto &x, const auto &y) { return x.first < y.first; });
        }

        void recordDrives(World::Impl &I, MachineData &md) {
            const std::vector<double> &lambda = md.m.lambda();
            for (std::size_t ri = 0; ri < md.joints.size(); ++ri) {
                const int row = md.driveRow[ri];
                if (row < 0 || std::size_t(row) >= lambda.size()) continue;
                JointSlot &j = I.joints[md.joints[ri].joint];
                j.lambda = lambda[std::size_t(row)];
                if (positionDrive(j.desc.type))
                    j.driveSat = j.desc.maxForce > 0.0 ? j.lambda / (j.desc.maxForce * I.h) : 0.0;
            }
        }

        // A stop that began to hold this sub-step was struck at the speed it was coming at: struck harder than
        // kStopBounceSpeed, it sends its joint back at its bounce times that, the next sub-step.
        void recordStops(World::Impl &I, MachineData &md) {
            const std::vector<double> &lambda = md.m.lambda();
            for (const JointRef &r : md.joints) {
                JointSlot &j = I.joints[r.joint];
                const double e = std::clamp(j.desc.bounce, 0.0, 1.0);
                for (JointSlot::Stop &s : j.stops) {
                    const bool holds =
                        s.row >= 0 && std::size_t(s.row) < lambda.size() && lambda[std::size_t(s.row)] > 0.0;
                    if (holds && !s.holding && s.approach > kStopBounceSpeed) s.leave = e * s.approach;
                    s.holding = holds;
                }
            }
        }

        void addJointRows(RowBuilder &rb) {
            for (std::size_t ri = 0; ri < rb.md.joints.size(); ++ri) {
                const JointRef &r = rb.md.joints[ri];
                if (!r.tree && !r.duplicate && kinematic(rb.I.joints[r.joint].desc.type)) rb.closureRows(r);
                rb.actuatorRows(ri);
            }
        }

        // The error the line search scores: Σ C² over the position rows, from the current poses.
        double positionResidual(World::Impl &I, MachineData &md) {
            md.errors.clear();
            RowBuilder rb{I, md, RowBuilder::Mode::Measure};
            addJointRows(rb);
            rb.ropeRows();
            rb.beltRows();
            double s = 0.0;
            for (double c : md.errors) s += c * c;
            return s;
        }

        // The pose the line search tries corrections from: the coordinates, and a floating root's own pose.
        struct Saved {
            Vec3 c0{};
            Quat R0{};
        };

        Saved save(MachineData &md) {
            md.savedQ = md.m.art.q;
            md.savedQRot = md.m.art.qRot;
            return {md.m.art.links[0].c, md.m.art.links[0].R};
        }

        void restore(MachineData &md, const Saved &st) {
            Articulation &art = md.m.art;
            art.q = md.savedQ;
            art.qRot = md.savedQRot;
            art.links[0].c = st.c0;
            art.links[0].R = st.R0;
            art.forwardKinematics();
        }

    } // namespace

    // The grabs on a machine's links: soft rows against the world, bounded as a capped drive is, so the linkage follows
    // within its joints and loops and pulls no harder than the cap. Along the world's axes, and about them when the
    // grab turns its link; a box of caps, which is what the machine's solve can bound.
    void World::Impl::grabRows(MachineData &md) {
        Machine &m = md.m;
        const int machine = int(&md - machines.data());
        for (std::size_t gi = 0; gi < grabs.size(); ++gi) {
            const GrabSlot &s = grabs[gi];
            const BodySlot *b = s.alive ? body(s.body) : nullptr;
            if (!b || b->group < 0 || groups[std::size_t(b->group)].machine != machine) continue;
            const Group &g = groups[std::size_t(b->group)];
            const Vec3 at = g.c + g.q * (b->offset + b->rot * s.local), error = at - s.target;
            const bool turns = s.turns && s.desc.maxTorque > 0.0;
            const Vec3 turn = turns ? rotationVectorOf(s.targetRot * conjugate(normalize(g.q * b->rot))) : Vec3{};
            const Vec3 axes[3] = {kX, kY, kZ};
            for (int k = 0; k < (turns ? 6 : 3); ++k) {
                const Vec3 axis = axes[k % 3];
                std::vector<double> &J = md.row;
                J.assign(std::size_t(m.dofs()), 0.0);
                if (k < 3) m.art.addPointRow(g.link, at, axis, 1.0, J.data());
                else m.art.addAngularRow(g.link, axis, 1.0, J.data());
                MachineRow row;
                const double cap = (k < 3 ? s.desc.maxForce : s.desc.maxTorque) * h;
                row.lo = -cap;
                row.hi = cap;
                springRow(m.inverseMassAlong(J.data()), s.desc.hertz, s.desc.damping, k < 3 ? error[k] : -turn[k - 3],
                          h, row.compliance, row.target);
                md.velTags.push_back((std::uint64_t(1) << 62) | (std::uint64_t(gi) << 8) | std::uint64_t(k));
                double *dst = m.addRow(row);
                std::copy(J.begin(), J.end(), dst);
            }
        }
    }

    void World::Impl::solveInternal(MachineData &md) {
        Machine &m = md.m;
        const Vec3 O = m.art.links[0].c;
        for (std::size_t l = 0; l < md.groupOfLink.size(); ++l) {
            const Group &g = groups[std::size_t(md.groupOfLink[l])];
            md.fext[l] = Force{cross(m.art.links[l].c - O, g.force) + g.torque, g.force};
        }
        m.dynamics(h, settings.gravity, md.fext);

        md.velTags.clear();
        md.driveRow.assign(md.joints.size(), -1);
        RowBuilder rb{*this, md, RowBuilder::Mode::Velocity};
        addJointRows(rb);
        rb.ropeRows();
        rb.beltRows();
        grabRows(md);
        contactRows(md);
        m.prepareRows();
        warmRows(*this, md.lastVel, md.velState, md.velTags);
        m.solveRows(md.velState);
        keepRows(md.lastVel, md.velState, md.velTags);
        m.buildMobility();
        m.prepareBounded();
        recordDrives(*this, md);
        recordRopes(md);
        recordBelts(md);
        writeVelocities(md);
    }

    void World::Impl::solvePositions(MachineData &md) {
        md.m.clearPosRows();
        md.posTags.clear();
        RowBuilder rb{*this, md, RowBuilder::Mode::Position};
        addJointRows(rb);
        rb.ropeRows();
        rb.beltRows();
        contactPositionRows(md);
        warmRows(*this, md.lastPos, md.posState, md.posTags);
        md.m.solvePositions(md.posState);
        keepRows(md.lastPos, md.posState, md.posTags);
    }

    void World::Impl::afterContacts(MachineData &md) {
        recordDrives(*this, md);
        for (std::size_t ri = 0; ri < md.joints.size(); ++ri)
            if (md.driveRow[ri] >= 0) joints[md.joints[ri].joint].impulse += joints[md.joints[ri].joint].lambda;
        recordStops(*this, md);
        recordRopes(md);
        recordBelts(md);
        recordContacts(md);
        writeVelocities(md);
    }

    void World::Impl::integrate(MachineData &md) {
        Machine &m = md.m;
        // The ceiling on one sub-step's position correction, over the whole machine: scaled, never zeroed, so a
        // correction that is merely too fast arrives late rather than not at all.
        double worst = 0.0;
        m.art.twists(m.pseudo().data(), md.twists);
        for (std::size_t l = 0; l < md.groupOfLink.size(); ++l) {
            const Motion &V = md.twists[l];
            const Vec3 vc = pointVelocity(V, m.art.links[l].c - m.art.O);
            const double radius = groups[std::size_t(md.groupOfLink[l])].radius;
            worst = std::max(worst, (length(vc) + length(V.w) * radius) * h);
        }
        md.correction = std::isfinite(worst) ? worst : 0.0;
        m.keepPseudo();
        if (!std::isfinite(worst)) m.scalePseudo(0.0);
        else if (worst > settings.maxCorrection) m.scalePseudo(settings.maxCorrection / worst);
        m.keepPseudo();

        // The safeguard: a correction is kept only if it lowers the position error against the plain dynamics
        // step, otherwise half of it, otherwise none. A set of position rows that can't all be met would otherwise
        // ask for the same correction every sub-step and the machine would creep.
        bool anyPseudo = false;
        for (double x : m.pseudo()) anyPseudo |= (x != 0.0);
        if (anyPseudo) {
            const Saved st = save(md);
            m.integrate(h);
            const double rFull = positionResidual(*this, md);
            restore(md, st);
            m.scalePseudo(0.0);
            m.integrate(h);
            const double rNone = positionResidual(*this, md);
            restore(md, st);
            if (rFull <= rNone) {
                m.restorePseudo();
            } else {
                m.restorePseudo(0.5);
                m.integrate(h);
                const double rHalf = positionResidual(*this, md);
                restore(md, st);
                if (rHalf < rNone) m.restorePseudo(0.5);
                else m.scalePseudo(0.0);
            }
        }
        m.integrate(h);
        writePoses(md);
    }

    // Once per step, so the row set can't change under the solver mid-step. Positions are measured from the poses
    // here, fresh: never from a trial pose of the line search.
    //
    // A held lever moves the target at its share of the drive's speed. Let go, target and setpoint park where the
    // drive actually got to: a loaded ram trails its target, and finishing that travel after the key is up reads as
    // the machine creeping on by itself.
    //
    // A valved drive (one with a force cap) shuts once it reaches its target, or when it is saturated and the load is
    // pushing it back: a check valve shuts against reverse flow, not against full pressure. The setpoint follows the
    // target at the drive's speed, as commanded motion the velocity drive carries; whatever the target jumped beyond
    // that is reached over later steps.
    void World::Impl::beginDrives(double dt) {
        for (int mi : steppedMachines)
            for (const JointRef &r : machines[std::size_t(mi)].joints) beginDrive(joints[r.joint], dt);
    }

    void World::Impl::beginDrive(JointSlot &j, double dt) {
        {
            JointDesc &d = j.desc;
            if (positionDrive(d.type)) {
                j.positionPrev = j.position;
                j.position = jointPosition(j);
                if (j.lever != 0.0) {
                    d.target = std::clamp(d.target + j.lever * d.speed * dt, d.min, d.max);
                    j.commanded = true;
                } else if (j.leverPrev != 0.0 && std::isfinite(j.position)) {
                    d.target = std::clamp(j.position, d.min, d.max);
                    j.targetFrom = j.targetTo = j.targetEff = d.target;
                    j.commanded = true;
                }
                j.leverPrev = j.lever;
            }
            if (positionDrive(d.type) && std::isfinite(d.maxForce)) {
                const double moved = j.position - j.positionPrev;
                if (std::fabs(d.target - j.position) <= kDriveReached) j.commanded = false;
                const bool wasLocked = j.locked;
                if (!j.commanded) j.locked = true;
                else if (d.target > j.position)
                    j.locked = j.driveSat >= 1.0 - kDriveSatSlack && moved < -kDriveBackstep;
                else j.locked = j.driveSat <= -1.0 + kDriveSatSlack && moved > kDriveBackstep;
                if (j.locked && !wasLocked) j.latchPending = true;
            }
            const double gap = d.target - j.targetFrom;
            const double move = d.speed > 0.0 ? std::clamp(gap, -d.speed * dt, d.speed * dt) : gap;
            j.targetTo = j.targetFrom + move;
            j.targetRate = d.speed > 0.0 ? move / dt : 0.0;
        }
    }

} // namespace hf
