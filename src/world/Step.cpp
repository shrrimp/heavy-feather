#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <vector>

#include "world/TestHooks.hpp"
#include "world/WorldImpl.hpp"

namespace hf {

    namespace {

        bool rigid(const Group &g) { return !g.isStatic && !g.frozen && g.machine < 0; }

        // The spin's own torque, ω × Iω, at the step's midpoint: I(ω' − ω) + h ω_m × Iω_m = 0 in the body frame,
        // solved by Newton. The midpoint keeps a free body's energy and angular momentum; taken at the start, a thin
        // body spinning near its long axis gains energy every step until it explodes, and left out it never precesses.
        //
        // A Newton step with no inverse, or none worth trusting, leaves the spin as it was for the sub-step.
        void gyroscopic(Group &g, double h) {
            const Mat3 R = toMat3(g.q);
            const Mat3 &I = g.inertiaBody;
            const Vec3 w = transpose(R) * g.w;
            const double tiny = 1e-12 * std::fabs(determinant(I));
            Vec3 next = w;
            for (int k = 0; k < 2; ++k) {
                const Vec3 m = 0.5 * (w + next), Im = I * m;
                const Vec3 f = I * (next - w) + h * cross(m, Im);
                const Mat3 J = I + 0.5 * h * (skew(m) * I - skew(Im));
                const double det = determinant(J);
                if (!std::isfinite(det) || !(std::fabs(det) > tiny)) return;
                next = next - inverse(J) * f;
            }
            g.w = R * next;
        }

#ifndef NDEBUG
        // What doesn't move this step is only ever read: a row that wrote into it would carry its numbers, a NaN
        // among them, to every island that touches it.
        void checkStill(const std::vector<Group> &groups) {
            for (const Group &g : groups) {
                if (moves(g) || g.kinematic) continue;
                assert(g.v == Vec3{} && g.w == Vec3{} && g.pv == Vec3{} && g.pw == Vec3{});
            }
        }
#endif

        // A step's phases, timed into a StepProfile when the host asks.
        struct Laps {
            using Clock = std::chrono::steady_clock;
            bool on = false;
            Clock::time_point t{};

            explicit Laps(bool profile) : on(profile) {
                if (on) t = Clock::now();
            }
            void lap(double &into) {
                if (!on) return;
                const Clock::time_point now = Clock::now();
                into += std::chrono::duration<double, std::milli>(now - t).count();
                t = now;
            }
        };

        void integrateRigid(Group &g, double h) {
            g.correction = (length(g.pv) + length(g.pw) * g.radius) * h;
            g.c += (g.v + g.pv) * h;
            const Vec3 w = g.w + g.pw;
            g.q = normalize(g.q + Quat{0.0, 0.5 * h * w} * g.q);
            g.pv = g.pw = Vec3{};
        }

        // The ceiling on how far a position correction may move a body in one sub-step: scaled, not zeroed, so a
        // correction that is merely too fast arrives late rather than not at all.
        void clampCorrection(Group &g, double h, double maxMove) {
            const double move = (length(g.pv) + length(g.pw) * g.radius) * h;
            if (!std::isfinite(move)) {
                g.pv = g.pw = Vec3{};
            } else if (move > maxMove) {
                g.pv *= maxMove / move;
                g.pw *= maxMove / move;
            }
        }

    } // namespace

    namespace {

        // A sub-step's phases, in order, and where each ends: the fault phase after it, and the lap it closes.
        constexpr int kPhases = 7;
        constexpr FaultPhase kPhaseEnds[kPhases] = {
            FaultPhase::Internal,         FaultPhase::Contacts,  FaultPhase::AfterContacts, FaultPhase::Positions,
            FaultPhase::ContactPositions, FaultPhase::Integrate, FaultPhase::Relax};
        // Into machines, contacts, positions, integrate, relax; -1: the lap runs on.
        constexpr int kPhaseLaps[kPhases] = {0, -1, 1, -1, 2, 3, 4};

        double *lapOf(StepProfile &p, int lap) {
            double *const laps[5] = {&p.machines, &p.contacts, &p.positions, &p.integrate, &p.relax};
            return laps[lap];
        }

    } // namespace

    // One phase of a sub-step for one island of this pass: a machine island's, with its machines, springs, ropes and
    // grabs; or a rigid island's.
    void World::Impl::phase(int which, std::size_t island, int i, int n) {
        const bool machinesPass = pass == 0;
        const std::span<const int> mine = passGroups[pass].of(island);
        switch (which) {
            case 0:
                if (machinesPass) {
                    // At the top of sub-step i a moving target is i/n of the way along.
                    const double alpha = double(i) / double(n);
                    eachMachineOf(island, [&](MachineData &md) {
                        for (const JointRef &r : md.joints) {
                            JointSlot &j = joints[r.joint];
                            j.targetEff = j.targetFrom + (j.targetTo - j.targetFrom) * alpha;
                        }
                    });
                }
                for (int gi : mine) {
                    Group &g = groups[std::size_t(gi)];
                    if (!rigid(g)) continue;
                    g.v += h * (g.invMass * g.force + g.gravityScale * settings.gravity);
                    const double k = 1.0 / (1.0 + h * g.damping);
                    g.v *= k;
                    if (g.fixedRotation) {
                        g.w = Vec3{}; // what the host wrote, or a rebuild shared out: the rows alone leave it at zero
                        continue;
                    }
                    g.w += h * (g.invInertiaWorld() * g.torque);
                    gyroscopic(g, h);
                    g.w *= k;
                }
                updateTurned(island);
                measureRopes(island);
                if (machinesPass) {
                    measureBelts(island);
                    eachMachineOf(island, [&](MachineData &md) { solveInternal(md); });
                }
                return;
            case 1:
                if (machinesPass) {
                    prepareContacts(island);
                    prepareSprings(island);
                    prepareRopes(island);
                    prepareGrabs(island);
                } else {
                    prepareRigidRows(island);
                    prepareRopes(island);
                }
                solveContacts(island);
                return;
            case 2:
                if (!machinesPass) {
                    afterRopes(island);
                    return;
                }
                recordGrips(island);
                eachMachineOf(island, [&](MachineData &md) { afterContacts(md); });
                afterRopes(island);
                return;
            case 3:
                if (machinesPass) eachMachineOf(island, [&](MachineData &md) { solvePositions(md); });
                return;
            case 4:
                solveContactPositions(island);
                for (int gi : mine)
                    if (rigid(groups[std::size_t(gi)]))
                        clampCorrection(groups[std::size_t(gi)], h, settings.maxCorrection);
                return;
            case 5:
                // What is kinematic first: a machine anchored on it is placed from where it is at the sub-step's end.
                for (int gi : mine) {
                    Group &g = groups[std::size_t(gi)];
                    if (rigid(g)) integrateRigid(g, h);
                    else if (g.kinematic) moveKinematic(g, double(i + 1) * h, i == n - 1);
                }
                if (machinesPass)
                    eachMachineOf(island, [&](MachineData &md) {
                        liveAnchors(md);
                        integrate(md);
                    });
                return;
            default:
                updateTurned(island);
                relaxContacts(island);
                if (machinesPass) eachMachineOf(island, [&](MachineData &md) { writeVelocities(md); });
                return;
        }
    }

    // A kinematic group no one island reads moves with the pass, before the islands' part of each phase.
    void World::Impl::loosePhase(int which, int i, int n) {
        for (int gi : looseKinematic[pass]) {
            Group &g = groups[std::size_t(gi)];
            if (which == 5) moveKinematic(g, double(i + 1) * h, i == n - 1);
            else if (which == 0 || which == kPhases - 1) g.turned = rotationVectorOf(g.q * conjugate(g.q0));
        }
    }

    // Which island moves each group in each pass, and the order the islands are handed out in: the busiest first, so
    // the last one taken is a light one.
    void World::Impl::islandsOfPass() {
        const std::size_t L = std::size_t(islands);
        const auto passOf = [&](int island) { return machineIsland[std::size_t(island)] ? 0 : 1; };
        kinematicOwner.resize(2 * groups.size());
        for (int g : kinematicGroups) kinematicOwner[2 * std::size_t(g)] = kinematicOwner[2 * std::size_t(g) + 1] = -1;
        const auto reads = [&](int group, int island) {
            if (island < 0 || !groups[std::size_t(group)].kinematic) return;
            int &owner = kinematicOwner[2 * std::size_t(group) + std::size_t(passOf(island))];
            if (owner == -1) owner = island;
            else if (owner != island) owner = -2;
        };
        for (const ContactData &c : contacts) {
            reads(c.ga, c.island);
            reads(c.gb, c.island);
        }
        for (int mi : steppedMachines) {
            const MachineData &md = machines[std::size_t(mi)];
            const int island = groups[std::size_t(md.groupOfLink[0])].island;
            for (const Anchor &a : md.anchors) reads(a.group, island);
            for (const JointRef &r : md.joints) {
                reads(r.A.group, island);
                reads(r.B.group, island);
            }
        }
        for (const JointRef &r : looseSprings) {
            const Group &a = groups[std::size_t(r.A.group)], &b = groups[std::size_t(r.B.group)];
            int island = -1;
            if (moves(a)) island = a.island;
            else if (moves(b)) island = b.island;
            reads(r.A.group, island);
            reads(r.B.group, island);
        }
        for (int ri : steppedRopes)
            for (const RopeBendState &b : ropes[std::size_t(ri)].bends) reads(b.group, ropes[std::size_t(ri)].island);
        for (std::size_t island = 0; island < L; ++island)
            for (int k : beltsByIsland.of(island))
                for (const RopeBendState &b : belts[std::size_t(k)].bends) reads(b.group, int(island));

        for (int p = 0; p < 2; ++p) {
            looseKinematic[p].clear();
            kinematicShared[p] = false;
            passGroups[p].build(L, steppedGroups.size(), [&](std::size_t k) {
                const int gi = steppedGroups[k];
                const Group &g = groups[std::size_t(gi)];
                if (g.kinematic) return std::max(-1, kinematicOwner[2 * std::size_t(gi) + std::size_t(p)]);
                return passOf(g.island) == p ? g.island : -1;
            });
            for (int &k : passGroups[p].order) k = steppedGroups[std::size_t(k)];
            for (int gi : steppedGroups) {
                if (!groups[std::size_t(gi)].kinematic) continue;
                const int owner = kinematicOwner[2 * std::size_t(gi) + std::size_t(p)];
                if (owner < 0) looseKinematic[p].push_back(gi);
                kinematicShared[p] = kinematicShared[p] || owner == -2;
            }
        }

        islandWeight.assign(L, 0.0);
        for (std::size_t island = 0; island < L; ++island)
            islandWeight[island] = double(contactStart[island + 1] - contactStart[island]);
        for (int mi : steppedMachines) {
            const MachineData &md = machines[std::size_t(mi)];
            islandWeight[std::size_t(groups[std::size_t(md.groupOfLink[0])].island)] += double(md.m.art.links.size());
        }
        for (std::vector<int> &list : passIslands) list.clear();
        for (std::size_t island = 0; island < L; ++island) passIslands[passOf(int(island))].push_back(int(island));
        for (std::vector<int> &list : passIslands)
            std::sort(list.begin(), list.end(), [&](int a, int b) {
                const double wa = islandWeight[std::size_t(a)], wb = islandWeight[std::size_t(b)];
                return wa != wb ? wa > wb : a < b;
            });
    }

    void World::Impl::step(double dt) {
        if (!(dt > 0.0)) return;
        const int n = std::max(1, settings.substeps);
        h = dt / n;
        stepDt = dt;
        pushesFresh = false;
        StepProfile profile;
        Laps laps(settings.profile);
        flips.erase(flips.begin(), flips.begin() + long(flipsCut));
        flipsCut = 0;

        build();
        wholeStep = everything || !settings.sleeping;
        if (everything) refreshEverything();
        if (everything || unitsStale) refreshUnits();
        everything = false;
        // A machine the host moved starts its rows cold.
        for (std::uint32_t i : written) {
            const BodySlot &b = bodies[i];
            if (!b.alive || !b.teleported || b.group < 0) continue;
            const int m = groups[std::size_t(b.group)].machine;
            if (m < 0) continue;
            machines[std::size_t(m)].lastVel.clear();
            machines[std::size_t(m)].lastPos.clear();
        }
        beginKinematic(dt);
        beginSleep();
        const auto stepped = [](const MachineData &md) { return !md.frozen; };

        // The host's forces, on whatever is stepped: a force on a sleeper woke it.
        for (int gi : steppedGroups) groups[std::size_t(gi)].force = groups[std::size_t(gi)].torque = Vec3{};
        std::sort(forced.begin(), forced.end());
        for (std::uint32_t i : forced) {
            BodySlot &b = bodies[i];
            b.forced = false;
            if (!b.alive || b.group < 0) continue;
            Group &g = groups[std::size_t(b.group)];
            const Vec3 d = g.q * b.offset;
            g.force += b.force;
            g.torque += b.torque + cross(d, b.force);
            b.force = b.torque = Vec3{};
        }
        forced.clear();

        for (MachineData &md : machines)
            if (stepped(md)) readState(md);
        beginBelts();
        beginFaults();
        for (JointSlot &j : joints) j.impulse = 0.0;
        beginDrives(dt);
        beginContacts();
        // The two passes' groups: the machine islands', the rigid islands', the kinematic ones in both.
        islandsOfPass();
        laps.lap(profile.begin);

        const int substeps[2] = {n, settings.rigidSubsteps > 0 ? settings.rigidSubsteps : n};
        for (pass = 0; pass < 2; ++pass) {
            const std::vector<int> &mine = passIslands[pass];
            if (mine.empty()) continue;
            const int steps = substeps[pass];
            h = dt / steps;
            // Each pass moves what is kinematic from where the step found it, at its own sub-steps.
            for (int gi : steppedGroups) {
                Group &g = groups[std::size_t(gi)];
                if (!g.kinematic) continue;
                g.c = g.c0;
                g.q = g.q0;
            }
            // A belt no machine runs this step holds nothing.
            if (pass == 0)
                for (BeltSlot &b : belts)
                    if (b.alive && b.machine < 0) b.grip.assign(b.guides.size(), 0.0);

            // Two islands or more, each its whole pass on one thread, every sub-step: one share of the workers a
            // pass rather than one a phase. Not when one island holds most of the work: its phases share theirs out
            // better on their own. Nor when a kinematic body is read by two of them, which must see it move in step.
            double total = 0.0, most = 0.0;
            for (int island : mine) {
                total += islandWeight[std::size_t(island)];
                most = std::max(most, islandWeight[std::size_t(island)]);
            }
            const bool whole = parallel && mine.size() >= 2 && 2.0 * most <= total && !kinematicShared[pass] &&
                               !testing::phaseHook && !settings.checkPhases;
            if (whole) {
                islandsShared = true;
#ifndef NDEBUG
                checkStill(groups);
#endif
                const bool timed = settings.profile;
                for (int island : mine)
                    std::fill(std::begin(islandRows[std::size_t(island)].laps),
                              std::end(islandRows[std::size_t(island)].laps), 0.0);
                parallel(mine.size(), [&](std::size_t k) {
                    const std::size_t island = std::size_t(mine[k]);
                    IslandRows &rows = islandRows[island];
                    Laps own(timed);
                    for (int i = 0; i < steps; ++i)
                        for (int w = 0; w < kPhases; ++w) {
                            phase(w, island, i, steps);
                            if (kPhaseLaps[w] >= 0) own.lap(rows.laps[kPhaseLaps[w]]);
                        }
                });
                for (int gi : looseKinematic[pass]) {
                    Group &g = groups[std::size_t(gi)];
                    moveKinematic(g, dt, true);
                    g.turned = rotationVectorOf(g.q * conjugate(g.q0));
                }
                islandsShared = false;
                // The pass's time, shared out as the islands spent theirs.
                double took = 0.0, spent[5] = {}, spentAll = 0.0;
                laps.lap(took);
                for (int island : mine)
                    for (int l = 0; l < 5; ++l) spent[l] += islandRows[std::size_t(island)].laps[l];
                for (double t : spent) spentAll += t;
                for (int l = 0; l < 5; ++l) {
                    if (spentAll > 0.0) *lapOf(profile, l) += took * spent[l] / spentAll;
                    else if (l == 0) profile.machines += took;
                }
                continue;
            }
            islandsShared = sideBySide && parallel;
            for (int i = 0; i < steps; ++i) {
#ifndef NDEBUG
                checkStill(groups);
#endif
                for (int w = 0; w < kPhases; ++w) {
                    loosePhase(w, i, steps);
                    eachIslandOf(mine, [&](std::size_t island) { phase(w, island, i, steps); });
                    afterPhase(kPhaseEnds[w], i);
                    if (kPhaseLaps[w] >= 0) laps.lap(*lapOf(profile, kPhaseLaps[w]));
                }
            }
            islandsShared = false;
        }
        pass = 0;
        h = dt / n;
        for (int gi : steppedGroups) {
            Group &g = groups[std::size_t(gi)];
            if (g.kinematic) moveKinematic(g, dt, true);
        }

        for (int mi : steppedMachines)
            for (const JointRef &r : machines[std::size_t(mi)].joints)
                joints[r.joint].targetFrom = joints[r.joint].targetTo;
        restitution();
        for (MachineData &md : machines)
            if (stepped(md)) writeVelocities(md);
        afterPhase(FaultPhase::Restitution, n);

        if (testing::phaseHook) testing::phaseHook(*this, n, FaultPhase::EndOfStep);
        // Nothing has read this step's state yet: an island gone wrong is put back before anything does.
        checkFaults(FaultPhase::EndOfStep);
        if (!faults.empty()) rollBack();
        endBelts();
        endRopes();
        storeContacts();
        carriedRows.clear();
        endSleep();
        keepResting();
        endStepBodies();
        lastReached.assign(reachedGroups.begin(), reachedGroups.end());
        for (const BodyId &id : flips) bodies[id.index].flipped = false;
        flipsCut = flips.size();

        stats = WorldStats{};
        stats.faults = int(faults.size());
        stats.rejected = rejected;
        stats.groupRebuilds = groupRebuilds;
        stats.machineRebuilds = machineRebuilds;
        rejected = groupRebuilds = machineRebuilds = 0;
        rowsOfKind[0] = rowsOfKind[1] = 0;
        for (std::size_t island = 0; island < std::size_t(islands); ++island) {
            if (machineIsland[island]) rowsOfKind[1] += int(islandRows[island].prep.size());
            else rowsOfKind[0] += islandRows[island].rigidRows;
        }
        stats.rigidRows = rowsOfKind[0];
        stats.machineRows = rowsOfKind[1];
        stats.contacts = rowsOfKind[1] + rowsOfKind[0];
        for (int ri : steppedRopes) {
            stats.ropeRows += ropes[std::size_t(ri)].machine >= 0;
            stats.sweptRopes += ropes[std::size_t(ri)].machine == -1;
        }
        stats.machines = int(machines.size());
        for (const MachineData &md : machines) {
            stats.links += int(md.groupOfLink.size());
            stats.dofs += md.m.dofs();
            if (!stepped(md)) continue;
            for (int ci : md.contacts) stats.contacts += contacts[std::size_t(ci)].row >= 0;
            stats.rows += md.m.rowCount();
            stats.lcpPivots += md.m.stats.lcpPivots;
            stats.lcpFallbacks += md.m.stats.lcpFallbacks;
        }
        for (int gi : steppedGroups) {
            const Group &g = groups[std::size_t(gi)];
            if (!moves(g)) continue;
            stats.stepped += int(membersOf(gi).size());
            if (faulted(g)) continue;
            for (std::uint32_t i : membersOf(gi)) bodies[i].faultStreak = 0;
        }
        stats.asleep = asleepCount;
#ifndef NDEBUG
        int asleep = 0;
        for (const BodySlot &b : bodies) asleep += b.alive && b.asleep;
        assert(asleep == asleepCount);
#endif
        stats.islands = islands;
        stats.settled = settledBodies;
        laps.lap(profile.end);
        profile.total = profile.begin + profile.machines + profile.contacts + profile.positions + profile.integrate +
                        profile.relax + profile.end;
        stats.profile = profile;
    }

} // namespace hf
