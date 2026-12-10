#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <utility>
#include <vector>

#include "world/WorldImpl.hpp"

// Sleeping: a body still for a few steps falls asleep unless something it touches still
// moves, and each step the awake bodies flood out to whatever they could disturb; the rest stand still, as if static.
// A machine sleeps and wakes whole, and a drive at work keeps it awake.
namespace hf {

    namespace {

        constexpr int kStillSteps = 8;
        constexpr double kStillSpeed2 = 5e-4;     // m²/s²
        constexpr double kStillSpin2 = 1e-4;      // (ω × radius)², m²/s²
        constexpr double kStillCorrection = 1e-5; // m the position pass may still be moving it
        constexpr int kMaxDepth = 2;              // contacts a wake travels through; joints don't count
        constexpr std::uint64_t kConductAge = 2;  // steps a pair still carries force after it last touched
        constexpr std::uint64_t kLostSupport = 2; // steps apart before a sleeper's support is gone: one is flicker
        constexpr std::uint64_t kForgetAge = 4;

        std::uint64_t keyOf(BodyId id) { return (std::uint64_t(id.index) << 32) | id.generation; }

        std::uint64_t hashOf(BodyId a, BodyId b, std::uint64_t feature) {
            std::uint64_t h = keyOf(a) * 0x9E3779B97F4A7C15ull;
            h ^= (keyOf(b) + 0x632BE59BD9B4E019ull + (h << 6) + (h >> 2)) * 0xC2B2AE3D27D4EB4Full;
            h ^= (feature + 0x165667B19E3779F9ull + (h << 6) + (h >> 2)) * 0x94D049BB133111EBull;
            return h ^ (h >> 31);
        }

        // An open-addressing table of contact indices, sized for count entries at most half full.
        void clearTable(std::vector<int> &table, std::size_t count) {
            std::size_t size = 16;
            while (size < 2 * count) size *= 2;
            table.assign(size, -1);
        }

        // The slot holding the entry same() matches, or the empty slot it would go in.
        template <typename Same>
        std::size_t probe(const std::vector<int> &table, std::uint64_t hash, Same same) {
            const std::size_t mask = table.size() - 1;
            std::size_t i = std::size_t(hash) & mask;
            while (table[i] >= 0 && !same(table[i])) i = (i + 1) & mask;
            return i;
        }
        BodyId idOf(std::uint64_t key) { return {std::uint32_t(key >> 32), std::uint32_t(key)}; }

        bool sweeping(const Group &g) { return g.kinematic && (g.v != Vec3{} || g.w != Vec3{}); }

        Touch touchOf(BodyId x, BodyId y, std::uint64_t step) {
            const std::uint64_t a = keyOf(x), b = keyOf(y);
            return {std::min(a, b), std::max(a, b), step};
        }

        // A drive moving its machine, or pushing to: an operator's lever held, a setpoint on its way, a drive still
        // bringing itself back to it, a motor on.
        bool atWork(const JointSlot &j) {
            constexpr double kOff = 1e-4;   // m or rad
            constexpr double kStall = 1e-6; // m or rad a step: short of its aim and no longer closing, it stalled
            const JointDesc &d = j.desc;
            if (d.type == JointType::Motor) return d.target != 0.0;
            if (!positionDrive(d.type)) return false;
            if (j.lever != 0.0 || j.targetFrom != d.target) return true;
            const bool held = std::isfinite(d.maxForce) && j.locked;
            const double want = driveAim(j, held);
            return std::fabs(j.position - want) > kOff && std::fabs(j.position - j.positionPrev) > kStall;
        }

        void wakeNext(World::Impl &I, std::uint64_t key) {
            if (BodySlot *b = I.body(idOf(key))) I.wakeNextStep(*b);
        }

        // A link between two dynamic groups, or one moving kinematic one: false for anything else.
        bool addLink(World::Impl &I, const BodySlot *a, const BodySlot *b, SleepLink l) {
            if (!a || !b || a->group == b->group) return false;
            const Group &ga = I.groups[std::size_t(a->group)], &gb = I.groups[std::size_t(b->group)];
            if ((ga.isStatic && !sweeping(ga)) || (gb.isStatic && !sweeping(gb))) return false;
            l.a = a->group;
            l.b = b->group;
            I.sleepLinks.push_back(l);
            return true;
        }

        // Stepped this step: the awake; one hop more to a sleeper an awake body is closing on, as it's about to be
        // hit; then along every link that carries force, a few contacts deep but through any number of joints. A
        // group's links are only looked at once the flood reaches it.
        void flood(World::Impl &I) {
            const std::size_t G = I.groups.size();
            I.reached = I.seeded;
            I.floodDepth.resize(G);
            I.linkFrom.resize(G);
            I.linkTo.resize(G);
            I.floodLinks.clear();
            I.floodQueue.clear();
            for (int g : I.seedGroups) {
                I.floodDepth[std::size_t(g)] = 0;
                I.floodQueue.push_back(g);
            }
            const std::size_t made = I.sleepLinks.size();
            for (std::size_t k = 0; k < made; ++k) {
                const SleepLink &l = I.sleepLinks[k];
                if (!l.approaching || I.seeded[std::size_t(l.a)] == I.seeded[std::size_t(l.b)]) continue;
                const int sleeper = I.seeded[std::size_t(l.a)] ? l.b : l.a;
                if (I.reached[std::size_t(sleeper)]) continue;
                I.reached[std::size_t(sleeper)] = 1;
                I.floodDepth[std::size_t(sleeper)] = 0;
                I.floodQueue.push_back(sleeper);
            }
            for (std::size_t head = 0; head < I.floodQueue.size(); ++head) {
                const int g = I.floodQueue[head];
                I.groupLinks(g);
                const bool deep = I.floodDepth[std::size_t(g)] >= kMaxDepth;
                for (int e = I.linkFrom[std::size_t(g)]; e < I.linkTo[std::size_t(g)]; ++e) {
                    const SleepLink &l = I.sleepLinks[std::size_t(I.floodLinks[std::size_t(e)])];
                    if (!l.conducts || (deep && !l.jointed)) continue;
                    const int o = l.a == g ? l.b : l.a;
                    if (I.reached[std::size_t(o)]) continue;
                    I.reached[std::size_t(o)] = 1;
                    I.floodDepth[std::size_t(o)] = I.floodDepth[std::size_t(g)] + (l.jointed ? 0 : 1);
                    I.floodQueue.push_back(o);
                }
            }
            // In order: most of the world reached, by going through it.
            if (8 * I.floodQueue.size() > G) {
                I.reachedGroups.clear();
                for (std::size_t g = 0; g < G; ++g)
                    if (I.reached[g]) I.reachedGroups.push_back(int(g));
            } else {
                I.reachedGroups.assign(I.floodQueue.begin(), I.floodQueue.end());
                std::sort(I.reachedGroups.begin(), I.reachedGroups.end());
            }

            if (I.wholeStep) {
                for (std::size_t g = 0; g < G; ++g) I.groups[g].frozen = !I.groups[g].isStatic && !I.reached[g];
            } else {
                for (int g : I.lastReached)
                    I.groups[std::size_t(g)].frozen = !I.groups[std::size_t(g)].isStatic && !I.reached[std::size_t(g)];
                for (int g : I.reachedGroups) I.groups[std::size_t(g)].frozen = false;
            }
            // The moving groups, and every kinematic one, in order.
            I.steppedGroups.clear();
            std::size_t k = 0;
            for (int g : I.reachedGroups) {
                for (; k < I.kinematicGroups.size() && I.kinematicGroups[k] < g; ++k)
                    I.steppedGroups.push_back(I.kinematicGroups[k]);
                if (k < I.kinematicGroups.size() && I.kinematicGroups[k] == g) ++k;
                if (moves(I.groups[std::size_t(g)]) || I.groups[std::size_t(g)].kinematic) I.steppedGroups.push_back(g);
            }
            for (; k < I.kinematicGroups.size(); ++k) I.steppedGroups.push_back(I.kinematicGroups[k]);
            I.steppedMachines.clear();
            for (std::size_t mi = 0; mi < I.machines.size(); ++mi) {
                MachineData &md = I.machines[mi];
                md.frozen = I.groups[std::size_t(md.groupOfLink[0])].frozen;
                if (!md.frozen) I.steppedMachines.push_back(int(mi));
            }
        }

        // The stepped groups split into islands: what touches or is jointed to what. Each one is a solve of its own.
        void findIslands(World::Impl &I) {
            std::vector<int> &root = I.islandOf;
            root.resize(I.groups.size());
            for (int g : I.reachedGroups) root[std::size_t(g)] = g;
            const auto find = [&](int x) {
                while (root[std::size_t(x)] != x) x = root[std::size_t(x)] = root[std::size_t(root[std::size_t(x)])];
                return x;
            };
            for (int e : I.floodLinks) {
                const SleepLink &l = I.sleepLinks[std::size_t(e)];
                if (!(l.touching || l.jointed) || !I.reached[std::size_t(l.a)] || !I.reached[std::size_t(l.b)])
                    continue;
                // A kinematic body joins no island: nothing it touches can push it.
                if (I.groups[std::size_t(l.a)].isStatic || I.groups[std::size_t(l.b)].isStatic) continue;
                const int a = find(l.a), b = find(l.b);
                if (a != b) root[std::size_t(std::max(a, b))] = std::min(a, b);
            }
            if (I.wholeStep)
                for (Group &gr : I.groups) gr.island = -1;
            else
                for (int g : I.lastReached) I.groups[std::size_t(g)].island = -1;
            I.islands = 0;
            for (int g : I.reachedGroups) {
                Group &gr = I.groups[std::size_t(g)];
                gr.island = -1;
                if (gr.isStatic || gr.frozen) continue;
                const int r = find(g);
                if (r == g) gr.island = I.islands++;
                else gr.island = I.groups[std::size_t(r)].island;
            }
        }

    } // namespace

    void World::Impl::beginSleep() {
        ++stepCount;
        // What the world kept between sleepers is gone with a body that's gone, the host moved, or reshaped, whose
        // touches wake. A contact the host hands again is the host's fresh look at one it keeps: that takes it in and
        // keeps its impulses. Any other it kept for a pair the host handed is gone. Only those can change: the kept
        // contacts of the bodies gone, moved or reshaped, and of the pairs handed.
        if (!kept.empty()) {
            clearTable(handedByKey, contacts.size());
            clearTable(handedByPair, contacts.size());
            for (std::size_t i = 0; i < contacts.size(); ++i) {
                const Contact &in = contacts[i].in;
                const auto sameKey = [&](int j) {
                    const Contact &o = contacts[std::size_t(j)].in;
                    return o.a == in.a && o.b == in.b && o.feature == in.feature;
                };
                const auto samePair = [&](int j) {
                    const Contact &o = contacts[std::size_t(j)].in;
                    return o.a == in.a && o.b == in.b;
                };
                int &byKey = handedByKey[probe(handedByKey, hashOf(in.a, in.b, in.feature), sameKey)];
                if (byKey < 0) byKey = int(i);
                int &byPair = handedByPair[probe(handedByPair, hashOf(in.a, in.b, 0), samePair)];
                if (byPair < 0) byPair = int(i);
            }
            indexKept();
            const auto keptOn = [&](std::uint32_t body) {
                return std::size_t(body) + 1 < keptStart.size() ? keptStart[body + 1] - keptStart[body] : 0;
            };
            // A pair's kept contacts are on both its bodies: the one with fewer is looked through.
            floodQueue.clear();
            for (std::uint32_t i : written)
                if (bodies[i].teleported) floodQueue.push_back(int(i));
            for (std::uint32_t i : removedBodies) floodQueue.push_back(int(i));
            for (std::uint32_t i : reshapedBodies) floodQueue.push_back(int(i));
            for (const ContactData &c : contacts)
                floodQueue.push_back(int(keptOn(c.in.a.index) <= keptOn(c.in.b.index) ? c.in.a.index : c.in.b.index));
            std::sort(floodQueue.begin(), floodQueue.end());
            floodQueue.erase(std::unique(floodQueue.begin(), floodQueue.end()), floodQueue.end());
            pending.clear();
            for (int i : floodQueue)
                if (keptOn(std::uint32_t(i)) > 0)
                    for (int e = keptStart[std::size_t(i)]; e < keptStart[std::size_t(i) + 1]; ++e)
                        pending.push_back(keptAt[std::size_t(e)]);
            std::sort(pending.begin(), pending.end());
            pending.erase(std::unique(pending.begin(), pending.end()), pending.end());
            std::size_t k = 0;
            for (int i : pending) {
                ContactData &c = kept[std::size_t(i)];
                BodySlot *a = body(c.in.a), *b = body(c.in.b);
                if (!a || !b || a->teleported || b->teleported) {
                    pending[k++] = i;
                    continue;
                }
                if (a->reshaped || b->reshaped) {
                    wakeNextStep(*a);
                    wakeNextStep(*b);
                    pending[k++] = i;
                    continue;
                }
                const int byKey = handedByKey[probe(handedByKey, hashOf(c.in.a, c.in.b, c.in.feature), [&](int j) {
                    const Contact &o = contacts[std::size_t(j)].in;
                    return o.a == c.in.a && o.b == c.in.b && o.feature == c.in.feature;
                })];
                if (byKey >= 0) {
                    ContactData &handed = contacts[std::size_t(byKey)];
                    c.in = handed.in;
                    handed.absorbed = true;
                } else if (handedByPair[probe(handedByPair, hashOf(c.in.a, c.in.b, 0), [&](int j) {
                               const Contact &o = contacts[std::size_t(j)].in;
                               return o.a == c.in.a && o.b == c.in.b;
                           })] >= 0) {
                    pending[k++] = i;
                }
            }
            pending.resize(k);
            dropKept();
        }
        removedBodies.clear();
        if (!reshapedBodies.empty()) {
            for (const ContactData &c : contacts) {
                BodySlot *a = body(c.in.a), *b = body(c.in.b);
                if (a && b && (a->reshaped || b->reshaped)) {
                    wakeNextStep(*a);
                    wakeNextStep(*b);
                }
            }
            for (std::uint32_t i : reshapedBodies) bodies[i].reshaped = false;
            reshapedBodies.clear();
        }

        // The seeds: every group with an awake body. Only the groups awake last step, and the bodies stirred since,
        // can have one.
        const std::size_t G = groups.size();
        seeded.assign(G, 0);
        seedGroups.clear();
        const auto look = [&](BodySlot &b) {
            if (!b.alive) return;
            if (b.wakeNext || !settings.sleeping) {
                setAsleep(b, false);
                b.wakeNext = false;
                b.stillSteps = 0;
            }
            const std::size_t g = std::size_t(b.group);
            if (b.asleep || groups[g].isStatic || seeded[g]) return;
            seeded[g] = 1;
            seedGroups.push_back(int(g));
        };
        if (wholeStep) {
            for (BodySlot &b : bodies) look(b);
        } else {
            for (int g : lastReached)
                for (std::uint32_t i : membersOf(g)) look(bodies[i]);
            for (std::uint32_t i : stirred) look(bodies[i]);
        }
        for (std::uint32_t i : stirred) bodies[i].stirred = false;
        stirred.clear();
        // A kinematic body on the move wakes what it reaches, as an awake body does.
        for (int g : kinematicGroups)
            if (sweeping(groups[std::size_t(g)]) && !seeded[std::size_t(g)]) {
                seeded[std::size_t(g)] = 1;
                seedGroups.push_back(g);
            }
        if (!std::is_sorted(seedGroups.begin(), seedGroups.end())) std::sort(seedGroups.begin(), seedGroups.end());
        const auto awake = [&](std::uint64_t key) {
            const BodySlot *b = body(idOf(key));
            return b && seeded[std::size_t(b->group)];
        };

        // The pairs touching now. One that touched lately, has an awake end so the host looked, and touches no
        // more has lost its support: both wake next step, which is soon enough for something that was resting.
        touchScratch.clear();
        // A contact the world keeps, handed again, is between sleepers: no support is lost there.
        for (const ContactData &c : contacts)
            if (!c.absorbed) touchScratch.push_back(touchOf(c.in.a, c.in.b, stepCount));
        std::sort(touchScratch.begin(), touchScratch.end());
        touchScratch.erase(std::unique(touchScratch.begin(), touchScratch.end(),
                                       [](const Touch &x, const Touch &y) { return !(x < y) && !(y < x); }),
                           touchScratch.end());
        const std::size_t now = touchScratch.size();
        bool keptPairsBuilt = false;
        for (const Touch &t : touches) {
            const std::uint64_t age = stepCount - t.step;
            if (age > kForgetAge || std::binary_search(touchScratch.begin(), touchScratch.begin() + long(now), t))
                continue;
            if (age >= kLostSupport && (awake(t.a) || awake(t.b))) {
                // A pair the world keeps still touches, though the host no longer hands it.
                if (!keptPairsBuilt) {
                    keptPairs.clear();
                    for (const ContactData &c : kept) {
                        const std::uint64_t a = keyOf(c.in.a), b = keyOf(c.in.b);
                        keptPairs.push_back({std::min(a, b), std::max(a, b)});
                    }
                    std::sort(keptPairs.begin(), keptPairs.end());
                    keptPairsBuilt = true;
                }
                if (std::binary_search(keptPairs.begin(), keptPairs.end(), std::pair{t.a, t.b})) {
                    touchScratch.push_back({t.a, t.b, stepCount});
                    continue;
                }
                wakeNext(*this, t.a);
                wakeNext(*this, t.b);
            }
            touchScratch.push_back(t);
        }
        touches.swap(touchScratch);
        std::sort(touches.begin(), touches.end());

        // Links between dynamic groups: the contacts, the pairs that touched a step or two ago, the ropes and the
        // belts now; the kept contacts and the joints of a group once the flood reaches it (groupLinks), in the
        // order they would all have been made in.
        sleepLinks.clear();
        for (const ContactData &c : contacts) {
            const BodySlot *a = body(c.in.a), *b = body(c.in.b);
            if (!a || !b || c.absorbed) continue; // its kept twin links them
            Vec3 ca, va, wa, cb, vb, wb;
            Quat q;
            bodyState(*a, ca, q, va, wa);
            bodyState(*b, cb, q, vb, wb);
            const Vec3 rel = vb + cross(wb, c.in.point - cb) - va - cross(wa, c.in.point - ca);
            addLink(*this, a, b, {.touching = true, .approaching = dot(rel, c.in.normal) < 0.0, .conducts = true});
        }
        for (const Touch &t : touches)
            if (stepCount - t.step <= kConductAge && t.step != stepCount)
                addLink(*this, body(idOf(t.a)), body(idOf(t.b)), {.conducts = true});
        // Most of the world awake, every link is made at once, as cheaply as the flood would make them.
        everyLink = 8 * seedGroups.size() > G;
        if (everyLink) {
            for (const ContactData &c : kept) addLink(*this, body(c.in.a), body(c.in.b), {.touching = true, .conducts = true});
            for (const JointSlot &j : joints)
                if (j.alive && j.desc.a.valid() && j.desc.b.valid())
                    addLink(*this, body(j.desc.a), body(j.desc.b), {.conducts = true, .jointed = true});
        }
        ropeLinksFrom = sleepLinks.size();
        // A rope ties everything that moves along it, past whatever doesn't: a load hung over a pulley on the ground
        // and the winch that holds it are one island. A slack one ties nothing until it could come taut.
        for (RopeSlot &r : ropes) {
            if (!r.alive || r.broken) continue;
            r.engaged = ropeEngaged(r);
            if (!r.engaged) continue;
            const BodySlot *last = nullptr;
            for (const RopePoint &p : r.route) {
                const BodySlot *b = body(p.body);
                if (!b || groups[std::size_t(b->group)].isStatic) continue;
                if (last) addLink(*this, last, b, {.conducts = true, .jointed = true});
                last = b;
            }
        }

        // A belt ties its carrier and every guide it runs round, as a joint does.
        for (const BeltSlot &belt : belts) {
            if (!belt.alive) continue;
            const BodySlot *last = body(belt.desc.carrier);
            if (last && groups[std::size_t(last->group)].isStatic) last = nullptr;
            for (const RopePoint &p : belt.route) {
                const BodySlot *b = body(p.body);
                if (!b || groups[std::size_t(b->group)].isStatic) continue;
                if (last) addLink(*this, last, b, {.conducts = true, .jointed = true});
                last = b;
            }
        }
        if (!seedGroups.empty()) {
            cheapStart.assign(G + 1, 0);
            for (const SleepLink &l : sleepLinks) {
                ++cheapStart[std::size_t(l.a) + 1];
                ++cheapStart[std::size_t(l.b) + 1];
            }
            for (std::size_t g = 0; g < G; ++g) cheapStart[g + 1] += cheapStart[g];
            cheapAt.resize(std::size_t(cheapStart[G]));
            heads.assign(cheapStart.begin(), cheapStart.end() - 1);
            for (std::size_t k = 0; k < sleepLinks.size(); ++k) {
                cheapAt[std::size_t(heads[std::size_t(sleepLinks[k].a)]++)] = int(k);
                cheapAt[std::size_t(heads[std::size_t(sleepLinks[k].b)]++)] = int(k);
            }
        }
        if (!seedGroups.empty() && !everyLink) {
            indexKept();
            indexJoints();
            keptLinkStep.resize(kept.size());
            keptLink.resize(kept.size());
            jointLinkStep.resize(joints.size());
            jointLink.resize(joints.size());
        }
        flood(*this);
        findIslands(*this);
    }

    void World::Impl::groupLinks(int group) {
        const std::size_t g = std::size_t(group);
        const std::span<const std::uint32_t> members = membersOf(group);
        linkFrom[g] = int(floodLinks.size());
        // In the order they were all made in: the contacts and touches, the kept contacts, the joints, the ropes and
        // belts. A group of one body finds its own in order.
        int e = cheapStart[g];
        for (; e < cheapStart[g + 1] && (everyLink || std::size_t(cheapAt[std::size_t(e)]) < ropeLinksFrom); ++e)
            floodLinks.push_back(cheapAt[std::size_t(e)]);
        if (everyLink) {
            linkTo[g] = int(floodLinks.size());
            return;
        }
        const auto inOrder = [&](std::size_t from) {
            if (members.size() > 1) std::sort(linkOrder.begin() + long(from), linkOrder.end());
        };
        // Made once a step, by whichever end the flood reaches first.
        const auto made = [&](std::size_t k, std::vector<std::uint64_t> &step, std::vector<int> &at, auto &&make) {
            if (step[k] != stepCount) {
                step[k] = stepCount;
                at[k] = make() ? int(sleepLinks.size() - 1) : -1;
            }
            if (at[k] >= 0) linkOrder.push_back({std::uint64_t(k), at[k]});
        };
        linkOrder.clear();
        for (std::uint32_t m : members) {
            if (std::size_t(m) + 1 >= keptStart.size()) continue;
            for (int k = keptStart[m]; k < keptStart[m + 1]; ++k) {
                const ContactData &c = kept[std::size_t(keptAt[std::size_t(k)])];
                made(std::size_t(keptAt[std::size_t(k)]), keptLinkStep, keptLink, [&] {
                    return addLink(*this, body(c.in.a), body(c.in.b), {.touching = true, .conducts = true});
                });
            }
        }
        inOrder(0);
        const std::size_t kepts = linkOrder.size();
        for (std::uint32_t m : members) {
            if (std::size_t(m) + 1 >= jointStart.size()) continue;
            for (int k = jointStart[m]; k < jointStart[m + 1]; ++k) {
                const JointDesc &d = joints[std::size_t(jointAt[std::size_t(k)])].desc;
                made(std::size_t(jointAt[std::size_t(k)]), jointLinkStep, jointLink, [&] {
                    return addLink(*this, body(d.a), body(d.b), {.conducts = true, .jointed = true});
                });
            }
        }
        inOrder(kepts);
        for (const auto &[order, link] : linkOrder) floodLinks.push_back(link);
        for (; e < cheapStart[g + 1]; ++e) floodLinks.push_back(cheapAt[std::size_t(e)]);
        linkTo[g] = int(floodLinks.size());
    }

    // Per unit, a group or a whole machine: still this step counts on, moving wakes it. Still long enough, it falls
    // asleep unless something it touches or is jointed to is still moving; asleep, it keeps no velocity at all.
    // Settled counts as still: a unit whose every group is still or settled, and that nothing works, falls asleep
    // the same way, and its settled groups are put at their midpoints as it does.
    void World::Impl::endSleep() {
        settledBodies = 0;
        if (!settings.sleeping) {
            for (Group &g : groups) g.slowFor = 0.0;
            return;
        }
        const std::size_t G = groups.size(), U = G + machines.size();
        unitStepped.assign(U, 0);
        unitStill.assign(U, 1);
        unitSteps.assign(U, INT_MAX);
        unitAsleep.assign(U, 1);
        unitVetoed.assign(U, 0);
        unitSettled.assign(U, settings.settling ? 1 : 0);
        unitBusy.assign(U, 0);
        unitShook.assign(U, 0);
        unitRestless.assign(U, 0);
        groupSettled.assign(G, 0);
        settles.resize(G);

        // Put somewhere by the host, it starts its record again.
        for (std::uint32_t i : written) {
            const BodySlot &b = bodies[i];
            if (b.alive && b.teleported && b.group >= 0) settles[std::size_t(b.group)].tracking = false;
        }
        // Not stepped, it keeps no record. Only one stepped last step can have one.
        if (wholeStep) {
            for (std::size_t g = 1; g < G; ++g)
                if (unitOf(int(g)) < 0 || groups[g].frozen) settles[g].tracking = false;
        } else {
            for (int g : lastReached)
                if (unitOf(g) < 0 || groups[std::size_t(g)].frozen) settles[std::size_t(g)].tracking = false;
        }
        // The units stepped: the moving groups', every group of a unit being stepped or none.
        steppedUnits.clear();
        for (int gi : steppedGroups) {
            const std::size_t g = std::size_t(gi);
            const Group &gr = groups[g];
            if (unitOf(gi) < 0) continue;
            const std::size_t u = std::size_t(unitOf(gi));
            if (!unitStepped[u]) steppedUnits.push_back(int(u));
            unitStepped[u] = 1;
            // Put back after a fault, it is at rest, but not still: it stays awake to try again.
            const double spin = length(gr.w) * gr.radius;
            const bool still = dot(gr.v, gr.v) < kStillSpeed2 && spin * spin < kStillSpin2 &&
                               gr.correction < kStillCorrection && !faulted(gr);
            if (!still) unitStill[u] = 0;
            if (!settings.settling) continue;
            // 2: settled about a midpoint far enough off to be worth putting it at.
            if (settleSample(settles[g], gr.c, gr.q, gr.radius, stepDt, settings) && !faulted(gr))
                groupSettled[g] = settleAmplitude(settles[g]) > settings.settleStill ? 2 : 1;
            if (!groupSettled[g] && !still) unitSettled[u] = 0;
            if (groupSettled[g] == 2 || !still) unitShook[u] = 1;
            if (settles[g].broke) unitRestless[u] = 1;
        }
        const auto unitOfBody = [&](const BodySlot *b) { return b && b->group >= 0 ? unitOf(b->group) : -1; };
        // A grabbed body is held by the host's hand: never still enough to sleep.
        for (const GrabSlot &s : grabs) {
            const int u = unitOfBody(s.alive ? body(s.body) : nullptr);
            if (u >= 0) unitBusy[std::size_t(u)] = 1;
        }
        // A spool at work keeps everything on its rope awake.
        for (const RopeSlot &r : ropes) {
            if (!r.alive || r.broken || !reeling(r)) continue;
            for (const RopePoint &p : r.route)
                if (const int u = unitOfBody(body(p.body)); u >= 0) unitBusy[std::size_t(u)] = 1;
        }
        for (std::size_t mi = 0; mi < machines.size(); ++mi) {
            const MachineData &md = machines[mi];
            if (!unitStepped[G + mi]) continue;
            bool working = false;
            for (const JointRef &r : md.joints) working = working || atWork(joints[r.joint]);
            // A belt running on idle guides moves no body, but it is not still.
            for (const MachineData::BeltLink &bl : md.belts) {
                const double v = belts[std::size_t(bl.belt)].speed;
                working = working || v * v >= kStillSpeed2;
            }
            if (working) unitBusy[G + mi] = 1;
            if (md.correction < kStillCorrection) continue;
            // Its links still but corrected all the same: settled only if every one of them is.
            unitStill[G + mi] = 0;
            for (int g : md.groupOfLink)
                if (!groupSettled[std::size_t(g)]) unitSettled[G + mi] = 0;
        }
        const auto eachSteppedBody = [&](auto &&f) {
            for (int g : steppedGroups) {
                const int u = unitOf(g);
                if (u < 0) continue;
                for (std::uint32_t i : membersOf(g)) f(bodies[i], std::size_t(u));
            }
        };
        eachSteppedBody([&](const BodySlot &b, std::size_t u) {
            unitSteps[u] = std::min(unitSteps[u], b.stillSteps);
            unitAsleep[u] = unitAsleep[u] && b.asleep;
        });
        for (int ui : steppedUnits) {
            const std::size_t u = std::size_t(ui);
            if (unitBusy[u]) unitStill[u] = unitSettled[u] = 0;
            // A sleeper stepped beside something awake keeps no velocity from one step to the next, so it never looks
            // fast; one that keeps moving all the same, a crane put to sleep at its midpoint while its hook still
            // swung, rising on its tyres a few millimetres a second, wakes.
            if (unitAsleep[u] && unitRestless[u]) unitStill[u] = unitSettled[u] = 0;
            if (unitStill[u] || unitSettled[u]) {
                unitSteps[u] = std::min(unitSteps[u] + 1, 1 << 20);
            } else {
                unitSteps[u] = 0;
                unitAsleep[u] = 0;
            }
            // Asleep already, or still all along: it falls asleep as it always did. Shaken, its buzzing groups are put
            // at their midpoints as it does (2).
            if (unitAsleep[u] || (unitStill[u] && !unitShook[u])) unitSettled[u] = 0;
            else if (unitShook[u]) unitSettled[u] = 2;
        }

        // A unit not stepped, beside one that is: its bodies' count, as a rope that broke left it.
        const auto stepsOf = [&](std::size_t u) {
            if (unitStepped[u] || unitSteps[u] != INT_MAX) return;
            const auto least = [&](int g) {
                for (std::uint32_t i : membersOf(g)) unitSteps[u] = std::min(unitSteps[u], bodies[i].stillSteps);
            };
            if (u < G) least(int(u));
            else
                for (int g : machines[u - G].groupOfLink) least(g);
        };
        // The veto travels one link a step. Falling asleep late costs nothing; a step early is a visible freeze.
        for (int e : floodLinks) {
            const SleepLink &l = sleepLinks[std::size_t(e)];
            if (!l.touching && !l.jointed) continue;
            const int ua = unitOf(l.a), ub = unitOf(l.b);
            if (ua < 0 || ub < 0 || ua == ub) continue;
            const std::size_t a = std::size_t(ua), b = std::size_t(ub);
            stepsOf(a);
            stepsOf(b);
            if (unitSteps[a] == 0) unitVetoed[b] = 1;
            if (unitSteps[b] == 0) unitVetoed[a] = 1;
        }
        for (int ui : steppedUnits) {
            const std::size_t u = std::size_t(ui);
            unitAsleep[u] = unitSteps[u] >= kStillSteps && (unitAsleep[u] || !unitVetoed[u]);
        }

        // Slow a while with nothing working it, a swing, a spin or a rock dies away as friction and air would end it:
        // a whole unit at once, so a machine's links keep moving together.
        unitSlow.assign(U, settings.settling && settings.restDamping > 0.0 ? 1 : 0);
        for (int gi : steppedGroups) {
            const Group &gr = groups[std::size_t(gi)];
            if (unitOf(gi) < 0) continue;
            const double spin = length(gr.w) * gr.radius, top = settings.restSpeed;
            if (gr.kinematic || dot(gr.v, gr.v) >= top * top || spin >= top) unitSlow[std::size_t(unitOf(gi))] = 0;
        }
        for (int gi : steppedGroups) {
            const std::size_t g = std::size_t(gi);
            Group &gr = groups[g];
            if (unitOf(gi) < 0) continue;
            const std::size_t u = std::size_t(unitOf(gi));
            settles[g].working = unitBusy[u];
            settles[g].waiting = !unitAsleep[u] && unitVetoed[u] && unitSteps[u] > 0;
            gr.slowFor = unitSlow[u] && !unitBusy[u] && !unitAsleep[u] ? gr.slowFor + stepDt : 0.0;
            if (gr.slowFor >= kRestAfter) {
                const double k = 1.0 / (1.0 + stepDt * settings.restDamping);
                gr.v *= k;
                gr.w *= k;
            }
            if (!unitAsleep[u]) continue;
            gr.v = gr.w = Vec3{};
            if (unitSettled[u] != 2 || groupSettled[g] != 2) continue;
            gr.c = settleCentre(settles[g]);
            gr.q = settleOrientation(settles[g]);
            settleHold(settles[g]);
        }
        eachSteppedBody([&](BodySlot &b, std::size_t u) {
            if (!b.alive) return;
            if (unitAsleep[u] && unitSettled[u]) ++settledBodies;
            b.stillSteps = unitSteps[u];
            setAsleep(b, unitAsleep[u]);
        });
    }

    void World::Impl::wakePartners(BodyId id) {
        const std::uint64_t key = keyOf(id);
        for (const Touch &t : touches)
            if (t.a == key || t.b == key) {
                wakeNext(*this, t.a);
                wakeNext(*this, t.b);
            }
        for (const ContactData &c : kept)
            if (c.in.a == id || c.in.b == id) {
                wakeNext(*this, keyOf(c.in.a));
                wakeNext(*this, keyOf(c.in.b));
            }
    }

    void World::Impl::setAsleep(BodySlot &b, bool asleep) {
        if (b.asleep == asleep) return;
        b.asleep = asleep;
        asleepCount += asleep ? 1 : -1;
        if (b.flipped) return;
        b.flipped = true;
        flips.push_back({std::uint32_t(&b - bodies.data()), b.generation});
    }

    void World::Impl::stir(BodySlot &b) {
        if (b.stirred) return;
        b.stirred = true;
        stirred.push_back(std::uint32_t(&b - bodies.data()));
    }

    void World::Impl::wakeUp(BodySlot &b) {
        setAsleep(b, false);
        b.stillSteps = 0;
        stir(b);
    }

    void World::Impl::wakeNextStep(BodySlot &b) {
        b.wakeNext = true;
        stir(b);
    }

    void World::Impl::refreshUnits() {
        const std::size_t G = groups.size();
        units.assign(G, -1);
        for (std::size_t g = 1; g < G; ++g)
            if (!groups[g].isStatic) units[g] = groups[g].machine >= 0 ? int(G) + groups[g].machine : int(g);
        unitsStale = false;
    }

    void World::Impl::refreshEverything() {
        const std::size_t G = groups.size();
        memberStart.assign(G + 1, 0);
        for (const BodySlot &b : bodies)
            if (b.alive && b.group >= 0) ++memberStart[std::size_t(b.group) + 1];
        for (std::size_t g = 0; g < G; ++g) memberStart[g + 1] += memberStart[g];
        memberOf.resize(std::size_t(memberStart[G]));
        heads.assign(memberStart.begin(), memberStart.end() - 1);
        for (std::size_t i = 0; i < bodies.size(); ++i)
            if (bodies[i].alive && bodies[i].group >= 0)
                memberOf[std::size_t(heads[std::size_t(bodies[i].group)]++)] = std::uint32_t(i);
        kinematicGroups.clear();
        for (std::size_t g = 0; g < G; ++g)
            if (groups[g].kinematic) kinematicGroups.push_back(int(g));
        lastReached.clear();
        keptIndexed = jointsIndexed = false;
    }

    void World::Impl::indexKept() {
        if (keptIndexed) return;
        keptIndexed = true;
        const std::size_t B = bodies.size();
        keptStart.assign(B + 1, 0);
        for (const ContactData &c : kept) {
            ++keptStart[std::size_t(c.in.a.index) + 1];
            ++keptStart[std::size_t(c.in.b.index) + 1];
        }
        for (std::size_t i = 0; i < B; ++i) keptStart[i + 1] += keptStart[i];
        keptAt.resize(std::size_t(keptStart[B]));
        heads.assign(keptStart.begin(), keptStart.end() - 1);
        for (std::size_t k = 0; k < kept.size(); ++k) {
            keptAt[std::size_t(heads[kept[k].in.a.index]++)] = int(k);
            keptAt[std::size_t(heads[kept[k].in.b.index]++)] = int(k);
        }
    }

    void World::Impl::indexJoints() {
        if (jointsIndexed) return;
        jointsIndexed = true;
        const std::size_t B = bodies.size();
        const auto linked = [](const JointSlot &j) { return j.alive && j.desc.a.valid() && j.desc.b.valid(); };
        jointStart.assign(B + 1, 0);
        for (const JointSlot &j : joints) {
            if (!linked(j)) continue;
            ++jointStart[std::size_t(j.desc.a.index) + 1];
            ++jointStart[std::size_t(j.desc.b.index) + 1];
        }
        for (std::size_t i = 0; i < B; ++i) jointStart[i + 1] += jointStart[i];
        jointAt.resize(std::size_t(jointStart[B]));
        heads.assign(jointStart.begin(), jointStart.end() - 1);
        for (std::size_t k = 0; k < joints.size(); ++k) {
            if (!linked(joints[k])) continue;
            jointAt[std::size_t(heads[joints[k].desc.a.index]++)] = int(k);
            jointAt[std::size_t(heads[joints[k].desc.b.index]++)] = int(k);
        }
    }

    // pending: the kept contacts to drop, in order.
    void World::Impl::dropKept() {
        if (pending.empty()) return;
        std::size_t k = std::size_t(pending[0]), d = 0;
        for (std::size_t i = k; i < kept.size(); ++i) {
            if (d < pending.size() && std::size_t(pending[d]) == i) {
                ++d;
                continue;
            }
            kept[k++] = kept[i];
        }
        kept.resize(k);
        keptIndexed = false;
    }

} // namespace hf
