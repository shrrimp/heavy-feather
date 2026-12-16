#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <numbers>
#include <tuple>
#include <vector>

#include "contact/ContactParams.hpp"
#include "math/Dense.hpp"
#include "world/WorldImpl.hpp"

namespace hf {

    namespace {

        constexpr int kRestitutionIterations = 4;
        constexpr int kProximalOuter = 4;
        // A machine island's relaxing and position sweeps, per sub-step.
        constexpr int kRelaxIterations = 2;
        constexpr int kPositionIterations = 16;
        constexpr int kLeanRopeContacts = 16;

        // The machine that solves a mechanism contact with its joints: the one both ends are on, or one end with the
        // other static. Any other contact is swept.
        int directMachine(const Contact &k, const Group &a, const Group &b) {
            if (!k.mechanism) return -1;
            const int ma = machineOf(a), mb = machineOf(b);
            if (ma >= 0 && (mb == ma || !moves(b))) return ma;
            if (mb >= 0 && !moves(a)) return mb;
            return -1;
        }

    } // namespace

    SoftParams SoftParams::fromHertz(double hertz, double zeta, double h) {
        const double omega = 2.0 * std::numbers::pi * std::min(hertz, 0.25 / h);
        const double a1 = 2.0 * zeta + h * omega;
        const double a2 = h * omega * a1;
        const double a3 = 1.0 / (1.0 + a2);
        return {omega / a1, a2 * a3, a3};
    }

    SoftParams SoftParams::fromSpring(double k, double zeta, double h, double kn) {
        // Past the frequency a sub-step can follow, a spring throws what it touches instead of carrying it.
        const double omega = 2.0 * std::numbers::pi * 0.25 / h;
        k = std::min(k, omega * omega / kn);
        const double c = 2.0 * zeta * std::sqrt(k / kn);
        const double gamma = 1.0 / (h * (c + h * k));
        return {k / (c + h * k), kn / (kn + gamma), gamma / (kn + gamma)};
    }

    // Once per step: the host's contacts in group frames, their warm start, and the approach speed a bounce
    // reflects, sampled before anything has touched a velocity.
    void World::Impl::beginContacts() {
        const std::size_t L = std::size_t(islands);
        for (int gi : steppedGroups) {
            Group &g = groups[std::size_t(gi)];
            g.c0 = g.c;
            g.q0 = g.q;
        }
        takeKept();
        newlyKept.clear();
        // What the world keeps is what the host handed once: room for as many as it has ever handed, made as the
        // host hands more, so a pile falling asleep allocates nothing as its contacts move into the world's keeping.
        const std::size_t room = contacts.capacity();
        if (newlyKept.capacity() < room) newlyKept.reserve(room);
        if (kept.capacity() < room) kept.reserve(room);
        if (keptScratch.capacity() < room) keptScratch.reserve(room);
        if (keptPairs.capacity() < room) keptPairs.reserve(room);
        if (keptAt.capacity() < 2 * room) keptAt.reserve(2 * room);
        if (pending.capacity() < 2 * room) pending.reserve(2 * room);
        if (keptLink.capacity() < room) {
            keptLink.reserve(room);
            keptLinkStep.reserve(room);
        }

        // A gap starts cold: replaying an impulse across it would pull the pair together. So does a pair the host
        // moved: what pushed it where it was doesn't push it where it is.
        const auto warmStart = [&](ContactData &c, const BodySlot &a, const BodySlot &b) {
            if (c.fromKept) return;
            const WarmStart key{{c.in.a, c.in.b, c.in.feature}};
            const auto it = std::lower_bound(warm.begin(), warm.end(), key);
            const bool usable = c.in.depth >= 0.0 && !a.teleported && !b.teleported;
            const bool found = usable && it != warm.end() && it->key == key.key;
            c.ln = found ? it->ln : 0.0;
            c.lt1 = found ? it->lt1 : 0.0;
            c.lt2 = found ? it->lt2 : 0.0;
            c.lr1 = found ? it->lr1 : 0.0;
            c.lr2 = found ? it->lr2 : 0.0;
            c.ls = found ? it->ls : 0.0;
        };

        std::size_t active = 0;
        for (std::size_t i = 0; i < contacts.size(); ++i) {
            ContactData &c = contacts[i];
            const BodySlot *a = body(c.in.a), *b = body(c.in.b);
            if (c.absorbed || !a || !b || a->group == b->group) continue;
            const Group &ga = groups[std::size_t(a->group)], &gb = groups[std::size_t(b->group)];
            if (!moves(ga) && !moves(gb)) {
                // Resting between sleepers, or a sleeper and the ground: the world keeps it, and what held it.
                if (!(ga.isStatic && gb.isStatic)) {
                    warmStart(c, *a, *b);
                    newlyKept.push_back(c);
                }
                continue;
            }
            c.ga = a->group;
            c.gb = b->group;
            c.rA = c.in.point - ga.c;
            c.rB = c.in.point - gb.c;
            c.depth0 = c.in.depth;
            c.n = c.in.normal;
            c.depth = c.in.depth;
            warmStart(c, *a, *b);
            c.lnMax = 0.0;
            c.grip = gripOf(c.in, gb);
            const Vec3 va = ga.v + cross(ga.w, c.rA);
            const Vec3 vb = c.grip.belt >= 0 ? gripVelocity(c) : gb.v + cross(gb.w, c.rB);
            c.vnImpact = dot(vb - va, c.n);
            c.machine = c.grip.belt >= 0 ? -1 : directMachine(c.in, ga, gb);
            c.row = -1;
            c.impact = 0;
            contacts[active++] = c;
        }
        contacts.resize(active);

        // Support travels one contact per iteration, so contacts are solved from the ground up: by how many contacts
        // separate them from something static. A counting sort, so equal depths keep the host's order.
        if (groupDepth.size() < groups.size()) groupDepth.resize(groups.size());
        for (const ContactData &c : contacts)
            for (int g : {c.ga, c.gb}) groupDepth[std::size_t(g)] = moves(groups[std::size_t(g)]) ? 1 << 30 : 0;
        for (bool changed = true; changed;) {
            changed = false;
            for (const ContactData &c : contacts) {
                int &a = groupDepth[std::size_t(c.ga)], &b = groupDepth[std::size_t(c.gb)];
                if (a > b + 1) a = b + 1, changed = true;
                if (b > a + 1) b = a + 1, changed = true;
            }
        }
        const auto depthOf = [&](const ContactData &c) {
            return std::size_t(
                std::min({groupDepth[std::size_t(c.ga)], groupDepth[std::size_t(c.gb)], int(contacts.size())}));
        };
        depthStart.resize(contacts.size() + 2); // resized, not assigned: it grows geometrically
        std::fill(depthStart.begin(), depthStart.end(), 0);
        for (const ContactData &c : contacts) ++depthStart[depthOf(c) + 1];
        for (std::size_t d = 1; d < depthStart.size(); ++d) depthStart[d] += depthStart[d - 1];
        contactScratch.resize(contacts.size());
        for (const ContactData &c : contacts) contactScratch[depthStart[depthOf(c)]++] = c;
        contacts.swap(contactScratch);

        // Then island by island, each in that order: an island is solved whole, on its own budget. One holding a
        // machine, a mechanism contact or a loose spring is a machine island.
        machineIsland.assign(L, 0);
        machineStart.assign(L + 1, 0);
        for (const MachineData &md : machines) {
            if (md.frozen) continue;
            const int island = groups[std::size_t(md.groupOfLink[0])].island;
            machineIsland[std::size_t(island)] = 1;
            ++machineStart[std::size_t(island) + 1];
        }
        for (std::size_t i = 1; i <= L; ++i) machineStart[i] += machineStart[i - 1];
        machineOrder.resize(std::size_t(machineStart[L]));
        heads.assign(machineStart.begin(), machineStart.end() - 1);
        for (std::size_t mi = 0; mi < machines.size(); ++mi) {
            if (machines[mi].frozen) continue;
            const int island = groups[std::size_t(machines[mi].groupOfLink[0])].island;
            machineOrder[std::size_t(heads[std::size_t(island)]++)] = int(mi);
        }
        for (const JointRef &r : looseSprings)
            for (int g : {r.A.group, r.B.group})
                if (moves(groups[std::size_t(g)])) machineIsland[std::size_t(groups[std::size_t(g)].island)] = 1;
        // A grabbed free body is swept with its contacts as a loose spring is.
        for (const GrabSlot &s : grabs) {
            const BodySlot *b = s.alive ? body(s.body) : nullptr;
            if (b && b->group >= 0 && moves(groups[std::size_t(b->group)]))
                machineIsland[std::size_t(groups[std::size_t(b->group)].island)] = 1;
        }
        // And a swept rope, as a loose spring.
        beginRopes();
        contactStart.assign(L + 1, 0);
        for (ContactData &c : contacts) {
            const Group &a = groups[std::size_t(c.ga)];
            c.island = moves(a) ? a.island : groups[std::size_t(c.gb)].island;
            if (c.in.mechanism) machineIsland[std::size_t(c.island)] = 1;
            ++contactStart[std::size_t(c.island) + 1];
        }
        for (std::size_t i = 1; i <= L; ++i) contactStart[i] += contactStart[i - 1];
        // A swept rope leaves a heap on its lean rows. A few contacts cost little as a machine island's, whose sweeps
        // settle a rope pulling a body against what it touches closer than one sweep a sub-step does.
        for (int ri : steppedRopes) {
            const RopeSlot &r = ropes[std::size_t(ri)];
            const std::size_t island = std::size_t(r.island);
            if (r.machine == -1 && contactStart[island + 1] - contactStart[island] < kLeanRopeContacts)
                machineIsland[island] = 1;
        }
        // Side by side only with three islands or more that have work, a machine or a heap of rows: each share of the
        // workers costs a wake, which a light step would spend more on than it saves.
        int busy = 0;
        for (std::size_t i = 0; i < L; ++i)
            busy += machineStart[i + 1] > machineStart[i] || contactStart[i + 1] - contactStart[i] >= 16;
        sideBySide = busy >= 3;
        heads.assign(contactStart.begin(), contactStart.end() - 1);
        for (const ContactData &c : contacts) contactScratch[std::size_t(heads[std::size_t(c.island)]++)] = c;
        contacts.swap(contactScratch);

        for (MachineData &md : machines) md.contacts.clear();
        for (std::size_t i = 0; i < contacts.size(); ++i)
            if (contacts[i].machine >= 0) machines[std::size_t(contacts[i].machine)].contacts.push_back(int(i));

        // What each island sweeps besides its contacts: its loose springs, ropes, grabs and belts.
        springsByIsland.build(L, looseSprings.size(), [&](std::size_t k) {
            const Group &a = groups[std::size_t(looseSprings[k].A.group)],
                        &b = groups[std::size_t(looseSprings[k].B.group)];
            if (moves(a)) return a.island;
            return moves(b) ? b.island : -1;
        });
        ropesByIsland.build(L, steppedRopes.size(),
                            [&](std::size_t k) { return ropes[std::size_t(steppedRopes[k])].island; });
        grabsByIsland.build(L, grabs.size(), [&](std::size_t k) {
            const GrabSlot &s = grabs[k];
            const BodySlot *b = s.alive ? body(s.body) : nullptr;
            if (!b || b->group < 0) return -1;
            const Group &g = groups[std::size_t(b->group)];
            return moves(g) && machineOf(g) < 0 ? g.island : -1;
        });
        beltsByIsland.build(L, belts.size(), [&](std::size_t k) {
            const BeltSlot &b = belts[k];
            if (!b.alive || b.machine < 0) return -1;
            return groups[std::size_t(machines[std::size_t(b.machine)].groupOfLink[0])].island;
        });
        beginRigidRows();

        // Each island's room in the rows' buffers: a row for each of its contacts, springs, ropes and grabs; an end and
        // a machine for each point of its ropes. Bound afresh, a pass that doesn't run this step leaves nothing of the
        // last behind: restitution reads these rows.
        islandRows.resize(L);
        std::size_t ends = 0, couplings = 0;
        for (std::size_t i = 0; i < L; ++i) {
            for (int k : ropesByIsland.of(i)) ends += ropes[std::size_t(steppedRopes[std::size_t(k)])].bends.size();
            const std::size_t n = ropesByIsland.of(i).size();
            couplings += n * n;
        }
        prepBuffer.resize(contacts.size());
        springBuffer.resize(springsByIsland.order.size());
        ropeBuffer.resize(steppedRopes.size());
        ropeEndBuffer.resize(ends);
        ropeBlockBuffer.resize(ends);
        ropeSBuffer.resize(couplings);
        ropePartBuffer.resize(steppedRopes.size() + L);
        grabBuffer.resize(grabsByIsland.order.size());
        impactBuffer.resize(rigidRows.size());
        pulledBuffer.resize(rigidRows.size());
        ends = couplings = 0;
        std::size_t parts = 0;
        for (std::size_t i = 0; i < L; ++i) {
            IslandRows &rows = islandRows[i];
            rows.prep.bind(prepBuffer, std::size_t(contactStart[i]), std::size_t(contactStart[i + 1]));
            rows.springs.bind(springBuffer, std::size_t(springsByIsland.start[i]),
                              std::size_t(springsByIsland.start[i + 1]));
            rows.ropes.bind(ropeBuffer, std::size_t(ropesByIsland.start[i]), std::size_t(ropesByIsland.start[i + 1]));
            rows.grabs.bind(grabBuffer, std::size_t(grabsByIsland.start[i]), std::size_t(grabsByIsland.start[i + 1]));
            rows.impacts.bind(impactBuffer, std::size_t(rigidStart[i]), std::size_t(rigidStart[i + 1]));
            rows.pulled.bind(pulledBuffer, std::size_t(rigidStart[i]), std::size_t(rigidStart[i + 1]));
            std::size_t mine = 0;
            for (int k : ropesByIsland.of(i)) mine += ropes[std::size_t(steppedRopes[std::size_t(k)])].bends.size();
            rows.ropeEnds.bind(ropeEndBuffer, ends, ends + mine);
            rows.ropeBlocks.bind(ropeBlockBuffer, ends, ends + mine);
            ends += mine;
            const std::size_t n = ropesByIsland.of(i).size();
            rows.ropeS.bind(ropeSBuffer, couplings, couplings + n * n);
            couplings += n * n;
            rows.ropeParts.bind(ropePartBuffer, parts, parts + n + 1);
            parts += n + 1;
            rows.rigidRows = 0;
        }
    }

    // A contact the world kept that the flood reached joins the solve, warm with its own impulses: one on a moving
    // group's body.
    void World::Impl::takeKept() {
        pending.clear();
        if (!kept.empty() && !steppedGroups.empty()) {
            indexKept();
            for (int g : steppedGroups) {
                if (!moves(groups[std::size_t(g)])) continue;
                for (std::uint32_t m : membersOf(g))
                    if (std::size_t(m) + 1 < keptStart.size())
                        for (int e = keptStart[m]; e < keptStart[m + 1]; ++e) pending.push_back(keptAt[std::size_t(e)]);
            }
            std::sort(pending.begin(), pending.end());
            pending.erase(std::unique(pending.begin(), pending.end()), pending.end());
        }
        for (int i : pending) {
            contacts.push_back(kept[std::size_t(i)]);
            contacts.back().fromKept = true;
        }
        dropKept();
    }

    // Once the step is done: a contact whose ends are all asleep or static now stays in the world, with its impulses,
    // until one of them wakes or the host hands the pair again. The host need only hand pairs with an awake end.
    void World::Impl::keepResting() {
        const auto resting = [&](const BodySlot &s) {
            const Group &g = groups[std::size_t(s.group)];
            return s.asleep || (g.isStatic && !g.kinematic);
        };
        for (const ContactData &c : contacts) {
            const BodySlot *a = body(c.in.a), *b = body(c.in.b);
            if (!a || !b || !resting(*a) || !resting(*b)) continue;
            if (groups[std::size_t(a->group)].isStatic && groups[std::size_t(b->group)].isStatic) continue;
            newlyKept.push_back(c);
        }
        if (newlyKept.empty()) return;
        const auto keyOf = [](const ContactData &c) { return ContactKey{c.in.a, c.in.b, c.in.feature}; };
        const auto before = [&](const ContactData &x, const ContactData &y) { return keyOf(x) < keyOf(y); };
        std::sort(newlyKept.begin(), newlyKept.end(), before);
        keptScratch.clear();
        std::merge(kept.begin(), kept.end(), newlyKept.begin(), newlyKept.end(), std::back_inserter(keptScratch),
                   before);
        // A key twice: the later answer stands.
        std::size_t k = 0;
        for (std::size_t i = 0; i < keptScratch.size(); ++i) {
            if (k > 0 && keyOf(keptScratch[k - 1]) == keyOf(keptScratch[i])) {
                keptScratch[k - 1] = keptScratch[i];
                continue;
            }
            if (k != i) keptScratch[k] = keptScratch[i];
            ++k;
        }
        keptScratch.resize(k);
        kept.swap(keptScratch);
        keptIndexed = false;
        newlyKept.clear();
    }

    // An impulse over the sub-step it was solved in: a machine island's, or a rigid island's at its own count. One the
    // world keeps between sleepers was solved in the island its ends were last stepped in.
    void World::Impl::gatherPushes() {
        pushes.clear();
        pushesFresh = true;
        if (!(stepDt > 0.0)) return;
        const double hMachine = stepDt / std::max(1, settings.substeps);
        const double hRigid = settings.rigidSubsteps > 0 ? stepDt / settings.rigidSubsteps : hMachine;
        const auto push = [&](const ContactData &c, bool machine) {
            const double inv = 1.0 / (machine ? hMachine : hRigid);
            const Vec3 &n = c.in.normal;
            Vec3 t1, t2;
            contactBasis(n, t1, t2);
            pushes.push_back({c.in.a, c.in.b, c.in.point, inv * (c.ln * n + c.lt1 * t1 + c.lt2 * t2),
                              inv * (c.lr1 * t1 + c.lr2 * t2 + c.ls * n)});
        };
        const auto onMachine = [&](const ContactData &c) {
            for (BodyId id : {c.in.a, c.in.b})
                if (const BodySlot *b = body(id); b && b->group >= 0 && groups[std::size_t(b->group)].machine >= 0)
                    return true;
            return false;
        };
        // One whose ends all came to rest this step is in the world's keeping already.
        const auto resting = [&](BodyId id) {
            const BodySlot *b = body(id);
            if (!b || b->group < 0) return true;
            const Group &g = groups[std::size_t(b->group)];
            return b->asleep || (g.isStatic && !g.kinematic);
        };
        for (const ContactData &c : contacts) {
            if (resting(c.in.a) && resting(c.in.b)) continue;
            const bool known = c.island >= 0 && std::size_t(c.island) < machineIsland.size();
            push(c, known ? machineIsland[std::size_t(c.island)] != 0 : onMachine(c));
        }
        for (const ContactData &c : kept) push(c, onMachine(c));
    }

    // The warm start for the next step. Only this step's contacts are kept, so the cache can't grow.
    void World::Impl::storeContacts() {
        warm.clear();
        for (const ContactData &c : contacts)
            warm.push_back({{c.in.a, c.in.b, c.in.feature}, c.ln, c.lt1, c.lt2, c.lr1, c.lr2, c.ls});
        std::sort(warm.begin(), warm.end());
    }

    namespace {

        void apply(World::Impl &I, const ContactPrep &p, const ContactData &c, double ln, double lt1, double lt2);

        // Angular impulses about t1, t2 (rolling) and n (spin) on both ends.
        void applyTurn(World::Impl &I, const ContactPrep &p, double l1, double l2, double ls) {
            Group &a = I.groups[std::size_t(p.a)], &b = I.groups[std::size_t(p.b)];
            if (p.writeA) a.w -= l1 * p.imAr1 + l2 * p.imAr2 + ls * p.imAs;
            if (p.writeB) b.w += l1 * p.imBr1 + l2 * p.imBr2 + ls * p.imBs;
            const double l[6] = {0.0, 0.0, 0.0, l1, l2, ls};
            machineImpulse(I, p, false, 6, l);
        }

        // ωB - ωA about t1, t2 and n.
        Vec3 turnVelocity(World::Impl &I, const ContactPrep &p, const ContactData &c) {
            const Group &a = I.groups[std::size_t(p.a)], &b = I.groups[std::size_t(p.b)];
            Vec3 w{};
            if (machineOf(b) < 0) w += b.w;
            if (machineOf(a) < 0) w -= a.w;
            double m[6] = {};
            machineVelocity(I, p, false, 6, m);
            return {dot(w, p.t1) + m[3], dot(w, p.t2) + m[4], dot(w, c.n) + m[5]};
        }

    } // namespace

    // The poses have moved since the host detected: the depth is re-derived, not re-detected. Each end moves with its
    // body, turning to first order, and the normal holds, so a rolling contact stays on the ground.
    // An end that isn't stepped hasn't moved since the host looked.
    double World::Impl::contactDepth(const ContactData &c) const {
        const Group &a = groups[std::size_t(c.ga)], &b = groups[std::size_t(c.gb)];
        const auto shift = [](const Group &g, const Vec3 &r) {
            return moves(g) || g.kinematic ? g.c - g.c0 + cross(g.turned, r) : Vec3{};
        };
        if (c.grip.belt < 0) return c.depth0 - dot(shift(b, c.rB) - shift(a, c.rA), c.n);
        // A guide spinning under its belt doesn't carry the belt round with it.
        const Group &carrier = groups[std::size_t(carrierGroup(belts[std::size_t(c.grip.belt)]))];
        const Vec3 turned = moves(carrier) || carrier.kinematic ? cross(carrier.turned, c.rB - c.grip.axle) : Vec3{};
        return c.depth0 - dot(shift(b, c.grip.axle) + turned - shift(a, c.rA), c.n);
    }

    void World::Impl::updateTurned(std::size_t island) {
        for (int gi : passGroups[pass].of(island)) {
            Group &g = groups[std::size_t(gi)];
            g.turned = rotationVectorOf(g.q * conjugate(g.q0));
        }
    }

    void World::Impl::prepareContacts(std::size_t island) {
        Slice<ContactPrep> &prep = islandRows[island].prep;
        prep.clear();
        eachMachineOf(island, [](MachineData &md) {
            for (const LinkResponse &R : md.responses) md.response[std::size_t(R.link)] = -1;
            md.responses.clear();
            md.responseArena.clear();
            md.arena.clear();
            md.runs[0] = md.runs[1] = LinkRun{};
        });
        prepareResponses(*this, island);
        const SoftParams soft = SoftParams::fromHertz(kContactHertz, kContactDamping, h);

        // A row's own terms read nothing a warm start changes: with track grips or links' responses to work through (a
        // solve through the whole machine each) and workers to share them, every contact's are worked out first, side
        // by side, each in its own slot of prep and of the response arena; then, in the contacts' order, the gaps no
        // one is closing are dropped, the rest warm started and closed up. Either way, exactly as one sweep through
        // would.
        const int first = contactStart[island], last = contactStart[island + 1];
        const auto candidate = [&](const ContactData &c) { return c.machine < 0; };
        // A belt's grip rows go in its guide's machine's arena.
        const auto gripRoom = [&](const ContactData &c) -> std::size_t {
            const std::size_t columns = gripColumns(*this, c);
            if (columns == 0) return 0;
            std::vector<double> &arena = machines[std::size_t(groups[std::size_t(c.gb)].machine)].responseArena;
            const std::size_t at = arena.size();
            arena.resize(at + columns, 0.0);
            return at;
        };
        const auto terms = [&](std::size_t ci, ContactPrep &p, std::size_t dense) {
            ContactData &c = contacts[ci];
            const Group &a = groups[std::size_t(c.ga)], &b = groups[std::size_t(c.gb)];
            p.contact = int(ci);
            p.a = c.ga;
            p.b = c.gb;

            // A machine end's mass is its whole linkage's, through W: its rigid terms are zero.
            const bool rigidA = moves(a) && machineOf(a) < 0, rigidB = moves(b) && machineOf(b) < 0;
            p.writeA = rigidA;
            p.writeB = rigidB;
            if (!rigidA && !rigidB && machineOf(a) < 0 && machineOf(b) < 0) return;
            p.imA = rigidA ? a.invMass : 0.0;
            p.imB = rigidB ? b.invMass : 0.0;
            p.invIwA = rigidA ? a.invInertiaWorld() : Mat3{};
            p.invIwB = rigidB ? b.invInertiaWorld() : Mat3{};

            // The lever arms hold for the step: a contact stays under a body that moves across it.
            p.r1 = c.rA;
            p.r2 = c.rB;
            contactBasis(c.n, p.t1, p.t2);
            p.r1cn = cross(p.r1, c.n);
            p.r2cn = cross(p.r2, c.n);
            p.r1ct1 = cross(p.r1, p.t1);
            p.r1ct2 = cross(p.r1, p.t2);
            p.r2ct1 = cross(p.r2, p.t1);
            p.r2ct2 = cross(p.r2, p.t2);
            p.imR1cn = p.invIwA * p.r1cn;
            p.imR2cn = p.invIwB * p.r2cn;
            p.imR1ct1 = p.invIwA * p.r1ct1;
            p.imR2ct1 = p.invIwB * p.r2ct1;
            p.imR1ct2 = p.invIwA * p.r1ct2;
            p.imR2ct2 = p.invIwB * p.r2ct2;
            p.kn = p.imA + p.imB + dot(p.r1cn, p.imR1cn) + dot(p.r2cn, p.imR2cn);
            p.kt1 = p.imA + p.imB + dot(p.r1ct1, p.imR1ct1) + dot(p.r2ct1, p.imR2ct1);
            p.kt2 = p.imA + p.imB + dot(p.r1ct2, p.imR1ct2) + dot(p.r2ct2, p.imR2ct2);
            p.kt12 = dot(p.r1ct1, p.imR1ct2) + dot(p.r2ct1, p.imR2ct2);
            p.turns = c.grip.belt < 0 && (c.in.rolling > 0.0 || c.in.spinning > 0.0);
            if (p.turns) {
                p.imAr1 = p.invIwA * p.t1;
                p.imAr2 = p.invIwA * p.t2;
                p.imAs = p.invIwA * c.n;
                p.imBr1 = p.invIwB * p.t1;
                p.imBr2 = p.invIwB * p.t2;
                p.imBs = p.invIwB * c.n;
                p.kr1 = dot(p.t1, p.imAr1 + p.imBr1);
                p.kr2 = dot(p.t2, p.imAr2 + p.imBr2);
                p.ks = dot(c.n, p.imAs + p.imBs);
            }
            addMachineSides(*this, p, c, dense);
        };
        // A gap is speculative: a rigid row that lets the pair close it within the sub-step and no faster, so a fast
        // body stops on a surface instead of passing through it. One the pair isn't closing fast enough to reach this
        // sub-step, with room to spare, could only solve to zero: the next sub-step looks again.
        const auto unreached = [&](const ContactData &c) {
            const RowKind kind = rowKind(c.in, c.depth);
            if (!kind.gap || c.lnMax > 0.0) return false;
            const Group &a = groups[std::size_t(c.ga)], &b = groups[std::size_t(c.gb)];
            const Vec3 va = a.v + cross(a.w, c.rA), vb = b.v + cross(b.w, c.rB);
            return -dot(vb - va, c.n) * h * kGapReach < -kind.excess;
        };
        const auto warmStart = [&](ContactPrep &p, ContactData &c) {
            Group &a = groups[std::size_t(c.ga)], &b = groups[std::size_t(c.gb)];
            if (p.writeA) a.pv = a.pw = Vec3{};
            if (p.writeB) b.pv = b.pw = Vec3{};
            if (!p.writeA && !p.writeB && machineOf(a) < 0 && machineOf(b) < 0) return false;
            // Neither end can move along the normal, so the contact can do nothing, and its rows would divide by zero.
            if (!(p.kn > 0.0)) return false;
            apply(*this, p, c, c.ln, c.lt1, c.lt2);
            if (p.turns) applyTurn(*this, p, c.lr1, c.lr2, c.ls);
            const RowKind kind = rowKind(c.in, c.depth);
            const RowTargets targets = rowTargets(kind, c.in, c.depth, h, p.kn, soft);
            p.spring = kind.spring;
            p.soft = targets.soft;
            p.vtarget = targets.vtarget;
            p.posBias = targets.posBias;
            return true;
        };

        const std::size_t fresh = freshResponses.size() / 2;
        std::size_t grips = 0;
        if (shareInside())
            for (int ci = first; ci < last; ++ci)
                grips += candidate(contacts[std::size_t(ci)]) && gripColumns(*this, contacts[std::size_t(ci)]) > 0;
        // Responses alone are worth a share of the workers only many at once: a light machine's few cost less than the
        // wake.
        if (grips < 4 && fresh < 16) {
            for (std::size_t k = 0; k < fresh; ++k) workOutFresh(*this, k);
            for (std::size_t ci = std::size_t(first); ci < std::size_t(last); ++ci) {
                ContactData &c = contacts[ci];
                if (!candidate(c)) continue;
                c.depth = contactDepth(c);
                if (unreached(c)) continue;
                ContactPrep p;
                terms(ci, p, gripRoom(c));
                if (warmStart(p, c)) prep.push_back(p);
            }
        } else {
            // A contact with an end on a machine link reads that link's response: its terms wait for the responses,
            // which are worked out beside the others'.
            const auto readsResponse = [&](const ContactData &c) {
                const Group &a = groups[std::size_t(c.ga)], &b = groups[std::size_t(c.gb)];
                if (machineOf(a) >= 0) return true;
                const bool grip = c.grip.belt >= 0 && machineOf(a) != b.machine;
                return machineOf(b) >= 0 && !grip;
            };
            prepContact.clear();
            prepDense.clear();
            prepNow.clear();
            prepLater.clear();
            for (std::size_t ci = std::size_t(first); ci < std::size_t(last); ++ci) {
                if (!candidate(contacts[ci])) continue;
                (readsResponse(contacts[ci]) ? prepLater : prepNow).push_back(int(prepContact.size()));
                prepContact.push_back(int(ci));
                prepDense.push_back(gripRoom(contacts[ci]));
            }
            const std::size_t count = prepContact.size(), now = prepNow.size();
            prep.resize(count);
            const auto prepare = [&](std::size_t k) {
                ContactData &c = contacts[std::size_t(prepContact[k])];
                c.depth = contactDepth(c);
                terms(std::size_t(prepContact[k]), prep[k], prepDense[k]);
            };
            constexpr std::size_t kBlock = 8;
            parallel(fresh + (now + kBlock - 1) / kBlock, [&](std::size_t task) {
                if (task < fresh) {
                    workOutFresh(*this, task);
                    return;
                }
                const std::size_t block = task - fresh;
                for (std::size_t k = block * kBlock, e = std::min(now, k + kBlock); k < e; ++k)
                    prepare(std::size_t(prepNow[k]));
            });
            for (int k : prepLater) prepare(std::size_t(k));
            std::size_t swept = 0;
            for (std::size_t k = 0; k < count; ++k) {
                ContactPrep &p = prep[k];
                ContactData &c = contacts[std::size_t(prepContact[k])];
                if (unreached(c) || !warmStart(p, c)) continue;
                if (swept != k) prep[swept] = p;
                ++swept;
            }
            prep.resize(swept);
        }
        flushRuns(*this, false, machineOrder.data() + machineStart[island],
                  machineStart[island + 1] - machineStart[island]);
    }

    namespace {

        struct RowVelocity {
            double n = 0.0, t1 = 0.0, t2 = 0.0;
        };

        // The relative velocity vB - vA at the contact: a rigid end from its group, a machine end from qdot (or its
        // pseudo-velocity, in the position pass) through its rows.
        RowVelocity rowVelocity(World::Impl &I, const ContactPrep &p, const ContactData &c, bool pseudo) {
            const Group &a = I.groups[std::size_t(p.a)], &b = I.groups[std::size_t(p.b)];
            Vec3 vrel{};
            if (machineOf(b) < 0) vrel += pseudo ? b.pv + cross(b.pw, p.r2) : b.v + cross(b.w, p.r2);
            if (machineOf(a) < 0) vrel -= pseudo ? a.pv + cross(a.pw, p.r1) : a.v + cross(a.w, p.r1);
            double m[3] = {};
            machineVelocity(I, p, pseudo, pseudo ? 1 : 3, m);
            return {dot(vrel, c.n) + m[0], dot(vrel, p.t1) + m[1], dot(vrel, p.t2) + m[2]};
        }

        void apply(World::Impl &I, const ContactPrep &p, const ContactData &c, double ln, double lt1, double lt2) {
            Group &a = I.groups[std::size_t(p.a)], &b = I.groups[std::size_t(p.b)];
            const Vec3 Pt = lt1 * p.t1 + lt2 * p.t2;
            if (p.writeA) {
                a.v -= p.imA * ln * c.n;
                a.w -= ln * p.imR1cn;
                a.v -= p.imA * Pt;
                a.w -= lt1 * p.imR1ct1 + lt2 * p.imR1ct2;
            }
            if (p.writeB) {
                b.v += p.imB * ln * c.n;
                b.w += ln * p.imR2cn;
                b.v += p.imB * Pt;
                b.w += lt1 * p.imR2ct1 + lt2 * p.imR2ct2;
            }
            const double l[3] = {ln, lt1, lt2};
            machineImpulse(I, p, false, 3, l);
        }

        // The friction pair's new accumulated impulse, clamped to the cone. With a machine end the 2×2 block is solved
        // exactly: a wheel's mobility lies along its rolling direction, and a row-by-row step diverges on it.
        void frictionStep(const ContactPrep &p, const RowVelocity &v, double maxT, double &lt1, double &lt2) {
            // A direction neither end can move along takes no impulse: a hinge's axis on a face square to it.
            double d1 = p.kt1 > 0.0 ? -v.t1 / p.kt1 : 0.0, d2 = p.kt2 > 0.0 ? -v.t2 / p.kt2 : 0.0;
            if (p.ns > 0 || p.denseMachine >= 0) {
                const double a = p.kt1, b = p.kt12, d = p.kt2;
                const double det = a * d - b * b;
                if (det > 1e-12 * a * d) {
                    d1 = -(d * v.t1 - b * v.t2) / det;
                    d2 = -(a * v.t2 - b * v.t1) / det;
                }
            }
            lt1 += d1;
            lt2 += d2;
            // Outside the cone, back onto its rim; not a number at all, nothing.
            const double len = std::sqrt(lt1 * lt1 + lt2 * lt2);
            if (!(len <= maxT)) {
                const double s = std::isfinite(len) && len > 0.0 ? maxT / len : 0.0;
                lt1 *= s;
                lt2 *= s;
            }
        }

        // One pass over a contact: soft when biased, the pure non-penetration row when relaxing.
        // Rolling and spin, resisted by up to their lever arm times the normal force, once the linear rows are done.
        void turnStep(World::Impl &I, const ContactPrep &p, ContactData &c, double ln) {
            const Vec3 w = turnVelocity(I, p, c);
            double l1 = p.kr1 > 0.0 ? c.lr1 - w.x / p.kr1 : 0.0, l2 = p.kr2 > 0.0 ? c.lr2 - w.y / p.kr2 : 0.0;
            const double maxR = c.in.rolling * ln, len = std::sqrt(l1 * l1 + l2 * l2);
            if (!(len <= maxR)) {
                const bool onRim = std::isfinite(len) && len > 0.0;
                l1 = onRim ? l1 * maxR / len : 0.0;
                l2 = onRim ? l2 * maxR / len : 0.0;
            }
            const double maxS = c.in.spinning * ln;
            const double ls = p.ks > 0.0 ? std::clamp(c.ls - w.z / p.ks, -maxS, maxS) : 0.0;
            applyTurn(I, p, l1 - c.lr1, l2 - c.lr2, ls - c.ls);
            c.lr1 = l1;
            c.lr2 = l2;
            c.ls = ls;
        }

        void sweepContact(World::Impl &I, ContactPrep &p, bool relax) {
            ContactData &c = I.contacts[std::size_t(p.contact)];
            const RowVelocity v = rowVelocity(I, p, c, false);
            const double lnn = relax ? relaxedPush(c.ln, v.n, p.vtarget, p.kn, p.spring)
                                     : std::max(0.0, c.ln + p.soft.massCoeff * (p.vtarget - v.n) / p.kn -
                                                         p.soft.impulseCoeff * (c.ln - p.refLn));
            double lt1 = c.lt1, lt2 = c.lt2;
            frictionStep(p, v, c.in.friction * lnn, lt1, lt2);
            const double dn = lnn - c.ln, d1 = lt1 - c.lt1, d2 = lt2 - c.lt2;
            c.ln = lnn;
            c.lnMax = std::max(c.lnMax, lnn);
            c.lt1 = lt1;
            c.lt2 = lt2;
            apply(I, p, c, dn, d1, d2);
            if (p.turns) turnStep(I, p, c, lnn);
        }

        // An island's machines' capped drives and limits.
        void sweepBounded(World::Impl &I, const int *machines, int count) {
            for (int k = 0; k < count; ++k) {
                MachineData &md = I.machines[std::size_t(machines[k])];
                if (md.m.boundedRows()) md.m.sweepBounded();
            }
        }

    } // namespace

    void World::Impl::prepareSprings(std::size_t island) {
        Slice<SpringPrep> &springs = islandRows[island].springs;
        springs.clear();
        for (int k : springsByIsland.of(island)) {
            const JointRef &r = looseSprings[std::size_t(k)];
            const JointDesc &d = joints[r.joint].desc;
            const Group &a = groups[std::size_t(r.A.group)], &b = groups[std::size_t(r.B.group)];
            const Vec3 pA = a.c + a.q * r.A.anchor, pB = b.c + b.q * r.B.anchor;
            const double len = length(pA - pB);
            if (!(len > 1e-9)) continue;

            SpringPrep sp;
            sp.a = r.A.group;
            sp.b = r.B.group;
            sp.n = (pA - pB) / len;
            sp.r1 = pA - a.c;
            sp.r2 = pB - b.c;
            const bool rigidA = moves(a) && machineOf(a) < 0, rigidB = moves(b) && machineOf(b) < 0;
            sp.imA = rigidA ? a.invMass : 0.0;
            sp.imB = rigidB ? b.invMass : 0.0;
            sp.imR1n = (rigidA ? a.invInertiaWorld() : Mat3{}) * cross(sp.r1, sp.n);
            sp.imR2n = (rigidB ? b.invInertiaWorld() : Mat3{}) * cross(sp.r2, sp.n);
            sp.k = sp.imA + sp.imB + dot(cross(sp.r1, sp.n), sp.imR1n) + dot(cross(sp.r2, sp.n), sp.imR2n);
            sp.writeA = rigidA;
            sp.writeB = rigidB;

            if (!moves(a) && !moves(b)) continue;
            for (int mi : {machineOf(a), machineOf(b)}) {
                if (mi < 0 || (sp.nb == 1 && sp.blocks[0].machine == mi)) continue;
                MachineData &md = machines[std::size_t(mi)];
                Machine &m = md.m;
                const int n = m.dofs();
                ContactBlock blk{mi, md.arena.size(), n};
                md.arena.resize(blk.off + 2 * std::size_t(n), 0.0);
                double *g = md.arena.data() + blk.off, *w = g + n;
                if (machineOf(a) == mi) m.art.addPointRow(a.link, pA, sp.n, 1.0, g);
                if (machineOf(b) == mi) m.art.addPointRow(b.link, pB, sp.n, -1.0, g);
                const double unheld = m.mobility(g, w);
                sp.k += std::max(dot(g, w, std::size_t(n)), kLockedMobility * unheld);
                sp.blocks[sp.nb++] = blk;
            }
            springRow(sp.k, d.hertz, d.damping, len - d.restLength, h, sp.gamma, sp.target);
            // Neither end can move along it: between two machines anchored on their hinge axes, say. It can do
            // nothing, and its row would be 0/0.
            if (!(sp.k + sp.gamma > 0.0)) continue;
            springs.push_back(sp);
        }
    }

    namespace {

        void sweepSpring(World::Impl &I, SpringPrep &sp) {
            Group &a = I.groups[std::size_t(sp.a)], &b = I.groups[std::size_t(sp.b)];
            double v = 0.0;
            if (machineOf(a) < 0) v += dot(a.v + cross(a.w, sp.r1), sp.n);
            if (machineOf(b) < 0) v -= dot(b.v + cross(b.w, sp.r2), sp.n);
            for (int k = 0; k < sp.nb; ++k) {
                const ContactBlock &blk = sp.blocks[k];
                const MachineData &md = I.machines[std::size_t(blk.machine)];
                v += dot(md.arena.data() + blk.off, md.m.art.qdot.data(), std::size_t(blk.n));
            }
            const double dl = (sp.target - v - sp.gamma * sp.lambda) / (sp.k + sp.gamma);
            sp.lambda += dl;
            if (sp.writeA) {
                a.v += sp.imA * dl * sp.n;
                a.w += dl * sp.imR1n;
            }
            if (sp.writeB) {
                b.v -= sp.imB * dl * sp.n;
                b.w -= dl * sp.imR2n;
            }
            for (int k = 0; k < sp.nb; ++k) {
                MachineData &md = I.machines[std::size_t(sp.blocks[k].machine)];
                md.m.applyContact(md.arena.data() + sp.blocks[k].off + std::size_t(sp.blocks[k].n), dl);
            }
        }

    } // namespace

    // The biased sweeps. The proximal anchor is re-taken each outer pass, so the impulse bleed cancels at the fixed
    // point. A machine's capped drives and limits are swept in the same loop as the contacts that load them.
    void World::Impl::solveContacts(std::size_t island) {
        // A rigid island's rows are its lean ones.
        if (!machineIsland[island]) {
            solveRigidIsland(int(island));
            rigidVelocitiesOut(island);
            return;
        }
        IslandRows &rows = islandRows[island];
        const int *island_machines = machineOrder.data() + machineStart[island];
        const int machineCount = machineStart[island + 1] - machineStart[island];
        const int iterations = std::max(1, settings.contactIterations);
        const int outer = std::min(kProximalOuter, iterations);
        const int inner = std::max(1, iterations / outer);
        for (int o = 0; o < outer; ++o) {
            for (ContactPrep &p : rows.prep)
                if (!p.spring) p.refLn = contacts[std::size_t(p.contact)].ln;
            for (int k = 0; k < inner; ++k) {
                for (SpringPrep &sp : rows.springs) sweepSpring(*this, sp);
                sweepRopes(rows, false);
                if (!rows.grabs.empty()) sweepGrabs(rows);
                for (ContactPrep &p : rows.prep) sweepContact(*this, p, false);
                flushRuns(*this, false, island_machines, machineCount);
                sweepBounded(*this, island_machines, machineCount);
            }
        }
    }

    // After the integration, and nothing is integrated from it: drains the separating velocity the bias added, and
    // leaves impulses the next warm start can trust.
    void World::Impl::relaxContacts(std::size_t island) {
        // A rigid island's rows are its lean ones.
        if (!machineIsland[island]) {
            relaxRigidIsland(int(island));
            rigidVelocitiesOut(island);
            return;
        }
        // A gap keeps what is left of it after the integration; anything touching is held to no approach at all.
        IslandRows &rows = islandRows[island];
        for (ContactPrep &p : rows.prep) {
            const ContactData &c = contacts[std::size_t(p.contact)];
            p.vtarget = std::min(0.0, contactDepth(c) - sinkReach(c.in)) / h;
        }
        const int *island_machines = machineOrder.data() + machineStart[island];
        const int machineCount = machineStart[island + 1] - machineStart[island];
        for (int k = 0; k < kRelaxIterations; ++k) {
            for (ContactPrep &p : rows.prep) sweepContact(*this, p, true);
            flushRuns(*this, false, island_machines, machineCount);
            sweepBounded(*this, island_machines, machineCount);
        }
    }

    void World::Impl::solveContactPositions(std::size_t island) {
        // A rigid island's rows are its lean ones.
        if (!machineIsland[island]) {
            rigidPositions(int(island));
            rigidPositionsOut(island);
            return;
        }
        IslandRows &rows = islandRows[island];
        const int *island_machines = machineOrder.data() + machineStart[island];
        const int machineCount = machineStart[island + 1] - machineStart[island];
        for (int k = 0; k < kPositionIterations; ++k) {
            // The ropes read their machines' pseudo-velocity directly: what the contacts pushed into it first.
            if (!rows.ropes.empty()) {
                flushRuns(*this, true, island_machines, machineCount);
                sweepRopes(rows, true);
            }
            for (ContactPrep &p : rows.prep) {
                if (p.posBias == 0.0) continue;
                const ContactData &c = contacts[std::size_t(p.contact)];
                const double dl = (p.posBias - rowVelocity(*this, p, c, true).n) / p.kn;
                const double nl = std::max(0.0, p.pseudo + dl); // push only, like the velocity row
                const double app = nl - p.pseudo;
                p.pseudo = nl;
                Group &a = groups[std::size_t(p.a)], &b = groups[std::size_t(p.b)];
                if (p.writeA) {
                    a.pv -= p.imA * app * c.n;
                    a.pw -= app * p.imR1cn;
                }
                if (p.writeB) {
                    b.pv += p.imB * app * c.n;
                    b.pw += app * p.imR2cn;
                }
                machineImpulse(*this, p, true, 1, &app);
            }
        }
        flushRuns(*this, true, island_machines, machineCount);
    }

    // Once per step, after every sub-step: a bounce is a property of the impact, solved against the speed the pair
    // actually met at.
    void World::Impl::restitution() {
        const std::size_t L = std::size_t(islands);
        for (int k = 0; k < kRestitutionIterations; ++k)
            for (std::size_t island = 0; island < L; ++island)
                for (ContactPrep &p : islandRows[island].prep) {
                    ContactData &c = contacts[std::size_t(p.contact)];
                    if (c.in.restitution <= 0.0 || compliant(c.in) || c.vnImpact > -kRestitutionMinSpeed ||
                        c.lnMax <= 0.0)
                        continue;
                    const double vn = rowVelocity(*this, p, c, false).n;
                    const double lnn = std::max(0.0, c.ln + (-c.in.restitution * c.vnImpact - vn) / p.kn);
                    const double dn = lnn - c.ln;
                    c.ln = lnn;
                    apply(*this, p, c, dn, 0.0, 0.0);
                }
        flushRuns(*this, false);
        for (int k = 0; k < kRestitutionIterations; ++k)
            for (MachineData &md : machines)
                for (int ci : md.contacts) {
                    const ContactData &c = contacts[std::size_t(ci)];
                    if (c.row < 0 || c.in.restitution <= 0.0 || c.vnImpact > -kRestitutionMinSpeed || c.lnMax <= 0.0)
                        continue;
                    md.m.pushRow(c.row, -c.in.restitution * c.vnImpact);
                }
        rigidRestitution();
        endRigidRows();
    }

} // namespace hf
