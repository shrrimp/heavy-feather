#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

#include "math/Dense.hpp"
#include "world/Checks.hpp"
#include "world/Routes.hpp"
#include "world/WorldImpl.hpp"

// Ropes: one row each, on the rope's slack, s = L - span >= 0, where L is what is paid out and span its length along
// the route as it lies. It only ever pulls, and it pulls every point of its route toward its neighbours at once: a
// sheave feels both strands that run round it, and the tension is the same all along the rope. Nothing in it grows
// with the rope's length.
//
// A rope never joins two machines into one. When every moving point of it is on one machine it is a row of that
// machine's solve, held exactly with the joints (MachineRows.cpp). Otherwise it is swept with the contacts, as a loose
// spring is, and the ropes of an island that move the same things are solved together and exactly, so four slings on a
// light hook share a heavy load whatever the masses; a rope moving nothing another one moves is a row of its own. A
// stretched rope is pulled back in the position pass; one with a spring is soft instead.
namespace hf {

    namespace {

        constexpr double kInf = std::numeric_limits<double>::infinity();
        constexpr double kPi = std::numbers::pi;
        constexpr double kRopeBeta = 0.8;      // fraction of a stretch corrected per sub-step, as a joint's error
        constexpr double kMaxPosBias = 1000.0; // m/s: a pose-only ceiling, it never becomes momentum
        constexpr double kRelEps = 1e-9;       // a rigid rope's compliance relative to its own mobility

        bool usable(const RopeDesc &d) {
            return nonNegative(d.length) && nonNegative(d.stiffness, true) && d.stiffness > 0.0 &&
                   nonNegative(d.damping) && nonNegative(d.strength, true) && nonNegative(d.speed) &&
                   nonNegative(d.maxForce, true) && nonNegative(d.brakeForce, true) && nonNegative(d.minLength) &&
                   nonNegative(d.maxLength, true) && d.minLength <= d.maxLength && d.spool <= RopeSpool::Both;
        }

        bool usable(const RopePoint &p) {
            return finite(p.position) && finite(p.axis) && nonNegative(p.radius) &&
                   (p.radius == 0.0 || length(p.axis) > 1e-9) && p.side >= -1 && p.side <= 1 &&
                   std::isfinite(p.slideMin) && std::isfinite(p.slideMax) && p.slideMin <= p.slideMax;
        }

        int spools(const RopeDesc &d) {
            switch (d.spool) {
                case RopeSpool::None: return 0;
                case RopeSpool::Both: return 2;
                default: return 1;
            }
        }

        double withinSpools(const RopeDesc &d, double length) {
            return spools(d) ? std::clamp(length, d.minLength, d.maxLength) : length;
        }

        // A sheave left to choose its side goes round the way the route bends there; a drum at an end, anticlockwise.
        void settleSides(std::vector<RopePoint> &route, const std::vector<RopeBendState> &bends) {
            const int count = int(route.size());
            for (int k = 0; k < count; ++k) {
                RopePoint &rp = route[std::size_t(k)];
                if (!sheave(rp) || rp.side != 0) continue;
                rp.side = 1;
                if (k == 0 || k == count - 1) continue;
                const RopeBendState &a = bends[std::size_t(k - 1)], &b = bends[std::size_t(k)],
                                    &c = bends[std::size_t(k + 1)];
                if (dot(b.n, cross(b.p - a.p, c.p - b.p)) < 0.0) rp.side = -1;
            }
        }

    } // namespace

    // A cord's velocity row on its slack, the spools paying out at their rate: a rigid cord lets the slack close within
    // the sub-step and no further, a stretchy one is a spring on its stretch, as stiff as EA over its length.
    void slackRow(const Slack &s, double k, double h, double &gamma, double &target) {
        const double slack = s.length - s.span;
        if (std::isfinite(s.stiffness)) {
            const double ks = s.stiffness / std::max(s.length, kMinSpringLength);
            const double hertz = k > 0.0 ? std::sqrt(ks * k) / (2.0 * kPi) : 0.0;
            double stretched = 0.0;
            springRow(k, hertz, s.damping, std::min(slack, 0.0), h, gamma, stretched);
            target = (slack < 0.0 ? stretched : -slack / h) - s.lengthRate;
            return;
        }
        gamma = kRelEps * k;
        target = -std::max(slack, 0.0) / h - s.lengthRate;
    }

    void ropeSlackRow(const RopeSlot &r, double k, double h, double &gamma, double &target) {
        slackRow({.length = r.length,
                  .span = r.span,
                  .stiffness = r.desc.stiffness,
                  .damping = r.desc.damping,
                  .lengthRate = r.lengthRate},
                 k, h, gamma, target);
    }

    // The position pass's target for a rigid rope: a stretch pulled back a share at a time, a slack one free to close.
    // An overloaded spool is paying out, not stretching.
    double positionTarget(const RopeSlot &r, double h) {
        const double s = r.length - r.span;
        if (s >= 0.0) return -s / h;
        return r.slipping ? 0.0 : std::min(kRopeBeta * -s / h, kMaxPosBias);
    }

    namespace {

        // A rope end on a group or, on a rigid island's lean path, on its solver body.
        template <typename Moving>
        double endRate(const RopeEnd &end, const Moving &b, bool pseudo) {
            return pseudo ? dot(end.lin, b.pv) + dot(end.ang, b.pw) : dot(end.lin, b.v) + dot(end.ang, b.w);
        }

        template <typename Moving>
        void endPull(const RopeEnd &end, Moving &b, double dl, bool pseudo) {
            (pseudo ? b.pv : b.v) += dl * end.imLin;
            (pseudo ? b.pw : b.w) += dl * end.imAng;
        }

        double velocityOf(const World::Impl &I, const IslandRows &rows, const RopePrep &p, bool pseudo) {
            double v = 0.0;
            for (int e = p.endBegin; e < p.endBegin + p.endCount; ++e) {
                const RopeEnd &end = rows.ropeEnds[std::size_t(e)];
                if (end.slot >= 0) v += endRate(end, I.solverBodies[std::size_t(end.slot)], pseudo);
                else v += endRate(end, I.groups[std::size_t(end.group)], pseudo);
            }
            for (int k = p.blockBegin; k < p.blockBegin + p.blockCount; ++k) {
                const ContactBlock &blk = rows.ropeBlocks[std::size_t(k)];
                const MachineData &md = I.machines[std::size_t(blk.machine)];
                const Machine &m = md.m;
                v += dot(md.arena.data() + blk.off, pseudo ? m.pseudo().data() : m.art.qdot.data(), std::size_t(blk.n));
            }
            return v;
        }

        void applyRope(World::Impl &I, const IslandRows &rows, const RopePrep &p, double dl, bool pseudo) {
            if (dl == 0.0) return;
            for (int e = p.endBegin; e < p.endBegin + p.endCount; ++e) {
                const RopeEnd &end = rows.ropeEnds[std::size_t(e)];
                if (!end.write) continue;
                if (end.slot >= 0) endPull(end, I.solverBodies[std::size_t(end.slot)], dl, pseudo);
                else endPull(end, I.groups[std::size_t(end.group)], dl, pseudo);
            }
            for (int k = p.blockBegin; k < p.blockBegin + p.blockCount; ++k) {
                const ContactBlock &blk = rows.ropeBlocks[std::size_t(k)];
                MachineData &md = I.machines[std::size_t(blk.machine)];
                md.m.applyContact(md.arena.data() + blk.off + std::size_t(blk.n), dl, pseudo);
            }
        }

        // How an impulse on rope b moves rope a's row: through the groups and machines they share.
        double coupling(const World::Impl &I, const IslandRows &rows, const RopePrep &a, const RopePrep &b) {
            double s = 0.0;
            for (int i = a.endBegin; i < a.endBegin + a.endCount; ++i)
                for (int j = b.endBegin; j < b.endBegin + b.endCount; ++j) {
                    const RopeEnd &x = rows.ropeEnds[std::size_t(i)], &y = rows.ropeEnds[std::size_t(j)];
                    if (x.group == y.group && y.write) s += dot(x.lin, y.imLin) + dot(x.ang, y.imAng);
                }
            for (int i = a.blockBegin; i < a.blockBegin + a.blockCount; ++i)
                for (int j = b.blockBegin; j < b.blockBegin + b.blockCount; ++j) {
                    const ContactBlock &x = rows.ropeBlocks[std::size_t(i)], &y = rows.ropeBlocks[std::size_t(j)];
                    if (x.machine != y.machine) continue;
                    const std::vector<double> &arena = I.machines[std::size_t(x.machine)].arena;
                    s += dot(arena.data() + x.off, arena.data() + y.off + std::size_t(y.n), std::size_t(x.n));
                }
            return s;
        }

    } // namespace

    RopeSlot *World::Impl::rope(RopeId id) {
        if (id.index >= ropes.size()) return nullptr;
        RopeSlot &r = ropes[id.index];
        return r.alive && r.generation == id.generation ? &r : nullptr;
    }

    const RopeSlot *World::Impl::rope(RopeId id) const { return const_cast<Impl *>(this)->rope(id); }

    void World::Impl::wakeRope(const RopeSlot &r) {
        for (const RopePoint &p : r.route) wakeUp(body(p.body));
    }

    // A ROPE SLACK by more than what it runs between could take up in two steps pulls nothing, so it ties nothing:
    // not into one island, not into one sleep. Two machines parked on a slack tow rope sleep apart, and come together
    // again as it closes. Pulling, wound, new or rerouted, it is engaged.
    bool World::Impl::ropeEngaged(const RopeSlot &r) {
        constexpr double kSlack = 0.05; // m, besides the closing
        if (r.force > 0.0 || r.lever != 0.0 || !r.laid) return true;
        double closing = 0.0;
        for (const RopePoint &p : r.route) {
            const BodySlot *s = body(p.body);
            if (!s || s->group < 0) continue;
            const Group &g = groups[std::size_t(s->group)];
            closing += length(g.v) + length(g.w) * g.radius;
        }
        return r.length - r.span < kSlack + 2.0 * closing * stepDt;
    }

    // Once a step: which ropes are stepped, each one's points on their groups, and how it is solved. A rope with
    // nothing moving on it waits, keeping its tension; one inside one machine is that machine's; the rest are swept,
    // with a machine island's rows or a heap's lean ones (beginContacts).
    void World::Impl::beginRopes() {
        steppedRopes.clear();
        brokenRopes.clear();
        for (MachineData &md : machines) md.ropes.clear();
        for (std::size_t ri = 0; ri < ropes.size(); ++ri) {
            RopeSlot &r = ropes[ri];
            if (!r.alive) continue;
            r.machine = -2;
            r.row = -1;
            if (r.broken) continue;
            int machine = -2, island = -1;
            bool swept = false;
            for (std::size_t k = 0; k < r.route.size(); ++k) {
                const RopePoint &rp = r.route[k];
                RopeBendState &b = r.bends[k];
                const BodySlot *s = body(rp.body);
                if (s && s->teleported) r.placed = false; // a sheave's angle can't follow a jump
                b.group = s ? s->group : 0;
                b.local = s ? s->offset + s->rot * (rp.position - s->desc.centerOfMass) : rp.position;
                b.axis = s ? s->rot * rp.axis : rp.axis;
                const Group &g = groups[std::size_t(b.group)];
                if (!moves(g)) continue;
                if (island < 0) island = g.island;
                const int m = machineOf(g);
                if (m < 0) swept = true;
                else if (machine == -2) machine = m;
                else if (machine != m) swept = true;
            }
            if (island < 0) continue;
            if (!r.engaged) {
                r.force = 0.0;
                continue;
            }
            r.machine = r.held = swept ? -1 : machine;
            r.island = island;
            r.length0 = r.length;
            r.peak = 0.0;
            if (r.machine >= 0) machines[std::size_t(r.machine)].ropes.push_back(int(ri));

            // The spools: a rate within their stock, the motor's cap while they turn, the brake's while they don't.
            // Paid out to the end, the rope is tied to the drum.
            const RopeDesc &d = r.desc;
            r.lengthRate = 0.0;
            r.cap = kInf;
            if (spools(d)) {
                double rate = r.lever * d.speed * spools(d);
                if ((rate > 0.0 && r.length >= d.maxLength) || (rate < 0.0 && r.length <= d.minLength)) rate = 0.0;
                r.lengthRate = rate;
                if (rate < 0.0) r.cap = d.maxForce;
                else if (r.length >= d.maxLength) r.cap = kInf;
                else if (rate > 0.0) r.cap = d.maxForce;
                else r.cap = d.brakeForce;
            }
            steppedRopes.push_back(int(ri));
        }
    }

    // A rope as it lies, from its groups' poses. A spool that slipped has paid out what the load took.
    void World::Impl::layRope(RopeSlot &r) {
        for (RopeBendState &b : r.bends) {
            const Group &g = groups[std::size_t(b.group)];
            b.p = g.c + g.q * b.local;
            b.n = normalize(g.q * b.axis);
        }
        const bool first = !r.placed;
        if (first) settleSides(r.route, r.bends);
        r.span = laySpan(r.route, r.bends, first, false);
        r.placed = true;
        r.laid = true;
        if (r.slipping) r.length = withinSpools(r.desc, std::max(r.length, r.span));
    }

    // Each sub-step, before anything is solved: every stepped rope as it lies.
    void World::Impl::measureRopes(std::size_t island) {
        for (int k : ropesByIsland.of(island)) layRope(ropes[std::size_t(steppedRopes[std::size_t(k)])]);
    }

    // The span of a route with md's links where the line search tried them: the rest stay where they are.
    double World::Impl::spanIn(const std::vector<RopePoint> &route, const std::vector<RopeBendState> &bends,
                               bool closed, const MachineData &md) {
        // Machines with ropes or belts build their rows side by side: the bends are each thread's to move.
        thread_local std::vector<RopeBendState> moved;
        moved = bends;
        for (RopeBendState &b : moved) {
            const Group &g = groups[std::size_t(b.group)];
            const bool link = g.machine >= 0 && &machines[std::size_t(g.machine)] == &md;
            const Vec3 c = link ? md.m.art.links[std::size_t(g.link)].c : g.c;
            const Quat q = link ? md.m.art.links[std::size_t(g.link)].R : g.q;
            b.p = c + q * b.local;
            b.n = normalize(q * b.axis);
        }
        return laySpan(route, moved, false, closed);
    }

    // Each sub-step, after the springs: the rows of the island's ropes no one machine holds, warm from the last
    // sub-step's tension.
    void World::Impl::prepareRopes(std::size_t island) {
        IslandRows &rows = islandRows[island];
        Slice<RopePrep> &ropePreps = rows.ropes;
        Slice<RopeEnd> &ropeEnds = rows.ropeEnds;
        Slice<ContactBlock> &ropeBlocks = rows.ropeBlocks;
        ropePreps.clear();
        ropeEnds.clear();
        ropeBlocks.clear();
        const bool lean = !machineIsland[island];
        for (int at : ropesByIsland.of(island)) {
            const int ri = steppedRopes[std::size_t(at)];
            RopeSlot &r = ropes[std::size_t(ri)];
            if (r.machine != -1) continue;
            RopePrep p;
            p.rope = ri;
            p.endBegin = int(ropeEnds.size());
            p.blockBegin = int(ropeBlocks.size());
            for (const RopeBendState &b : r.bends) {
                if (!b.touching || b.dir == Vec3{}) continue;
                const Group &g = groups[std::size_t(b.group)];
                const int mi = machineOf(g);
                if (mi >= 0) {
                    ContactBlock *blk = nullptr;
                    for (int k = p.blockBegin; k < int(ropeBlocks.size()); ++k)
                        if (ropeBlocks[std::size_t(k)].machine == mi) blk = &ropeBlocks[std::size_t(k)];
                    MachineData &md = machines[std::size_t(mi)];
                    if (!blk) {
                        ropeBlocks.push_back({mi, md.arena.size(), md.m.dofs()});
                        blk = &ropeBlocks.back();
                        md.arena.resize(blk->off + 2 * std::size_t(blk->n), 0.0);
                    }
                    md.m.art.addPointRow(g.link, b.pull, b.dir, -1.0, md.arena.data() + blk->off);
                    continue;
                }
                // A group that doesn't move is only read: a kinematic one's motion counts, the ground's is nothing.
                if (!moves(g) && !g.kinematic) continue;
                RopeEnd *end = nullptr;
                for (int e = p.endBegin; e < int(ropeEnds.size()); ++e)
                    if (ropeEnds[std::size_t(e)].group == b.group) end = &ropeEnds[std::size_t(e)];
                if (!end) {
                    ropeEnds.push_back({});
                    end = &ropeEnds.back();
                    end->group = b.group;
                    end->slot = lean ? slotOfGroup[std::size_t(b.group)] : -1;
                    end->write = moves(g);
                }
                end->lin -= b.dir;
                end->ang -= cross(b.pull - g.c, b.dir);
            }
            p.endCount = int(ropeEnds.size()) - p.endBegin;
            p.blockCount = int(ropeBlocks.size()) - p.blockBegin;
            for (int e = p.endBegin; e < p.endBegin + p.endCount; ++e) {
                RopeEnd &end = ropeEnds[std::size_t(e)];
                if (!end.write) continue;
                // On the lean path, the masses its contacts were built with.
                if (end.slot >= 0) {
                    const SolverBody &sb = solverBodies[std::size_t(end.slot)];
                    end.imLin = sb.invMass * end.lin;
                    end.imAng = sb.invI * end.ang;
                } else {
                    const Group &g = groups[std::size_t(end.group)];
                    end.imLin = g.invMass * end.lin;
                    end.imAng = g.invInertiaWorld() * end.ang;
                }
                p.k += dot(end.lin, end.imLin) + dot(end.ang, end.imAng);
            }
            for (int b = p.blockBegin; b < p.blockBegin + p.blockCount; ++b) {
                const ContactBlock &blk = ropeBlocks[std::size_t(b)];
                MachineData &md = machines[std::size_t(blk.machine)];
                double *g = md.arena.data() + blk.off, *w = g + blk.n;
                const double unheld = md.m.mobility(g, w);
                p.k += std::max(dot(g, w, std::size_t(blk.n)), kLockedMobility * unheld);
            }
            ropeSlackRow(r, p.k, h, p.gamma, p.target);
            // Nothing on it can move along it: a rope between two anchored hinges' axles, say.
            if (!(p.k + p.gamma > 0.0)) {
                ropeEnds.resize(std::size_t(p.endBegin));
                ropeBlocks.resize(std::size_t(p.blockBegin));
                continue;
            }
            p.hi = r.cap * h;
            p.posTarget = positionTarget(r, h);
            p.lambda = std::clamp(r.force * h, 0.0, p.hi);
            applyRope(*this, rows, p, p.lambda, false);
            ropePreps.push_back(p);
        }

        // Ropes that move nothing in common are apart: each set coupled through what they move is solved alone, and a
        // rope on its own is one row. Ordered set by set, a set's couplings made once a sub-step.
        const std::size_t n = ropePreps.size();
        rows.ropeParts.clear();
        rows.ropeS.clear();
        if (n == 0) return;
        rows.ropeParts.push_back(0);
        if (n == 1) {
            rows.ropeParts.push_back(1);
            return;
        }
        rows.ropeParts.clear();
        SolveScratch &sc = scratch();
        sc.ropeShares.clear();
        for (std::size_t x = 0; x < n; ++x) {
            const RopePrep &p = ropePreps[x];
            for (int e = p.endBegin; e < p.endBegin + p.endCount; ++e)
                if (ropeEnds[std::size_t(e)].write) sc.ropeShares.push_back({ropeEnds[std::size_t(e)].group, int(x)});
            for (int k = p.blockBegin; k < p.blockBegin + p.blockCount; ++k)
                sc.ropeShares.push_back({-1 - ropeBlocks[std::size_t(k)].machine, int(x)});
        }
        std::sort(sc.ropeShares.begin(), sc.ropeShares.end());
        sc.ropeRoot.resize(n);
        for (std::size_t x = 0; x < n; ++x) sc.ropeRoot[x] = int(x);
        const auto root = [&](int x) {
            while (sc.ropeRoot[std::size_t(x)] != x) {
                sc.ropeRoot[std::size_t(x)] = sc.ropeRoot[std::size_t(sc.ropeRoot[std::size_t(x)])];
                x = sc.ropeRoot[std::size_t(x)];
            }
            return x;
        };
        for (std::size_t k = 1; k < sc.ropeShares.size(); ++k) {
            if (sc.ropeShares[k].first != sc.ropeShares[k - 1].first) continue;
            const int x = root(sc.ropeShares[k].second), y = root(sc.ropeShares[k - 1].second);
            sc.ropeRoot[std::size_t(std::max(x, y))] = std::min(x, y);
        }
        // Each set where its first rope was, in the order they came.
        sc.ropeShares.clear();
        for (std::size_t x = 0; x < n; ++x) sc.ropeShares.push_back({root(int(x)), int(x)});
        std::sort(sc.ropeShares.begin(), sc.ropeShares.end());
        sc.ropeSorted.assign(ropePreps.begin(), ropePreps.end());
        std::size_t cells = 0;
        for (std::size_t x = 0; x < n; ++x) {
            ropePreps[x] = sc.ropeSorted[std::size_t(sc.ropeShares[x].second)];
            if (x == 0 || sc.ropeShares[x].first != sc.ropeShares[x - 1].first) rows.ropeParts.push_back(int(x));
        }
        rows.ropeParts.push_back(int(n));
        for (std::size_t c = 0; c + 1 < rows.ropeParts.size(); ++c) {
            const std::size_t m = std::size_t(rows.ropeParts[c + 1] - rows.ropeParts[c]);
            if (m > 1) cells += m * m;
        }
        rows.ropeS.resize(cells);
        double *S = rows.ropeS.data();
        for (std::size_t c = 0; c + 1 < rows.ropeParts.size(); ++c) {
            const std::size_t first = std::size_t(rows.ropeParts[c]), m = std::size_t(rows.ropeParts[c + 1]) - first;
            if (m < 2) continue;
            for (std::size_t x = 0; x < m; ++x)
                for (std::size_t y = 0; y < m; ++y)
                    S[x * m + y] = x == y ? ropePreps[first + x].k
                                          : coupling(*this, rows, ropePreps[first + x], ropePreps[first + y]);
            S += m * m;
        }
    }

    namespace {

        // A rope moving nothing another one moves: its row on its own.
        void sweepRope(World::Impl &I, IslandRows &rows, RopePrep &p, bool pseudo) {
            if (pseudo && std::isfinite(I.ropes[std::size_t(p.rope)].desc.stiffness)) return;
            const double v = velocityOf(I, rows, p, pseudo);
            double &l = pseudo ? p.pseudo : p.lambda;
            const double nl = pseudo ? std::max(0.0, l + (p.posTarget - v) / (p.k + p.gamma))
                                     : std::clamp(l + (p.target - v - p.gamma * l) / (p.k + p.gamma), 0.0, p.hi);
            const double dl = nl - l;
            l = nl;
            applyRope(I, rows, p, dl, pseudo);
        }

    } // namespace

    // A set of ropes moving the same things, from `begin`, couplings S: one block, solved exactly given what everything
    // else in the island is doing.
    // w = (S + Γ) x + (v - S λ - target): free rows meet their target, rows at 0 open, rows at their cap pull it.
    void World::Impl::sweepRopeSet(IslandRows &rows, int begin, int n, const double *S, bool pseudo) {
        SolveScratch &sc = scratch();
        Slice<RopePrep> &ropePreps = rows.ropes;
        // The position pass pulls back a stretched rigid rope; a stretchy one's spring does that itself.
        const auto rigid = [&](const RopePrep &p) { return !std::isfinite(ropes[std::size_t(p.rope)].desc.stiffness); };
        const std::size_t m = std::size_t(n);
        sc.ropeA.assign(S, S + m * m);
        sc.ropeB.resize(m);
        sc.ropeLo.assign(m, 0.0);
        sc.ropeHi.resize(m);
        sc.ropeX.resize(m);
        sc.ropeV.resize(m);
        sc.ropeState.resize(m);
        for (std::size_t i = 0; i < m; ++i)
            sc.ropeV[i] = velocityOf(*this, rows, ropePreps[std::size_t(begin) + i], pseudo);
        for (std::size_t i = 0; i < m; ++i) {
            const RopePrep &p = ropePreps[std::size_t(begin) + i];
            const double l = pseudo ? p.pseudo : p.lambda;
            double Sl = 0.0;
            for (std::size_t j = 0; j < m; ++j)
                Sl += S[i * m + j] *
                      (pseudo ? ropePreps[std::size_t(begin) + j].pseudo : ropePreps[std::size_t(begin) + j].lambda);
            sc.ropeA[i * m + i] += p.gamma;
            sc.ropeB[i] = sc.ropeV[i] - Sl - (pseudo ? p.posTarget : p.target);
            sc.ropeHi[i] = p.hi;
            if (pseudo) sc.ropeHi[i] = rigid(p) ? kInf : 0.0;
            sc.ropeX[i] = l;
            sc.ropeState[i] = RowState::Free;
            if (l <= 0.0) sc.ropeState[i] = RowState::AtLo;
            else if (l >= sc.ropeHi[i]) sc.ropeState[i] = RowState::AtHi;
        }
        solveBoxLcp(sc.ropeA, sc.ropeB, sc.ropeLo, sc.ropeHi, n, sc.ropeX, sc.ropeState, sc.ropeLcp);
        for (std::size_t i = 0; i < m; ++i) {
            RopePrep &p = ropePreps[std::size_t(begin) + i];
            double &l = pseudo ? p.pseudo : p.lambda;
            const double nl = std::isfinite(sc.ropeX[i]) ? sc.ropeX[i] : l;
            const double dl = nl - l;
            l = nl;
            applyRope(*this, rows, p, dl, pseudo);
        }
    }

    // One sweep of an island's swept ropes, on the velocity or on the position pass's pseudo-velocity, set by set.
    void World::Impl::sweepRopes(IslandRows &rows, bool pseudo) {
        const double *S = rows.ropeS.data();
        for (std::size_t c = 0; c + 1 < rows.ropeParts.size(); ++c) {
            const int begin = rows.ropeParts[c], n = rows.ropeParts[c + 1] - begin;
            if (n == 1) {
                sweepRope(*this, rows, rows.ropes[std::size_t(begin)], pseudo);
                continue;
            }
            sweepRopeSet(rows, begin, n, S, pseudo);
            S += std::size_t(n) * std::size_t(n);
        }
    }

    // A machine's ropes' tensions, from its solve.
    void World::Impl::recordRopes(MachineData &md) {
        const std::vector<double> &lambda = md.m.lambda();
        for (int ri : md.ropes) {
            RopeSlot &r = ropes[std::size_t(ri)];
            if (r.row >= 0 && std::size_t(r.row) < lambda.size()) r.force = lambda[std::size_t(r.row)] / h;
        }
    }

    // Each sub-step, its velocities solved: every stepped rope's tension, and what its spools did. A spool at its cap
    // is slipping: it pays out what the load takes, measured once the rope has moved. One that reaches the end of its
    // stock stops there: wound in, its brake holds; paid out, the rope is tied to the drum.
    void World::Impl::afterRopes(std::size_t island) {
        for (const RopePrep &p : islandRows[island].ropes) ropes[std::size_t(p.rope)].force = p.lambda / h;
        for (int k : ropesByIsland.of(island)) {
            RopeSlot &r = ropes[std::size_t(steppedRopes[std::size_t(k)])];
            r.peak = std::max(r.peak, r.force);
            const RopeDesc &d = r.desc;
            if (!spools(d)) continue;
            r.slipping = std::isfinite(r.cap) && r.force >= kSlipping * r.cap;
            r.length = withinSpools(d, r.length + r.lengthRate * h);
            if (r.lengthRate > 0.0 && r.length >= d.maxLength) {
                r.lengthRate = 0.0;
                r.cap = kInf;
            } else if (r.lengthRate < 0.0 && r.length <= d.minLength) {
                r.lengthRate = 0.0;
                r.cap = d.brakeForce;
            }
        }
    }

    // Once the step is done: every rope as the step left it, for the host to read, a rope with nothing
    // moving on it too. And a rope pulled harder than it is strong breaks, and pulls nothing from the
    // next step on.
    void World::Impl::endRopes() {
        for (RopeSlot &r : ropes)
            if (r.alive && !r.broken) layRope(r);
        for (int ri : steppedRopes) {
            RopeSlot &r = ropes[std::size_t(ri)];
            if (r.broken || !(r.peak > r.desc.strength)) continue;
            r.broken = true;
            r.force = 0.0;
            r.slipping = false;
            brokenRopes.push_back({std::uint32_t(ri), r.generation});
            wakeRope(r);
        }
    }

    RopeId World::addRope(const RopeDesc &desc, std::span<const RopePoint> route) {
        Impl &I = *impl_;
        for (const RopePoint &p : route)
            if (p.body.valid() && !I.body(p.body)) return {};
        if (route.size() < 2 || !usable(desc)) return I.reject(RopeId{});
        for (const RopePoint &p : route)
            if (!usable(p)) return I.reject(RopeId{});
        std::uint32_t index;
        if (!I.freeRopes.empty()) {
            index = I.freeRopes.back();
            I.freeRopes.pop_back();
        } else {
            index = std::uint32_t(I.ropes.size());
            I.ropes.emplace_back();
        }
        RopeSlot &r = I.ropes[index];
        RopeSlot fresh;
        fresh.generation = r.generation;
        r = std::move(fresh);
        r.alive = true;
        r.desc = desc;
        r.route.assign(route.begin(), route.end());
        for (RopePoint &p : r.route)
            if (sheave(p)) p.axis = normalize(p.axis);
        r.bends.assign(route.size(), RopeBendState{});
        r.length = withinSpools(desc, desc.length);
        I.wakeRope(r);
        return {index, r.generation};
    }

    double World::routeSpan(std::span<const RopePoint> route, std::span<RopeBend> path) const {
        const Impl &I = *impl_;
        if (route.size() < 2) return 0.0;
        std::vector<RopePoint> points(route.begin(), route.end());
        std::vector<RopeBendState> bends(route.size());
        for (std::size_t k = 0; k < points.size(); ++k) {
            RopePoint &p = points[k];
            if (!usable(p) || (p.body.valid() && !I.body(p.body))) return 0.0;
            if (sheave(p)) p.axis = normalize(p.axis);
            Vec3 c{}, v, w;
            Quat q{};
            if (const BodySlot *b = I.body(p.body)) {
                I.bodyState(*b, c, q, v, w);
                bends[k].p = c + q * (p.position - b->desc.centerOfMass);
            } else {
                bends[k].p = p.position;
            }
            bends[k].n = q * p.axis;
        }
        settleSides(points, bends);
        const double span = laySpan(points, bends, true, false);
        for (std::size_t k = 0; k < std::min(path.size(), bends.size()); ++k)
            path[k] = {bends[k].in, bends[k].out, bends[k].touching};
        return span;
    }

    void World::removeRope(RopeId id) {
        Impl &I = *impl_;
        RopeSlot *r = I.rope(id);
        if (!r) return;
        I.wakeRope(*r);
        r->alive = false;
        ++r->generation;
        r->route.clear();
        r->bends.clear();
        I.freeRopes.push_back(id.index);
    }

    bool World::contains(RopeId id) const { return impl_->rope(id) != nullptr; }

    bool World::setRope(RopeId id, const RopeDesc &desc) {
        Impl &I = *impl_;
        RopeSlot *r = I.rope(id);
        if (!r) return false;
        if (!usable(desc)) return I.reject(false);
        if (desc.length != r->desc.length) r->length = desc.length;
        r->desc = desc;
        r->length = withinSpools(desc, r->length);
        r->broken = false;
        I.wakeRope(*r);
        return true;
    }

    RopeDesc World::ropeDesc(RopeId id) const {
        const RopeSlot *r = impl_->rope(id);
        return r ? r->desc : RopeDesc{};
    }

    bool World::setRopeRoute(RopeId id, std::span<const RopePoint> route) {
        Impl &I = *impl_;
        RopeSlot *r = I.rope(id);
        if (!r) return false;
        for (const RopePoint &p : route)
            if (p.body.valid() && !I.body(p.body)) return false;
        if (route.size() < 2) return I.reject(false);
        for (const RopePoint &p : route)
            if (!usable(p)) return I.reject(false);
        // A point that stays keeps what it was: a sheave its tangents and its angle, which a host adding and dropping
        // the points a rope catches on, step after step, must not reset. The same point slid along its body keeps its
        // angle too, and a new sheave whose side is given is laid alone.
        const auto same = [](const RopePoint &a, const RopePoint &b) {
            return a.body == b.body && a.position == b.position && a.radius == b.radius && a.slideMin == b.slideMin &&
                   a.slideMax == b.slideMax && a.guarded == b.guarded &&
                   (a.radius == 0.0 || (a.axis == normalize(b.axis) && (b.side == 0 || a.side == b.side)));
        };
        const auto slid = [](const RopePoint &a, const RopePoint &b) {
            return a.body == b.body && a.radius == b.radius && a.guarded == b.guarded &&
                   (a.radius == 0.0 || (a.axis == normalize(b.axis) && (b.side == 0 || a.side == b.side)));
        };
        // m a point may move on the body it is on without waking anything: a host sliding where a rope catches as it
        // settles would keep its load awake for ever.
        constexpr double kStir = 1e-3;
        std::vector<RopeBendState> bends(route.size());
        std::vector<RopePoint> points(route.begin(), route.end());
        bool changed = route.size() != r->route.size(), kept = true, stirred = changed;
        std::size_t from = 0;
        for (std::size_t k = 0; k < points.size(); ++k) {
            if (sheave(points[k])) points[k].axis = normalize(points[k].axis);
            std::size_t found = r->route.size();
            for (std::size_t j = from; j < r->route.size(); ++j)
                if (same(r->route[j], route[k])) {
                    found = j;
                    break;
                }
            if (found == r->route.size() && k >= from && k < r->route.size() && slid(r->route[k], route[k])) {
                found = k;
                changed = true;
                stirred = stirred || length(route[k].position - r->route[k].position) > kStir;
            }
            if (found < r->route.size()) {
                bends[k] = r->bends[found];
                points[k].side = r->route[found].side;
                changed = changed || found != k;
                stirred = stirred || found != k;
                from = found + 1;
            } else {
                changed = stirred = true;
                if (sheave(points[k]) && points[k].side == 0) kept = false;
                bends[k].fresh = sheave(points[k]);
            }
        }
        if (!changed) return true;
        if (stirred) I.wakeRope(*r);
        r->route = std::move(points);
        r->bends = std::move(bends);
        r->placed = r->placed && kept;
        if (!stirred) return true;
        r->laid = false;
        I.wakeRope(*r);
        return true;
    }

    bool World::setRopeLength(RopeId id, double length) {
        Impl &I = *impl_;
        RopeSlot *r = I.rope(id);
        if (!r) return false;
        if (!nonNegative(length)) return I.reject(false);
        r->length = withinSpools(r->desc, length);
        r->slipping = false;
        I.wakeRope(*r);
        return true;
    }

    bool World::setSpoolLever(RopeId id, double lever) {
        Impl &I = *impl_;
        RopeSlot *r = I.rope(id);
        if (!r) return false;
        if (!std::isfinite(lever)) return I.reject(false);
        const double l = std::clamp(lever, -1.0, 1.0);
        if (l != r->lever) I.wakeRope(*r);
        r->lever = l;
        return true;
    }

    double World::ropeLength(RopeId id) const {
        const RopeSlot *r = impl_->rope(id);
        return r ? r->length : 0.0;
    }

    double World::ropeSpan(RopeId id) const {
        const RopeSlot *r = impl_->rope(id);
        return r ? r->span : 0.0;
    }

    double World::ropeTension(RopeId id) const {
        const RopeSlot *r = impl_->rope(id);
        return r && !r->broken ? r->force : 0.0;
    }

    RopeInfo World::ropeInfo(RopeId id) const {
        const RopeSlot *r = impl_->rope(id);
        if (!r) return {};
        RopeInfo info;
        info.machine = r->held;
        info.taut = !r->broken && r->force > 0.0;
        info.slipping = r->slipping;
        info.broken = r->broken;
        return info;
    }

    int World::ropePath(RopeId id, std::span<RopeBend> out) const {
        const RopeSlot *r = impl_->rope(id);
        if (!r) return 0;
        const std::size_t count = std::min(out.size(), r->bends.size());
        for (std::size_t k = 0; k < count; ++k) out[k] = {r->bends[k].in, r->bends[k].out, r->bends[k].touching};
        return int(count);
    }

    std::span<const RopeId> World::brokenRopes() const { return impl_->brokenRopes; }

} // namespace hf
