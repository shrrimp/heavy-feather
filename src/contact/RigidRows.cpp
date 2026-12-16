#include <algorithm>
#include <cmath>
#include <limits>

#include "contact/ContactParams.hpp"
#include "math/Dense.hpp"
#include "world/WorldImpl.hpp"

// A rigid island's contacts, lean. A row is built once a step: its basis, its lever arms and its effective masses
// hold for the step, as the body inertias it was built with do, and only its depth is refreshed each sub-step. The
// bodies it pushes sit together in one array, a moving body's slot written, any other only read.
namespace hf {

    namespace {

        constexpr int kProximalOuter = 4;
        constexpr int kRestitutionIterations = 4;
        constexpr int kRelaxIterations = 2; // a machine island's: what an impact's rows get
        // A sweep passes a heavy body's weight down through a light one only a little per sub-step. Past this ratio
        // the heavy body tips before it is held, so those islands are solved exactly instead.
        constexpr double kExactMassRatio = 8.0;
        constexpr double kExactUpright = 0.7071; // within 45° of gravity: the light body holds the heavy one up
        // Lighter than this is debris, like a 0.3 kg breaking chip: piles of it would make the dense solve too dear.
        constexpr double kExactMinMass = 2.0; // kg
        // The dense solve costs the cube of its rows; bigger islands keep the sweep.
        constexpr int kExactMaxRows = 128;
        // What an island's exact solves may cost a step, in passes of kExactMaxRows rows, about 2 ms: a pile the
        // pivoting can't settle -- a player walking on it -- would otherwise take tens. Past it the island is swept
        // until the next.
        constexpr double kExactBudget = 64.0;
        // The PGS backstop of a solve out of passes, in passes.
        constexpr double kExactBackstop = 4.0;
        // Keeps a row that other rows already fully constrain from making the matrix singular.
        constexpr double kExactFloor = 1e-9;

        struct Velocity {
            double n = 0.0, t1 = 0.0, t2 = 0.0;
        };

        Velocity velocityOf(const std::vector<SolverBody> &B, const RigidRow &r, bool pseudo) {
            const SolverBody &a = B[std::size_t(r.a)], &b = B[std::size_t(r.b)];
            const Vec3 v = pseudo ? (b.pv + cross(b.pw, r.r2)) - (a.pv + cross(a.pw, r.r1))
                                  : (b.v + cross(b.w, r.r2)) - (a.v + cross(a.w, r.r1));
            return {dot(v, r.n), dot(v, r.t1), dot(v, r.t2)};
        }

        // An impulse P at the contact: -P on a, +P on b.
        void push(std::vector<SolverBody> &B, const RigidRow &r, const Vec3 &P) {
            SolverBody &a = B[std::size_t(r.a)], &b = B[std::size_t(r.b)];
            if (a.moves) {
                a.v -= a.invMass * P;
                a.w -= a.invI * cross(r.r1, P);
            }
            if (b.moves) {
                b.v += b.invMass * P;
                b.w += b.invI * cross(r.r2, P);
            }
        }

        void turn(std::vector<SolverBody> &B, const RigidRow &r, const Vec3 &L) {
            SolverBody &a = B[std::size_t(r.a)], &b = B[std::size_t(r.b)];
            if (a.moves) a.w -= a.invI * L;
            if (b.moves) b.w += b.invI * L;
        }

        void turnStep(std::vector<SolverBody> &B, const RigidRow &r, RigidTurn &t, double ln) {
            const SolverBody &a = B[std::size_t(r.a)], &b = B[std::size_t(r.b)];
            const Vec3 w = b.w - a.w;
            double l1 = t.kr1 > 0.0 ? t.lr1 - dot(w, r.t1) / t.kr1 : 0.0;
            double l2 = t.kr2 > 0.0 ? t.lr2 - dot(w, r.t2) / t.kr2 : 0.0;
            const double maxR = t.rolling * ln, len = std::sqrt(l1 * l1 + l2 * l2);
            if (!(len <= maxR)) {
                const bool onRim = std::isfinite(len) && len > 0.0;
                l1 = onRim ? l1 * maxR / len : 0.0;
                l2 = onRim ? l2 * maxR / len : 0.0;
            }
            const double maxS = t.spinning * ln;
            const double ls = t.ks > 0.0 ? std::clamp(t.ls - dot(w, r.n) / t.ks, -maxS, maxS) : 0.0;
            turn(B, r, (l1 - t.lr1) * r.t1 + (l2 - t.lr2) * r.t2 + (ls - t.ls) * r.n);
            t.lr1 = l1;
            t.lr2 = l2;
            t.ls = ls;
        }

        // One pass over a row: soft while solving, the bare non-penetration row when relaxing.
        void sweep(std::vector<SolverBody> &B, std::vector<RigidTurn> &turns, RigidRow &r, bool relax) {
            const Velocity v = velocityOf(B, r, false);
            const double lnn =
                relax
                    ? relaxedPush(r.ln, v.n, r.vtarget, r.kn, r.spring)
                    : std::max(0.0, r.ln + r.massCoeff * (r.vtarget - v.n) / r.kn - r.impulseCoeff * (r.ln - r.refLn));
            double lt1 = r.lt1 + (r.kt1 > 0.0 ? -v.t1 / r.kt1 : 0.0);
            double lt2 = r.lt2 + (r.kt2 > 0.0 ? -v.t2 / r.kt2 : 0.0);
            const double maxT = r.friction * lnn, len = std::sqrt(lt1 * lt1 + lt2 * lt2);
            if (!(len <= maxT)) {
                const double s = std::isfinite(len) && len > 0.0 ? maxT / len : 0.0;
                lt1 *= s;
                lt2 *= s;
            }
            push(B, r, (lnn - r.ln) * r.n + (lt1 - r.lt1) * r.t1 + (lt2 - r.lt2) * r.t2);
            r.ln = lnn;
            r.lnMax = std::max(r.lnMax, lnn);
            r.lt1 = lt1;
            r.lt2 = lt2;
            if (r.turn >= 0) turnStep(B, r, turns[std::size_t(r.turn)], lnn);
        }

        // The proximal loop: the anchor the soft rows bleed toward is re-taken each outer pass, so the bleed cancels
        // at the fixed point. The island's ropes, if given, are swept with the rows, before them as a machine island
        // sweeps its own.
        template <typename Rows>
        void solve(World::Impl &I, const Rows &rows, int count, int iterations, IslandRows *roped = nullptr) {
            if ((count == 0 && !roped) || iterations <= 0) return;
            const int outer = std::min(kProximalOuter, iterations);
            const int inner = std::max(1, iterations / outer);
            for (int o = 0; o < outer; ++o) {
                for (int k = 0; k < count; ++k) {
                    RigidRow &r = rows(k);
                    if (!r.spring) r.refLn = r.ln;
                }
                for (int i = 0; i < inner; ++i) {
                    if (roped) I.sweepRopes(*roped, false);
                    for (int k = 0; k < count; ++k) {
                        RigidRow &r = rows(k);
                        if (r.active) sweep(I.solverBodies, I.rigidTurns, r, false);
                    }
                }
            }
        }

        template <typename Rows>
        void relaxRows(World::Impl &I, const Rows &rows, int count, int iterations) {
            for (int i = 0; i < iterations; ++i)
                for (int k = 0; k < count; ++k) {
                    RigidRow &r = rows(k);
                    if (r.active) sweep(I.solverBodies, I.rigidTurns, r, true);
                }
        }

        ExactRow pointRow(const std::vector<SolverBody> &B, const RigidRow &r, const Vec3 &d) {
            const SolverBody &a = B[std::size_t(r.a)], &b = B[std::size_t(r.b)];
            ExactRow e;
            e.a = r.a;
            e.b = r.b;
            e.lin = d;
            e.angA = cross(r.r1, d);
            e.angB = cross(r.r2, d);
            e.dvA = -a.invMass * d;
            e.dwA = -(a.invI * e.angA);
            e.dvB = b.invMass * d;
            e.dwB = b.invI * e.angB;
            return e;
        }

        ExactRow turnRow(const std::vector<SolverBody> &B, const RigidRow &r, const Vec3 &d) {
            const SolverBody &a = B[std::size_t(r.a)], &b = B[std::size_t(r.b)];
            ExactRow e;
            e.a = r.a;
            e.b = r.b;
            e.angA = d;
            e.angB = d;
            e.dwA = -(a.invI * d);
            e.dwB = b.invI * d;
            return e;
        }

        double exactVelocity(const std::vector<SolverBody> &B, const ExactRow &e, bool pseudo) {
            const SolverBody &a = B[std::size_t(e.a)], &b = B[std::size_t(e.b)];
            if (pseudo) return dot(e.lin, b.pv - a.pv) + dot(e.angB, b.pw) - dot(e.angA, a.pw);
            return dot(e.lin, b.v - a.v) + dot(e.angB, b.w) - dot(e.angA, a.w);
        }

        void exactPush(std::vector<SolverBody> &B, const ExactRow &e, double l, bool pseudo) {
            SolverBody &a = B[std::size_t(e.a)], &b = B[std::size_t(e.b)];
            if (a.moves) {
                Vec3 &v = pseudo ? a.pv : a.v, &w = pseudo ? a.pw : a.w;
                v += l * e.dvA;
                w += l * e.dwA;
            }
            if (b.moves) {
                Vec3 &v = pseudo ? b.pv : b.v, &w = pseudo ? b.pw : b.w;
                v += l * e.dvB;
                w += l * e.dwB;
            }
        }

        // J_i M⁻¹ J_jᵀ
        double coupling(const std::vector<SolverBody> &B, const ExactRow &i, const ExactRow &j) {
            double s = 0.0;
            if (B[std::size_t(i.a)].moves) {
                if (i.a == j.a) s -= dot(i.lin, j.dvA) + dot(i.angA, j.dwA);
                if (i.a == j.b) s -= dot(i.lin, j.dvB) + dot(i.angA, j.dwB);
            }
            if (B[std::size_t(i.b)].moves) {
                if (i.b == j.a) s += dot(i.lin, j.dvA) + dot(i.angB, j.dwA);
                if (i.b == j.b) s += dot(i.lin, j.dvB) + dot(i.angB, j.dwB);
            }
            return s;
        }

    } // namespace

    void World::Impl::beginRigidRows() {
        rigidRows.clear();
        rigidTurns.clear();
        solverBodies.clear();
        slotOfGroup.assign(groups.size(), -1);
        rigidStart.assign(std::size_t(islands) + 1, 0);
        const auto slot = [&](int gi) {
            int &s = slotOfGroup[std::size_t(gi)];
            if (s >= 0) return s;
            s = int(solverBodies.size());
            const Group &g = groups[std::size_t(gi)];
            SolverBody b;
            b.group = gi;
            b.moves = moves(g);
            b.invMass = b.moves ? g.invMass : 0.0;
            b.invI = b.moves ? g.invInertiaWorld() : Mat3{};
            // What doesn't move keeps its velocity through the step: a kinematic body's, or none.
            b.v = g.v;
            b.w = g.w;
            solverBodies.push_back(b);
            return s;
        };
        for (std::size_t ci = 0; ci < contacts.size(); ++ci) {
            const ContactData &c = contacts[ci];
            if (machineIsland[std::size_t(c.island)]) continue;
            RigidRow r;
            r.contact = int(ci);
            r.a = slot(c.ga);
            r.b = slot(c.gb);
            r.n = c.n;
            contactBasis(c.n, r.t1, r.t2);
            r.r1 = c.rA;
            r.r2 = c.rB;
            const SolverBody &a = solverBodies[std::size_t(r.a)], &b = solverBodies[std::size_t(r.b)];
            const auto mass = [&](const Vec3 &d) {
                const Vec3 ca = cross(r.r1, d), cb = cross(r.r2, d);
                return a.invMass + b.invMass + dot(ca, a.invI * ca) + dot(cb, b.invI * cb);
            };
            r.kn = mass(r.n);
            r.kt1 = mass(r.t1);
            r.kt2 = mass(r.t2);
            // Neither end can move along the normal: it can do nothing.
            if (!(r.kn > 0.0)) continue;
            r.friction = c.in.friction;
            r.ln = c.ln;
            r.lt1 = c.lt1;
            r.lt2 = c.lt2;
            if (c.in.rolling > 0.0 || c.in.spinning > 0.0) {
                RigidTurn t;
                const Mat3 I = a.invI + b.invI;
                t.kr1 = dot(r.t1, I * r.t1);
                t.kr2 = dot(r.t2, I * r.t2);
                t.ks = dot(r.n, I * r.n);
                t.lr1 = c.lr1;
                t.lr2 = c.lr2;
                t.ls = c.ls;
                t.rolling = c.in.rolling;
                t.spinning = c.in.spinning;
                r.turn = int(rigidTurns.size());
                rigidTurns.push_back(t);
            }
            rigidRows.push_back(r);
            ++rigidStart[std::size_t(c.island) + 1];
        }
        for (std::size_t i = 1; i < rigidStart.size(); ++i) rigidStart[i] += rigidStart[i - 1];
        // A rigid island's swept ropes pull its solver bodies, one with no contact too.
        for (int ri : steppedRopes) {
            const RopeSlot &r = ropes[std::size_t(ri)];
            if (r.machine != -1 || machineIsland[std::size_t(r.island)]) continue;
            for (const RopeBendState &b : r.bends) {
                const Group &g = groups[std::size_t(b.group)];
                if (moves(g)) solverBodies[std::size_t(slot(b.group))].pulled = true;
                else if (g.kinematic) slot(b.group);
            }
        }
        rigidBodiesByIsland.build(std::size_t(islands), solverBodies.size(), [&](std::size_t k) {
            const SolverBody &b = solverBodies[k];
            return b.moves ? groups[std::size_t(b.group)].island : -1;
        });

        heavyIsland.assign(std::size_t(islands), 0);
        exactIsland.assign(std::size_t(islands), 0);
        exactWork.assign(std::size_t(islands), 0.0);
        const double g = length(settings.gravity);
        if (!(g > 0.0)) return;
        const Vec3 up = -settings.gravity / g;
        for (const RigidRow &r : rigidRows) {
            const SolverBody &a = solverBodies[std::size_t(r.a)], &b = solverBodies[std::size_t(r.b)];
            if (!a.moves || !b.moves) continue;
            const double rise = dot(r.n, up);
            if (std::fabs(rise) < kExactUpright) continue;
            const SolverBody &upper = rise > 0.0 ? b : a, &lower = rise > 0.0 ? a : b;
            if (lower.invMass > 1.0 / kExactMinMass) continue;
            if (lower.invMass > kExactMassRatio * upper.invMass)
                heavyIsland[std::size_t(groups[std::size_t(a.group)].island)] = 1;
        }
    }

    void World::Impl::prepareRigidRows(std::size_t island) {
        IslandRows &out = islandRows[island];
        out.impacts.clear();
        out.pulled.clear();
        out.rigidRows = 0;
        for (int k : rigidBodiesByIsland.of(island)) {
            SolverBody &b = solverBodies[std::size_t(k)];
            const Group &g = groups[std::size_t(b.group)];
            b.v = g.v;
            b.w = g.w;
            b.pv = b.pw = Vec3{};
        }
        const SoftParams soft = SoftParams::fromHertz(kContactHertz, kContactDamping, h);
        int rows = 0;
        for (int k = rigidStart[island]; k < rigidStart[island + 1]; ++k) {
            RigidRow &r = rigidRows[std::size_t(k)];
            ContactData &c = contacts[std::size_t(r.contact)];
            c.depth = contactDepth(c);
            if (c.impact > 0) --c.impact;
            // A gap is speculative: the pair may close it within the sub-step and no faster. One it isn't closing
            // fast enough to reach could only solve to zero: the next sub-step looks again.
            const RowKind kind = rowKind(c.in, c.depth);
            const double approach = -velocityOf(solverBodies, r, false).n;
            r.active = !(kind.gap && r.lnMax <= 0.0 && approach * h * kGapReach < -kind.excess);
            if (!r.active) continue;
            ++out.rigidRows;
            rows += r.turn >= 0 ? 6 : 3;
            if (approach > kRestitutionMinSpeed) c.impact = 2;
            if (c.impact > 0) out.impacts.push_back(k);
            if (solverBodies[std::size_t(r.a)].pulled || solverBodies[std::size_t(r.b)].pulled) out.pulled.push_back(k);
            const RowTargets targets = rowTargets(kind, c.in, c.depth, h, r.kn, soft);
            r.spring = kind.spring;
            r.massCoeff = targets.soft.massCoeff;
            r.impulseCoeff = targets.soft.impulseCoeff;
            r.vtarget = targets.vtarget;
            r.posBias = targets.posBias;
            if (kind.spring) r.refLn = 0.0;
            r.pseudo = 0.0;
            push(solverBodies, r, r.ln * r.n + r.lt1 * r.t1 + r.lt2 * r.t2);
            if (r.turn >= 0) {
                const RigidTurn &t = rigidTurns[std::size_t(r.turn)];
                turn(solverBodies, r, t.lr1 * r.t1 + t.lr2 * r.t2 + t.ls * r.n);
            }
        }
        exactIsland[island] = heavyIsland[island] && rows <= kExactMaxRows && exactWork[island] < kExactBudget;
    }

    void World::Impl::solveRigidIsland(int island) {
        const std::size_t i = std::size_t(island);
        if (exactIsland[i]) {
            exactVelocities(island, false);
            return;
        }
        const int begin = rigidStart[i], count = rigidStart[i + 1] - begin;
        IslandRows *roped = islandRows[i].ropes.empty() ? nullptr : &islandRows[i];
        solve(
            *this, [&](int k) -> RigidRow & { return rigidRows[std::size_t(begin + k)]; }, count,
            std::max(1, settings.rigidIterations), roped);
        // An impact's rows, on a machine island's budget of their own.
        const Slice<int> &impacts = islandRows[i].impacts;
        solve(
            *this, [&](int k) -> RigidRow & { return rigidRows[std::size_t(impacts[std::size_t(k)])]; },
            int(impacts.size()), std::max(1, settings.contactIterations));
        // So are the ropes, with the rows of what they pull: a rope's tension settles with the contacts sharing it.
        if (!roped) return;
        const Slice<int> &pulled = islandRows[i].pulled;
        solve(
            *this, [&](int k) -> RigidRow & { return rigidRows[std::size_t(pulled[std::size_t(k)])]; },
            int(pulled.size()), std::max(1, settings.contactIterations), roped);
    }

    void World::Impl::relaxRigidIsland(int island) {
        const std::size_t i = std::size_t(island);
        const int begin = rigidStart[i], count = rigidStart[i + 1] - begin;
        for (int k = begin; k < begin + count; ++k) {
            RigidRow &r = rigidRows[std::size_t(k)];
            if (!r.active) continue;
            const ContactData &c = contacts[std::size_t(r.contact)];
            r.vtarget = std::min(0.0, contactDepth(c) - sinkReach(c.in)) / h;
        }
        if (exactIsland[i]) {
            if (settings.rigidRelaxIterations > 0) exactVelocities(island, true);
            return;
        }
        relaxRows(
            *this, [&](int k) -> RigidRow & { return rigidRows[std::size_t(begin + k)]; }, count,
            std::max(0, settings.rigidRelaxIterations));
        const Slice<int> &impacts = islandRows[i].impacts;
        relaxRows(
            *this, [&](int k) -> RigidRow & { return rigidRows[std::size_t(impacts[std::size_t(k)])]; },
            int(impacts.size()), kRelaxIterations);
    }

    // Penetration past the slop, pushed out with a pseudo-velocity the integration spends and forgets.
    void World::Impl::rigidPositions(int island) {
        const std::size_t i = std::size_t(island);
        const int iterations = std::max(0, settings.rigidPositionIterations);
        if (exactIsland[i]) {
            if (iterations > 0) exactPositions(island);
            return;
        }
        IslandRows &rows = islandRows[i];
        for (int it = 0; it < iterations; ++it) {
            if (!rows.ropes.empty()) sweepRopes(rows, true);
            for (int k = rigidStart[i]; k < rigidStart[i + 1]; ++k) {
                RigidRow &r = rigidRows[std::size_t(k)];
                if (!r.active || r.posBias == 0.0) continue;
                const double nl = std::max(0.0, r.pseudo + (r.posBias - velocityOf(solverBodies, r, true).n) / r.kn);
                const double d = nl - r.pseudo;
                r.pseudo = nl;
                SolverBody &a = solverBodies[std::size_t(r.a)], &b = solverBodies[std::size_t(r.b)];
                const Vec3 P = d * r.n;
                if (a.moves) {
                    a.pv -= a.invMass * P;
                    a.pw -= a.invI * cross(r.r1, P);
                }
                if (b.moves) {
                    b.pv += b.invMass * P;
                    b.pw += b.invI * cross(r.r2, P);
                }
            }
        }
    }

    // Same rows as the sweep, solved in one go so a heavy body's weight reaches the ground this sub-step instead of
    // over many.
    void World::Impl::exactVelocities(int island, bool relax) {
        SolveScratch &sc = scratch();
        const std::size_t i = std::size_t(island);
        sc.exactRows.clear();
        sc.exactX.clear();
        bool impact = false;
        for (int k = rigidStart[i]; k < rigidStart[i + 1]; ++k) {
            const RigidRow &r = rigidRows[std::size_t(k)];
            if (!r.active) continue;
            impact = impact || contacts[std::size_t(r.contact)].impact > 0;
            const int normal = int(sc.exactRows.size());
            ExactRow n = pointRow(solverBodies, r, r.n);
            n.target = r.vtarget;
            n.anchor = r.spring ? 0.0 : r.ln;
            n.proximal = !r.spring;
            n.hi = std::numeric_limits<double>::infinity();
            if (!relax) {
                n.relEps = r.impulseCoeff / r.massCoeff;
            } else if (r.spring) {
                n.lo = r.ln;
                n.hi = r.ln;
            } else {
                n.relEps = kContactYield;
            }
            sc.exactRows.push_back(n);
            sc.exactX.push_back(r.ln);

            const SolverBody &a = solverBodies[std::size_t(r.a)], &b = solverBodies[std::size_t(r.b)];
            const Vec3 v = (b.v + cross(b.w, r.r2)) - (a.v + cross(a.w, r.r1));
            const FrictionAxes axes = frictionAxes(r.n, r.t1, v);
            const auto following = [&](ExactRow e, double ratio, double l, bool paired) {
                e.relEps = kContactYield;
                e.anchor = l;
                e.follow = {normal, ratio};
                e.pairedWithNext = paired;
                sc.exactRows.push_back(e);
                sc.exactX.push_back(l);
            };
            const Vec3 F = r.lt1 * r.t1 + r.lt2 * r.t2;
            following(pointRow(solverBodies, r, axes.t1), r.friction, dot(F, axes.t1), !axes.sliding);
            following(pointRow(solverBodies, r, axes.t2), axes.sliding ? 0.0 : r.friction, dot(F, axes.t2), false);
            if (r.turn >= 0) {
                const RigidTurn &t = rigidTurns[std::size_t(r.turn)];
                const Vec3 R = t.lr1 * r.t1 + t.lr2 * r.t2;
                following(turnRow(solverBodies, r, axes.t1), t.rolling, dot(R, axes.t1), true);
                following(turnRow(solverBodies, r, axes.t2), t.rolling, dot(R, axes.t2), false);
                following(turnRow(solverBodies, r, r.n), t.spinning, t.ls, false);
            }
        }
        // Re-anchoring each pass stiffens the soft rows, as the sweep's outer passes do; an impact gets more of them.
        int outer = 1;
        if (!relax) {
            int iterations = settings.rigidIterations;
            if (impact) iterations = std::max(iterations, settings.contactIterations);
            outer = std::min(kProximalOuter, std::max(1, iterations));
        }
        // The island's ropes, given what the contacts do, then the contacts exactly, given the ropes.
        IslandRows &rows = islandRows[i];
        const bool roped = !relax && !rows.ropes.empty();
        if (roped) sweepRopes(rows, false);
        solveExact(island, false);
        for (int o = 1; o < outer; ++o) {
            for (std::size_t k = 0; k < sc.exactRows.size(); ++k)
                if (sc.exactRows[k].proximal) sc.exactRows[k].anchor = sc.exactX[k];
            if (roped) sweepRopes(rows, false);
            solveExact(island, false);
        }

        std::size_t e = 0;
        for (int k = rigidStart[i]; k < rigidStart[i + 1]; ++k) {
            RigidRow &r = rigidRows[std::size_t(k)];
            if (!r.active) continue;
            const Vec3 &t1 = sc.exactRows[e + 1].lin, &t2 = sc.exactRows[e + 2].lin;
            r.ln = sc.exactX[e];
            r.lnMax = std::max(r.lnMax, r.ln);
            const Vec3 F = sc.exactX[e + 1] * t1 + sc.exactX[e + 2] * t2;
            r.lt1 = dot(F, r.t1);
            r.lt2 = dot(F, r.t2);
            e += 3;
            if (r.turn < 0) continue;
            RigidTurn &t = rigidTurns[std::size_t(r.turn)];
            const Vec3 R = sc.exactX[e] * t1 + sc.exactX[e + 1] * t2;
            t.lr1 = dot(R, r.t1);
            t.lr2 = dot(R, r.t2);
            t.ls = sc.exactX[e + 2];
            e += 3;
        }
    }

    // Position rows get the contact's softness: fully rigid, redundant contacts keep the pivoting from settling.
    void World::Impl::exactPositions(int island) {
        SolveScratch &sc = scratch();
        const std::size_t i = std::size_t(island);
        const SoftParams soft = SoftParams::fromHertz(kContactHertz, kContactDamping, h);
        sc.exactRows.clear();
        sc.exactX.clear();
        for (int k = rigidStart[i]; k < rigidStart[i + 1]; ++k) {
            const RigidRow &r = rigidRows[std::size_t(k)];
            if (!r.active || r.posBias == 0.0) continue;
            ExactRow n = pointRow(solverBodies, r, r.n);
            n.target = r.posBias;
            n.relEps = soft.impulseCoeff / soft.massCoeff;
            n.hi = std::numeric_limits<double>::infinity();
            sc.exactRows.push_back(n);
            sc.exactX.push_back(0.0);
        }
        if (!islandRows[i].ropes.empty()) sweepRopes(islandRows[i], true);
        solveExact(island, true);

        std::size_t e = 0;
        for (int k = rigidStart[i]; k < rigidStart[i + 1]; ++k) {
            RigidRow &r = rigidRows[std::size_t(k)];
            if (r.active && r.posBias != 0.0) r.pseudo = sc.exactX[e++];
        }
    }

    // The same regularised system a machine solves for its rows: w = (A + Γ) x + (J v - A x0 - target - Γ anchor).
    void World::Impl::solveExact(int island, bool pseudo) {
        SolveScratch &sc = scratch();
        const std::size_t m = sc.exactRows.size();
        if (m == 0) return;
        sc.exactA.resize(m * m);
        sc.exactB.resize(m);
        sc.exactLo.resize(m);
        sc.exactHi.resize(m);
        sc.exactState.resize(m);
        sc.exactFollow.resize(m);
        sc.exactX0 = sc.exactX;
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = i; j < m; ++j) {
                const double s = coupling(solverBodies, sc.exactRows[i], sc.exactRows[j]);
                sc.exactA[i * m + j] = s;
                sc.exactA[j * m + i] = s;
            }
        double maxDiag = 0.0;
        for (std::size_t i = 0; i < m; ++i) maxDiag = std::max(maxDiag, sc.exactA[i * m + i]);
        const double floor = std::max(kExactFloor * maxDiag, 1e-300);
        for (std::size_t i = 0; i < m; ++i) {
            const ExactRow &e = sc.exactRows[i];
            const double Ax = dot(sc.exactA.data() + i * m, sc.exactX0.data(), m);
            const double compliance = std::max(e.relEps * sc.exactA[i * m + i], floor);
            sc.exactA[i * m + i] += compliance;
            sc.exactB[i] = exactVelocity(solverBodies, e, pseudo) - Ax - e.target - compliance * e.anchor;
            sc.exactLo[i] = e.lo;
            sc.exactHi[i] = e.hi;
            sc.exactFollow[i] = e.follow;
        }
        // Warm start: each row starts in the state its last impulse puts it in.
        for (std::size_t i = 0; i < m; ++i) {
            const Follow &f = sc.exactFollow[i];
            double lo = sc.exactLo[i], hi = sc.exactHi[i];
            if (f.row >= 0) {
                hi = f.ratio * std::max(0.0, sc.exactX[std::size_t(f.row)]);
                lo = -hi;
            }
            if (sc.exactX[i] <= lo) sc.exactState[i] = RowState::AtLo;
            else if (sc.exactX[i] >= hi) sc.exactState[i] = RowState::AtHi;
            else sc.exactState[i] = RowState::Free;
        }
        const double size = double(m) / double(kExactMaxRows), perPass = size * size * size;
        double &work = exactWork[std::size_t(island)];
        const int passes = int(std::clamp((kExactBudget - work) / perPass, 1.0, 64.0));
        const BoxLcpStats st = solveBoxLcp(sc.exactA, sc.exactB, sc.exactLo, sc.exactHi, int(m), sc.exactX,
                                           sc.exactState, sc.exactLcp, sc.exactFollow, passes);
        work += (double(st.passes) + (st.fallback ? kExactBackstop : 0.0)) * perPass;

        for (std::size_t i = 0; i < m; ++i)
            if (!std::isfinite(sc.exactX[i])) sc.exactX[i] = sc.exactX0[i];
        // The LCP bounds each friction row separately; the pair must stay inside the circle.
        for (std::size_t i = 0; i + 1 < m; ++i) {
            const ExactRow &e = sc.exactRows[i];
            if (!e.pairedWithNext) continue;
            const double cap = e.follow.ratio * std::max(0.0, sc.exactX[std::size_t(e.follow.row)]);
            const double len = std::hypot(sc.exactX[i], sc.exactX[i + 1]);
            if (len > cap) {
                sc.exactX[i] *= cap / len;
                sc.exactX[i + 1] *= cap / len;
            }
        }
        for (std::size_t i = 0; i < m; ++i)
            exactPush(solverBodies, sc.exactRows[i], sc.exactX[i] - sc.exactX0[i], pseudo);
    }

    void World::Impl::rigidVelocitiesOut(std::size_t island) {
        for (int k : rigidBodiesByIsland.of(island)) {
            const SolverBody &b = solverBodies[std::size_t(k)];
            Group &g = groups[std::size_t(b.group)];
            g.v = b.v;
            g.w = b.w;
        }
    }

    void World::Impl::rigidPositionsOut(std::size_t island) {
        for (int k : rigidBodiesByIsland.of(island)) {
            const SolverBody &b = solverBodies[std::size_t(k)];
            Group &g = groups[std::size_t(b.group)];
            g.pv = b.pv;
            g.pw = b.pw;
        }
    }

    // A bounce is a property of the impact: solved once the sub-steps are done, against the speed the pair met at.
    void World::Impl::rigidRestitution() {
        for (int it = 0; it < kRestitutionIterations; ++it)
            for (RigidRow &r : rigidRows) {
                const ContactData &c = contacts[std::size_t(r.contact)];
                if (c.in.restitution <= 0.0 || compliant(c.in) || c.vnImpact > -kRestitutionMinSpeed || r.lnMax <= 0.0)
                    continue;
                const double vn = velocityOf(solverBodies, r, false).n;
                const double lnn = std::max(0.0, r.ln + (-c.in.restitution * c.vnImpact - vn) / r.kn);
                push(solverBodies, r, (lnn - r.ln) * r.n);
                r.ln = lnn;
            }
        for (std::size_t island = 0; island < std::size_t(islands); ++island) rigidVelocitiesOut(island);
    }

    void World::Impl::endRigidRows() {
        for (const RigidRow &r : rigidRows) {
            ContactData &c = contacts[std::size_t(r.contact)];
            c.ln = r.ln;
            c.lt1 = r.lt1;
            c.lt2 = r.lt2;
            c.lnMax = r.lnMax;
            if (r.turn >= 0) {
                const RigidTurn &t = rigidTurns[std::size_t(r.turn)];
                c.lr1 = t.lr1;
                c.lr2 = t.lr2;
                c.ls = t.ls;
            }
        }
    }

} // namespace hf
