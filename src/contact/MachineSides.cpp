#include <algorithm>
#include <cstddef>
#include <vector>

#include "math/Dense.hpp"
#include "world/WorldImpl.hpp"

namespace hf {

    namespace {

        // This sub-step's slot for one machine link's response, taken the first time a contact asks for it; `fresh`
        // when it was taken now and is still to be worked out.
        int responseSlot(World::Impl &I, int mi, int link, bool &fresh) {
            MachineData &md = I.machines[std::size_t(mi)];
            if (md.response.size() != md.m.art.links.size()) md.response.assign(md.m.art.links.size(), -1);
            int &at = md.response[std::size_t(link)];
            fresh = at < 0;
            if (fresh) {
                LinkResponse R;
                R.link = link;
                R.off = md.responseArena.size();
                md.responseArena.resize(R.off + 6 * std::size_t(md.m.dofs()));
                at = int(md.responses.size());
                md.responses.push_back(R);
            }
            return at;
        }

        void workOut(MachineData &md, int at) {
            LinkResponse &R = md.responses[std::size_t(at)];
            md.m.linkResponse(R.link, md.responseArena.data() + R.off, R.held, R.unheld);
        }

        int responseFor(World::Impl &I, int mi, int link) {
            bool fresh = false;
            const int at = responseSlot(I, mi, link, fresh);
            if (fresh) workOut(I.machines[std::size_t(mi)], at);
            return at;
        }

        const LinkResponse &responseOf(const World::Impl &I, const MachineSide &s) {
            return I.machines[std::size_t(s.machine)].responses[std::size_t(s.response)];
        }

        double quadratic(const double M[6][6], const Force &a, const Force &b) {
            double s = 0.0;
            for (int r = 0; r < 6; ++r)
                for (int c = 0; c < 6; ++c) s += component(a, r) * M[r][c] * component(b, c);
            return s;
        }

        Motion times(const double M[6][6], const Force &f) {
            double out[6];
            for (int r = 0; r < 6; ++r) {
                out[r] = 0.0;
                for (int c = 0; c < 6; ++c) out[r] += M[r][c] * component(f, c);
            }
            return {Vec3{out[0], out[1], out[2]}, Vec3{out[3], out[4], out[5]}};
        }

        int rowsOf(const ContactPrep &p) { return p.turns ? 6 : 3; }

        // The rows' directions as wrenches at x (about O): forces along n, t1, t2, then torques about t1, t2, n.
        void wrenchesAt(const ContactPrep &p, const ContactData &c, const Vec3 &x, double sign, Force *psi) {
            psi[0] = sign * pointForce(x, c.n);
            psi[1] = sign * pointForce(x, p.t1);
            psi[2] = sign * pointForce(x, p.t2);
            psi[3] = Force{sign * p.t1, Vec3{}};
            psi[4] = Force{sign * p.t2, Vec3{}};
            psi[5] = Force{sign * c.n, Vec3{}};
        }

        // The contact rows' mobility through its machine ends: with the loops held, and let go for the floor.
        struct Mobility {
            double held[6] = {}, unheld[6] = {}, held12 = 0.0;
        };

        // An end on a machine link: no solve of its own, the link's response carries it. Its wrenches are the
        // caller's to write.
        MachineSide &linkSide(World::Impl &I, ContactPrep &p, int machine, int link) {
            MachineSide &s = p.sides[p.ns++];
            s.machine = machine;
            s.response = responseFor(I, machine, link);
            s.n = I.machines[std::size_t(machine)].m.dofs();
            return s;
        }

        void addOwn(World::Impl &I, const ContactPrep &p, const MachineSide &s, Mobility &k) {
            const LinkResponse &R = responseOf(I, s);
            for (int x = 0; x < rowsOf(p); ++x) {
                k.held[x] += quadratic(R.held, s.psi[x], s.psi[x]);
                k.unheld[x] += quadratic(R.unheld, s.psi[x], s.psi[x]);
            }
            k.held12 += quadratic(R.held, s.psi[1], s.psi[2]);
        }

        // Two ends on one machine: a push on either link moves the other, so the pair's mobility has a cross term.
        // Without it, two links a loop locks together would look free to each other.
        void addCross(World::Impl &I, const ContactPrep &p, const MachineSide &sa, const MachineSide &sb, Mobility &k) {
            const LinkResponse &Ra = responseOf(I, sa), &Rb = responseOf(I, sb);
            const MachineData &md = I.machines[std::size_t(sa.machine)];
            const Articulation &art = md.m.art;
            double H[6][6]; // a's twist from a unit wrench on b
            for (int col = 0; col < 6; ++col) {
                const double *Z = md.responseArena.data() + Rb.off + std::size_t(col) * std::size_t(sb.n);
                const Motion t = art.twistOf(Ra.link, Z);
                for (int r = 0; r < 6; ++r) H[r][col] = component(t, r);
            }
            for (int x = 0; x < rowsOf(p); ++x) k.held[x] += 2.0 * quadratic(H, sa.psi[x], sb.psi[x]);
            k.held12 += quadratic(H, sa.psi[1], sb.psi[2]) + quadratic(H, sa.psi[2], sb.psi[1]);
        }

        void addMobility(ContactPrep &p, const Mobility &k) {
            const auto floored = [&](int x) { return std::max(k.held[x], kLockedMobility * k.unheld[x]); };
            p.kn += floored(0);
            p.kt1 += floored(1);
            p.kt2 += floored(2);
            p.kt12 += k.held12;
            if (p.turns) {
                p.kr1 += floored(3);
                p.kr2 += floored(4);
                p.ks += floored(5);
            }
        }

        // A belt's end pushes its guide at the axle, so the guide's suspension carries it and its spin doesn't count
        // the belt's speed twice. The carrier takes the push's moment about the axle, and the pull along the belt
        // turns the belt's link against the carrier. Three links of one machine: its rows are written over the
        // machine's whole velocity once, rather than swept a link at a time.
        void addGripRows(World::Impl &I, ContactPrep &p, const ContactData &c, std::size_t &dense) {
            const BeltSlot &belt = I.belts[std::size_t(c.grip.belt)];
            const Group &guide = I.groups[std::size_t(p.b)], &carrier = I.groups[std::size_t(I.carrierGroup(belt))];
            MachineData &md = I.machines[std::size_t(guide.machine)];
            Machine &m = md.m;
            const Articulation &art = m.art;
            const std::size_t n = std::size_t(m.dofs());
            const Vec3 axle = guide.c + c.grip.axle, lever = p.r2 - c.grip.axle;
            const Vec3 axis = art.links[std::size_t(belt.link)].R * Vec3{1.0, 0.0, 0.0};
            const bool onCarrier = carrier.machine == guide.machine && !carrier.frozen;
            const Vec3 along[3] = {c.n, p.t1, p.t2};
            p.denseMachine = guide.machine;
            p.denseOff = dense;
            dense += 6 * n;
            double *g = md.responseArena.data() + p.denseOff;
            Mobility k;
            for (int x = 0; x < 3; ++x) {
                double *gx = g + std::size_t(x) * n, *wx = g + std::size_t(3 + x) * n;
                const double pull = dot(along[x], c.grip.way) * belt.radius;
                art.addPointRow(guide.link, axle, along[x], 1.0, gx);
                art.addAngularRow(belt.link, axis, pull, gx);
                if (onCarrier) {
                    const Vec3 turn = cross(lever, along[x]) - pull * axis;
                    const double size = length(turn);
                    if (size > 0.0) art.addAngularRow(carrier.link, turn / size, size, gx);
                }
                k.unheld[x] = m.mobility(gx, wx);
                k.held[x] = dot(gx, wx, n);
            }
            k.held12 = dot(g + n, g + 5 * n, n);
            addMobility(p, k);
        }

    } // namespace

    // Every link this sub-step's contacts in the island will ask for, worked out machine by machine side by side on the
    // host's workers: a machine's links share its scratch, so each machine's go in turn. One missed here is worked out
    // when asked for. fresh holds machine then response, a pair each.
    void prepareResponses(World::Impl &I, std::size_t island) {
        const bool share = I.shareInside();
        std::vector<int> &fresh = I.freshResponses;
        fresh.clear();
        for (int ci = I.contactStart[island]; ci < I.contactStart[island + 1]; ++ci) {
            const ContactData &c = I.contacts[std::size_t(ci)];
            if (c.machine >= 0) continue;
            for (int gi : {c.ga, c.gb}) {
                const Group &g = I.groups[std::size_t(gi)];
                if (machineOf(g) < 0) continue;
                if (!share) {
                    responseFor(I, g.machine, g.link);
                    continue;
                }
                bool taken = false;
                const int at = responseSlot(I, g.machine, g.link, taken);
                if (!taken) continue;
                fresh.push_back(g.machine);
                fresh.push_back(at);
            }
        }
        if (!share) return;
        // Grouped by machine, each group's in the order they were taken.
        const std::size_t count = fresh.size() / 2;
        std::vector<int> &order = I.freshOrder;
        order.resize(count);
        for (std::size_t k = 0; k < count; ++k) order[k] = int(k);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            const int ma = fresh[2 * std::size_t(a)], mb = fresh[2 * std::size_t(b)];
            return ma != mb ? ma < mb : a < b;
        });
        std::vector<int> &starts = I.freshStarts;
        starts.clear();
        const auto machineAt = [&](std::size_t k) { return fresh[2 * std::size_t(order[k])]; };
        for (std::size_t k = 0; k < count; ++k)
            if (k == 0 || machineAt(k) != machineAt(k - 1)) starts.push_back(int(k));
        starts.push_back(int(count));
        const auto machine = [&](std::size_t m) {
            MachineData &md = I.machines[std::size_t(machineAt(std::size_t(starts[m])))];
            for (int k = starts[m]; k < starts[m + 1]; ++k)
                workOut(md, fresh[2 * std::size_t(order[std::size_t(k)]) + 1]);
        };
        const std::size_t machines = starts.size() - 1;
        if (machines >= 2 && count >= 4) {
            I.parallel(machines, machine);
            return;
        }
        for (std::size_t m = 0; m < machines; ++m) machine(m);
    }

    std::size_t gripColumns(const World::Impl &I, const ContactData &c) {
        if (c.grip.belt < 0) return 0;
        const Group &a = I.groups[std::size_t(c.ga)], &b = I.groups[std::size_t(c.gb)];
        if (machineOf(a) == b.machine || b.machine < 0) return 0;
        return 6 * std::size_t(I.machines[std::size_t(b.machine)].m.dofs());
    }

    void addMachineSides(World::Impl &I, ContactPrep &p, const ContactData &c, std::size_t &dense) {
        const Group &a = I.groups[std::size_t(p.a)], &b = I.groups[std::size_t(p.b)];
        if (machineOf(a) >= 0) {
            MachineSide &s = linkSide(I, p, a.machine, a.link);
            wrenchesAt(p, c, a.c + p.r1 - I.machines[std::size_t(a.machine)].m.art.O, -1.0, s.psi);
        }
        // A belt touching its own machine has no cross terms with its dense rows: there it is an ordinary contact.
        if (c.grip.belt >= 0 && machineOf(a) != b.machine) {
            addGripRows(I, p, c, dense);
        } else if (machineOf(b) >= 0) {
            MachineSide &s = linkSide(I, p, b.machine, b.link);
            wrenchesAt(p, c, b.c + p.r2 - I.machines[std::size_t(b.machine)].m.art.O, 1.0, s.psi);
        }
        // Each machine's mobility is floored as one, its ends' cross terms in it.
        if (p.ns == 2 && p.sides[0].machine == p.sides[1].machine) {
            Mobility k;
            addOwn(I, p, p.sides[0], k);
            addOwn(I, p, p.sides[1], k);
            addCross(I, p, p.sides[0], p.sides[1], k);
            addMobility(p, k);
        } else {
            for (int i = 0; i < p.ns; ++i) {
                Mobility k;
                addOwn(I, p, p.sides[i], k);
                addMobility(p, k);
            }
        }
    }

} // namespace hf

namespace hf {

    namespace {

        void flushRun(World::Impl &I, int mi, bool pseudo) {
            MachineData &md = I.machines[std::size_t(mi)];
            LinkRun &run = md.runs[pseudo];
            if (run.response < 0) return;
            const LinkResponse &R = md.responses[std::size_t(run.response)];
            md.m.applyWrench(md.responseArena.data() + R.off, run.F, pseudo);
            run.response = -1;
        }

        // The run on this link: its twist read once, then kept current by the impulses swept into it.
        LinkRun &runOn(World::Impl &I, int mi, int response, bool pseudo) {
            MachineData &md = I.machines[std::size_t(mi)];
            LinkRun &run = md.runs[pseudo];
            if (run.response != response) {
                flushRun(I, mi, pseudo);
                const Machine &m = md.m;
                const LinkResponse &R = md.responses[std::size_t(response)];
                run.response = response;
                run.V = m.art.twistOf(R.link, pseudo ? m.pseudo().data() : m.art.qdot.data());
                run.F = Force{};
            }
            return run;
        }

    } // namespace

    void machineVelocity(World::Impl &I, const ContactPrep &p, bool pseudo, int rows, double *v) {
        for (int k = 0; k < p.ns; ++k) {
            const MachineSide &s = p.sides[k];
            const Motion &V = runOn(I, s.machine, s.response, pseudo).V;
            for (int r = 0; r < rows; ++r) v[r] += dot(V, s.psi[r]);
        }
        if (p.denseMachine < 0) return;
        // A run on the machine has impulses not yet in its velocity: in first, and its twist read again after.
        flushRun(I, p.denseMachine, pseudo);
        const MachineData &md = I.machines[std::size_t(p.denseMachine)];
        const Machine &m = md.m;
        const std::size_t n = std::size_t(m.dofs());
        const double *x = pseudo ? m.pseudo().data() : m.art.qdot.data();
        for (int r = 0; r < std::min(rows, 3); ++r)
            v[r] += dot(md.responseArena.data() + p.denseOff + std::size_t(r) * n, x, n);
    }

    void machineImpulse(World::Impl &I, const ContactPrep &p, bool pseudo, int rows, const double *l) {
        for (int k = 0; k < p.ns; ++k) {
            const MachineSide &s = p.sides[k];
            Force f{};
            for (int r = 0; r < rows; ++r) f += l[r] * s.psi[r];
            LinkRun &run = runOn(I, s.machine, s.response, pseudo);
            run.F += f;
            run.V += times(responseOf(I, s).held, f);
        }
        if (p.denseMachine < 0) return;
        flushRun(I, p.denseMachine, pseudo);
        MachineData &md = I.machines[std::size_t(p.denseMachine)];
        const std::size_t n = std::size_t(md.m.dofs());
        for (int r = 0; r < std::min(rows, 3); ++r)
            if (l[r] != 0.0)
                md.m.applyContact(md.responseArena.data() + p.denseOff + std::size_t(3 + r) * n, l[r], pseudo);
    }

    void flushRuns(World::Impl &I, bool pseudo) {
        for (std::size_t mi = 0; mi < I.machines.size(); ++mi) flushRun(I, int(mi), pseudo);
    }

    void flushRuns(World::Impl &I, bool pseudo, const int *machines, int count) {
        for (int k = 0; k < count; ++k) flushRun(I, machines[k], pseudo);
    }

} // namespace hf
