#pragma once

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>
#include <tuple>
#include <utility>
#include <vector>

#include "hf/World.hpp"
#include "solver/Machine.hpp"
#include "world/Settle.hpp"
#include "world/Storage.hpp"

namespace hf {

    // A joint end resolved onto the group it acts on.
    struct End {
        int group = 0;
        bool isStatic = true;
        Vec3 anchor{}; // in the group's frame, from its centre of mass
        Quat frame{};  // in the group's frame
    };

    struct JointRef {
        std::uint32_t joint = 0;
        End A, B;
        int linkA = -1, linkB = -1; // -1: a static end
        bool tree = false;
        bool duplicate = false;
        int treeLink = -1; // the child link of a tree joint
        double sign = 1.0; // the joint's own coordinate = sign × the articulation's
    };

    // What a machine is anchored on: a group that doesn't move with it, its root links' (link >= 0, whose pose the
    // articulation keeps as the anchor's) or, for a floating machine, its closures'. Moved, it carries the machine.
    struct Anchor {
        int group = 0;
        int link = -1;
        Vec3 c{}; // as last followed, when link < 0
        Quat q{};
    };

    // A run of contacts on one link, swept against its twist, written to the machine once the run ends.
    struct LinkRun {
        int response = -1;
        Motion V;
        Force F;
    };

    // A machine link's response to unit wrenches this sub-step (Machine::linkResponse), shared by its contacts: Z in
    // its machine's response arena at off, and the link's 6×6 inverse inertia with nothing held.
    struct LinkResponse {
        int link = -1;
        std::size_t off = 0;
        double held[6][6] = {}, unheld[6][6] = {};
    };

    struct MachineData {
        Machine m;
        std::vector<int> groupOfLink;
        std::vector<Anchor> anchors;
        bool anchored = false; // any of its joints holds it to something that doesn't move with it
        std::vector<JointRef> joints;
        std::vector<Force> fext;
        std::vector<RowState> velState, posState;
        std::vector<std::uint64_t> velTags, posTags;
        std::vector<int> driveRow; // per joint ref: its drive row, or -1
        // Each row's active set as last solved, sorted by tag: the next solve's warm start. Only the rows of the
        // last solve are kept, so a removed joint leaves nothing behind.
        std::vector<std::pair<std::uint64_t, RowState>> lastVel, lastPos;

        // Per link: its response this sub-step, in responses, or -1. The responses' Z, a belt grip's rows and the
        // springs' and swept ropes' rows on it live in its own arenas, so the island it is in builds them alone.
        std::vector<int> response;
        std::vector<LinkResponse> responses;
        std::vector<double> responseArena, arena;
        LinkRun runs[2]; // on its velocity, and on its pseudo-velocity
        // The contacts it solves with its joints: between two of its links, or one and the static world.
        std::vector<int> contacts;
        std::vector<int> ropes; // the ropes it solves with its joints: every moving point of theirs is one of its links
        // Its belts, each one's link after the groups' links: a belt's link stands for no group.
        struct BeltLink {
            int belt = 0;
            int link = 0;
        };
        std::vector<BeltLink> belts;
        int groupOf(std::size_t link) const { return link < groupOfLink.size() ? groupOfLink[link] : -1; }
        double correction = 0.0; // how far the position pass moved its links in the last sub-step, at most
        bool frozen = false;     // asleep this step, every link of it

        // Kept from step to step, so a warm step allocates nothing.
        std::vector<Motion> twists;
        std::vector<Vec3> c, v, w;
        std::vector<Quat> R;
        std::vector<double> row, errors, savedQ;
        std::vector<Quat> savedQRot;
    };

    struct ContactData {
        Contact in;
        int ga = 0, gb = 0; // groups
        Vec3 rA{}, rB{};    // the point from each group's centre, as the step began
        double depth0 = 0.0;
        Vec3 n{};
        double depth = 0.0; // refreshed every sub-step
        double ln = 0.0, lt1 = 0.0, lt2 = 0.0;
        double lr1 = 0.0, lr2 = 0.0, ls = 0.0; // angular impulses resisting rolling (about t1, t2) and spin (about n)
        double lnMax = 0.0, vnImpact = 0.0;
        // A contact solved in a machine's direct solve: that machine, its first row this sub-step (-1: none), and
        // the friction directions of its rows.
        int machine = -1, row = -1;
        Vec3 t1{}, t2{};
        int island = -1; // its moving end's
        // Sub-steps left of an impact: a gap closed in this one, and the next warm-starts with what stopped it.
        int impact = 0;
        bool fromKept = false; // the world kept it between sleepers: its impulses are its own warm start
        bool absorbed = false; // handed again for a contact the world keeps, which took its fresh look at it
        // On a running belt: its index, the guide carrying it, the guide's axle from its group's centre and the
        // belt's way there (world), as the step began. belt < 0: an ordinary contact.
        struct Grip {
            int belt = -1, guide = -1;
            Vec3 axle{}, way{};
        } grip;
    };

    // A contact end on a machine: its rows through the machine's mobility, n doubles each, in its arena as
    // gn, gt1, gt2, then W gn, W gt1, W gt2, and when the contact resists rolling or spin, the angular rows about t1,
    // t2 and n after them the same way.
    struct ContactBlock {
        int machine = -1;
        std::size_t off = 0;
        int n = 0;
    };

    // Two links of one machine its held rows lock together have ~0 relative mobility through W. Floored at this much
    // of their unconstrained mobility, far below any real mass ratio, a contact or spring between them stays finite.
    constexpr double kLockedMobility = 1e-7;

    // A contact's end on a machine link, through that link's shared response: its wrenches psi for n, t1, t2 and the
    // turn rows about t1, t2, n.
    struct MachineSide {
        int machine = -1;
        int response = -1;
        Force psi[6];
        int n = 0; // the machine's dofs
    };

    struct ContactPrep {
        int contact = 0;
        int a = 0, b = 0; // groups
        Mat3 invIwA{}, invIwB{};
        Vec3 r1{}, r2{}, t1{}, t2{};
        Vec3 r1cn{}, r2cn{}, r1ct1{}, r1ct2{}, r2ct1{}, r2ct2{};
        Vec3 imR1cn{}, imR2cn{}, imR1ct1{}, imR1ct2{}, imR2ct1{}, imR2ct2{};
        double imA = 0.0, imB = 0.0;
        double kn = 0.0, kt1 = 0.0, kt2 = 0.0;
        double kt12 = 0.0;  // t1 W t2, for the exact 2×2 friction solve on a machine end
        bool turns = false; // resists rolling or spin
        Vec3 imAr1{}, imAr2{}, imAs{}, imBr1{}, imBr2{}, imBs{}; // each end's I⁻¹ along t1, t2 and n
        double kr1 = 0.0, kr2 = 0.0, ks = 0.0;
        SoftParams soft;
        double vtarget = 0.0, refLn = 0.0, posBias = 0.0, pseudo = 0.0;
        bool spring = false; // compliant and within its sink: a spring this sub-step
        // Which ends the sweeps write: a moving rigid group. A static, sleeping or machine end is only read, so
        // nothing a row computes ever lands in a group that another island reads.
        bool writeA = false, writeB = false;
        int ns = 0;
        MachineSide sides[2];
        // A belt's end: its rows over its machine's whole velocity, each row's g and then W g, three of each, in
        // responseArena at denseOff. -1: none.
        int denseMachine = -1;
        std::size_t denseOff = 0;
    };

    // A spring between bodies that aren't in one machine: a soft row swept with the contacts. Its velocity is
    // vA - vB along n at the anchors; a machine end keeps g then W g in its machine's arena.
    struct SpringPrep {
        int a = 0, b = 0;
        Vec3 n{}, r1{}, r2{}, imR1n{}, imR2n{};
        double imA = 0.0, imB = 0.0;
        double k = 0.0, gamma = 0.0, target = 0.0, lambda = 0.0;
        bool writeA = false, writeB = false; // as a contact's
        int nb = 0;
        ContactBlock blocks[2];
    };

    // A swept rope's row on one group that isn't a machine link: how its velocity and spin make the slack shrink (J,
    // summed over the rope's points on it) and, for a moving group it writes, what an impulse does to them.
    struct RopeEnd {
        int group = 0;
        int slot = -1; // its solver body, on a rigid island's lean path
        Vec3 lin{}, ang{};
        Vec3 imLin{}, imAng{};
        bool write = false;
    };

    // Ropes.cpp: a rope that isn't inside one machine, this sub-step: one row, J v + gamma λ = target with
    // 0 <= λ <= hi, J v the rate its slack grows by the bodies' motion. Its rigid groups in ropeEnds, its machines (g
    // then W g in each one's arena) in ropeBlocks. The ropes of an island are solved together, exactly: see sweepRopes.
    struct RopePrep {
        int rope = 0;
        int endBegin = 0, endCount = 0, blockBegin = 0, blockCount = 0;
        double k = 0.0, gamma = 0.0, target = 0.0, hi = 0.0, lambda = 0.0;
        double posTarget = 0.0, pseudo = 0.0; // its position row, a stretched rope without a spring
    };

    // RigidRows.cpp: what a rigid island's contact rows push. A body that moves this step gets its own slot, and
    // anything else they touch (the ground, a sleeper, a kinematic body) a slot that is only ever read.
    struct SolverBody {
        Vec3 v{}, w{}, pv{}, pw{};
        Mat3 invI{}; // world, as the step began; zero for a body that doesn't move
        double invMass = 0.0;
        int group = 0;
        bool moves = false;
        bool pulled = false; // by a swept rope
    };

    // A contact in a rigid island, lean: built once a step, its lever arms and masses held for the step, only its
    // depth refreshed each sub-step. Its impulses live here until the step is done.
    struct RigidRow {
        int contact = 0;
        int a = 0, b = 0; // solver bodies
        Vec3 n{}, t1{}, t2{}, r1{}, r2{};
        double kn = 0.0, kt1 = 0.0, kt2 = 0.0;
        double friction = 0.0;
        double ln = 0.0, lt1 = 0.0, lt2 = 0.0, lnMax = 0.0, refLn = 0.0;
        double vtarget = 0.0, posBias = 0.0, pseudo = 0.0, massCoeff = 1.0, impulseCoeff = 0.0;
        int turn = -1;           // into rigidTurns, when it resists rolling or spin
        std::uint8_t active = 0; // swept this sub-step: touching, or a gap it can reach
        std::uint8_t spring = 0; // compliant and within its sink
    };

    struct RigidTurn {
        double kr1 = 0.0, kr2 = 0.0, ks = 0.0;
        double lr1 = 0.0, lr2 = 0.0, ls = 0.0;
        double rolling = 0.0, spinning = 0.0;
    };

    // RigidRows.cpp: one contact row of an island solved exactly in place of the sweep.
    struct ExactRow {
        int a = 0, b = 0;                // solver bodies
        Vec3 lin{}, angA{}, angB{};      // J is (-lin, -angA) on a and (lin, angB) on b
        Vec3 dvA{}, dwA{}, dvB{}, dwB{}; // what a unit impulse does to each end
        double target = 0.0, relEps = 0.0, anchor = 0.0;
        double lo = 0.0, hi = 0.0;
        Follow follow;
        bool pairedWithNext = false; // with the next row, a friction or rolling pair kept in its circle
        bool proximal = true;        // false for a spring, whose anchor stays at zero
    };

    // A grab on a free body this sub-step: soft rows along the world's axes, then about them, swept with the contacts,
    // each set held within its cap together.
    struct GrabPrep {
        int grab = 0, group = 0;
        Vec3 r{}; // the grabbed point from the group's centre
        double k[6] = {}, gamma[6] = {}, target[6] = {}, lambda[6] = {};
        bool turns = false;
        Mat3 invIw{};
    };

    // Sleep.cpp: a link between two dynamic groups, through the host's contacts or a joint, for the flood.
    struct SleepLink {
        int a = 0, b = 0;
        bool touching = false;    // a contact this step
        bool approaching = false; // and closing
        bool conducts = false;    // touching now or a step or two ago: force travels across it
        bool jointed = false;
    };

    // When two bodies last touched, so that a support that stops touching wakes what it held.
    struct Touch {
        std::uint64_t a = 0, b = 0; // each body's index and generation, a < b
        std::uint64_t step = 0;
        bool operator<(const Touch &o) const { return std::tie(a, b) < std::tie(o.a, o.b); }
    };

    struct ContactKey {
        BodyId a, b;
        std::uint64_t feature = 0;
        bool operator==(const ContactKey &) const = default;
        bool operator<(const ContactKey &o) const {
            return std::tie(a.index, a.generation, b.index, b.generation, feature) <
                   std::tie(o.a.index, o.a.generation, o.b.index, o.b.generation, o.feature);
        }
    };

    // Last step's impulses on a contact, found again by its key.
    struct WarmStart {
        ContactKey key;
        double ln = 0.0, lt1 = 0.0, lt2 = 0.0, lr1 = 0.0, lr2 = 0.0, ls = 0.0;
        bool operator<(const WarmStart &o) const { return key < o.key; }
    };

    // Ropes.cpp: a rigid rope's position row target, and any rope's velocity row (gamma, target) for an effective
    // inverse mass k, J v the rate its slack grows by the bodies' motion.
    double positionTarget(const RopeSlot &r, double h);
    void ropeSlackRow(const RopeSlot &r, double k, double h, double &gamma, double &target);
    // A cord's slack row, a rope's or a belt's: length out, span as it lies, and how fast spools pay it out.
    struct Slack {
        double length = 0.0, span = 0.0;
        double stiffness = 0.0, damping = 0.0;
        double lengthRate = 0.0;
    };
    void slackRow(const Slack &s, double k, double h, double &gamma, double &target);

    // MachineSides.cpp: a contact's machine sides. The rows are n, t1, t2 and then the turn rows r1, r2, s; velocities
    // add into v, impulses come in l. pseudo picks the position pass's pseudo-velocity over the velocity. Anything
    // that reads or writes a machine's velocity directly must flush the runs first.
    // A belt's grip on its guide is written over the guide's machine's whole velocity: 6 × its dofs doubles in the
    // response arena, taken at `dense`, which moves past them. gripColumns is how many a contact will take there.
    std::size_t gripColumns(const World::Impl &I, const ContactData &c);
    void addMachineSides(World::Impl &I, ContactPrep &p, const ContactData &c, std::size_t &dense);
    void prepareResponses(World::Impl &I, std::size_t island);
    void workOutFresh(World::Impl &I, std::size_t k); // the k-th response prepareResponses only took
    void machineVelocity(World::Impl &I, const ContactPrep &p, bool pseudo, int rows, double *v);
    void machineImpulse(World::Impl &I, const ContactPrep &p, bool pseudo, int rows, const double *l);
    void flushRuns(World::Impl &I, bool pseudo);
    void flushRuns(World::Impl &I, bool pseudo, const int *machines, int count);

    // Indices sorted into islands, each island's in the order they came: island i's are order[start[i]] up to
    // order[start[i + 1]]. One left out has island -1.
    struct ByIsland {
        std::vector<int> start, order, heads;
        template <class F>
        void build(std::size_t islands, std::size_t count, F &&islandOf) {
            start.assign(islands + 1, 0);
            for (std::size_t k = 0; k < count; ++k)
                if (const int i = islandOf(k); i >= 0) ++start[std::size_t(i) + 1];
            for (std::size_t i = 1; i <= islands; ++i) start[i] += start[i - 1];
            order.resize(std::size_t(start[islands]));
            heads.assign(start.begin(), start.end() - 1);
            for (std::size_t k = 0; k < count; ++k)
                if (const int i = islandOf(k); i >= 0) order[std::size_t(heads[std::size_t(i)]++)] = int(k);
        }
        std::span<const int> of(std::size_t island) const {
            return {order.data() + start[island], std::size_t(start[island + 1] - start[island])};
        }
    };

    // An island's share of a buffer the step sized for every island at once, as much as it could ever need: filled
    // like a vector, never past its room, so the island's thread writes nothing another reads.
    template <class T>
    struct Slice {
        T *at = nullptr;
        std::size_t count = 0, room = 0;

        void bind(std::vector<T> &buffer, std::size_t begin, std::size_t end) {
            at = buffer.data() + begin;
            room = end - begin;
            count = 0;
        }
        void clear() { count = 0; }
        void push_back(const T &v) {
            assert(count < room);
            at[count++] = v;
        }
        // Grown, the new slots are as new.
        void resize(std::size_t n) {
            assert(n <= room);
            for (std::size_t k = count; k < n; ++k) at[k] = T{};
            count = n;
        }
        std::size_t size() const { return count; }
        bool empty() const { return count == 0; }
        T *data() { return at; }
        T *begin() { return at; }
        T *end() { return at + count; }
        const T *begin() const { return at; }
        const T *end() const { return at + count; }
        T &back() { return at[count - 1]; }
        T &operator[](std::size_t k) { return at[k]; }
        const T &operator[](std::size_t k) const { return at[k]; }
    };

    // One island's rows this sub-step, built and swept by whichever thread takes the island: its contacts' (in the
    // contacts' order), its loose springs', its swept ropes' and its grabs'; a rigid island's impacts.
    struct IslandRows {
        Slice<ContactPrep> prep;
        Slice<SpringPrep> springs;
        Slice<RopePrep> ropes;
        Slice<RopeEnd> ropeEnds;
        Slice<ContactBlock> ropeBlocks;
        Slice<int> ropeParts; // where each set of ropes coupled through what they move starts, and where the last ends
        Slice<double> ropeS;  // each set's couplings, m × m, one after another
        Slice<GrabPrep> grabs;
        Slice<int> impacts;  // a rigid island's rows taking an impact
        Slice<int> pulled;   // and its rows on a body one of its ropes pulls
        int rigidRows = 0;   // and how many it sweeps
        double laps[5] = {}; // its phases' time this pass, when the step is timed
    };

    struct HF_NO_EXPORT World::Impl {
        WorldSettings settings;
        std::vector<BodySlot> bodies;
        std::vector<JointSlot> joints;
        std::vector<GrabSlot> grabs;
        std::vector<RopeSlot> ropes;
        std::vector<BeltSlot> belts;
        std::vector<std::uint32_t> freeBodies, freeJoints, freeGrabs, freeRopes, freeBelts;
        std::vector<Group> groups; // 0: the world
        std::vector<MachineData> machines;
        std::vector<JointRef> looseSprings; // springs not inside one machine, solved in the contact sweep
        // Every group and machine rebuilt, as a weld changing needs. Short of that, only the machines of the groups
        // touched: what a joint changing, or a body joining or leaving one, needs.
        bool dirty = true;
        std::vector<int> touched, touchedMachines, freeGroups;
        std::vector<std::uint8_t> machineMark;
        double h = 0.0;
        double stepDt = 0.0;              // the last step's
        std::vector<ContactForce> pushes; // contactForces, built when asked once a step
        bool pushesFresh = false;

        std::vector<ContactData> contacts;
        std::vector<int> steppedRopes;   // Ropes.cpp: this step's
        std::vector<RopeId> brokenRopes; // the last step's
        std::vector<BeltId> brokenBelts;
        std::vector<IslandRows> islandRows; // per island, its share of the buffers below
        std::vector<ContactPrep> prepBuffer;
        std::vector<SpringPrep> springBuffer;
        std::vector<RopePrep> ropeBuffer;
        std::vector<RopeEnd> ropeEndBuffer;
        std::vector<ContactBlock> ropeBlockBuffer;
        std::vector<double> ropeSBuffer;
        std::vector<int> ropePartBuffer;
        std::vector<GrabPrep> grabBuffer;
        std::vector<int> impactBuffer, pulledBuffer;
        // prepareResponses and prepareContacts sharing out one island's work.
        std::vector<int> freshResponses, prepContact, prepNow, prepLater;
        std::vector<std::size_t> prepDense;
        std::vector<WarmStart> warm; // sorted by key
        // Contacts between bodies that are all asleep or static, kept from step to step with their impulses, so the
        // host hands only pairs with an awake end. Sorted by key.
        std::vector<ContactData> kept, keptScratch, newlyKept;
        // This step's handed contacts by key, and which pairs were handed: open addressing, reused step to step.
        std::vector<int> handedByKey, handedByPair;
        std::vector<std::pair<std::uint64_t, std::uint64_t>> keptPairs; // built when a lost support needs them
        // The rows of machines just rebuilt, so their first solve still warm-starts.
        std::vector<std::pair<std::uint64_t, RowState>> carriedRows;
        std::vector<int> groupDepth;
        std::vector<std::size_t> depthStart;
        std::vector<ContactData> contactScratch;
        WorldStats stats;

        // Faults.cpp: what a faulted island is put back to, and what the host is told.
        struct DriveSave {
            std::uint32_t joint = 0;
            JointSlot slot;
        };
        struct FaultSite {
            int island = -1;
            int group = -1; // the offending group, whose first body the fault names; -1: named already
        };
        std::vector<DriveSave> driveSaves; // the stepped machines' joints, as the step began
        std::vector<Fault> faults;         // this step's, and where each was found
        std::vector<FaultSite> faultSites;
        std::vector<std::uint8_t> islandFaulted;
        std::vector<int> bodyOfGroup, islandBodies;
        int rejected = 0; // calls refused since the last step

        // Moves.cpp: what the host wrote since the last step, and what the last step moved.
        std::vector<std::uint32_t> written;
        std::vector<BodyId> movedBodies;
        int groupRebuilds = 0, machineRebuilds = 0; // since the last step
        std::vector<std::uint8_t> groupMark;

        std::uint64_t stepCount = 0;
        std::vector<std::uint32_t> reshapedBodies;
        std::vector<SleepLink> sleepLinks;
        std::vector<Touch> touches, touchScratch;
        std::vector<int> floodDepth, floodQueue, unitSteps, islandOf;
        int islands = 0;

        // Sleep.cpp: a step goes through what is awake, what was stirred since and what they reach, so a world asleep
        // costs next to nothing. Something changed wholesale, a body, a group or a flag, and the next step goes through
        // every body and group instead.
        bool everything = true;
        bool wholeStep = true;                    // this step's: everything, or nothing sleeps
        std::vector<std::uint32_t> stirred;       // woken, or to wake next step, since a step last looked
        std::vector<std::uint32_t> removedBodies; // since the last step: their kept contacts go
        std::vector<int> lastReached;             // the groups the last step reached, ascending
        std::vector<int> seedGroups, reachedGroups, kinematicGroups, steppedUnits, pending;
        std::vector<int> memberStart; // each group's bodies, from memberStart[g] in memberOf
        std::vector<std::uint32_t> memberOf;
        std::vector<int> keptStart, keptAt, jointStart, jointAt; // each body's kept contacts and joints, by index
        bool keptIndexed = false, jointsIndexed = false;
        // The flood's links: a group's, once it is reached, from linkFrom[g] to linkTo[g] in floodLinks. Those made
        // whole each step come first in sleepLinks, the ropes' and belts' from ropeLinksFrom, each group's from
        // cheapStart[g] in cheapAt.
        std::vector<int> floodLinks, linkFrom, linkTo, cheapStart, cheapAt;
        std::vector<std::pair<std::uint64_t, int>> linkOrder;
        std::vector<std::uint64_t> keptLinkStep, jointLinkStep; // the step each kept contact's and joint's link was made
        std::vector<int> keptLink, jointLink;
        std::size_t ropeLinksFrom = 0;
        bool everyLink = false; // this step's links all made at once
        // World::sleepChanges; from flipsCut on, those since the last step ended.
        std::vector<BodyId> flips;
        std::size_t flipsCut = 0;
        int asleepCount = 0;
        void wakeUp(BodySlot &b);
        void wakeUp(BodySlot *b) {
            if (b) wakeUp(*b);
        }
        void wakeNextStep(BodySlot &b);
        void setAsleep(BodySlot &b, bool asleep);
        void stir(BodySlot &b);
        // Each group's unit, a group or a whole machine, as Sleep.cpp counts them: -1 for a static one.
        std::vector<int> units;
        bool unitsStale = true;
        void refreshUnits();
        int unitOf(int group) const { return units[std::size_t(group)]; }
        std::span<const std::uint32_t> membersOf(int group) const {
            return {memberOf.data() + memberStart[std::size_t(group)],
                    std::size_t(memberStart[std::size_t(group) + 1] - memberStart[std::size_t(group)])};
        }
        void refreshEverything(); // members and kinematic groups, after everything changed
        void indexKept();
        void indexJoints();
        void dropKept(); // the kept contacts in pending, ascending
        // The host's workers, and whether this step's islands are many and busy enough to share them out.
        World::Parallel parallel;
        bool sideBySide = false;
        template <class F>
        void eachIslandOf(const std::vector<int> &list, F &&f) {
            if (sideBySide && parallel) {
                parallel(list.size(), [&](std::size_t k) { f(std::size_t(list[k])); });
                return;
            }
            for (int island : list) f(std::size_t(island));
        }
        // An island's stepped machines, in the order they always solve in.
        template <class F>
        void eachMachineOf(std::size_t island, F &&f) {
            for (int k = machineStart[island]; k < machineStart[island + 1]; ++k)
                f(machines[std::size_t(machineOrder[std::size_t(k)])]);
        }
        // This step's moving and kinematic groups, and its stepped machines. A step is two passes, each of its own
        // sub-steps: the machine islands', then the rigid islands'. Each moves its islands' groups and the kinematic
        // ones, each from where the step found it.
        std::vector<int> steppedGroups, steppedMachines;
        int pass = 0;                      // 0: the machine islands', 1: the rigid islands'
        std::vector<std::uint32_t> forced; // bodies with a force or torque for the next step
        // Per pass, its groups by island. A kinematic group read by one island only is that island's to move; one
        // read by none or several, loose, is moved by the pass, between its phases.
        ByIsland passGroups[2];
        std::vector<int> looseKinematic[2], kinematicOwner;
        bool kinematicShared[2] = {false, false}; // read by two islands or more: the islands go phase by phase
        // Per island, as beginContacts sorted them: its contacts and its machines, and whether it holds a machine;
        // its loose springs, stepped ropes, grabs and belts.
        std::vector<int> contactStart, machineStart, machineOrder, heads;
        std::vector<std::uint8_t> machineIsland;
        ByIsland springsByIsland, ropesByIsland, grabsByIsland, beltsByIsland, rigidBodiesByIsland;
        // Each pass's islands, the busiest first, and how busy each is: its contacts, and its machines' links.
        std::vector<int> passIslands[2];
        std::vector<double> islandWeight;
        // The islands shared out on the workers: no phase inside one shares out work of its own.
        bool islandsShared = false;
        bool shareInside() const { return parallel && !islandsShared; }
        std::vector<SolverBody> solverBodies;
        std::vector<RigidRow> rigidRows; // island by island (rigidStart)
        std::vector<RigidTurn> rigidTurns;
        std::vector<int> rigidStart, slotOfGroup;
        // Per island: a heavy body rests on a light one this step, and its contacts are solved exactly this sub-step;
        // and what its exact solves have cost this step, in passes of the largest size.
        std::vector<std::uint8_t> heavyIsland, exactIsland;
        std::vector<double> exactWork;
        // An island's exact solve and its rope block, being solved: a thread's own, as islands solve side by side.
        struct SolveScratch {
            std::vector<double> ropeA, ropeB, ropeLo, ropeHi, ropeX, ropeV;
            std::vector<std::pair<int, int>> ropeShares; // what each rope moves, and which rope
            std::vector<int> ropeRoot;
            std::vector<RopePrep> ropeSorted;
            std::vector<RowState> ropeState;
            BoxLcpScratch ropeLcp;
            std::vector<ExactRow> exactRows;
            std::vector<double> exactA, exactB, exactLo, exactHi, exactX, exactX0;
            std::vector<RowState> exactState;
            std::vector<Follow> exactFollow;
            BoxLcpScratch exactLcp;
        };
        static SolveScratch &scratch() {
            thread_local SolveScratch s;
            return s;
        }
        int rowsOfKind[2] = {0, 0}; // rigid, machine: the last sub-step's
        std::vector<std::uint8_t> seeded, reached, unitStepped, unitStill, unitAsleep, unitVetoed;
        // Per group, kept beside the groups rather than in them, out of the solver's way.
        std::vector<Settle> settles;
        std::vector<std::uint8_t> groupSettled, unitSettled, unitBusy, unitShook, unitRestless, unitSlow;
        int settledBodies = 0; // put to sleep at their midpoint this step

        BodySlot *body(BodyId id);
        const BodySlot *body(BodyId id) const;
        JointSlot *joint(JointId id);
        const JointSlot *joint(JointId id) const;
        RopeSlot *rope(RopeId id);
        const RopeSlot *rope(RopeId id) const;
        BeltSlot *belt(BeltId id);
        const BeltSlot *belt(BeltId id) const;
        double jointPosition(const JointSlot &j) const; // from the bodies' poses
        double jointVelocity(const JointSlot &j) const; // from the bodies' velocities
        // A joint's frame on a body in the world, and how it moves: its point's velocity, its angular velocity.
        void jointFrame(BodyId body, const Frame &f, Vec3 &p, Quat &q, Vec3 &v, Vec3 &w) const;

        // Groups.cpp
        void rebuildGroups();
        int addGroup(BodySlot &b); // a body alone: a group of its own, in place
        void freeGroup(int group);
        void setGroupMass(int group, const BodySlot &b);
        void touch(int group); // its machine, if any, and the one it may join, rebuilt before the next step
        void touchJoint(const JointDesc &d);
        void touchJointsOf(BodyId body);   // its joints' machines: it joins or leaves one
        void bodyMassChanged(BodySlot &b); // in place for a body alone in its group, else a rebuild
        void moveCenterOfMass(BodySlot &b, const Vec3 &centerOfMass); // its origin where it was
        template <typename Find>
        void placeWelds(Find &find);
        void bodyState(const BodySlot &b, Vec3 &c, Quat &q, Vec3 &v, Vec3 &w) const;

        // Machines.cpp
        void buildMachines(); // every machine, or only those of the touched groups
        void readState(MachineData &md);
        void writeVelocities(MachineData &md);
        void writePoses(MachineData &md);

        // MachineRows.cpp
        void beginDrives(double dt);
        void beginDrive(JointSlot &j, double dt);
        void solveInternal(MachineData &md);
        void grabRows(MachineData &md);
        void afterContacts(MachineData &md);
        void solvePositions(MachineData &md);
        void integrate(MachineData &md);

        // Contacts.cpp
        void beginContacts();
        void takeKept(); // the kept contacts the flood reached, into the step's
        void contactRows(MachineData &md);               // its direct contacts' velocity rows, beside its joints'
        void contactPositionRows(MachineData &md);       // and their position rows
        void recordContacts(MachineData &md);            // their answers, back into the contacts
        double contactDepth(const ContactData &c) const; // refreshed from the poses, after updateTurned
        void updateTurned(std::size_t island);           // its groups in this pass
        void prepareContacts(std::size_t island);
        void prepareSprings(std::size_t island);
        void prepareGrabs(std::size_t island);
        void sweepGrabs(IslandRows &rows);
        void solveContacts(std::size_t island);
        void relaxContacts(std::size_t island);
        void solveContactPositions(std::size_t island);
        void restitution();
        void storeContacts();
        void keepResting(); // once the step is done: contacts left between sleepers stay in the world

        // Ropes.cpp
        void beginRopes();         // once a step, in beginContacts: which are stepped, and how each is solved
        void layRope(RopeSlot &r); // as it lies: its bends and its span
        void measureRopes(std::size_t island); // each sub-step, before the machines' solves: the ropes as they lie
        void prepareRopes(std::size_t island); // the swept ones' rows, after the springs'
        void sweepRopeSet(IslandRows &rows, int begin, int n, const double *S, bool pseudo);
        void sweepRopes(IslandRows &rows, bool pseudo);
        void recordRopes(MachineData &md);   // the rows its solve held, read back
        void afterRopes(std::size_t island); // each sub-step, its velocities solved: the spools' length
        void endRopes();                     // once the step is done: peaks, breaks
        void wakeRope(const RopeSlot &r);
        bool ropeEngaged(const RopeSlot &r);
        double ropeSpanIn(const RopeSlot &r, const MachineData &md) { return spanIn(r.route, r.bends, false, md); }
        double spanIn(const std::vector<RopePoint> &route, const std::vector<RopeBendState> &bends, bool closed,
                      const MachineData &md);

        // Belts.cpp
        void touchBelt(const BeltSlot &b); // the machines it makes, rebuilt before the next step
        void wakeBelt(const BeltSlot &b);
        int carrierGroup(const BeltSlot &b) const; // 0 for the world
        // The groups a belt joins into one machine: its carrier's and its guides'; the static ones too.
        void beltGroups(const BeltSlot &b, std::vector<int> &out) const;
        void beginBelts();         // once a step, after the machines are read: which machine holds each, and where
        void layBelt(BeltSlot &b); // as it lies: its bends, its span
        void placeTeeth(BeltSlot &b);
        void measureBelts(std::size_t island); // each sub-step, before the machines' solves
        bool loopOf(const BeltDesc &desc, std::span<const BeltGuide> loop, BeltSlot &b) const;
        bool guidesHere(std::span<const BeltGuide> loop) const;
        ContactData::Grip gripOf(const Contact &k, const Group &guide) const;
        Vec3 gripVelocity(const ContactData &c) const; // the belt's at the point, on b's end
        void recordGrips(std::size_t island);          // each guide's push from its belt's contacts
        void recordBelts(MachineData &md);             // the rows its solve held, read back
        void endBelts(); // once the step is done, faults put back: how far each has run, what broke
        void removeBeltsOn(JointId hinge);
        void dropBelt(std::uint32_t index);
        // Where its link turns on its carrier's group, as a joint's end; and the link's state in the world, from the
        // belt's position and speed and its carrier's pose: what readState reads.
        End beltEnd(const BeltSlot &b) const;
        void beltLinkState(const BeltSlot &b, Vec3 &c, Quat &R, Vec3 &v, Vec3 &w) const;

        // RigidRows.cpp
        void beginRigidRows();                     // once a step, after beginContacts
        void prepareRigidRows(std::size_t island); // each sub-step, before the sweeps
        void solveRigidIsland(int island);         // its velocity sweeps
        void rigidPositions(int island);
        void relaxRigidIsland(int island);
        void exactVelocities(int island, bool relax);
        void exactPositions(int island);
        void solveExact(int island, bool pseudo);
        void rigidVelocitiesOut(std::size_t island); // the sweeps' answers, back into the groups
        void rigidPositionsOut(std::size_t island);
        void rigidRestitution();
        void endRigidRows(); // the impulses, back into the contacts
        void gatherPushes();

        // Faults.cpp
        template <typename T>
        T reject(T refused) {
            ++rejected;
            return refused;
        }
        void beginFaults(); // before beginDrives: what a fault puts back
        void afterPhase(FaultPhase phase, int substep);
        void checkFaults(FaultPhase phase); // a fault in each island that has a NaN, or at the end a body too fast
        void rollBack();                    // the faulted islands, as the step found them
        bool faulted(const Group &g) const {
            return g.island >= 0 && std::size_t(g.island) < islandFaulted.size() &&
                   islandFaulted[std::size_t(g.island)];
        }

        // Moves.cpp
        void build(); // the groups and machines, if anything changed them
        void noteWritten(BodySlot &b);
        // Moves the marked groups rigidly, taking the pose (fromC, fromQ) to (toC, toQ): positions turn about fromC,
        // velocities turn too. Their bodies are moved by the host: their contacts and machine rows start cold.
        void moveGroups(const std::vector<std::uint8_t> &mark, const Vec3 &fromC, const Quat &fromQ, const Vec3 &toC,
                        const Quat &toQ);
        void movedByHost(const std::vector<std::uint8_t> &mark); // their bodies written, cold, and awake
        bool followAnchors(MachineData &md); // carried along by a static anchor that moved: true if it was
        void liveAnchors(MachineData &md);   // a kinematic anchor's pose and motion, as they are now
        void carryAnchoredOn(int group);     // every machine anchored on the group, sleeping or not
        void markMachine(int machine, std::vector<std::uint8_t> &mark) const;
        void beginKinematic(double dt); // each kinematic group's velocity, to its target over the step
        void moveKinematic(Group &g, double t, bool last) const;
        void endStepBodies(); // what moved, and the host's writes forgotten

        // Sleep.cpp
        void beginSleep();            // who is stepped: the awake, and what they reach
        void endSleep();              // who falls asleep, and who lost the support they slept on
        void wakePartners(BodyId id); // whatever it touched lately
        void groupLinks(int group);   // its links, in the order they were made, into floodLinks

        // Step.cpp
        void step(double dt);
        void islandsOfPass(); // passGroups, the kinematic groups' owners
        // One phase of sub-step i of n for one island of this pass. kPhases of them make a sub-step.
        void phase(int which, std::size_t island, int i, int n);
        void loosePhase(int which, int i, int n); // the loose kinematic groups' part of it
    };

} // namespace hf
