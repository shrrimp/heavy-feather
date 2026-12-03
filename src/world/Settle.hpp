#pragma once

#include <cstdint>

#include "hf/math/Quat.hpp"
#include "hf/math/Vec3.hpp"

// Settling: a body that buzzes in place, a few millimetres at a few hertz and never still, is told from one that is
// going somewhere by splitting its pose in two. The slow part is the pose low-passed twice below kSettleCutoff: it
// holds still while the body only oscillates, whatever mix of frequencies above the cutoff it oscillates at, and moves
// with anything slower, a swing or a creep. The fast part is what is left. Small fast, still slow, crossing its mean
// often enough and not growing, for long enough: the body is settled, and may sleep at the slow pose, its midpoint.
namespace hf {

    constexpr double kSettleHertz = 2.0;      // the slowest oscillation that is a buzz; anything slower is motion
    constexpr double kSettleCutoff = 0.5;     // Hz, of the low pass that finds the midpoint
    constexpr double kSettleAmplitude = 5e-3; // m, the most the fast part may reach from the midpoint
    constexpr double kSettleDrift = 5e-4;     // m, the most the midpoint may move while it settles,
    constexpr double kSettleCreep = 2.5e-4;   // m/s, and the most it may creep on top of that: a voxel in 200 s
    constexpr double kSettleWarm = 1.0;       // s the low pass takes to find the midpoint, before a run starts
    constexpr double kSettleBlock = 0.5;      // s: a run is judged over its last kSettleBlocks of these
    constexpr int kSettleBlocks = 3;
    constexpr double kSettleGrowth = 2.0; // the most the swing may grow from one block to the next
    constexpr double kSettleNoise = 2e-5; // m: the fast part this near zero is on neither side of it
    constexpr double kSettleStill = 5e-4; // m: a swing this small, at any frequency, is no swing at all
    constexpr double kSettleTurn = 0.5;   // rad from its reference before the turn is measured afresh

    struct Settle {
        bool tracking = false;
        bool settled = false;                  // the last sample's answer
        bool broke = false;                    // the last sample ended a run: too wide, moved, or growing
        bool held = false;                     // put at its midpoint: moved off it at all, it broke
        bool working = false, waiting = false; // its unit's, the last step: for the readout
        Quat ref{};                            // turns are measured from it
        Vec3 c1{}, c2{};                       // the centre of mass, low-passed once and twice
        Vec3 r1{}, r2{};                       // the turn from ref, likewise
        Vec3 anchorC{}, anchorR{};             // the slow part as the run began
        double age = 0.0;                      // s since the record began
        double quiet = 0.0;                    // s of this run
        double block = 0.0;                    // s into this block
        int blocks = 0;                        // full blocks in this run, at most kSettleBlocks
        double offset = 0.0;                   // the fast part this step
        // The fast part's largest, and its crossings of zero per axis, position then turn: this block, then the ones
        // before it.
        double peaks[kSettleBlocks + 1] = {};
        std::uint16_t crossings[kSettleBlocks + 1][6] = {};
        std::int8_t sign[6] = {};
    };

    // One step's pose into the record. True: settled.
    bool settleSample(Settle &s, const Vec3 &c, const Quat &q, double radius, double dt);
    void settleRestart(Settle &s);
    // Put at its midpoint to sleep: the record goes on from there, so a sleeper stepped beside something awake that
    // moves off it is seen to.
    void settleHold(Settle &s);
    Vec3 settleCentre(const Settle &s);
    Quat settleOrientation(const Settle &s);
    double settleAmplitude(const Settle &s); // the fast part's largest, over the blocks judged
    double settleHertz(const Settle &s);     // the fastest axis', likewise

} // namespace hf
