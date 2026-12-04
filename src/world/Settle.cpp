#include "world/Settle.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <numbers>

#include "math/Spatial.hpp"

namespace hf {

    namespace {

        void begin(Settle &s, const Vec3 &c, const Quat &q) {
            s = Settle{};
            s.tracking = true;
            s.ref = q;
            s.c1 = s.c2 = s.anchorC = c;
        }

        int signOf(double x) {
            if (x > kSettleNoise) return 1;
            if (x < -kSettleNoise) return -1;
            return 0;
        }

        // The blocks judged: this one and the full ones before it.
        int judged(const Settle &s) { return std::min(s.blocks, kSettleBlocks) + 1; }

        bool sample(Settle &s, const Vec3 &c, const Quat &q, double radius, double dt, const WorldSettings &w) {
            s.broke = false;
            Vec3 r = s.tracking ? rotationVectorOf(q * conjugate(s.ref)) : Vec3{};
            if (!s.tracking || length(r) > kSettleTurn) {
                begin(s, c, q);
                r = Vec3{};
            }
            const double a = dt / (dt + 1.0 / (2.0 * std::numbers::pi * kSettleCutoff));
            s.c1 += a * (c - s.c1);
            s.c2 += a * (s.c1 - s.c2);
            s.r1 += a * (r - s.r1);
            s.r2 += a * (s.r1 - s.r2);
            s.age += dt;

            const Vec3 fast = c - s.c2, turn = radius * (r - s.r2);
            const double amp = std::max(length(fast), length(turn));
            s.offset = amp;
            const double drift = w.settleDrift + w.settleCreep * s.quiet;
            if (s.held && (length(c - s.anchorC) > w.settleDrift || radius * length(r - s.anchorR) > w.settleDrift)) {
                settleRestart(s);
                s.broke = true;
                return false;
            }
            // The low pass still finding its way from where the record began.
            if (s.age < kSettleWarm) {
                settleRestart(s);
                return false;
            }
            if (amp > kSettleAmplitude || length(s.c2 - s.anchorC) > drift ||
                radius * length(s.r2 - s.anchorR) > drift) {
                settleRestart(s);
                s.broke = true;
                return false;
            }
            const double axes[6] = {fast.x, fast.y, fast.z, turn.x, turn.y, turn.z};
            for (int k = 0; k < 6; ++k) {
                const int sg = signOf(axes[k]);
                if (sg == 0) continue;
                if (s.sign[k] != 0 && sg != s.sign[k] && s.crossings[0][k] < 0xFFFF) ++s.crossings[0][k];
                s.sign[k] = std::int8_t(sg);
            }
            s.quiet += dt;
            s.block += dt;
            s.peaks[0] = std::max(s.peaks[0], amp);
            if (s.blocks > 0 && s.peaks[0] > kSettleGrowth * s.peaks[1] + kSettleNoise) {
                settleRestart(s);
                s.broke = true;
                return false;
            }
            if (s.block >= kSettleBlock) {
                for (int i = kSettleBlocks; i > 0; --i) {
                    s.peaks[i] = s.peaks[i - 1];
                    std::copy(std::begin(s.crossings[i - 1]), std::end(s.crossings[i - 1]), s.crossings[i]);
                }
                s.peaks[0] = 0.0;
                std::fill(std::begin(s.crossings[0]), std::end(s.crossings[0]), std::uint16_t(0));
                s.block = 0.0;
                s.blocks = std::min(s.blocks + 1, kSettleBlocks);
            }
            if (s.blocks < kSettleBlocks) return false;
            return settleAmplitude(s) <= w.settleStill || settleHertz(s) >= kSettleHertz;
        }

    } // namespace

    void settleRestart(Settle &s) {
        s.held = false;
        s.anchorC = s.c2;
        s.anchorR = s.r2;
        s.quiet = s.block = 0.0;
        s.blocks = 0;
        std::fill(std::begin(s.peaks), std::end(s.peaks), 0.0);
        for (auto &block : s.crossings) std::fill(std::begin(block), std::end(block), std::uint16_t(0));
    }

    void settleHold(Settle &s) {
        s.c1 = s.c2;
        s.r1 = s.r2;
        settleRestart(s);
        s.held = true;
    }

    bool settleSample(Settle &s, const Vec3 &c, const Quat &q, double radius, double dt, const WorldSettings &w) {
        s.settled = sample(s, c, q, radius, dt, w);
        return s.settled;
    }

    Vec3 settleCentre(const Settle &s) { return s.c2; }

    Quat settleOrientation(const Settle &s) { return normalize(rotationVector(s.r2) * s.ref); }

    double settleAmplitude(const Settle &s) { return *std::max_element(s.peaks, s.peaks + judged(s)); }

    double settleHertz(const Settle &s) {
        const double seconds = s.block + kSettleBlock * std::min(s.blocks, kSettleBlocks);
        if (!(seconds > 0.0)) return 0.0;
        int most = 0;
        for (int k = 0; k < 6; ++k) {
            int n = 0;
            for (int i = 0; i < judged(s); ++i) n += s.crossings[i][k];
            most = std::max(most, n);
        }
        return double(most) / (2.0 * seconds);
    }

} // namespace hf
