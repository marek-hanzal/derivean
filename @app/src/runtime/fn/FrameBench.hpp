#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::app {

struct FrameBench {
    int targetFrames{0};
    int warmupFrames{30};
    bool fly{false};
    double loadMs{0.0};
    int seenFrames{0};
    std::vector<double> frameMs;
    std::vector<double> simMs;

    [[nodiscard]] bool enabled() const noexcept { return targetFrames > 0; }

    void record(double wallMs, double nativeMs) {
        if (!enabled()) return;
        ++seenFrames;
        if (seenFrames <= warmupFrames) return;
        frameMs.push_back(wallMs);
        simMs.push_back(nativeMs);
    }

    [[nodiscard]] bool finished() const noexcept {
        return enabled() && int(frameMs.size()) >= targetFrames;
    }

    void printSummary() const {
        if (frameMs.empty()) return;
        auto pct = [](std::vector<double> v, double p) {
            std::sort(v.begin(), v.end());
            const size_t idx = std::min(v.size() - 1, size_t(std::floor(p * double(v.size() - 1))));
            return v[idx];
        };
        double sum = 0.0, simSum = 0.0, jitterSum = 0.0;
        int over16 = 0, over33 = 0;
        for (size_t i = 0; i < frameMs.size(); ++i) {
            sum += frameMs[i];
            simSum += simMs[i];
            if (frameMs[i] > 16.67) ++over16;
            if (frameMs[i] > 33.33) ++over33;
            if (i > 0) jitterSum += std::abs(frameMs[i] - frameMs[i - 1]);
        }
        const double n = double(frameMs.size());
        const double avg = sum / n;
        const double simAvg = simSum / n;
        double varSum = 0.0;
        for (double v : frameMs) varSum += (v - avg) * (v - avg);
        const double stddev = std::sqrt(varSum / n);
        const double jitterAbs = frameMs.size() > 1 ? jitterSum / double(frameMs.size() - 1) : 0.0;
        std::printf(
            "BENCH frames=%zu load_ms=%.1f | frame_ms avg=%.2f p50=%.2f p95=%.2f p99=%.2f max=%.2f "
            "| jitter_abs=%.2f stddev=%.2f over16=%d over33=%d "
            "| sim_ms avg=%.2f p50=%.2f p95=%.2f p99=%.2f max=%.2f\n",
            frameMs.size(), loadMs,
            avg, pct(frameMs, 0.50), pct(frameMs, 0.95), pct(frameMs, 0.99), pct(frameMs, 1.0),
            jitterAbs, stddev, over16, over33,
            simAvg, pct(simMs, 0.50), pct(simMs, 0.95), pct(simMs, 0.99), pct(simMs, 1.0));
    }
};

} // namespace derivean::app
