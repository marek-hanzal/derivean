#include "sphere/fn/SphereLandformFlow.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "sphere/constant/Fluvial.hpp"
#include "sphere/type/SphereDetail.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::sim {
namespace {

// Shielding varies on a metre scale. The table keeps the per-vertex sweep
// in multiply/add arithmetic and uses the same exponential as the reach law.
double exposedRock(double cover) {
    constexpr int SamplesPerShieldingDepth = 64;
    constexpr int Samples = 16 * SamplesPerShieldingDepth;
    static const auto exposure = [] {
        std::array<double, Samples + 1> value{};
        for (int i = 0; i <= Samples; ++i)
            value[i] = exact::exp(-double(i) / SamplesPerShieldingDepth);
        return value;
    }();
    const double index = cover * (SamplesPerShieldingDepth / FluvialCoverShieldingM);
    if (index >= Samples) return 0.0;
    const int bin = int(index);
    return std::lerp(exposure[bin], exposure[bin + 1], index - bin);
}

struct FlowLinks {
    std::array<float, 6> share{};
    float slope{};
    uint8_t upstream{};
};

} // namespace

std::vector<LandformFlow> routeLandformRunoff(const SphereDetailGrid& grid,
                                            std::span<const LandformColumn> column,
                                            std::span<const LandformLayers> advected,
                                            Workers* workers) {
    const int n = int(column.size());
    std::vector<double> discharge(n);
    std::vector<float> z(n);
    std::vector<uint8_t> drains(n);
    std::vector<FlowLinks> links(n);
    std::vector<LandformFlow> result(n);

    const auto surface = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const auto& c = column[i];
            const auto& h = advected[i];
            z[i] = std::max(c.head, c.ground + h[0] + h[1] + h[2] + h[3]);
            drains[i] = c.solid && !c.submerged;
            discharge[i] = c.runoff;
        }
    };
    const auto prepare = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            auto& link = links[i];
            if (!drains[i]) continue;
            float total = 0.0f;
            for (size_t k = 0; k < grid.neighbors[i].size(); ++k) {
                const int j = grid.neighbors[i][k];
                if (j < 0) break;
                const float drop = z[i] - z[j];
                if (drop < 0.0f && drains[j]) ++link.upstream;
                if (drop <= 0.0f) continue;
                const float slope = drop * grid.inverseDistance[i][k];
                link.share[k] = slope;
                link.slope += slope * slope;
                total += slope;
            }
            // Split flow among all downhill faces. The near-equilateral
            // mesh uses equal contour widths (Quinn et al., credits/landscape.md).
            if (total <= 0.0f) continue;
            const float inverse = 1.0f / total;
            for (auto& share : link.share) share *= inverse;
            link.slope *= inverse;
        }
    };
    const auto parallel = [&](const auto& work) {
        if (workers && n >= 8192) workers->parallelFor(n, work, 4096);
        else work(0, n);
    };
    parallel(surface);
    parallel(prepare);

    // Descending links form a DAG. A fixed ready order gives the same
    // rounding and relief for any worker count.
    std::vector<int32_t> ready;
    ready.reserve(size_t(n));
    for (int i = 0; i < n; ++i)
        if (drains[i] && links[i].upstream == 0) ready.push_back(i);
    for (size_t next = 0; next < ready.size(); ++next) {
        const int i = ready[next];
        const auto& link = links[i];
        if (link.slope <= 0.0f) continue;
        for (size_t k = 0; k < link.share.size(); ++k) {
            const float part = link.share[k];
            if (part <= 0.0f) continue;
            const int j = grid.neighbors[i][k];
            discharge[j] += discharge[i] * part;
            if (drains[j] && --links[j].upstream == 0) ready.push_back(j);
        }
    }

    parallel([&](int begin, int end) {
        const double inverseWidth = 1.0 / grid.meanSpacing;
        for (int i = begin; i < end; ++i) {
            const double q = discharge[i];
            if (q <= 0.0) continue;
            const auto& c = column[i];
            const auto& h = advected[i];
            const double cover = std::max(0.0, double(c.base[2] + c.base[3] + h[2] + h[3]));
            const double exposure = exposedRock(cover);
            // Unit-discharge stream power weights within a parent reach.
            // The accepted source volume still comes from the regional solve.
            const double power = std::sqrt(q * inverseWidth) * links[i].slope;
            const double settling = FluvialSettlingMPerYear * grid.area[i];
            const double deposit = links[i].slope > 0.0f ? q * (settling / (q + settling)) : q;
            result[i] = {float(power * exposure), float(power * (1.0 - exposure)), float(deposit / grid.area[i])};
        }
    });
    return result;
}

} // namespace derivean::sim
