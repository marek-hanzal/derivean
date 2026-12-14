#include "voxel-material/fn/DominantAppearance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "voxel-material/constant/AppearancePrecision.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <ranges>
#include <vector>

namespace derivean::render {
namespace {
double supportWeight(const VoxelMaterialSource& candidate, const VoxelMaterialSource& other) {
    const double temperatureDistance = std::abs(candidate.temperatureKelvin - other.temperatureKelvin) /
                                       std::min(candidate.temperatureKelvin, other.temperatureKelvin);
    const double liquidFractionDistance = std::abs(candidate.liquidVolumeFraction - other.liquidVolumeFraction);
    const double distance = std::max(temperatureDistance, liquidFractionDistance) / appearanceInputResolution;
    // Keep full support within one input step and fade it to zero over the next step.
    return std::clamp(2 - distance, 0.0, 1.0);
}
} // namespace

VoxelMaterialSource dominantAppearance(std::span<const AppearanceExposure> exposures) {
    std::vector<double> supportBySource;
    supportBySource.reserve(exposures.size());
    for (const auto& candidate : exposures) {
        world::CompensatedSum support;
        for (const auto& exposure : exposures) {
            world::accumulate(support, exposure.areaSquareMeters * supportWeight(candidate.source, exposure.source));
        }
        supportBySource.push_back(world::combined(support));
    }

    const double greatestSupport = *std::ranges::max_element(supportBySource);
    auto comparable =
        std::views::iota(std::size_t{0}, exposures.size()) | std::views::filter([&](auto index) {
            return greatestSupport - supportBySource[index] <= appearanceInputResolution * greatestSupport;
        });
    // A partition can change the largest patch while leaving the total support of a distinct state intact.
    const auto& winningState = exposures[*comparable.begin()].source;
    auto equivalent = comparable | std::views::filter([&](auto index) {
                          return 1 - supportWeight(winningState, exposures[index].source) <= appearanceInputResolution;
                      });
    const auto patchArea = [&](std::size_t index) {
        return exposures[index].largestPointAreaSquareMeters;
    };
    const double largestPatch = patchArea(*std::ranges::max_element(equivalent, {}, patchArea));
    const auto selected = std::ranges::find_if(equivalent, [&](auto index) {
        return largestPatch - patchArea(index) <= relativeAppearanceAreaRoundoff * largestPatch;
    });
    return exposures[*selected].source;
}
} // namespace derivean::render
