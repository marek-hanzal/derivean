#include "free-surface-fracture/fn/EvaluateFreeSurfaceFractureScreening.hpp"

#include "edge-crack-bending/fn/CriticalBendingCrackDepthMeters.hpp"
#include "olivine-fracture/constant/OlivineOpeningToughness.hpp"

#include <cmath>

namespace derivean::application {
namespace {

void recordShallowerThreshold(FreeSurfaceCrackThreshold& threshold, double tensionPascals, double thicknessMeters,
    double westOffsetMeters, double toughnessPascalRootMeters) noexcept {
    threshold.hasTension = true;
    const auto depth = simulation::edgeCrackBending::criticalBendingCrackDepthMeters(
        tensionPascals, thicknessMeters, toughnessPascalRootMeters);
    if (depth && (!threshold.depthMeters || *depth < *threshold.depthMeters)) {
        threshold.depthMeters = depth;
        threshold.westOffsetMeters = westOffsetMeters;
    }
}

} // namespace

std::optional<FreeSurfaceFractureScreening> evaluateFreeSurfaceFractureScreening(
    std::span<const double> upperStressPascals, std::span<const double> skinThicknessesMeters, double cellLengthMeters) noexcept {
    using namespace simulation::olivineFracture;
    if (skinThicknessesMeters.size() < 3 || skinThicknessesMeters.size() - 2 != upperStressPascals.size() ||
        !std::isfinite(cellLengthMeters) || cellLengthMeters <= 0.0) return std::nullopt;

    FreeSurfaceFractureScreening screening{};
    for (std::size_t sample = 0; sample < upperStressPascals.size(); ++sample) {
        const double stress = upperStressPascals[sample];
        const double thickness = skinThicknessesMeters[sample + 1];
        if (!std::isfinite(stress) || !std::isfinite(thickness) || thickness <= 0.0) return std::nullopt;
        if (stress == 0.0) continue;

        const double westOffset = (static_cast<double>(sample) + 1.5) * cellLengthMeters;
        auto& atLowerToughness = stress > 0.0 ? screening.upperFaceAtLowerToughness : screening.lowerFaceAtLowerToughness;
        auto& atUpperToughness = stress > 0.0 ? screening.upperFaceAtUpperToughness : screening.lowerFaceAtUpperToughness;
        const double tension = std::abs(stress);
        recordShallowerThreshold(atLowerToughness, tension, thickness, westOffset, lowerOpeningToughnessPascalRootMeters);
        recordShallowerThreshold(atUpperToughness, tension, thickness, westOffset, upperOpeningToughnessPascalRootMeters);
    }
    return screening;
}

} // namespace derivean::application
