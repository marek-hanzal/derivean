#include "post-impact-melt-pressure/fn/MeasurePostImpactMeltPressure.hpp"

#include "post-impact-initial-state/fn/IntegratePostImpactMantleGravity.hpp"
#include "post-impact-melt-connection/fn/ComputePostImpactMeltFaceArea.hpp"

#include <cmath>
#include <numeric>

namespace derivean::simulation::postImpact {

std::optional<PostImpactMeltPressure> measurePostImpactMeltPressure(
    std::array<std::span<const mixtureRadialCooling::MixtureCoolingShell>, 2> columns,
    const PostImpactMeltPassage& passage, double surfaceEdgeLengthMeters) {
    if (columns[0].size() != columns[1].size() || !(passage.shallowDepthMeters >= 0.0) ||
        !(passage.deepDepthMeters > passage.shallowDepthMeters) ||
        !(passage.deepDepthMeters <= surfaceRadiusMeters - coreRadiusMeters) ||
        !std::isfinite(surfaceEdgeLengthMeters) || surfaceEdgeLengthMeters <= 0.0) {
        return std::nullopt;
    }

    PostImpactMeltPressure result;
    std::array<double, 2> pressureAtTopPascals{};
    double pressureDifferenceAtTopPascals = 0.0;
    double topDepthMeters = 0.0;
    double wetAreaSquareMeters = 0.0;
    for (std::size_t layer = 0; layer < columns[0].size(); ++layer) {
        const auto& first = columns[0][layer];
        const auto& second = columns[1][layer];
        const double bottomDepthMeters = first.inwardBoundaryDepthMeters;
        const double referenceVolume = first.volumePerSquareMeter;
        if (!(bottomDepthMeters > topDepthMeters && bottomDepthMeters <= passage.deepDepthMeters) ||
            bottomDepthMeters != second.inwardBoundaryDepthMeters || !(referenceVolume > 0.0) ||
            !std::isfinite(referenceVolume) || referenceVolume != second.volumePerSquareMeter ||
            first.constituentsPerSquareMeter.back().massKilograms != 0.0 ||
            second.constituentsPerSquareMeter.back().massKilograms != 0.0) {
            return std::nullopt;
        }

        const double firstMassPerSquareMeter = first.constituentsPerSquareMeter.front().massKilograms;
        const double secondMassPerSquareMeter = second.constituentsPerSquareMeter.front().massKilograms;
        const std::array densities{firstMassPerSquareMeter / referenceVolume,
                                   secondMassPerSquareMeter / referenceVolume};
        if (!std::isfinite(densities[0]) || !std::isfinite(densities[1]) || densities[0] < 0.0 || densities[1] < 0.0) {
            return std::nullopt;
        }
        const double densityDifference = (firstMassPerSquareMeter - secondMassPerSquareMeter) / referenceVolume;

        if (topDepthMeters >= passage.shallowDepthMeters) {
            const double midpointMeters = std::midpoint(topDepthMeters, bottomDepthMeters);
            const double areaSquareMeters = computePostImpactMeltFaceAreaSquareMeters(
                surfaceEdgeLengthMeters, surfaceRadiusMeters, topDepthMeters, bottomDepthMeters);
            const double midpointPotential = integratePostImpactMantleGravity(topDepthMeters, midpointMeters);
            // Integrate the pressure difference directly. Subtracting the full overburden pressures loses small
            // contrasts.
            const double differencePascals = pressureDifferenceAtTopPascals + densityDifference * midpointPotential;
            result.layers.push_back({topDepthMeters,
                                     bottomDepthMeters,
                                     areaSquareMeters,
                                     {pressureAtTopPascals[0] + densities[0] * midpointPotential,
                                      pressureAtTopPascals[1] + densities[1] * midpointPotential},
                                     differencePascals});
            wetAreaSquareMeters += areaSquareMeters;
            result.pressureForceTowardSecondNewtons += areaSquareMeters * differencePascals;
        } else if (bottomDepthMeters > passage.shallowDepthMeters) {
            return std::nullopt; // The resolved passage starts on a shell boundary.
        }

        if (bottomDepthMeters == passage.deepDepthMeters) {
            if (!(wetAreaSquareMeters > 0.0) || !std::isfinite(wetAreaSquareMeters) ||
                !std::isfinite(result.pressureForceTowardSecondNewtons)) {
                return std::nullopt;
            }
            result.areaWeightedPressureDifferencePascals =
                result.pressureForceTowardSecondNewtons / wetAreaSquareMeters;
            return result;
        }
        const double layerPotential = integratePostImpactMantleGravity(topDepthMeters, bottomDepthMeters);
        pressureAtTopPascals[0] += densities[0] * layerPotential;
        pressureAtTopPascals[1] += densities[1] * layerPotential;
        pressureDifferenceAtTopPascals += densityDifference * layerPotential;
        topDepthMeters = bottomDepthMeters;
    }
    return std::nullopt;
}

} // namespace derivean::simulation::postImpact
