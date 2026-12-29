#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"

namespace derivean::engine::terrainArchetypes {

double evaluateArchetypeThreeDimensionalSignedDistanceDelta(const core::Vector3Double& queryWorldPositionMeters,
                                                            double queryElevationMeters,
                                                            double macroSurfaceElevationMeters,
                                                            const WorldArchetypeContext& worldContext,
                                                            const RegionalArchetypeWeights& regionalWeights,
                                                            double horizontalFilterWidthMeters) noexcept {
    static_cast<void>(queryWorldPositionMeters);
    static_cast<void>(queryElevationMeters);
    static_cast<void>(macroSurfaceElevationMeters);
    static_cast<void>(worldContext);
    static_cast<void>(horizontalFilterWidthMeters);

    if (regionalWeights.isFallback) {
        return 0.0;
    }
    switch (regionalWeights.primaryIdentifier) {
    case ArchetypeIdentifier::Fallback:
    case ArchetypeIdentifier::MoltenSilicateOcean:
    case ArchetypeIdentifier::LiquidWaterOcean:
        return 0.0;
    }
    return 0.0;
}

ArchetypeThreeDimensionalDetailSample evaluateArchetypeThreeDimensionalSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters,
    double macroSurfaceElevationMeters, const core::Vector3Double& outwardUnitNormalWorld, double upwardNormalCosine,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double horizontalFilterWidthMeters) noexcept {
    static_cast<void>(queryWorldPositionMeters);
    static_cast<void>(queryElevationMeters);
    static_cast<void>(macroSurfaceElevationMeters);
    static_cast<void>(outwardUnitNormalWorld);
    static_cast<void>(upwardNormalCosine);
    static_cast<void>(worldContext);
    static_cast<void>(horizontalFilterWidthMeters);

    ArchetypeThreeDimensionalDetailSample sample{};
    if (regionalWeights.isFallback) {
        return sample;
    }
    switch (regionalWeights.primaryIdentifier) {
    case ArchetypeIdentifier::Fallback:
    case ArchetypeIdentifier::MoltenSilicateOcean:
    case ArchetypeIdentifier::LiquidWaterOcean:
        return sample;
    }
    return sample;
}

} // namespace derivean::engine::terrainArchetypes
