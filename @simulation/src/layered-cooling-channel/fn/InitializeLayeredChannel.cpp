#include "layered-cooling-channel/fn/InitializeLayeredChannel.hpp"

#include "cooling-channel/fn/CoolingChannelThermodynamics.hpp"

#include <cmath>

namespace derivean::simulation::layeredCoolingChannel {

LayeredCoolingChannelState initializeLayeredChannel(const freeSurfaceChannel::FreeSurfaceChannelState& channel,
    double referenceDepthMeters, const conductiveLayerColumn::ConductiveColumnProperties& properties, unsigned int subdivisions) {
    LayeredCoolingChannelState result{};
    // Three cells through the one-second diffusion length. Grow deeper cells gradually to
    // resolve the steep early gradient without sampling the whole two metres at this resolution.
    constexpr double resolutionTimeSeconds = 1.0;
    constexpr double cellsPerDiffusionLength = 3.0;
    constexpr double thicknessGrowth = 1.4;
    const double diffusivity = properties.conductivityWattsPerMeterKelvin /
        (properties.densityKilogramsPerCubicMeter * properties.material.specificHeatCapacityJoulesPerKilogramKelvin);
    double thickness = std::sqrt(diffusivity * resolutionTimeSeconds) / cellsPerDiffusionLength;
    if (!(thickness > 0.0 && std::isfinite(thickness) && referenceDepthMeters > 0.0 &&
        std::isfinite(referenceDepthMeters)) || subdivisions == 0) return result;
    std::vector<double> fractions;
    double remainingDepth = referenceDepthMeters;
    while (remainingDepth > 0.0) {
        const double depth = remainingDepth < thickness * (1.0 + thicknessGrowth) ? remainingDepth : thickness;
        const double fraction = (depth / referenceDepthMeters) / static_cast<double>(subdivisions);
        fractions.insert(fractions.end(), subdivisions, fraction);
        remainingDepth -= depth;
        thickness *= thicknessGrowth;
    }
    const double massPerMeter = properties.densityKilogramsPerCubicMeter * properties.areaSquareMeters;
    const double startingSpecificEnthalpy = coolingChannel::specificLiquidEnthalpy(
        properties.material.phase.liquidusKelvin, properties.material);
    for (double offset : channel.cellSurfaceOffsetsMeters) {
        auto& column = result.columns.emplace_back();
        column.reserve(fractions.size());
        for (double fraction : fractions) {
            const double mass = massPerMeter * (referenceDepthMeters + offset) * fraction;
            column.push_back({mass, mass * startingSpecificEnthalpy});
        }
    }
    result.faceWeightedVelocitiesMetersPerSecond = channel.faceVelocitiesMetersPerSecond;
    result.faceDepthWeights.assign(channel.faceVelocitiesMetersPerSecond.size(), 1.0);
    return result;
}

} // namespace derivean::simulation::layeredCoolingChannel
