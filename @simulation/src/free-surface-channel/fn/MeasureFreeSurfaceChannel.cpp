#include "free-surface-channel/fn/MeasureFreeSurfaceChannel.hpp"

namespace derivean::simulation::freeSurfaceChannel {

FreeSurfaceChannelBalance measureFreeSurfaceChannel(
    const FreeSurfaceChannelGeometry& geometry, const FreeSurfaceChannelState& state) noexcept {
    const double massPerMeter = geometry.densityKilogramsPerCubicMeter * geometry.cellLengthMeters * geometry.widthMeters;
    FreeSurfaceChannelBalance balance{};
    for (double displacement : state.cellSurfaceOffsetsMeters) {
        balance.massKilograms += massPerMeter * (geometry.referenceDepthMeters + displacement);
        balance.potentialEnergyJoules += 0.5 * geometry.gravityMetersPerSecondSquared *
            massPerMeter * displacement * displacement;
    }
    const double faceMass = massPerMeter * geometry.referenceDepthMeters;
    for (double velocity : state.faceVelocitiesMetersPerSecond) {
        balance.kineticEnergyJoules += 0.5 * faceMass * velocity * velocity;
    }
    return balance;
}

} // namespace derivean::simulation::freeSurfaceChannel
