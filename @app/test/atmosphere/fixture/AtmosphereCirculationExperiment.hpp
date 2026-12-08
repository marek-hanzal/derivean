#pragma once

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::application::test::atmosphere {

struct ZonalCirculationSummary {
    bool succeeded = false;
    double tropicalLowerZonalMetersPerSecond = 0.0;
    double midlatitudeLowerZonalMetersPerSecond = 0.0;
    double upperJetZonalMetersPerSecond = 0.0;
    double tropicalLowerMeridionalNorthMetersPerSecond = 0.0;
    double tropicalLowerMeridionalSouthMetersPerSecond = 0.0;
    double tropicalUpperMeridionalNorthMetersPerSecond = 0.0;
    double tropicalUpperMeridionalSouthMetersPerSecond = 0.0;
    double maximumUpperWindSpeedMetersPerSecond = 0.0;
    double relativeMassDrift = 0.0;
    double relativeEnergyDrift = 0.0;
};

ZonalCirculationSummary runHeldSuarezCirculationExperiment(
    const render::device::GraphicsDevice& graphicsDevice,
    double signedAngularVelocityRadiansPerSecond,
    int simulatedDays
);

} // namespace derivean::application::test::atmosphere
