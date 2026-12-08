#pragma once

namespace derivean::simulation::dropletSettling {

struct LiquidSettlingProperties {
    double dispersedDensityKilogramsPerCubicMeter;
    double carrierDensityKilogramsPerCubicMeter;
    double carrierDynamicViscosityPascalSeconds;
    double dropletDiameterMeters;
};

} // namespace derivean::simulation::dropletSettling
