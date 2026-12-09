#pragma once

namespace derivean::simulation::coolingSettlingSphere {

struct CoupledSphereShellReading {
    double outerDepthMeters;
    double innerDepthMeters;
    double temperatureKelvin;
    double dispersedMeltFraction;
    double carrierMeltFraction;
    double dispersedVolumeFraction;
    double inwardDispersedFluxKilogramsPerSquareMeterSecond;
};

} // namespace derivean::simulation::coolingSettlingSphere
