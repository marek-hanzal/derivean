#pragma once

#include <vector>

namespace derivean::simulation::radialSegregation {

struct RadialSegregationState {
    std::vector<double> initialDispersedVolumeFractions;
    std::vector<double> dispersedVolumeFractions;
    double initialDispersedMassKilograms;
    double dispersedMassKilograms;
    double initialCarrierMassKilograms;
    double carrierMassKilograms;
    double initialMeanDispersedRadiusMeters;
    double meanDispersedRadiusMeters;
    double initialGravitationalEnergyJoules;
    double gravitationalEnergyJoules;
    double dissipatedHeatJoules;
};

} // namespace derivean::simulation::radialSegregation
