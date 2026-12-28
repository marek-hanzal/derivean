#pragma once

#include "brittle-discontinuity/schema/JointCleavageTensor.hpp"

namespace derivean::engine::mesoscaleIncision {

// Continuous physical, mechanical, and hydraulic properties evaluated uniformly from a StratifiedHorizonDescriptor.
struct EvaluatedHorizonProperties {
    double thicknessMeters = 0.0;
    double solidBulkDensityKilogramsPerCubicMeter = 2'650.0;
    double effectivePorosityFraction = 0.0;
    double effectiveGrainDiameterMeters = 1.0e-4;
    double effectiveCementationFraction = 1.0;
    double effectiveBrittleDamageFraction = 0.0;
    double competenceFraction = 0.5;
    double streamPowerErodibilityPerYear = 0.0;
    double criticalHillslopeGradient = 1.0;
    double hillslopeDiffusivitySquareMetersPerYear = 0.005;
    double matrixPermeabilitySquareMeters = 0.0;
    double horizontalFracturePermeabilitySquareMeters = 0.0;
    double verticalFracturePermeabilitySquareMeters = 0.0;
    double effectiveHorizontalPermeabilitySquareMeters = 0.0;
    double effectiveVerticalPermeabilitySquareMeters = 0.0;
    double horizontalHydraulicConductivityMetersPerSecond = 0.0;
    double verticalHydraulicConductivityMetersPerSecond = 0.0;
    brittleDiscontinuity::JointCleavageTensor jointCleavageTensor{};
};

} // namespace derivean::engine::mesoscaleIncision
