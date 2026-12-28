#pragma once

#include <limits>

namespace derivean::engine::stratifiedContinuum {

// Per-span structural support, directional overhang geometry, and stress demand summary
// evaluated by the compressive load-arching field solver.
struct StratifiedSpanStressSummary {
    bool isDirectlyGrounded = false;
    bool isSupportedTwoSidedEast = false;
    bool isSupportedTwoSidedNorth = false;
    bool hasExposedAirGapBelow = false;
    double exposedLateralFaceFraction = 0.0;
    double distanceToGroundedEastNegativeMeters = std::numeric_limits<double>::infinity();
    double distanceToGroundedEastPositiveMeters = std::numeric_limits<double>::infinity();
    double distanceToGroundedNorthNegativeMeters = std::numeric_limits<double>::infinity();
    double distanceToGroundedNorthPositiveMeters = std::numeric_limits<double>::infinity();
    double cantileverOverhangLengthMeters = 0.0;
    double bridgeClearSpanLengthMeters = std::numeric_limits<double>::infinity();
    double archSoffitCamberRiseMeters = 0.0;
    double compressiveStressMegapascals = 0.0;
    double basalCompressiveStressMegapascals = 0.0;
    double archCompressiveThrustMegapascals = 0.0;
    double flexuralTensileDemandMegapascals = 0.0;
    double shearStressDemandMegapascals = 0.0;
    double effectiveTensileStrengthMegapascals = 0.0;
    double effectiveShearStrengthMegapascals = 0.0;
    bool exceedsStructuralCapacity = false;
};

} // namespace derivean::engine::stratifiedContinuum
