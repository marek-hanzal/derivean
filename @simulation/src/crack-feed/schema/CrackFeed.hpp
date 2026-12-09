#pragma once

namespace derivean::simulation::crackFeed {

struct CrackFeed {
    double clearInletApertureMeters = 0.0;
    double inletFreezeSeconds = 0.0;
    double reachedMeters = 0.0;
    double inletMassKilograms = 0.0;
    double remainingFeedKilograms = 0.0;
    double deliveredKilograms = 0.0;
    double deliveredLiquidKilograms = 0.0;
    double bondedAreaSquareMeters = 0.0;
    double retainedEnthalpyJoules = 0.0;
    double heatToWallsJoules = 0.0;
    double driveWorkJoules = 0.0;
};

} // namespace derivean::simulation::crackFeed
