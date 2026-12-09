#pragma once

namespace derivean::simulation::crackFeed {

struct CrackFeedGeometry {
    double apertureMeters;
    double inletLengthMeters;
    double slotLengthMeters;
    double slotWallHeightMeters;
    double wallTemperatureKelvin;
    double pressureDropPascals;
    double liquidViscosityPascalSeconds;
};

} // namespace derivean::simulation::crackFeed
