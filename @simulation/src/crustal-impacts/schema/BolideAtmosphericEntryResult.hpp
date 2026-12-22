#pragma once

namespace derivean::simulation::crustalImpacts {

// Authoritative physical atmospheric-entry outcome for one incoming bolide (Chyba, Thomas & Zahnle 1993; Hills & Goda
// 1993; Collins, Melosh & Marcus 2005 Eqs. 7-18). Satisfies exact kinetic-energy conservation:
//   surfaceDeliveredKineticEnergyJoules + atmosphericHeatingEnergyJoules == incomingKineticEnergyJoules.
struct BolideAtmosphericEntryResult {
    bool enteredAtmosphere = false;
    bool fragmented = false;
    bool airburstOccurred = false;
    double impactorYieldStrengthPascals = 0.0;
    double breakupParameter = 0.0;
    double breakupAltitudeMeters = 0.0;
    double dispersionLengthMeters = 0.0;
    double airburstAltitudeMeters = 0.0;
    double surfaceImpactSpeedMetersPerSecond = 0.0;
    double surfaceDeliveredKineticEnergyJoules = 0.0;
    double atmosphericHeatingEnergyJoules = 0.0;

    bool operator==(const BolideAtmosphericEntryResult&) const = default;
};

} // namespace derivean::simulation::crustalImpacts
