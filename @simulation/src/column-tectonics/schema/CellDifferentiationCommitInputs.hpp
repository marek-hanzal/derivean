#pragma once

namespace derivean::simulation::columnTectonics {

// Finalized per-cell conservative mass, energy, and process-tracking inputs committed in Pass 3.
struct CellDifferentiationCommitInputs {
    double basaltChangeKilograms = 0.0;
    double felsicChangeKilograms = 0.0;
    double mantleChangeKilograms = 0.0;
    double crustEnergyChangeJoules = 0.0;
    double mantleEnergyChangeJoules = 0.0;
    double freshRidgeFraction = 0.0;
    double ridgeEmplacedMassKilograms = 0.0;
    double decompressionMeltMassKilograms = 0.0;
    double recycleFraction = 0.0;
    double surfaceRecycleFraction = 0.0;
    double localSubductionVolatileRecycleFraction = 0.0;
    double localRecycledBasaltMassKilograms = 0.0;
    double localRecycledFelsicMassKilograms = 0.0;
    double localSubductedIronFraction = 0.0;
    double delaminatedBasaltMassKilograms = 0.0;
    double delaminatedSurfaceIronMassKilograms = 0.0;
    double segregatedCoreIronEnergyJoules = 0.0;
    double delaminatedLithosphereMeters = 0.0;
    double incomingArcFelsicMassKilograms = 0.0;
    double localAnatecticFelsicMassKilograms = 0.0;
    double archeanCratonMassKilograms = 0.0;
    double archeanCratonMeltedBasaltMassKilograms = 0.0;
    float emplacementTimeGigayears = 0.0F;
};

} // namespace derivean::simulation::columnTectonics
