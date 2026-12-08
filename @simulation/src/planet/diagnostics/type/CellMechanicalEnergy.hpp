#pragma once


namespace derivean::simulation::planet {

struct CellMechanicalEnergy {
    double kineticEnergyJoules = 0.0;
    double availablePotentialEnergyJoules = 0.0;
};

} // namespace derivean::simulation::planet
