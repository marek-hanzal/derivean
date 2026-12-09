#pragma once

namespace derivean::simulation::brittleBond {

struct BrittleBondResponse {
    double normalStressPascals;
    double initialElasticEnergyJoules;
    double remainingElasticEnergyJoules;
    double separationCostJoules;
    double newSurfaceEnergyJoules;
    double releasedMechanicalEnergyJoules;
    bool broken;
};

} // namespace derivean::simulation::brittleBond
