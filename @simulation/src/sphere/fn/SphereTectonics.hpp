#pragma once

#include "sphere/fn/SphereLid.hpp"

#include <cstddef>
#include <vector>

namespace derivean::sim {

class Workers;
struct SpherePlanet;

double slabVolumeAt(const SpherePlanet& planet, std::size_t cell);
void projectTectonicFeedbackToMantle(const SpherePlanet& planet, double boundaryM,
                                    std::vector<double>& conductance, std::vector<double>& slabCooling);
void stepSphereTectonics(SpherePlanet& planet, double dtYears, LidHeat lidHeat, Workers* workers);

} // namespace derivean::sim
