#pragma once

#include "sphere/type/SpherePlanet.hpp"

namespace derivean::sim {

struct MeltSupply {
    MagmaticStock magma;
    double arcVolume{};
    double waterSourceVolume{}; // m³ basalt equivalent weighted by batch water extraction
    double carbonSourceVolume{}; // m³ basalt equivalent weighted by batch carbon extraction
    double buoyantVolume{};     // m³ basalt equivalent from active thermal ascent
};

MeltSupply mantleMeltSupply(const SpherePlanet& planet, int cell, ArcSupply arc, double dtYears);

} // namespace derivean::sim
