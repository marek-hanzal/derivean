#pragma once

#include "sphere/type/SphereTectonics.hpp"

#include <span>
#include <vector>

namespace derivean::sim {

class Workers;
struct SpherePlanet;

void remeltOpenCrust(SpherePlanet& planet);
void moveSphereCrust(SpherePlanet& planet, std::span<const double> flux, double dtYears, Workers* workers);
std::vector<ArcSupply> subductSphereCrust(SpherePlanet& planet, double dtYears, Workers* workers = nullptr,
                                        std::span<const double> compression = {}, std::span<const uint8_t> openedCells = {},
                                        std::span<double> edgeFlux = {}, std::span<const double> localizedClosing = {});
void exchangeSphereCrust(SpherePlanet& planet, double dtYears, Workers* workers = nullptr);

} // namespace derivean::sim
