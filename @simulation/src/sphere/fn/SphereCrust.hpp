#pragma once

#include "sphere/type/SphereTectonics.hpp"

#include <span>
#include <vector>

namespace derivean::sim {

class Workers;
struct SpherePlanet;

struct MegathrustPeak {
    double moment{};
    double massKg{};
    int32_t cell{-1};
};

void remeltOpenCrust(SpherePlanet& planet);
void moveSphereCrust(SpherePlanet& planet, std::span<const double> flux, double dtYears, Workers* workers);
std::vector<ArcSupply> subductSphereCrust(SpherePlanet& planet, double dtYears, Workers* workers = nullptr,
                                        std::span<const double> compression = {}, std::span<const uint8_t> openedCells = {},
                                        std::span<double> edgeFlux = {}, std::span<const double> localizedClosing = {},
                                        std::vector<double>* edgeSlipAccumM = nullptr);
void subductSphereCrustInto(SpherePlanet& planet, double dtYears, std::vector<ArcSupply>& arcSupply,
                            Workers* workers = nullptr,
                            std::span<const double> compression = {}, std::span<const uint8_t> openedCells = {},
                            std::span<double> edgeFlux = {}, std::span<const double> localizedClosing = {},
                            std::vector<double>* edgeSlipAccumM = nullptr);
void recordStepMegathrustQuake(SpherePlanet& planet, std::span<const double> edgeSlipM);
void exchangeSphereCrust(SpherePlanet& planet, double dtYears, Workers* workers = nullptr);

} // namespace derivean::sim
