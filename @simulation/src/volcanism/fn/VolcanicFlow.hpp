#pragma once

#include "planet/type/World.hpp"

#include <span>

namespace derivean::volcanism {

VolcanicFlowUpdate advanceVolcanicFlows(planet::World& world, double targetSeconds, int maxQuanta = 128);
VolcanicFlowUpdate advanceVolcanicFlows(VolcanicFlowState& state, planet::Planet& planet, std::span<const seismology::GeoSite> sites,
                                        double targetSeconds, int maxQuanta = 128, const weather::SpectralAir* air = nullptr);

VolcanicDepositSample volcanicFlowDepositAt(const planet::Planet& planet, geometry::Vec3 unitDir, double filterMeters = 0.0);
double volcanicMouthElevation(const planet::Planet& planet, const seismology::GeoEvent& eruption);
std::vector<VolcanicFlowSample> volcanicFlowsNear(const planet::World& world, geometry::Vec3 observerUnit,
                                                  double maxRangeM, size_t limit);

} // namespace derivean::volcanism
