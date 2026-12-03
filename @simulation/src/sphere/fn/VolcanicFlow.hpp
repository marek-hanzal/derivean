#pragma once

#include "sphere/type/SphereWorld.hpp"

#include <span>

namespace derivean::sim {

VolcanicFlowUpdate advanceVolcanicFlows(SphereWorld& world, double targetSeconds, int maxQuanta = 128);
VolcanicFlowUpdate advanceVolcanicFlows(VolcanicFlowState& state, planet::Planet& planet, std::span<const seismology::GeoSite> sites,
                                        double targetSeconds, int maxQuanta = 128, const SpectralAir* air = nullptr);

VolcanicDepositSample volcanicFlowDepositAt(const planet::Planet& planet, geometry::Vec3 unitDir, double filterMeters = 0.0);
double volcanicMouthElevation(const planet::Planet& planet, const seismology::GeoEvent& eruption);
std::vector<VolcanicFlowSample> volcanicFlowsNear(const SphereWorld& world, geometry::Vec3 observerUnit,
                                                double maxRangeM, size_t limit);

} // namespace derivean::sim
