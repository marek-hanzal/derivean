#pragma once

#include "sphere/type/SphereWorld.hpp"

#include <span>

namespace derivean::sim {

VolcanicFlowUpdate advanceVolcanicFlows(SphereWorld& world, double targetSeconds, int maxQuanta = 128);
VolcanicFlowUpdate advanceVolcanicFlows(VolcanicFlowState& state, SpherePlanet& planet, std::span<const GeoSite> sites,
                                        double targetSeconds, int maxQuanta = 128, const SpectralAir* air = nullptr);

VolcanicDepositSample volcanicFlowDepositAt(const SpherePlanet& planet, geometry::Vec3 unitDir, double filterMeters = 0.0);
double volcanicMouthElevation(const SpherePlanet& planet, const GeoEvent& eruption);
std::vector<VolcanicFlowSample> volcanicFlowsNear(const SphereWorld& world, geometry::Vec3 observerUnit,
                                                double maxRangeM, size_t limit);

} // namespace derivean::sim
