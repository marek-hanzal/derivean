#pragma once

#include "seismology/type/GeoEvents.hpp"
#include "volcanism/type/VolcanicContext.hpp"
#include "volcanism/type/VolcanicFlow.hpp"
#include "weather/type/SpectralAir.hpp"

#include <span>
#include <vector>

namespace derivean::volcanism {

// Seeds a fresh live VolcanicFlowState with loaded checkpoint deposit pages so subsequent
// eruptions append to prior deposits rather than replacing them with an empty snapshot.
void seedVolcanicFlowDeposits(VolcanicFlowState& state,
                              const std::shared_ptr<const VolcanicDepositSnapshot>& deposits);

VolcanicFlowUpdate advanceVolcanicFlows(VolcanicFlowState& state, VolcanicFlowContext& ctx,
                                        std::span<const seismology::GeoSite> sites,
                                        double targetSeconds, int maxQuanta = 128,
                                        const weather::SpectralAir* air = nullptr);

VolcanicDepositSample volcanicFlowDepositAt(const VolcanicDepositSnapshot* deposits, geometry::Vec3 unitDir,
                                            double filterMeters = 0.0);
double volcanicMouthElevation(const VolcanicDepositSnapshot* deposits, const seismology::GeoEvent& eruption);
std::vector<VolcanicFlowSample> volcanicFlowsNear(const VolcanicFlowState& state, geometry::Vec3 observerUnit,
                                                  double maxRangeM, size_t limit);

} // namespace derivean::volcanism
