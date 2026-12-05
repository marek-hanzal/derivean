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

// Invalidates cached pre-volcanic ground heights across all regions when geology commits.
void invalidateVolcanicGroundCache(VolcanicFlowState& state, uint64_t geologyRevision);

// Samples and records a timestamped ambient weather entry for each non-submarine volcanic site
// so multi-step weather batches preserve causal weather history for subsequent volcanic flow ticks.
void recordVolcanicFlowWeather(VolcanicFlowState& state, const VolcanicFlowContext& ctx,
                               std::span<const seismology::GeoSite> sites,
                               const weather::SpectralAir& air);

// Merges timestamped causal weather samples captured during a batched async weather run into
// `state.weatherHistory`, preserving sorted order and pruning samples superseded by `solvedSeconds`.
void mergeVolcanicFlowWeather(VolcanicFlowState& state,
                              const std::map<int32_t, std::vector<VolcanicFlowWeather>>& history);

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
