#pragma once

#include "volcanism/fn/VolcanicFlowStep.hpp"
#include "volcanism/fn/VolcanicSource.hpp"
#include "volcanism/type/VolcanicContext.hpp"

#include <algorithm>
#include <limits>
#include <map>
#include <memory>
#include <span>
#include <vector>

namespace derivean::volcanism {

inline constexpr double CurrentTick = 2.0;
inline constexpr double LavaTick = 12.0;
inline constexpr double PlanningWindow = 86400.0;
inline constexpr double NoTime = std::numeric_limits<double>::infinity();
inline constexpr uint32_t SourceCell = uint32_t(VolcanicFlowHalfCells * VolcanicFlowSide + VolcanicFlowHalfCells);

struct PlannedFlow {
    seismology::GeoEvent event;
    VolcanicFlowStages stages;
    double collapseHeadM{};
};

inline double flowOverlap(double from, double to, double start, double duration) {
    return std::max(0.0, std::min(to, start + duration) - std::max(from, start));
}

inline bool currentPresent(const VolcanicFlowRegion& region) {
    return !region.mobile[size_t(VolcanicFlowKind::Pyroclastic)].empty();
}

inline bool lavaPresent(const VolcanicFlowRegion& region) {
    return !region.mobile[size_t(VolcanicFlowKind::Lava)].empty() || !region.cooling.empty();
}

inline bool currentFeeds(const PlannedFlow& flow, double from, double to) {
    const auto& s = flow.stages;
    return s.pyroclastRateM3S > 0.0 && flowOverlap(from, to, s.pyroclastStartSeconds, s.pyroclastDurationSeconds) > 0.0;
}

VolcanicDepositSnapshot& editVolcanicSnapshot(VolcanicFlowState& state);
VolcanicDepositRegion& editVolcanicRegion(VolcanicFlowState& state, size_t index);
std::vector<PlannedFlow> planVolcanicFlows(std::span<const seismology::GeoSite> sites, double from, double to, double& nextStart);
void emitVolcanicFlow(VolcanicFlowState& state, VolcanicFlowContext& ctx, const PlannedFlow& flow,
                      double from, double to, bool lavaWindow, std::map<int32_t, VolcanicFlowEdits>& changes);

} // namespace derivean::volcanism
