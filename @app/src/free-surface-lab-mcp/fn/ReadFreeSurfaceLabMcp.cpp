#include "free-surface-lab-mcp/fn/ReadFreeSurfaceLabMcp.hpp"

#include "free-surface-crack-feed/fn/EvaluateFreeSurfaceCrackFeed.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-lab/fn/MeasureFreeSurfaceLabEnergy.hpp"
#include "free-surface-neighbor-edge-crack/fn/EvaluateFreeSurfaceNeighborEdgeCracks.hpp"
#include "free-surface-thermal-onset/schema/FreeSurfaceThermalOnsetHistory.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {
namespace {

using nlohmann::json;

json readCrackTransfer(const freeSurfaceThermalOnset::FreeSurfaceThermalOnsetHistory& thermalOnset, double elapsedSeconds) {
    const auto& captured = thermalOnset.connectedStripTransfer;
    if (!captured) return {{"status", "waiting_for_cut"}};
    json readings{{"onsetSeconds", captured->onset.elapsedSeconds}};
    if (!captured->fillTrial) {
        readings["status"] = "no_fill_trial";
        return readings;
    }
    const auto feedAge = std::max(0.0, elapsedSeconds - captured->onset.elapsedSeconds);
    const auto feed = freeSurfaceCrackFeed::evaluateFreeSurfaceCrackFeed(*captured->fillTrial, feedAge);
    if (!feed) {
        readings["status"] = "feed_failed";
        return readings;
    }
    readings["bondedAreaSquareMeters"] = feed->bondedAreaSquareMeters;
    readings["deliveredKilograms"] = feed->deliveredKilograms;
    readings["clearInletApertureMeters"] = feed->clearInletApertureMeters;
    if (feed->bondedAreaSquareMeters <= 0.0) {
        readings["status"] = "waiting_for_solid_bridge";
        return readings;
    }
    readings["status"] = "solid_bridge";
    auto trials = json::array();
    const auto edgeCracks = freeSurfaceNeighborEdgeCrack::evaluateFreeSurfaceNeighborEdgeCracks(
        *captured->fillTrial, feed->bondedAreaSquareMeters, captured->transfer.restraint);
    using BridgeStatus = simulation::crackTipBridgeTransfer::CrackTipBridgeTransfer::Status;
    for (std::size_t trialIndex = 0; trialIndex < edgeCracks.size(); ++trialIndex) {
        json trial{{"preparedDepthFraction", freeSurfaceNeighborEdgeCrack::preparedDepthFractions[trialIndex]}};
        if (const auto& crack = edgeCracks[trialIndex]) {
            trial["initialDepthMeters"] = crack->before.initialDepthMeters;
            trial["depthBeforeRuptureMeters"] = crack->before.finalDepthMeters;
            switch (crack->transfer.status) {
                case BridgeStatus::BeforePlacement: trial["status"] = "limit_before_placement"; break;
                case BridgeStatus::BridgeHeld: trial["status"] = "bridge_held"; break;
                case BridgeStatus::Ruptured:
                    trial["status"] = "ruptured";
                    trial["neighborForceIncreaseNewtons"] = crack->transfer.unloading.neighborForceIncreaseNewtons;
                    if (const auto& after = crack->transfer.neighborAfter) trial["depthAfterRuptureMeters"] = after->finalDepthMeters;
                    break;
            }
        } else {
            trial["status"] = "trial_failed";
        }
        trials.push_back(std::move(trial));
    }
    readings["neighborEdgeCrackTrials"] = std::move(trials);
    return readings;
}

} // namespace

nlohmann::json readFreeSurfaceLabMcp(const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state,
    const freeSurfaceThermalOnset::FreeSurfaceThermalOnsetHistory& thermalOnset,
    double elapsedSeconds, double initialReliefMeters, double initialEnergyJoules) {
    using namespace freeSurfaceLab;
    using namespace simulation::conductiveLayerColumn;
    using namespace simulation::layeredCoolingChannel;
    const auto surface = readLayeredChannelSurface(state, channelMassPerMeter, channelGeometry.referenceDepthMeters);
    const auto limits = std::ranges::minmax(surface.cellSurfaceOffsetsMeters);
    const auto& centerLayers = state.columns[channelCellCount / 2];
    const auto temperature = readRadiatingBoundaryKelvin(centerLayers.front(), columnProperties);
    return {
        {"initialReliefMeters", initialReliefMeters},
        {"reliefMeters", limits.max - limits.min},
        {"surfaceOffsetsMeters", surface.cellSurfaceOffsetsMeters},
        {"cellLengthMeters", channelGeometry.cellLengthMeters},
        {"referenceDepthMeters", channelGeometry.referenceDepthMeters},
        {"peakMobileSpeedMetersPerSecond", measurePeakMobileSpeedMetersPerSecond(state)},
        {"centerSurfaceTemperatureKelvin", temperature ? json(*temperature) : json(nullptr)},
        {"centerSolidSkinMeters", temperature ? json(readSolidSkinMeters(centerLayers, columnProperties, *temperature)) : json(nullptr)},
        {"radiatedJoules", state.radiatedJoules},
        {"relativeEnergyDrift", (measureFreeSurfaceLabEnergyJoules(state) - initialEnergyJoules) / initialEnergyJoules},
        {"connectedSkin", thermalOnset.hasConnectedSkin},
        {"crackBridge", readCrackTransfer(thermalOnset, elapsedSeconds)},
    };
}

} // namespace derivean::application
