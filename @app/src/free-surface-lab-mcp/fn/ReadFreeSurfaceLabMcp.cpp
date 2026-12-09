#include "free-surface-lab-mcp/fn/ReadFreeSurfaceLabMcp.hpp"

#include "free-surface-bending/fn/EvaluateFreeSurfaceBendingTrial.hpp"
#include "free-surface-crack-feed/fn/EvaluateFreeSurfaceCrackFeed.hpp"
#include "free-surface-hydroelastic/constant/FreeSurfaceHydroelasticFixture.hpp"
#include "free-surface-hydroelastic/fn/AdvanceFreeSurfaceHydroelasticLab.hpp"
#include "hydroelastic-channel/fn/AdvanceHydroelasticChannel.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-lab/fn/MeasureFreeSurfaceLabEnergy.hpp"
#include "free-surface-neighbor-edge-crack/fn/EvaluateFreeSurfaceNeighborEdgeCracks.hpp"
#include "free-surface-thermal-onset/schema/FreeSurfaceThermalOnsetHistory.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"
#include "live-cooling-lid/fn/AdvanceLiveCoolingLid.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {
namespace {

using nlohmann::json;

json readLiveLid(const simulation::liveCoolingLid::LiveCoolingLidState& state) {
    const auto& bonds = state.bonds;
    const auto failureTime = [&](std::size_t contact) -> json {
        const auto age = bonds.failureAgeSeconds[contact];
        return age ? json(*age) : json(nullptr);
    };
    return {
        {"connected", state.connected},
        {"cutSectionIndex", state.cutSection ? json(*state.cutSection) : json(nullptr)},
        {"initialFlawDepthMeters", state.initialFlawDepthMeters},
        {"flawedBondForceNewtons", bonds.supportForceNewtons[0]},
        {"flawedBondFailedAtSeconds", failureTime(0)},
        {"neighborBondForceNewtons", bonds.supportForceNewtons[1]},
        {"neighborBondFailedAtSeconds", failureTime(1)},
        {"heldControlNeighborForceNewtons", state.intactNeighborForceNewtons},
        {"thermalDriveWorkJoules", state.thermalDriveWorkJoules},
        {"elasticEnergyJoules", bonds.elasticEnergyJoules},
        {"fractureWorkJoules", bonds.fractureWorkJoules},
        {"releasedMechanicalEnergyJoules", bonds.releasedMechanicalEnergyJoules},
        {"mechanicalEnergyResidualJoules", simulation::liveCoolingLid::measureLiveCoolingLidEnergyResidualJoules(state)},
    };
}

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

json readLocalPressure(const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state) {
    const auto reading = sampleFreeSurfaceLocalPressure(state);
    if (!reading) return nullptr;

    const auto readResponse = [](const simulation::floatingElasticStrip::FloatingElasticStripResponse& response,
        double forceAcrossFaceNewtons) {
        return json{
            {"deflectionsMeters", response.deflectionsMeters},
            {"bendingEnergyJoules", response.bendingEnergyJoules},
            {"buoyancyEnergyJoules", response.buoyancyEnergyJoules},
            {"appliedWorkJoules", response.appliedWorkJoules},
            {"forceAcrossFaceNewtons", forceAcrossFaceNewtons},
        };
    };
    return {
        {"loadedCellIndex", reading->loadedCellIndex},
        {"cutFaceIndex", reading->cutFaceIndex},
        {"appliedPressurePascals", reading->appliedPressurePascals},
        {"reservoirPressurePascals", reading->reservoirPressurePascals},
        {"cellAreaSquareMeters", freeSurfaceLab::columnProperties.areaSquareMeters},
        {"hydrostaticStiffnessPascalsPerMeter", freeSurfaceLab::channelGeometry.densityKilogramsPerCubicMeter *
            freeSurfaceLab::channelGeometry.gravityMetersPerSecondSquared},
        {"intact", readResponse(reading->intact, reading->intactForceAcrossFaceNewtons)},
        {"open", readResponse(reading->open, reading->openForceAcrossFaceNewtons)},
    };
}

json readHydroelastic(const freeSurfaceLab::FreeSurfaceHydroelasticLab& lab, double elapsedSeconds) {
    const auto balance = simulation::hydroelasticChannel::measureHydroelasticChannel(lab.model, lab.current.surface);
    const double currentEnergy = balance.liquid.potentialEnergyJoules + balance.liquid.kineticEnergyJoules +
        balance.bendingEnergyJoules + balance.lidKineticEnergyJoules;
    return {
        {"pressureElapsedSeconds", std::max(0.0, elapsedSeconds - 0.5 * lab.model.stepSeconds)},
        {"lidPressureAnomaliesPascals", lab.current.lidPressureAnomaliesPascals},
        {"drivingPressureAnomaliesPascals", lab.current.drivingPressureAnomaliesPascals},
        {"liquidMassKilograms", balance.liquid.massKilograms},
        {"faceVelocitiesMetersPerSecond", lab.current.surface.faceVelocitiesMetersPerSecond},
        {"liquidPotentialEnergyJoules", balance.liquid.potentialEnergyJoules},
        {"liquidKineticEnergyJoules", balance.liquid.kineticEnergyJoules},
        {"lidBendingEnergyJoules", balance.bendingEnergyJoules},
        {"lidKineticEnergyJoules", balance.lidKineticEnergyJoules},
        {"initialMechanicalEnergyJoules", lab.initialMechanicalEnergyJoules},
        {"mechanicalEnergyResidualJoules", currentEnergy - lab.initialMechanicalEnergyJoules},
        {"liquidDepthMeters", lab.model.liquidGeometry.referenceDepthMeters},
        {"cellAreaSquareMeters", freeSurfaceLab::columnProperties.areaSquareMeters},
        {"liquidDensityKilogramsPerCubicMeter", lab.model.liquidGeometry.densityKilogramsPerCubicMeter},
    };
}

} // namespace

nlohmann::json readFreeSurfaceLabMcp(const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state,
    const freeSurfaceThermalOnset::FreeSurfaceThermalOnsetHistory& thermalOnset,
    const simulation::liveCoolingLid::LiveCoolingLidState& liveLid,
    double elapsedSeconds, double initialReliefMeters, double initialEnergyJoules,
    const freeSurfaceLab::FreeSurfaceHydroelasticLab* hydroelastic) {
    using namespace freeSurfaceLab;
    using namespace simulation::conductiveLayerColumn;
    using namespace simulation::layeredCoolingChannel;
    const auto surface = readLayeredChannelSurface(state, channelMassPerMeter, channelGeometry.referenceDepthMeters);
    const auto limits = std::ranges::minmax(surface.cellSurfaceOffsetsMeters);
    const auto& centerLayers = state.columns[channelCellCount / 2];
    const auto temperature = hydroelastic ? std::optional{preparedLidTemperatureKelvin} :
        readRadiatingBoundaryKelvin(centerLayers.front(), columnProperties);
    const double energy = hydroelastic ? measureFreeSurfaceLabThermalEnergyJoules(state) +
        measureHydroelasticMechanicalEnergyJoules(*hydroelastic) : measureFreeSurfaceLabEnergyJoules(state);
    return {
        {"initialReliefMeters", initialReliefMeters},
        {"reliefMeters", limits.max - limits.min},
        {"surfaceOffsetsMeters", surface.cellSurfaceOffsetsMeters},
        {"cellLengthMeters", channelGeometry.cellLengthMeters},
        {"referenceDepthMeters", channelGeometry.referenceDepthMeters},
        {"peakMobileSpeedMetersPerSecond", measurePeakMobileSpeedMetersPerSecond(state)},
        {"centerSurfaceTemperatureKelvin", temperature ? json(*temperature) : json(nullptr)},
        {"centerSolidSkinMeters", hydroelastic ? json(preparedLidThicknessMeters) :
            temperature ? json(readSolidSkinMeters(centerLayers, columnProperties, *temperature)) : json(nullptr)},
        {"radiatedJoules", state.radiatedJoules},
        {"relativeEnergyDrift", (energy - initialEnergyJoules) / initialEnergyJoules},
        {"connectedSkin", hydroelastic || thermalOnset.hasConnectedSkin},
        {"liveLid", hydroelastic ? json(nullptr) : readLiveLid(liveLid)},
        {"localPressure", hydroelastic ? json(nullptr) : readLocalPressure(state)},
        {"hydroelastic", hydroelastic ? readHydroelastic(*hydroelastic, elapsedSeconds) : json(nullptr)},
        {"crackBridge", hydroelastic ? json(nullptr) : readCrackTransfer(thermalOnset, elapsedSeconds)},
    };
}

} // namespace derivean::application
