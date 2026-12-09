#include "free-surface-bending/fn/EvaluateFreeSurfaceBendingTrial.hpp"

#include "floating-crack-growth/fn/EvaluateFloatingCrackGrowth.hpp"
#include "floating-crack-transfer/fn/EvaluateFloatingCrackTransfer.hpp"
#include "floating-elastic-strip/fn/EvaluateFloatingElasticStrip.hpp"
#include "free-surface-crack-growth/constant/FreeSurfaceCrackSpecimen.hpp"
#include "free-surface-crack-transfer/constant/FreeSurfaceTransferSpecimen.hpp"
#include "free-surface-fracture/fn/EvaluateFreeSurfaceFractureScreening.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::application {

FreeSurfaceBendingTrial evaluateFreeSurfaceBendingTrial(
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state, FreeSurfaceBendingAction action) {
    using namespace freeSurfaceLab;
    using namespace simulation::conductiveLayerColumn;
    using namespace simulation::layeredCoolingChannel;
    using namespace simulation::silicateElasticity;
    using Status = FreeSurfaceBendingTrial::Status;

    std::array<double, channelCellCount> skinThicknesses{};
    if (state.columns.size() != skinThicknesses.size()) return {.status = Status::Invalid};
    for (std::size_t cell = 0; cell < state.columns.size(); ++cell) {
        const auto& column = state.columns[cell];
        if (column.empty()) return {.status = Status::Invalid};
        const auto boundary = readRadiatingBoundaryKelvin(column.front(), columnProperties);
        if (!boundary) return {.status = Status::Invalid};
        skinThicknesses[cell] = readSolidSkinMeters(column, columnProperties, *boundary);
        if (skinThicknesses[cell] <= 0.0) return {.status = Status::WaitingForSkin};
        if (!(layerLiquidMassKilograms(column.back(), columnProperties) > 0.0)) return {.status = Status::WaitingForLiquid};
    }

    constexpr double hydrostaticStiffness = channelGeometry.densityKilogramsPerCubicMeter * channelGeometry.gravityMetersPerSecondSquared;
    constexpr simulation::floatingElasticStrip::FloatingElasticStripGeometry stripGeometry{
        channelGeometry.cellLengthMeters, channelGeometry.widthMeters, forsteriteYoungModulusPascalsAt1200Kelvin,
        forsteritePoissonRatioAt1200Kelvin, hydrostaticStiffness,
    };
    const auto surface = readLayeredChannelSurface(state, channelMassPerMeter, channelGeometry.referenceDepthMeters);
    const auto& offsets = surface.cellSurfaceOffsetsMeters;
    const double meanElevation = std::accumulate(offsets.begin(), offsets.end(), 0.0) / static_cast<double>(offsets.size());
    const bool loaded = action == FreeSurfaceBendingAction::ApplyWaveLoad;
    std::array<double, channelCellCount> pressures{};
    if (loaded) {
        std::ranges::transform(offsets, pressures.begin(),
            [meanElevation](double offset) { return hydrostaticStiffness * (offset - meanElevation); });
    }
    auto response = evaluateFloatingElasticStrip(stripGeometry, skinThicknesses, pressures);
    if (!response) return {.status = Status::Invalid};
    const auto fractureScreening = evaluateFreeSurfaceFractureScreening(
        response->upperBendingStressPascals, skinThicknesses, stripGeometry.cellLengthMeters);
    if (!fractureScreening) return {.status = Status::Invalid};
    auto crackTransfer = simulation::floatingCrackTransfer::evaluateFloatingCrackTransfer(
        stripGeometry, skinThicknesses, pressures, freeSurfaceCrackSpecimen, freeSurfaceTransferSpecimen);
    auto singleCrack = crackTransfer && !crackTransfer->firstGrowth
        ? simulation::floatingCrackGrowth::evaluateFloatingCrackGrowth(stripGeometry, skinThicknesses, pressures, freeSurfaceCrackSpecimen)
        : std::nullopt;

    const auto skinRange = std::ranges::minmax(skinThicknesses);
    FreeSurfaceBendingTrial trial{
        .status = loaded ? Status::Loaded : Status::Unloaded,
        .stiffnessOffsetsMeters = std::vector<double>(offsets.size()),
        .upperBendingStressPascals = std::move(response->upperBendingStressPascals),
        .fractureScreening = *fractureScreening,
        .crackGrowth = std::move(singleCrack),
        .crackTransfer = std::move(crackTransfer),
        .minimumSkinMeters = skinRange.min,
        .maximumSkinMeters = skinRange.max,
        .bendingEnergyJoules = response->bendingEnergyJoules,
    };
    for (std::size_t cell = 0; cell < offsets.size(); ++cell) {
        const double displacement = response->deflectionsMeters[cell];
        trial.stiffnessOffsetsMeters[cell] = displacement - pressures[cell] / hydrostaticStiffness;
        trial.peakLoadPascals = std::max(trial.peakLoadPascals, std::abs(pressures[cell]));
        trial.peakDeflectionMeters = std::max(trial.peakDeflectionMeters, std::abs(displacement));
        trial.peakStiffnessOffsetMeters = std::max(trial.peakStiffnessOffsetMeters, std::abs(trial.stiffnessOffsetsMeters[cell]));
    }
    return trial;
}

} // namespace derivean::application
