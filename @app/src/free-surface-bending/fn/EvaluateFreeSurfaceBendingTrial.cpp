#include "free-surface-bending/fn/EvaluateFreeSurfaceBendingTrial.hpp"

#include "floating-crack-growth/fn/EvaluateFloatingCrackGrowth.hpp"
#include "floating-crack-transfer/fn/EvaluateFloatingCrackTransfer.hpp"
#include "floating-elastic-strip/fn/EvaluateFloatingElasticStrip.hpp"
#include "free-surface-crack-growth/constant/FreeSurfaceCrackSpecimen.hpp"
#include "free-surface-crack-transfer/constant/FreeSurfaceTransferSpecimen.hpp"
#include "free-surface-fracture/fn/EvaluateFreeSurfaceFractureScreening.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"
#include "local-strip-pressure/fn/EvaluateLocalStripPressure.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::application {

namespace {

using StripSamples = std::array<double, freeSurfaceLab::channelCellCount>;
using Status = FreeSurfaceBendingTrial::Status;
using namespace simulation::silicateElasticity;

constexpr auto channelGeometry = freeSurfaceLab::channelGeometry;
constexpr double hydrostaticStiffness = channelGeometry.densityKilogramsPerCubicMeter * channelGeometry.gravityMetersPerSecondSquared;
constexpr simulation::floatingElasticStrip::FloatingElasticStripGeometry stripGeometry{
    channelGeometry.cellLengthMeters, channelGeometry.widthMeters, forsteriteYoungModulusPascalsAt1200Kelvin,
    forsteritePoissonRatioAt1200Kelvin, hydrostaticStiffness,
};

[[nodiscard]] Status readStripLoading(const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state,
    StripSamples& skinThicknesses, StripSamples& pressures) {
    using namespace simulation::conductiveLayerColumn;
    using namespace simulation::layeredCoolingChannel;
    const auto& columnProperties = freeSurfaceLab::columnProperties;
    if (state.columns.size() != skinThicknesses.size()) return Status::Invalid;
    for (std::size_t cell = 0; cell < state.columns.size(); ++cell) {
        const auto& column = state.columns[cell];
        if (column.empty()) return Status::Invalid;
        const auto boundary = readRadiatingBoundaryKelvin(column.front(), columnProperties);
        if (!boundary) return Status::Invalid;
        skinThicknesses[cell] = readSolidSkinMeters(column, columnProperties, *boundary);
        if (skinThicknesses[cell] <= 0.0) return Status::WaitingForSkin;
        if (!(layerLiquidMassKilograms(column.back(), columnProperties) > 0.0)) return Status::WaitingForLiquid;
    }

    const auto surface = readLayeredChannelSurface(state, freeSurfaceLab::channelMassPerMeter, channelGeometry.referenceDepthMeters);
    const auto& offsets = surface.cellSurfaceOffsetsMeters;
    const double meanElevation = std::accumulate(offsets.begin(), offsets.end(), 0.0) / static_cast<double>(offsets.size());
    std::ranges::transform(offsets, pressures.begin(),
        [meanElevation](double offset) { return hydrostaticStiffness * (offset - meanElevation); });
    return Status::Ready;
}

[[nodiscard]] std::optional<simulation::localStripPressure::LocalStripPressureReading> compareLocalPressure(
    const StripSamples& skinThicknesses, const StripSamples& pressures) {
    // The prepared cut is the middle face. The proof actuator loads the adjacent cell on its west side.
    constexpr std::size_t cutFaceIndex = freeSurfaceLab::channelCellCount / 2;
    constexpr std::size_t loadedCellIndex = cutFaceIndex - 1;
    return simulation::localStripPressure::evaluateLocalStripPressure(
        stripGeometry, skinThicknesses, loadedCellIndex, cutFaceIndex, pressures[loadedCellIndex]);
}

} // namespace

std::optional<simulation::localStripPressure::LocalStripPressureReading> sampleFreeSurfaceLocalPressure(
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state) {
    StripSamples skinThicknesses{};
    StripSamples pressures{};
    if (readStripLoading(state, skinThicknesses, pressures) != Status::Ready) return std::nullopt;
    return compareLocalPressure(skinThicknesses, pressures);
}

FreeSurfaceBendingTrial evaluateFreeSurfaceBendingTrial(
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state, FreeSurfaceBendingAction action) {
    StripSamples skinThicknesses{};
    StripSamples pressures{};
    const auto status = readStripLoading(state, skinThicknesses, pressures);
    if (status != Status::Ready) return {.status = status};
    const bool loaded = action == FreeSurfaceBendingAction::ApplyWaveLoad;
    if (!loaded) pressures.fill(0.0);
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
        .stiffnessOffsetsMeters = std::vector<double>(pressures.size()),
        .upperBendingStressPascals = std::move(response->upperBendingStressPascals),
        .fractureScreening = *fractureScreening,
        .crackGrowth = std::move(singleCrack),
        .crackTransfer = std::move(crackTransfer),
        .localPressure = loaded ? compareLocalPressure(skinThicknesses, pressures) : std::nullopt,
        .minimumSkinMeters = skinRange.min,
        .maximumSkinMeters = skinRange.max,
        .bendingEnergyJoules = response->bendingEnergyJoules,
    };
    for (std::size_t cell = 0; cell < pressures.size(); ++cell) {
        const double displacement = response->deflectionsMeters[cell];
        trial.stiffnessOffsetsMeters[cell] = displacement - pressures[cell] / hydrostaticStiffness;
        trial.peakLoadPascals = std::max(trial.peakLoadPascals, std::abs(pressures[cell]));
        trial.peakDeflectionMeters = std::max(trial.peakDeflectionMeters, std::abs(displacement));
        trial.peakStiffnessOffsetMeters = std::max(trial.peakStiffnessOffsetMeters, std::abs(trial.stiffnessOffsetsMeters[cell]));
    }
    return trial;
}

} // namespace derivean::application
