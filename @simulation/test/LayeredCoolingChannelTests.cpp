#include "conductive-layer-column/fn/AdvanceConductiveLayerColumn.hpp"
#include "free-surface-channel/fn/MeasureFreeSurfaceChannel.hpp"
#include "layered-cooling-channel/fn/AdvanceLayeredChannel.hpp"
#include "layered-cooling-channel/fn/InitializeLayeredChannel.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <utility>

namespace derivean::simulation::test {
namespace {

using namespace conductiveLayerColumn;
using namespace layeredCoolingChannel;
constexpr auto& reference = thermalSphere::referenceThermalSphere;
constexpr freeSurfaceChannel::FreeSurfaceChannelGeometry geometry{3.0, 8.0, 2.0, reference.densityKilogramsPerCubicMeter, 9.81};
constexpr ConductiveColumnProperties properties{
    {reference.phaseChange, reference.specificHeatCapacityJoulesPerKilogramKelvin, reference.emissivity},
    reference.thermalConductivityWattsPerMeterKelvin, reference.densityKilogramsPerCubicMeter,
    geometry.cellLengthMeters * geometry.widthMeters,
};
constexpr double massPerMeter = properties.areaSquareMeters * properties.densityKilogramsPerCubicMeter;
constexpr double stepSeconds = 1.0 / 120.0;

[[nodiscard]] bool checkClosedVerticalConduction() {
    auto insulated = properties;
    insulated.material.emissivity = 0.0;
    // Two 1 cm cells with a 10 K gradient entirely in the liquid range.
    constexpr double thickness = 0.01;
    constexpr double mass = massPerMeter * thickness;
    constexpr double cooler = reference.phaseChange.liquidusKelvin;
    constexpr double warmer = cooler + 10.0;
    const double coolerEnergy = mass * coolingChannel::specificLiquidEnthalpy(cooler, insulated.material);
    const double warmerEnergy = mass * coolingChannel::specificLiquidEnthalpy(warmer, insulated.material);
    std::array<ConductiveLayer, 2> layers{{{mass, coolerEnergy}, {mass, warmerEnergy}}};
    std::array<double, 2> cooledLiquidMasses{};
    auto wrongOutputSize = layers;
    const bool rejectsPartialOutput = !advanceConductiveLayerColumn(wrongOutputSize, insulated, stepSeconds,
        std::span{cooledLiquidMasses}.first(1)) && wrongOutputSize.front().enthalpyJoules == coolerEnergy;
    const auto radiated = advanceConductiveLayerColumn(layers, insulated, stepSeconds, cooledLiquidMasses);
    const double expected = insulated.conductivityWattsPerMeterKelvin * insulated.areaSquareMeters *
        (warmer - cooler) * stepSeconds / thickness;
    const double actual = layers.front().enthalpyJoules - coolerEnergy;
    auto unstable = layers;
    // A one-sided radiative step moves the surface cell across the liquidus.
    auto radiating = wrongOutputSize;
    const auto emitted = advanceConductiveLayerColumn(radiating, properties, stepSeconds, cooledLiquidMasses);
    const bool readsCooledLayers = emitted && *emitted > 0.0 && cooledLiquidMasses.front() < mass &&
        cooledLiquidMasses.front() == layerLiquidMassKilograms(radiating.front(), properties) &&
        cooledLiquidMasses.back() == layerLiquidMassKilograms(radiating.back(), properties);
    return rejectsPartialOutput && readsCooledLayers && radiated == 0.0 && std::abs(actual - expected) < 1.0e-8 &&
        std::abs((layers.back().enthalpyJoules - warmerEnergy) + actual) < 1.0e-8 &&
        !advanceConductiveLayerColumn(unstable, insulated, 100.0);
}

[[nodiscard]] double totalEnergy(const LayeredCoolingChannelState& state) {
    const auto surface = readLayeredChannelSurface(state, massPerMeter, geometry.referenceDepthMeters);
    const auto balance = measureFreeSurfaceChannel(geometry, surface);
    double energy = state.radiatedJoules + balance.kineticEnergyJoules + balance.potentialEnergyJoules;
    for (const auto& column : state.columns) {
        for (const auto& layer : column) energy += layer.enthalpyJoules;
    }
    return energy;
}

[[nodiscard]] bool checkCoolingRun(bool flat, unsigned int subdivisions, double& skinMeters) {
    const std::vector<double> offsets = flat ? std::vector<double>(5) : std::vector<double>{-0.05, 0.0, 0.10, 0.0, -0.05};
    auto state = initializeLayeredChannel({offsets, std::vector<double>(4)}, geometry.referenceDepthMeters, properties, subdivisions);
    const double initialEnergy = totalEnergy(state);
    const double initialMass = measureFreeSurfaceChannel(geometry,
        readLayeredChannelSurface(state, massPerMeter, geometry.referenceDepthMeters)).massKilograms;
    constexpr int stepsPerMinute = 120 * 60;
    LayeredCoolingChannelState trial;
    LayeredCoolingChannelWorkspace workspace;
    if (advanceLayeredChannel(geometry, properties, state, 100.0, trial, workspace)) return false;
    for (int step = 1; step <= 10 * stepsPerMinute; ++step) {
        if (!advanceLayeredChannel(geometry, properties, state, stepSeconds, trial, workspace) ||
            trial.radiatedJoules <= state.radiatedJoules) return false;
        std::swap(state, trial);
        if (step % stepsPerMinute == 0) {
            const auto view = readLayeredChannelSurface(state, massPerMeter, geometry.referenceDepthMeters);
            const auto balance = measureFreeSurfaceChannel(geometry, view);
            if (std::abs(totalEnergy(state) / initialEnergy - 1.0) > 1.0e-10 ||
                std::abs(balance.massKilograms / initialMass - 1.0) > 1.0e-11) return false;
            if (flat && (balance.kineticEnergyJoules != 0.0 ||
                !std::ranges::all_of(view.cellSurfaceOffsetsMeters, [&](double offset) {
                    return offset == view.cellSurfaceOffsetsMeters.front();
                }))) return false;
        }
    }
    const auto& center = state.columns[2];
    const auto boundary = readRadiatingBoundaryKelvin(center.front(), properties);
    if (!boundary) return false;
    skinMeters = readSolidSkinMeters(center, properties, *boundary);
    const double temperatureAtFloorCell = layerTemperatureKelvin(center.back(), properties);
    const bool mobile = std::ranges::all_of(state.faceDepthWeights, [](double weight) { return weight > 0.9; });
    const auto endSurface = readLayeredChannelSurface(state, massPerMeter, geometry.referenceDepthMeters);
    return skinMeters > 0.003 && skinMeters < 0.020 &&
        temperatureAtFloorCell > reference.phaseChange.liquidusKelvin - 0.1 && mobile &&
        (flat || measureFreeSurfaceChannel(geometry, endSurface).kineticEnergyJoules > 0.0);
}

} // namespace

int runLayeredCoolingChannelTests() {
    double flatSkin = 0.0;
    double coarseSkin = 0.0;
    double refinedSkin = 0.0;
    const bool flux = checkClosedVerticalConduction();
    const bool flat = checkCoolingRun(true, 1, flatSkin);
    const bool coarse = checkCoolingRun(false, 1, coarseSkin);
    const bool refined = checkCoolingRun(false, 2, refinedSkin);
    const bool converges = std::abs(coarseSkin - refinedSkin) < 0.0004;
    std::printf("[layered cooling] Fourier flux=%d flat=%d moving=%d refined=%d | skin %.3f / %.3f mm\n",
        flux, flat, coarse, refined, 1000.0 * coarseSkin, 1000.0 * refinedSkin);
    return !(flux && flat && coarse && refined && converges);
}

} // namespace derivean::simulation::test
