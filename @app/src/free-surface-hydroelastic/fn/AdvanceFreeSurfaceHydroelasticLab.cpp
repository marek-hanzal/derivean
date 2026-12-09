#include "free-surface-hydroelastic/fn/AdvanceFreeSurfaceHydroelasticLab.hpp"

#include "cooling-channel/fn/CoolingChannelThermodynamics.hpp"
#include "free-surface-hydroelastic/constant/FreeSurfaceHydroelasticFixture.hpp"
#include "free-surface-lab/fn/SampleFreeSurfaceLabDisturbance.hpp"
#include "hydroelastic-channel/fn/AdvanceHydroelasticChannel.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

#include <array>
#include <cmath>
#include <utility>

namespace derivean::application::freeSurfaceLab {

std::optional<FreeSurfaceHydroelasticLab> prepareFreeSurfaceHydroelasticLab(bool flatStart) {
    using namespace simulation::hydroelasticChannel;
    using namespace simulation::silicateElasticity;
    std::array<double, channelCellCount> thicknesses{};
    thicknesses.fill(preparedLidThicknessMeters);
    auto model = prepareHydroelasticChannel(coveredLiquidGeometry, thicknesses, columnProperties.densityKilogramsPerCubicMeter,
        forsteriteYoungModulusPascalsAt1200Kelvin, forsteritePoissonRatioAt1200Kelvin, simulationStepSeconds);
    if (!model) return std::nullopt;

    HydroelasticChannelStep state{
        .surface = {std::vector<double>(channelCellCount), std::vector<double>(channelCellCount - 1)},
        .lidPressureAnomaliesPascals = std::vector<double>(channelCellCount),
        .drivingPressureAnomaliesPascals = std::vector<double>(channelCellCount),
    };
    if (!flatStart) {
        // Use the existing wave crest in the shallow-water velocity scale and its smooth footprint.
        const double peakSpeed = crestDisplacementMeters *
            std::sqrt(coveredLiquidGeometry.gravityMetersPerSecondSquared / coveredLiquidGeometry.referenceDepthMeters);
        auto& velocities = state.surface.faceVelocitiesMetersPerSecond;
        for (std::size_t face = 0; face < velocities.size(); ++face) {
            const double meters = static_cast<double>(face + 1) * channelGeometry.cellLengthMeters - channelHalfLengthMeters;
            velocities[face] = peakSpeed * sampleFreeSurfaceLabDisturbance(meters);
        }
    }

    FreeSurfaceHydroelasticLab lab{std::move(*model), std::move(state), {}, {}, 0.0};
    lab.initialMechanicalEnergyJoules = measureHydroelasticMechanicalEnergyJoules(lab);
    return lab;
}

bool advanceFreeSurfaceHydroelasticLab(FreeSurfaceHydroelasticLab& lab) {
    if (!advanceHydroelasticChannel(lab.model, lab.current.surface, lab.trial, lab.workspace)) return false;
    std::swap(lab.current, lab.trial);
    return true;
}

void projectFreeSurfaceHydroelasticLayers(const FreeSurfaceHydroelasticLab& lab,
    simulation::layeredCoolingChannel::LayeredCoolingChannelState& layerView) {
    const auto& state = lab.current.surface;
    constexpr double liquidSpecificEnthalpy = simulation::coolingChannel::specificLiquidEnthalpy(
        channelMaterial.phase.liquidusKelvin, channelMaterial);
    constexpr double solidSpecificEnthalpy = channelMaterial.specificHeatCapacityJoulesPerKilogramKelvin *
        (preparedLidTemperatureKelvin - channelMaterial.phase.solidusKelvin);
    layerView.columns.resize(channelCellCount);
    for (std::size_t cell = 0; cell < layerView.columns.size(); ++cell) {
        const double solidMass = columnProperties.areaSquareMeters * lab.model.lidMassKilogramsPerSquareMeter[cell];
        const double liquidMass = channelMassPerMeter * (coveredLiquidGeometry.referenceDepthMeters + state.cellSurfaceOffsetsMeters[cell]);
        auto& column = layerView.columns[cell];
        column.resize(2);
        column[0] = {solidMass, solidMass * solidSpecificEnthalpy};
        column[1] = {liquidMass, liquidMass * liquidSpecificEnthalpy};
    }
    layerView.faceWeightedVelocitiesMetersPerSecond = state.faceVelocitiesMetersPerSecond;
    layerView.faceDepthWeights.assign(state.faceVelocitiesMetersPerSecond.size(), 1.0);
    layerView.radiatedJoules = 0.0;
}

double measureHydroelasticMechanicalEnergyJoules(const FreeSurfaceHydroelasticLab& lab) noexcept {
    const auto balance = measureHydroelasticChannel(lab.model, lab.current.surface);
    return balance.liquid.potentialEnergyJoules + balance.liquid.kineticEnergyJoules +
        balance.bendingEnergyJoules + balance.lidKineticEnergyJoules;
}

} // namespace derivean::application::freeSurfaceLab
