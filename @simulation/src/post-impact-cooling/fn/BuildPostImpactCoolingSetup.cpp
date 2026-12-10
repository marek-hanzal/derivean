#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-cooling/fn/BuildMixtureEnthalpyTable.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingShells.hpp"
#include "radiating-surface/fn/ComputeRadiationResistanceLength.hpp"
#include "radiating-surface/fn/ComputeSphericalSurfaceResistance.hpp"

#include <cmath>
#include <numbers>
#include <utility>

namespace derivean::simulation::postImpact {

std::optional<PostImpactCoolingSetup> buildPostImpactCoolingSetup(std::uint32_t samplesPerDoubling,
                                                                  PostImpactPhaseLaw phaseLaw) {
    if (samplesPerDoubling == 0U) {
        return std::nullopt;
    }
    constexpr double conductivity = mantleConductivityWattsPerMeterKelvin;
    const double blackbodyFlux =
        material::computeRadiativeHeatFluxWattsPerSquareMeter(1.0, mantlePotentialTemperatureKelvin, 0.0);
    // Keep the same grid in the insulated control. Only the boundary flux differs.
    const double firstThickness = radiatingSurface::computeRadiationResistanceLengthMeters(
                                      conductivity, mantlePotentialTemperatureKelvin, blackbodyFlux) /
                                  samplesPerDoubling;
    const double stepGrowth = std::expm1(std::numbers::ln2 / samplesPerDoubling);
    auto enthalpyTable =
        mixtureCooling::buildMixtureEnthalpyTable(coolingMaterials, enthalpyReferenceTemperatureKelvin);
    if (!enthalpyTable) {
        return std::nullopt;
    }
    auto shells = buildPostImpactCoolingShells(*enthalpyTable, firstThickness, 1.0 + stepGrowth, phaseLaw);
    if (shells.empty()) {
        return std::nullopt;
    }
    for (auto& shell : shells) {
        const auto& localTable = shell.localEnthalpyTable ? *shell.localEnthalpyTable : *enthalpyTable;
        const auto& lastKnot = localTable.knots.back();
        auto& liquid = shell.liquidEquilibriumReference;
        liquid.temperatureKelvin = lastKnot.temperatureKelvin;
        for (std::size_t constituent = 0; constituent < shell.constituentsPerSquareMeter.size(); ++constituent) {
            const double mass = shell.constituentsPerSquareMeter[constituent].massKilograms;
            liquid.enthalpyJoulesPerSquareMeter +=
                mass * lastKnot.constituents[constituent].liquidSideJoulesPerKilogram;
            liquid.heatCapacityJoulesPerSquareMeterKelvin += mass * localTable.liquidSpecificHeats[constituent];
        }
    }
    const double surfaceResistance = radiatingSurface::computeSphericalSurfaceResistance(
        shells.front().midpointDepthMeters, surfaceRadiusMeters, conductivity);
    const double firstStep = firstThickness * shells.front().constituentsPerSquareMeter[0].massKilograms *
                             mantleSpecificHeatJoulesPerKilogramKelvin / conductivity;
    return PostImpactCoolingSetup{std::move(*enthalpyTable), std::move(shells), surfaceResistance, firstStep,
                                  stepGrowth};
}

} // namespace derivean::simulation::postImpact
