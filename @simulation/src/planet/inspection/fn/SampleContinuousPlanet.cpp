#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "math/type/Vector3Double.hpp"
#include "planet/type/PlanetContinuousSample.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include "material/type/MaterialIdentifier.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "sphere/type/DelaunayBarycentricLocation.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

namespace {

material::MaterialIdentifier resolveSampledMaterial(
    material::MaterialIdentifier selectedMaterial,
    material::MaterialIdentifier primaryMaterial,
    const material::PhaseEquilibriumState& equilibrium
) noexcept {
    using material::MaterialIdentifier;
    const auto selectedBase = material::extractBaseMaterial(selectedMaterial);
    const auto primaryBase = material::extractBaseMaterial(primaryMaterial);
    if (selectedBase == primaryBase || primaryBase == MaterialIdentifier::Water || primaryBase == MaterialIdentifier::Ice) {
        return equilibrium.effectiveMaterialIdentifier;
    }
    if (!material::isMoltenMaterial(material::resolveThermodynamicMaterialIdentifier(primaryMaterial))) {
        return selectedMaterial;
    }
    if (equilibrium.isRheologicallyLocked) {
        if (selectedBase != MaterialIdentifier::Water && selectedBase != MaterialIdentifier::Ice &&
            selectedBase != MaterialIdentifier::SilicateMagma &&
            material::getMaterialProperties(selectedBase).rheologyModel == material::RheologyModel::RigidSolid) {
            return selectedBase;
        }
    } else if (material::isMoltenMaterial(material::resolveThermodynamicMaterialIdentifier(selectedBase))) {
        return material::makeMoltenMaterial(selectedBase);
    }
    return equilibrium.effectiveMaterialIdentifier;
}

PlanetContinuousSample interpolateFromDelaunayLocation(
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const sphere::DelaunayBarycentricLocation& location,
    const math::Vector3Double& unitDirection
) noexcept {
    const auto [firstCellIndex, secondCellIndex, thirdCellIndex] = location.vertexCellIndices;
    const auto [firstWeight, secondWeight, thirdWeight] = location.barycentricWeights;
    const auto interpolate = [&](const std::vector<double>& field) noexcept {
        return firstWeight * field[firstCellIndex] + secondWeight * field[secondCellIndex] +
               thirdWeight * field[thirdCellIndex];
    };
    const auto interpolateOptional = [&](const std::vector<double>& field, double fallback) noexcept {
        return (firstCellIndex < field.size() && secondCellIndex < field.size() && thirdCellIndex < field.size())
            ? interpolate(field)
            : fallback;
    };
    const auto interpolateRate = [&](const std::vector<double>& field) noexcept -> std::optional<double> {
        const double rate = interpolateOptional(field, std::numeric_limits<double>::quiet_NaN());
        return std::isfinite(rate) ? std::optional{rate} : std::nullopt;
    };

    // A material label comes from the dominant corner, with its GPU table slot breaking
    // ties, as in WorldSurfaceVertex.slang. Enthalpy continues to interpolate across the triangle.
    const auto readMaterial = [&state](std::uint32_t cellIndex) {
        return cellIndex < state.cellMaterialIdentifiers.size()
            ? state.cellMaterialIdentifiers[cellIndex] : state.primaryFluidMaterial;
    };
    auto materialIdentifier = readMaterial(firstCellIndex);
    double greatestWeight = firstWeight;
    for (std::size_t cornerIndex = 1; cornerIndex < location.vertexCellIndices.size(); ++cornerIndex) {
        const double weight = location.barycentricWeights[cornerIndex];
        if (weight < greatestWeight) {
            continue;
        }
        const auto candidate = readMaterial(location.vertexCellIndices[cornerIndex]);
        if (weight > greatestWeight ||
            material::computeGpuMaterialTableIndex(candidate) < material::computeGpuMaterialTableIndex(materialIdentifier)) {
            materialIdentifier = candidate;
            greatestWeight = weight;
        }
    }

    const double depth = interpolate(state.fluidDepthMeters);
    const double bedrock = interpolate(state.bedrockElevationMeters);

    // Interpolate conserved column enthalpy (h * theta) directly so phase boundaries and
    // isothermal latent-heat plateaus never lose or invent thermal energy across handoff (#78).
    // Sample the actual wet depth and use zero raw specific enthalpy on dry columns, as in the GPU landing patch.
    const double columnEnthalpyEquivalentKelvinMeters = interpolate(state.depthTemperatureProduct);
    const double specificEnthalpyEquivalentKelvin =
        depth > 0.0 ? columnEnthalpyEquivalentKelvinMeters / depth : 0.0;
    const material::PhaseEquilibriumState equilibrium =
        material::equilibratePhaseFromEnthalpy(specificEnthalpyEquivalentKelvin, state.primaryFluidMaterial);

    // Sample conserved column momentum in the common planet frame before projecting at the query direction.
    const math::Vector3Double columnMomentum{
        interpolate(state.momentumComponentX),
        interpolate(state.momentumComponentY),
        interpolate(state.momentumComponentZ),
    };
    math::Vector3Double eastTangent{};
    math::Vector3Double northTangent{};
    sphere::computeGeographicEastNorthTangents(unitDirection, eastTangent, northTangent);
    const double momentumDepthMeters = std::max(depth, 1.0e-6);
    const double flowEast = math::computeDotProduct(columnMomentum, eastTangent) / momentumDepthMeters;
    const double flowNorth = math::computeDotProduct(columnMomentum, northTangent) / momentumDepthMeters;
    const double crustThickness = interpolateOptional(state.crustThicknessMeters, 0.0);

    return PlanetContinuousSample{
        .materialIdentifier = resolveSampledMaterial(materialIdentifier, state.primaryFluidMaterial, equilibrium),
        .fluidDepthMeters = depth,
        .bedrockElevationMeters = bedrock,
        .surfaceElevationOffsetMeters = (bedrock + depth) - configuration.referenceFluidDepthMeters,
        .temperatureKelvin = equilibrium.temperatureKelvin,
        .specificEnthalpyEquivalentKelvin = specificEnthalpyEquivalentKelvin,
        .columnEnthalpyEquivalentKelvinMeters = columnEnthalpyEquivalentKelvinMeters,
        .solidFraction = equilibrium.solidFraction,
        .flowEastMetersPerSecond = flowEast,
        .flowNorthMetersPerSecond = flowNorth,
        .flowSpeedMetersPerSecond = std::hypot(flowEast, flowNorth),
        .depthRateMetersPerSecond = interpolateRate(state.depthRateMetersPerSecond),
        .temperatureRateKelvinPerSecond = interpolateRate(state.temperatureRateKelvinPerSecond),
        .mantleTemperatureDeltaKelvin = interpolateOptional(state.mantleTemperatureDeltaKelvin, 0.0),
        .crustThicknessMeters = crustThickness,
        .chemicalCrustThicknessMeters = interpolateOptional(state.chemicalCrustThicknessMeters, 0.0),
        .crustFelsicFraction = interpolateOptional(state.crustFelsicFraction, 0.0),
        .lithosphereThicknessMeters = interpolateOptional(state.lithosphereThicknessMeters, crustThickness),
        .crustAgeSeconds = interpolateOptional(state.crustAgeSeconds, 0.0),
    };
}

} // namespace

PlanetContinuousSample samplePlanetContinuousAtDirection(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection
) noexcept {
    const sphere::DelaunayBarycentricLocation location =
        sphere::locateDelaunayBarycentric(grid, unitDirection);
    return interpolateFromDelaunayLocation(configuration, state, location, unitDirection);
}

PlanetContinuousSample samplePlanetContinuousWithHint(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection,
    std::uint32_t& hintTriangleIndex
) noexcept {
    const sphere::DelaunayBarycentricLocation location =
        sphere::locateDelaunayBarycentricWithHint(grid, unitDirection, hintTriangleIndex);
    return interpolateFromDelaunayLocation(configuration, state, location, unitDirection);
}

} // namespace derivean::simulation::planet
