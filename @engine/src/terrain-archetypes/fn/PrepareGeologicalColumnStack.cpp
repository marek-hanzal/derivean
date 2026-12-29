#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/HorizonConstituentBreakdown.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalColumnProvenanceHelpers.hpp"
#include "terrain-archetypes/fn/InternalGeologicalConstituentMixture.hpp"
#include "terrain-archetypes/fn/InternalGeologicalCyclicityHorizons.hpp"
#include "terrain-archetypes/fn/InternalGeologicalPlanetaryFrame.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes {
namespace {

void populateHorizonsFromStratigraphyState(
    const simulation::columnStratigraphy::ColumnStratigraphyState& stratigraphyState, std::uint32_t columnIndex,
    PreparedGeologicalColumnStack& stackOut) noexcept {
    const std::size_t index = static_cast<std::size_t>(columnIndex);
    if (index >= stratigraphyState.activeUnitCount.size() || stratigraphyState.layers.empty()) {
        return;
    }
    const std::uint32_t activeCount = std::min(static_cast<std::uint32_t>(stratigraphyState.activeUnitCount[index]),
                                               std::min(static_cast<std::uint32_t>(stratigraphyState.layers.size()),
                                                        static_cast<std::uint32_t>(maximumPreparedGeologicalHorizons)));
    double currentDepthMeters = 0.0;
    for (std::uint32_t reverseOffset = 0U; reverseOffset < activeCount; ++reverseOffset) {
        const std::uint32_t unitIndexFromMoho = (activeCount - 1U) - reverseOffset;
        const auto unit =
            simulation::columnStratigraphy::readStratigraphicHorizonUnit(stratigraphyState, index, unitIndexFromMoho);
        const auto massSummary = simulation::columnStratigraphy::evaluateHorizonMassAndThickness(unit);
        if (!(massSummary.bulkThicknessMeters >= geologicalStackMinimumHorizonThicknessMeters)) {
            continue;
        }
        const auto breakdown = simulation::columnStratigraphy::decomposeStratigraphicHorizonConstituents(unit);
        const detail::GeologicalConstituentMassArray masses{
            breakdown.crystallineMaficMassPerArea, breakdown.crystallineFelsicMassPerArea,
            breakdown.coarseClasticMassPerArea,    breakdown.fineClasticMassPerArea,
            breakdown.carbonateRockMassPerArea,    breakdown.evaporiteMassPerArea,
            breakdown.surfaceIronMassPerArea,
        };
        detail::appendPreparedHorizonBounded(
            stackOut,
            detail::evaluateHorizonFromConstituentMasses(
                masses, currentDepthMeters, massSummary.bulkThicknessMeters, static_cast<double>(unit.porosityFraction),
                static_cast<double>(unit.cementationFraction), static_cast<double>(unit.brittleDamageFraction),
                static_cast<std::uint8_t>(unitIndexFromMoho), unit.basalUnconformitySharpness));
        currentDepthMeters += massSummary.bulkThicknessMeters;
    }
}

} // namespace

PreparedGeologicalColumnStack prepareGeologicalColumnStack(
    const WorldArchetypeContext& worldContext,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState) noexcept {
    PreparedGeologicalColumnStack prepared{};
    prepared.radialUpUnit = detail::sanitizeUnitDirectionVector(worldContext.unitDirection);
    prepared.strikeAxisUnit =
        detail::orthonormalizeTangentUnitVector(prepared.radialUpUnit, worldContext.tectonicStrikeWorldUnit);
    prepared.dipAxisUnit =
        detail::sanitizeUnitDirectionVector(core::computeCrossProduct(prepared.radialUpUnit, prepared.strikeAxisUnit));
    const detail::ConstantPlanetaryAxisSelection dipSelection =
        detail::selectConstantPlanetaryAxes(prepared.dipAxisUnit);
    prepared.constantDipAxisCount = static_cast<std::uint8_t>(std::min<std::size_t>(dipSelection.count, 3U));
    double dipWeightSum = 0.0;
    for (std::uint8_t slot = 0U; slot < prepared.constantDipAxisCount; ++slot) {
        prepared.constantDipAxes[slot] = dipSelection.bindings[slot].axisUnit;
        prepared.constantStrikeAxes[slot] =
            detail::selectOrthogonalConstantAxis(dipSelection.bindings[slot].axisUnit, prepared.strikeAxisUnit);
        prepared.constantDipAxisWeights[slot] = dipSelection.bindings[slot].weight;
        dipWeightSum += dipSelection.bindings[slot].weight;
    }
    if (dipWeightSum > 1.0e-12) {
        for (std::uint8_t slot = 0U; slot < prepared.constantDipAxisCount; ++slot) {
            prepared.constantDipAxisWeights[slot] /= dipWeightSum;
        }
    }
    prepared.fabricAnisotropyAxisUnit = prepared.strikeAxisUnit;
    prepared.fabricCrossAxisUnit = prepared.dipAxisUnit;

    const core::Vector3Double rawWindVector = worldContext.prevailingWindWorldVectorMetersPerSecond;
    const core::Vector3Double tangentWindVector =
        core::finitePosition(rawWindVector)
            ? core::subtractVectors(rawWindVector,
                                    core::scaleVector(prepared.radialUpUnit,
                                                      core::computeDotProduct(rawWindVector, prepared.radialUpUnit)))
            : core::Vector3Double{0.0, 0.0, 0.0};
    const double tangentWindSpeedMetersPerSecond = core::computeVectorLength(tangentWindVector);
    if (std::isfinite(tangentWindSpeedMetersPerSecond) && tangentWindSpeedMetersPerSecond > 1.0e-4) {
        prepared.prevailingWindSpeedMetersPerSecond = std::min(tangentWindSpeedMetersPerSecond, 120.0);
        prepared.prevailingWindAxisUnit = core::scaleVector(tangentWindVector, 1.0 / tangentWindSpeedMetersPerSecond);
        prepared.windAnisotropyStrength =
            detail::evaluateHermiteSmoothStep(1.5, 14.0, prepared.prevailingWindSpeedMetersPerSecond);
    } else {
        prepared.prevailingWindSpeedMetersPerSecond = 0.0;
        prepared.prevailingWindAxisUnit = prepared.strikeAxisUnit;
        prepared.windAnisotropyStrength = 0.0;
    }
    prepared.windCrossAxisUnit = detail::sanitizeUnitDirectionVector(
        core::computeCrossProduct(prepared.radialUpUnit, prepared.prevailingWindAxisUnit));

    prepared.planetRadiusMeters =
        worldContext.planetRadiusMeters > 1.0 ? worldContext.planetRadiusMeters : defaultPlanetRadiusMeters;
    prepared.baseMacroElevationMeters = detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    prepared.effectiveStrainIntensity = std::clamp(detail::sanitizeNonNegativeDouble(worldContext.strainRatePerSecond) /
                                                       geologicalStackReferenceStrainRatePerSecond,
                                                   0.0, geologicalStackMaximumNormalizedStrain);
    prepared.signedConvergenceDirection =
        detail::sanitizeFiniteDouble(worldContext.signedConvergencePerSecond, 0.0) < -1.0e-18 ? -1.0 : 1.0;
    prepared.effectiveBrittleDamage = detail::sanitizeClampedUnitDouble(worldContext.brittleDamage);
    const double explicitFabricStrength = detail::sanitizeClampedUnitDouble(worldContext.lithosphereFabricStrength);
    const double strainDrivenFabricStrength =
        detail::evaluateHermiteSmoothStep(0.15, 1.5, prepared.effectiveStrainIntensity) * 0.65;
    prepared.fabricAnisotropyStrength =
        std::clamp(std::max(explicitFabricStrength, strainDrivenFabricStrength), 0.0, 1.0);
    prepared.localSlopeGradient = detail::sanitizeNonNegativeDouble(worldContext.localSlopeGradient);
    prepared.soilThicknessMeters = detail::sanitizeNonNegativeDouble(worldContext.soilThicknessMeters);
    prepared.poreMoistureFraction = detail::sanitizeClampedUnitDouble(worldContext.poreMoistureFraction);

    const double precipitationWetness = detail::evaluateHermiteSmoothStep(
        0.0, livePrecipitationFullWetnessRateMetersPerSecond,
        detail::sanitizeNonNegativeDouble(worldContext.livePrecipitationRateMetersPerSecond));
    prepared.liveWetnessFraction = std::clamp(std::max(precipitationWetness, prepared.poreMoistureFraction), 0.0, 1.0);

    const double snowFromMassMeters = detail::sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter) /
                                      snowPackBulkDensityKilogramsPerCubicMeter;
    const double terrestrialIceMeters =
        (detail::sanitizeNonNegativeDouble(worldContext.waterDepthMeters) < liquidWaterMinimumDepthMeters)
            ? (detail::sanitizeClampedUnitDouble(worldContext.surfaceIceFraction) *
               terrestrialIceCapThicknessScaleMeters)
            : 0.0;
    prepared.snowThicknessMeters =
        std::clamp(std::max(snowFromMassMeters, terrestrialIceMeters), 0.0, maximumSnowCapThicknessMeters);
    prepared.glacialErosionDepthMeters = detail::sanitizeNonNegativeDouble(worldContext.glacialErosionDepthMeters);

    prepared.vegetationCoverFactor = detail::evaluateHermiteSmoothStep(
        0.05, geologicalStackVegetationFullCarbonKilogramsPerSquareMeter,
        detail::sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter));
    const double rawTemperatureKelvin =
        detail::sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    prepared.surfaceTemperatureKelvin =
        rawTemperatureKelvin > 0.0 ? rawTemperatureKelvin : defaultSurfaceTemperatureKelvin;

    const double slopeExposure = detail::evaluateHermiteSmoothStep(0.15, 0.85, prepared.localSlopeGradient);
    const double fluvialExposure = detail::evaluateHermiteSmoothStep(
        1.0, 120.0, detail::sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond));
    const double glacialExposure = detail::evaluateHermiteSmoothStep(0.5, 40.0, prepared.glacialErosionDepthMeters);
    prepared.erosionExposureIntensity = std::clamp(
        std::max({slopeExposure, fluvialExposure, glacialExposure, 0.60 * prepared.effectiveBrittleDamage}), 0.0, 1.0);
    prepared.planetSeed = worldContext.planetSeed;
    prepared.columnIndex = worldContext.columnIndex;

    if (stratigraphyState != nullptr) {
        populateHorizonsFromStratigraphyState(*stratigraphyState, worldContext.columnIndex, prepared);
    }
    if (prepared.horizonCount == 0U) {
        detail::populateConservedCyclicFallbackHorizons(worldContext, prepared);
    }
    return prepared;
}

PreparedGeologicalColumnStack prepareGeologicalColumnStackFromPlanetColumn(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    const LiveArchetypeEvents& liveEvents) noexcept {
    const WorldArchetypeContext worldContext =
        buildWorldArchetypeContextFromPlanetColumn(columns, columnIndex, liveEvents);
    return prepareGeologicalColumnStack(worldContext, &columns.stratigraphy);
}

} // namespace derivean::engine::terrainArchetypes
