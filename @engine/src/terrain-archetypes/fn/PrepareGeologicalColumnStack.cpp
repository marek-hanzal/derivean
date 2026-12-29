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
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes {
namespace {

void appendPreparedHorizon(PreparedGeologicalColumnStack& stackOut, const PreparedGeologicalHorizon& horizon) noexcept {
    if (stackOut.horizonCount >= maximumPreparedGeologicalHorizons) {
        return;
    }
    stackOut.horizons[stackOut.horizonCount] = horizon;
    ++stackOut.horizonCount;
}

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
        appendPreparedHorizon(
            stackOut,
            detail::evaluateHorizonFromConstituentMasses(
                masses, currentDepthMeters, massSummary.bulkThicknessMeters, static_cast<double>(unit.porosityFraction),
                static_cast<double>(unit.cementationFraction), static_cast<double>(unit.brittleDamageFraction),
                static_cast<std::uint8_t>(unitIndexFromMoho), unit.basalUnconformitySharpness));
        currentDepthMeters += massSummary.bulkThicknessMeters;
    }
}

void populateFallbackHorizonsFromContext(const WorldArchetypeContext& worldContext,
                                         PreparedGeologicalColumnStack& stackOut) noexcept {
    const double lithification = detail::sanitizeClampedUnitDouble(worldContext.sedimentLithificationFraction);
    const double damage = detail::sanitizeClampedUnitDouble(worldContext.brittleDamage);
    double currentDepthMeters = 0.0;
    std::uint8_t syntheticIndex = 0U;

    const auto appendSingleConstituentLayer = [&](std::size_t constituentIndex, double thicknessMeters,
                                                  double porosityFraction, double cementationFraction) noexcept {
        if (!(thicknessMeters >= geologicalStackMinimumHorizonThicknessMeters) ||
            stackOut.horizonCount >= maximumPreparedGeologicalHorizons) {
            return;
        }
        detail::GeologicalConstituentMassArray masses{};
        masses[constituentIndex] =
            thicknessMeters * geologicalConstituentPropertyTable[constituentIndex].grainDensityKilogramsPerCubicMeter;
        appendPreparedHorizon(stackOut, detail::evaluateHorizonFromConstituentMasses(
                                            masses, currentDepthMeters, thicknessMeters, porosityFraction,
                                            cementationFraction, damage, syntheticIndex, 0.25f));
        currentDepthMeters += thicknessMeters;
        ++syntheticIndex;
    };

    appendSingleConstituentLayer(geologicalConstituentIndexEvaporite,
                                 detail::sanitizeNonNegativeDouble(worldContext.evaporiteThicknessMeters), 0.05,
                                 std::max(0.5, lithification));
    appendSingleConstituentLayer(geologicalConstituentIndexCarbonate,
                                 detail::sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters),
                                 0.30 * (1.0 - 0.65 * lithification), lithification);
    appendSingleConstituentLayer(geologicalConstituentIndexCoarseClastic,
                                 detail::sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters),
                                 0.32 * (1.0 - 0.65 * lithification), lithification);
    appendSingleConstituentLayer(geologicalConstituentIndexFineClastic,
                                 detail::sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters),
                                 0.40 * (1.0 - 0.65 * lithification), lithification);

    const double maficShare = detail::sanitizeClampedUnitDouble(worldContext.basaltFraction);
    const double felsicShare = detail::sanitizeClampedUnitDouble(worldContext.felsicFraction);
    const double basementWeightSum = maficShare + felsicShare;
    const double normalizedMafic = basementWeightSum > 1.0e-6 ? (maficShare / basementWeightSum) : 0.60;
    const double normalizedFelsic = basementWeightSum > 1.0e-6 ? (felsicShare / basementWeightSum) : 0.40;
    const double basementThicknessMeters =
        std::max(geologicalStackDefaultBasementThicknessMeters,
                 detail::sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters) +
                     detail::sanitizeNonNegativeDouble(worldContext.volcanicEdificeThicknessMeters));
    detail::GeologicalConstituentMassArray basementMasses{};
    basementMasses[geologicalConstituentIndexCrystallineMafic] = normalizedMafic * basementThicknessMeters;
    basementMasses[geologicalConstituentIndexCrystallineFelsic] = normalizedFelsic * basementThicknessMeters;
    appendPreparedHorizon(stackOut, detail::evaluateHorizonFromConstituentMasses(basementMasses, currentDepthMeters,
                                                                                 basementThicknessMeters, 0.02, 1.0,
                                                                                 damage, syntheticIndex, 0.80f));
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
    const double glacialExposure = detail::evaluateHermiteSmoothStep(
        0.5, 40.0, detail::sanitizeNonNegativeDouble(worldContext.glacialErosionDepthMeters));
    prepared.erosionExposureIntensity = std::clamp(
        std::max({slopeExposure, fluvialExposure, glacialExposure, 0.60 * prepared.effectiveBrittleDamage}), 0.0, 1.0);
    prepared.planetSeed = worldContext.planetSeed;
    prepared.columnIndex = worldContext.columnIndex;

    if (stratigraphyState != nullptr) {
        populateHorizonsFromStratigraphyState(*stratigraphyState, worldContext.columnIndex, prepared);
    }
    if (prepared.horizonCount == 0U) {
        populateFallbackHorizonsFromContext(worldContext, prepared);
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
