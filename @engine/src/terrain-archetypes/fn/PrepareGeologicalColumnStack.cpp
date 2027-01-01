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
#include <numbers>
#include <utility>

namespace derivean::engine::terrainArchetypes {
namespace {

constexpr std::uint32_t minimumAuthoritativeMultiHorizonUnits = 3U;

void populateHorizonsFromStratigraphyState(
    const simulation::columnStratigraphy::ColumnStratigraphyState& stratigraphyState,
    const WorldArchetypeContext& worldContext, SharedColumnHorizonProfile& profileOut) noexcept {
    const std::size_t index = static_cast<std::size_t>(worldContext.columnIndex);
    if (index >= stratigraphyState.activeUnitCount.size() || stratigraphyState.layers.empty()) {
        return;
    }
    const std::uint32_t activeCount = std::min(static_cast<std::uint32_t>(stratigraphyState.activeUnitCount[index]),
                                               std::min(static_cast<std::uint32_t>(stratigraphyState.layers.size()),
                                                        static_cast<std::uint32_t>(maximumPreparedGeologicalHorizons)));
    // Homogenized 1-2 unit columns (such as Sandbox Showcase or unstratified basement+cover columns) defer to the
    // conserved cyclic multi-horizon builder so layered escarpments and folded belts retain full vertical bedding.
    if (activeCount < minimumAuthoritativeMultiHorizonUnits) {
        return;
    }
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
            profileOut,
            detail::evaluateHorizonFromConstituentMasses(
                masses, currentDepthMeters, massSummary.bulkThicknessMeters, static_cast<double>(unit.porosityFraction),
                static_cast<double>(unit.cementationFraction), static_cast<double>(unit.brittleDamageFraction),
                static_cast<std::uint8_t>(unitIndexFromMoho), unit.basalUnconformitySharpness, &worldContext));
        currentDepthMeters += massSummary.bulkThicknessMeters;
    }
}

} // namespace

SharedColumnHorizonProfile prepareColumnHorizonProfile(
    const WorldArchetypeContext& worldContext,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState) noexcept {
    SharedColumnHorizonProfile profile{};
    if (stratigraphyState != nullptr) {
        populateHorizonsFromStratigraphyState(*stratigraphyState, worldContext, profile);
    }
    if (profile.horizonCount == 0U) {
        detail::populateConservedCyclicFallbackHorizons(worldContext, profile);
    }
    return profile;
}

PreparedGeologicalColumnStack prepareGeologicalColumnStackWithHorizons(
    const WorldArchetypeContext& worldContext, const SharedColumnHorizonProfile* sharedHorizonProfile) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    PreparedGeologicalColumnStack prepared{};
    prepared.horizonProfile = sharedHorizonProfile;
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
        const double inverseWeightSum = 1.0 / dipWeightSum;
        for (std::uint8_t slot = 0U; slot < prepared.constantDipAxisCount; ++slot) {
            prepared.constantDipAxisWeights[slot] *= inverseWeightSum;
        }
    }

    const core::Vector3Double rawWindVector = worldContext.prevailingWindWorldVectorMetersPerSecond;
    const core::Vector3Double tangentWindVector =
        core::finitePosition(rawWindVector)
            ? core::subtractVectors(rawWindVector,
                                    core::scaleVector(prepared.radialUpUnit,
                                                      core::computeDotProduct(rawWindVector, prepared.radialUpUnit)))
            : core::Vector3Double{0.0, 0.0, 0.0};
    const double tangentWindSpeedMetersPerSecond = core::computeVectorLength(tangentWindVector);
    if (std::isfinite(tangentWindSpeedMetersPerSecond) && tangentWindSpeedMetersPerSecond > 1.0e-4) {
        const double clampedWindSpeed = std::min(tangentWindSpeedMetersPerSecond, 120.0);
        prepared.prevailingWindAxisUnit = core::scaleVector(tangentWindVector, 1.0 / tangentWindSpeedMetersPerSecond);
        prepared.windAnisotropyStrength =
            static_cast<float>(detail::evaluateHermiteSmoothStep(1.5, 14.0, clampedWindSpeed));
    } else {
        prepared.prevailingWindAxisUnit = prepared.strikeAxisUnit;
        prepared.windAnisotropyStrength = 0.0f;
    }
    prepared.windCrossAxisUnit = detail::sanitizeUnitDirectionVector(
        core::computeCrossProduct(prepared.radialUpUnit, prepared.prevailingWindAxisUnit));

    prepared.planetRadiusMeters =
        worldContext.planetRadiusMeters > 1.0 ? worldContext.planetRadiusMeters : defaultPlanetRadiusMeters;
    prepared.baseMacroElevationMeters = detail::sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double strainIntensity = std::clamp(detail::sanitizeNonNegativeDouble(worldContext.strainRatePerSecond) /
                                                  geologicalStackReferenceStrainRatePerSecond,
                                              0.0, geologicalStackMaximumNormalizedStrain);
    prepared.effectiveStrainIntensity = static_cast<float>(strainIntensity);
    prepared.signedConvergenceDirection =
        detail::sanitizeFiniteDouble(worldContext.signedConvergencePerSecond, 0.0) < -1.0e-18 ? -1.0f : 1.0f;
    const double brittleDamage = detail::sanitizeClampedUnitDouble(worldContext.brittleDamage);
    prepared.effectiveBrittleDamage = static_cast<float>(brittleDamage);
    const double explicitFabricStrength = detail::sanitizeClampedUnitDouble(worldContext.lithosphereFabricStrength);
    const double strainDrivenFabricStrength = detail::evaluateHermiteSmoothStep(0.15, 1.5, strainIntensity) * 0.65;
    prepared.fabricAnisotropyStrength =
        static_cast<float>(std::clamp(std::max(explicitFabricStrength, strainDrivenFabricStrength), 0.0, 1.0));
    const double slopeGradient = detail::sanitizeNonNegativeDouble(worldContext.localSlopeGradient);
    prepared.localSlopeGradient = static_cast<float>(slopeGradient);
    prepared.soilThicknessMeters =
        static_cast<float>(detail::sanitizeNonNegativeDouble(worldContext.soilThicknessMeters));
    const double poreMoisture = detail::sanitizeClampedUnitDouble(worldContext.poreMoistureFraction);
    prepared.poreMoistureFraction = static_cast<float>(poreMoisture);

    const double precipitationWetness = detail::evaluateHermiteSmoothStep(
        0.0, livePrecipitationFullWetnessRateMetersPerSecond,
        detail::sanitizeNonNegativeDouble(worldContext.livePrecipitationRateMetersPerSecond));

    const double snowFromMassMeters = detail::sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter) /
                                      snowPackBulkDensityKilogramsPerCubicMeter;
    const double terrestrialIceMeters =
        (detail::sanitizeNonNegativeDouble(worldContext.waterDepthMeters) < liquidWaterMinimumDepthMeters)
            ? (detail::sanitizeClampedUnitDouble(worldContext.surfaceIceFraction) *
               terrestrialIceCapThicknessScaleMeters)
            : 0.0;
    prepared.snowThicknessMeters = static_cast<float>(
        std::clamp(std::max(snowFromMassMeters, terrestrialIceMeters), 0.0, maximumSnowCapThicknessMeters));
    const double glacialDepthMeters = detail::sanitizeNonNegativeDouble(worldContext.glacialErosionDepthMeters);
    prepared.glacialErosionDepthMeters = static_cast<float>(glacialDepthMeters);

    prepared.vegetationCoverFactor = static_cast<float>(detail::evaluateHermiteSmoothStep(
        0.05, geologicalStackVegetationFullCarbonKilogramsPerSquareMeter,
        detail::sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter)));
    // Subsurface crustal groundwater (poreMoisture) represents matte capillary soil moisture inside flat humus
    // meadows rather than standing liquid surface film (capped below liquid pooling so dry hillsides and exposed rock
    // never varnish into glossy plastic; real rain or liquid water still drives full 0..1 film wetness).
    const double flatHumicDepressionMask =
        (1.0 - detail::evaluateHermiteSmoothStep(0.18, 0.38, slopeGradient)) *
        detail::evaluateHermiteSmoothStep(0.08, 0.28, static_cast<double>(prepared.soilThicknessMeters)) *
        detail::evaluateHermiteSmoothStep(0.18, 0.45, static_cast<double>(prepared.vegetationCoverFactor));
    const double humicSoilMoisture = poreMoisture * flatHumicDepressionMask * 0.34;
    prepared.liveWetnessFraction =
        static_cast<float>(std::clamp(std::max(precipitationWetness, humicSoilMoisture), 0.0, 1.0));
    const double rawTemperatureKelvin =
        detail::sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    prepared.surfaceTemperatureKelvin =
        static_cast<float>(rawTemperatureKelvin > 0.0 ? rawTemperatureKelvin : defaultSurfaceTemperatureKelvin);

    const double slopeExposure = detail::evaluateHermiteSmoothStep(0.15, 0.85, slopeGradient);
    const double fluvialExposure = detail::evaluateHermiteSmoothStep(
        1.0, 120.0, detail::sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond));
    const double glacialExposure = detail::evaluateHermiteSmoothStep(0.5, 40.0, glacialDepthMeters);
    prepared.erosionExposureIntensity = static_cast<float>(
        std::clamp(std::max({slopeExposure, fluvialExposure, glacialExposure, 0.60 * brittleDamage}), 0.0, 1.0));
    prepared.planetSeed = worldContext.planetSeed;
    prepared.strataSeed = detail::mixSplitMix64Bits(worldContext.planetSeed ^ 0x53545241544132ULL);
    prepared.strataPhasePrimary = twoPi * detail::convertBitsToUnitDouble(prepared.strataSeed);
    prepared.strataPhaseSecondary =
        twoPi * detail::convertBitsToUnitDouble(detail::mixSplitMix64Bits(prepared.strataSeed));
    return prepared;
}

OwnedGeologicalColumnStack prepareGeologicalColumnStack(
    const WorldArchetypeContext& worldContext,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState) noexcept {
    SharedColumnHorizonProfile profile = prepareColumnHorizonProfile(worldContext, stratigraphyState);
    PreparedGeologicalColumnStack stack = prepareGeologicalColumnStackWithHorizons(worldContext, nullptr);
    return OwnedGeologicalColumnStack{profile, stack};
}

OwnedGeologicalColumnStack prepareGeologicalColumnStackFromPlanetColumn(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    const LiveArchetypeEvents& liveEvents) noexcept {
    const WorldArchetypeContext worldContext =
        buildWorldArchetypeContextFromPlanetColumn(columns, columnIndex, liveEvents);
    return prepareGeologicalColumnStack(worldContext, &columns.stratigraphy);
}

} // namespace derivean::engine::terrainArchetypes
