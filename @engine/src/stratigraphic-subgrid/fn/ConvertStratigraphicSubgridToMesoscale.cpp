#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::stratigraphicSubgrid {

namespace {

[[nodiscard]] double readSafeDoubleField(const std::vector<double>& field, std::uint32_t index,
                                         double fallback) noexcept {
    if (index < field.size() && std::isfinite(field[index])) {
        return field[index];
    }
    return fallback;
}

[[nodiscard]] double readSafeFloatField(const std::vector<float>& field, std::uint32_t index,
                                        double fallback) noexcept {
    if (index < field.size() && std::isfinite(field[index])) {
        return static_cast<double>(field[index]);
    }
    return fallback;
}

} // namespace

mesoscaleIncision::StratifiedHorizonProfile convertSubgridCellToHorizonProfile(
    const StratigraphicSubgridCell& cell, double surfaceReferenceElevationMeters, double beddingDipGradientEast,
    double beddingDipGradientNorth) noexcept {
    mesoscaleIncision::StratifiedHorizonProfile profile{};
    profile.beddingDipGradientEast = std::isfinite(beddingDipGradientEast) ? beddingDipGradientEast : 0.0;
    profile.beddingDipGradientNorth = std::isfinite(beddingDipGradientNorth) ? beddingDipGradientNorth : 0.0;

    const std::uint32_t boundedCount =
        std::min(cell.activeHorizonCount, mesoscaleIncision::maximumStratigraphicHorizonsPerColumn);
    double totalStackThicknessMeters = 0.0;
    std::uint32_t emittedCount = 0U;

    for (std::uint32_t unitIndex = 0U; unitIndex < boundedCount; ++unitIndex) {
        const StratigraphicSubgridHorizonUnit& source = cell.horizons[unitIndex];
        const double totalMafic = std::max(0.0, source.maficSilicateMassPerAreaKilogramsPerSquareMeter);
        const double totalFelsic = std::max(0.0, source.felsicSilicateMassPerAreaKilogramsPerSquareMeter);
        const double totalSilicate = totalMafic + totalFelsic;
        const double coarseClastic =
            std::min(std::max(0.0, source.coarseClasticMassPerAreaKilogramsPerSquareMeter), totalSilicate);
        const double fineClastic = std::min(std::max(0.0, source.fineClasticMassPerAreaKilogramsPerSquareMeter),
                                            std::max(0.0, totalSilicate - coarseClastic));
        const double crystallineSilicate = std::max(0.0, totalSilicate - (coarseClastic + fineClastic));
        const double crystallineShare = totalSilicate > 0.0 ? (crystallineSilicate / totalSilicate) : 0.0;

        mesoscaleIncision::StratifiedHorizonDescriptor descriptor{
            .maficSilicateMassPerAreaKilogramsPerSquareMeter = totalMafic * crystallineShare,
            .felsicSilicateMassPerAreaKilogramsPerSquareMeter = totalFelsic * crystallineShare,
            .coarseClasticMassPerAreaKilogramsPerSquareMeter = coarseClastic,
            .fineClasticMassPerAreaKilogramsPerSquareMeter = fineClastic,
            .carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, source.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter),
            .evaporiteMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, source.evaporiteMassPerAreaKilogramsPerSquareMeter),
            .surfaceIronMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, source.surfaceIronMassPerAreaKilogramsPerSquareMeter),
            .poreFluidMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, source.poreFluid.carrierFluidMassPerAreaKilogramsPerSquareMeter),
            .porosityFraction = source.porosityFraction,
            .cementationFraction = source.cementationFraction,
            .brittleDamageFraction = source.brittleDamageFraction,
            .fabricCoherenceFraction = source.fabricCoherenceFraction,
            .fabricStrikeRadians = source.fabricStrikeRadians,
            .basalUnconformitySharpness = source.basalUnconformitySharpness,
        };
        const double thicknessMeters = mesoscaleIncision::computeStratifiedHorizonThicknessMeters(descriptor);
        if (!(thicknessMeters > 1.0e-5)) {
            continue;
        }
        profile.horizons[emittedCount++] = descriptor;
        totalStackThicknessMeters += thicknessMeters;
    }

    profile.horizonCount = emittedCount;
    profile.baseElevationMeters =
        (std::isfinite(surfaceReferenceElevationMeters) ? surfaceReferenceElevationMeters : 0.0) -
        totalStackThicknessMeters;
    return profile;
}

brittleDiscontinuity::TectonicStrainRegimeInput buildTectonicStrainRegimeFromPlanetColumns(
    const simulation::planetColumns::PlanetColumns& columns,
    const simulation::columnTectonics::ColumnDeformationFieldSnapshot* deformationSnapshot, std::uint32_t columnIndex,
    const glm::dvec3& worldUnitDirection, double elevationMeters, double referenceDatumElevationMeters,
    std::uint64_t worldSeed) noexcept {
    const glm::dvec3 lagrangianOrigin = computeLagrangianSubcellDirection(columns, columnIndex, worldUnitDirection);
    const double planetRadiusMeters =
        std::max(columns.parameters.referenceRadiusMeters, brittleDiscontinuity::minimumPlanetRadiusMeters);

    const double baseDamage = std::clamp(readSafeDoubleField(columns.brittleDamage, columnIndex, 0.0), 0.0, 1.0);
    const double totalStrainRate = std::max(0.0, readSafeDoubleField(columns.strainRatePerSecond, columnIndex, 0.0));
    const double crustalThicknessMeters =
        std::clamp(readSafeDoubleField(columns.crustalTotalThicknessMeters, columnIndex, 35'000.0), 1'000.0, 120'000.0);
    const double surfaceLiquid =
        std::clamp(readSafeDoubleField(columns.surfaceLiquidFraction, columnIndex, 0.0), 0.0, 1.0);
    const double maficEdifice =
        std::max(0.0, readSafeDoubleField(columns.maficVolcanicEdificeThicknessMeters, columnIndex, 0.0));
    const double felsicEdifice =
        std::max(0.0, readSafeDoubleField(columns.felsicVolcanicEdificeThicknessMeters, columnIndex, 0.0));

    double signedConvergence = 0.0;
    double shearStrainRate = totalStrainRate;
    double effectiveDamage = baseDamage;
    double strikeCoherence = std::clamp(readSafeDoubleField(columns.lithosphereFabric, columnIndex, 0.0), 0.0, 1.0);
    glm::dvec3 strikeWorldDirection{1.0, 0.0, 0.0};

    if (deformationSnapshot != nullptr && columnIndex < deformationSnapshot->signedConvergencePerSecond.size()) {
        signedConvergence = readSafeFloatField(deformationSnapshot->signedConvergencePerSecond, columnIndex, 0.0);
        shearStrainRate =
            std::max(0.0, readSafeFloatField(deformationSnapshot->deviatoricShearRatePerSecond, columnIndex, 0.0));
        effectiveDamage = std::max(
            effectiveDamage,
            std::clamp(readSafeFloatField(deformationSnapshot->maximumIncidentEdgeDamage, columnIndex, 0.0), 0.0, 1.0));
        const double strikeEast = readSafeFloatField(deformationSnapshot->principalStrikeEast, columnIndex, 0.0);
        const double strikeNorth = readSafeFloatField(deformationSnapshot->principalStrikeNorth, columnIndex, 0.0);
        const double strikeMagnitude = std::hypot(strikeEast, strikeNorth);
        if (strikeMagnitude > 1.0e-5) {
            const glm::dvec3 normalizedWorld =
                brittleDiscontinuity::normalizeDirectionOrFallback(worldUnitDirection, glm::dvec3{0.0, 1.0, 0.0});
            const double horizontalSquared =
                normalizedWorld.x * normalizedWorld.x + normalizedWorld.z * normalizedWorld.z;
            const glm::dvec3 poleAxis =
                horizontalSquared < 1.0e-12 ? glm::dvec3{0.0, 0.0, 1.0} : glm::dvec3{0.0, 1.0, 0.0};
            const glm::dvec3 eastUnit = glm::normalize(glm::cross(poleAxis, normalizedWorld));
            const glm::dvec3 northUnit = glm::cross(normalizedWorld, eastUnit);
            strikeWorldDirection = brittleDiscontinuity::normalizeDirectionOrFallback(
                eastUnit * strikeEast + northUnit * strikeNorth, eastUnit);
            strikeCoherence = std::max(strikeCoherence, std::clamp(strikeMagnitude, 0.0, 1.0));
        }
    }

    const double edificeMeltPotential = std::clamp((maficEdifice + felsicEdifice) / 1'500.0, 0.0, 1.0);
    const double divergenceMeltPotential = std::clamp(
        std::max(0.0, -signedConvergence) / (2.0 * brittleDiscontinuity::referenceConvergenceRatePerSecond), 0.0, 1.0);
    const double meltPotential =
        std::clamp(std::max({edificeMeltPotential, divergenceMeltPotential, surfaceLiquid}), 0.0, 1.0);

    return brittleDiscontinuity::TectonicStrainRegimeInput{
        .crustMaterialOriginDirection = lagrangianOrigin,
        .elevationMeters = std::isfinite(elevationMeters) ? elevationMeters : 0.0,
        .referenceDatumElevationMeters =
            std::isfinite(referenceDatumElevationMeters) ? referenceDatumElevationMeters : 0.0,
        .planetRadiusMeters = planetRadiusMeters,
        .worldSeed = worldSeed != 0U ? worldSeed : columns.parameters.seed,
        .principalStrikeUnitDirection = strikeWorldDirection,
        .strikeCoherenceFraction = strikeCoherence,
        .signedHorizontalConvergencePerSecond = signedConvergence,
        .shearStrainRatePerSecond = shearStrainRate,
        .brittleDamageFraction = effectiveDamage,
        .crustalThicknessMeters = crustalThicknessMeters,
        .meltIntrusionPotentialFraction = meltPotential,
        .effectiveLayerViscosityContrast = 25.0,
    };
}

std::uint32_t locateNearestSubgridCellIndex(const StratigraphicInventorySubgrid& subgrid,
                                            const glm::dvec3& worldUnitDirection) noexcept {
    if (subgrid.gridSide == 0U || subgrid.cells.empty()) {
        return 0U;
    }
    const glm::dvec3 normalized =
        brittleDiscontinuity::normalizeDirectionOrFallback(worldUnitDirection, subgrid.centerOriginDirection);
    const glm::dvec3 offsetMeters = (normalized - subgrid.centerOriginDirection) * subgrid.planetRadiusMeters;
    const double halfSpanMeters = 0.5 * static_cast<double>(subgrid.gridSide - 1U) * subgrid.cellSpacingMeters;
    const double inverseSpacing = 1.0 / std::max(subgrid.cellSpacingMeters, 1.0);
    const double continuousColumn =
        (glm::dot(offsetMeters, subgrid.eastUnitDirection) + halfSpanMeters) * inverseSpacing;
    const double continuousRow = (glm::dot(offsetMeters, subgrid.northUnitDirection) + halfSpanMeters) * inverseSpacing;
    const auto columnIndex = static_cast<std::uint32_t>(
        std::clamp(std::lround(continuousColumn), 0L, static_cast<long>(subgrid.gridSide - 1U)));
    const auto rowIndex = static_cast<std::uint32_t>(
        std::clamp(std::lround(continuousRow), 0L, static_cast<long>(subgrid.gridSide - 1U)));
    const std::uint32_t cellIndex = rowIndex * subgrid.gridSide + columnIndex;
    return cellIndex < subgrid.cells.size() ? cellIndex : 0U;
}

} // namespace derivean::engine::stratigraphicSubgrid
