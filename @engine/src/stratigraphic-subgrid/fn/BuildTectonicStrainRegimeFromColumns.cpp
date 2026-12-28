#include "stratigraphic-subgrid/fn/ConvertStratigraphicSubgridToMesoscale.hpp"

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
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

brittleDiscontinuity::TectonicStrainRegimeInput buildTectonicStrainRegimeFromPlanetColumns(
    const simulation::planetColumns::PlanetColumns& columns,
    const simulation::columnTectonics::ColumnDeformationFieldSnapshot* deformationSnapshot, std::uint32_t columnIndex,
    const glm::dvec3& worldUnitDirection, double elevationMeters, double referenceDatumElevationMeters,
    std::uint64_t worldSeed) noexcept {
    const glm::dvec3 normalizedWorld =
        brittleDiscontinuity::normalizeDirectionOrFallback(worldUnitDirection, glm::dvec3{0.0, 1.0, 0.0});
    const glm::dvec3 lagrangianOrigin = computeLagrangianSubcellDirection(columns, columnIndex, normalizedWorld);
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
    const glm::dvec3 strikeLagrangianDirection = brittleDiscontinuity::normalizeDirectionOrFallback(
        applyMinimalSphericalRotation(normalizedWorld, lagrangianOrigin, strikeWorldDirection), strikeWorldDirection);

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
        .principalStrikeUnitDirection = strikeLagrangianDirection,
        .strikeCoherenceFraction = strikeCoherence,
        .signedHorizontalConvergencePerSecond = signedConvergence,
        .shearStrainRatePerSecond = shearStrainRate,
        .brittleDamageFraction = effectiveDamage,
        .crustalThicknessMeters = crustalThicknessMeters,
        .meltIntrusionPotentialFraction = meltPotential,
        .effectiveLayerViscosityContrast = 25.0,
    };
}

brittleDiscontinuity::TectonicStrainRegimeInput buildContinuousTectonicStrainRegimeFromPlanetColumns(
    const simulation::planetColumns::PlanetColumns& columns,
    const simulation::columnTectonics::ColumnDeformationFieldSnapshot* deformationSnapshot,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, const std::array<double, 3U>& barycentricWeights,
    const glm::dvec3& worldUnitDirection, double elevationMeters, double referenceDatumElevationMeters,
    std::uint64_t worldSeed) noexcept {
    const glm::dvec3 continuousLagrangian =
        computeContinuousLagrangianDirection(columns, vertexCellIndices, barycentricWeights, worldUnitDirection);
    double weightSum = 0.0;
    double signedConvergence = 0.0;
    double shearStrainRate = 0.0;
    double brittleDamage = 0.0;
    double crustalThickness = 0.0;
    double strikeCoherence = 0.0;
    double meltPotential = 0.0;
    glm::dvec3 blendedStrike{0.0, 0.0, 0.0};
    glm::dvec3 referenceStrike{0.0, 0.0, 0.0};
    bool hasReferenceStrike = false;

    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = std::max(0.0, barycentricWeights[corner]);
        if (!(weight > 0.0) || vertexCellIndices[corner] >= columns.columnCount()) {
            continue;
        }
        const auto cornerRegime = buildTectonicStrainRegimeFromPlanetColumns(
            columns, deformationSnapshot, vertexCellIndices[corner], worldUnitDirection, elevationMeters,
            referenceDatumElevationMeters, worldSeed);
        weightSum += weight;
        signedConvergence += weight * cornerRegime.signedHorizontalConvergencePerSecond;
        shearStrainRate += weight * cornerRegime.shearStrainRatePerSecond;
        brittleDamage += weight * cornerRegime.brittleDamageFraction;
        crustalThickness += weight * cornerRegime.crustalThicknessMeters;
        strikeCoherence += weight * cornerRegime.strikeCoherenceFraction;
        meltPotential += weight * cornerRegime.meltIntrusionPotentialFraction;
        glm::dvec3 cornerStrike = cornerRegime.principalStrikeUnitDirection;
        if (!hasReferenceStrike) {
            referenceStrike = cornerStrike;
            hasReferenceStrike = true;
        } else if (glm::dot(cornerStrike, referenceStrike) < 0.0) {
            cornerStrike = -cornerStrike;
        }
        blendedStrike += weight * cornerStrike;
    }

    const double planetRadiusMeters =
        std::max(columns.parameters.referenceRadiusMeters, brittleDiscontinuity::minimumPlanetRadiusMeters);
    if (!(weightSum > 0.0)) {
        return buildTectonicStrainRegimeFromPlanetColumns(columns, deformationSnapshot, vertexCellIndices[0U],
                                                          worldUnitDirection, elevationMeters,
                                                          referenceDatumElevationMeters, worldSeed);
    }
    const double inverseWeight = 1.0 / weightSum;
    const glm::dvec3 fallbackStrike = std::abs(continuousLagrangian.y) < 0.99
                                          ? glm::dvec3{continuousLagrangian.z, 0.0, -continuousLagrangian.x}
                                          : glm::dvec3{1.0, 0.0, 0.0};
    return brittleDiscontinuity::TectonicStrainRegimeInput{
        .crustMaterialOriginDirection = continuousLagrangian,
        .elevationMeters = std::isfinite(elevationMeters) ? elevationMeters : 0.0,
        .referenceDatumElevationMeters =
            std::isfinite(referenceDatumElevationMeters) ? referenceDatumElevationMeters : 0.0,
        .planetRadiusMeters = planetRadiusMeters,
        .worldSeed = worldSeed != 0U ? worldSeed : columns.parameters.seed,
        .principalStrikeUnitDirection =
            brittleDiscontinuity::normalizeDirectionOrFallback(blendedStrike, fallbackStrike),
        .strikeCoherenceFraction = std::clamp(strikeCoherence * inverseWeight, 0.0, 1.0),
        .signedHorizontalConvergencePerSecond = signedConvergence * inverseWeight,
        .shearStrainRatePerSecond = std::max(0.0, shearStrainRate * inverseWeight),
        .brittleDamageFraction = std::clamp(brittleDamage * inverseWeight, 0.0, 1.0),
        .crustalThicknessMeters = std::clamp(crustalThickness * inverseWeight, 1'000.0, 120'000.0),
        .meltIntrusionPotentialFraction = std::clamp(meltPotential * inverseWeight, 0.0, 1.0),
        .effectiveLayerViscosityContrast = 25.0,
    };
}

} // namespace derivean::engine::stratigraphicSubgrid
