#pragma once

#include "brittle-discontinuity/fn/EvaluateJointCleavageTensor.hpp"
#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"
#include "mesoscale-incision/schema/StratifiedHorizonProfile.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world::detail {

// Planet-fixed Voronoi column cleavage anchor keeping joint normals, spacing, and phase origin invariant across
// shifted Band B quadtree tile centers, SurfaceExplorer re-anchoring, and LOD splits within the same Voronoi cell.
struct BandBColumnCleavageAnchor {
    glm::dvec3 columnDirectionUnit{0.0, 1.0, 0.0};
    engine::brittleDiscontinuity::JointCleavageTensor cleavageTensor{};
    bool valid = false;
};

[[nodiscard]] inline double readInterpolatedMacroElevationMeters(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, const glm::dvec3& unitDirection,
    std::uint32_t& triangleHintInOut) noexcept {
    const auto located =
        engine::surfaceExplorer::locatePlanetaryDelaunayTriangleWithHint(planetary, unitDirection, triangleHintInOut);
    double elevationMeters = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = located.vertexCellIndices[corner];
        if (cellIndex < planetary.cellElevationsMeters.size()) {
            elevationMeters += located.barycentricWeights[corner] * planetary.cellElevationsMeters[cellIndex];
        }
    }
    return elevationMeters;
}

// Probes macro elevation gradient strictly along planet-fixed spherical East/North axes with an isotropic 0.45 slope
// cap so derived bedding normals stay invariant under chart rotation and re-anchoring.
[[nodiscard]] inline glm::dvec3 probePlanetFixedDipGradientWorld(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, double planetRadiusMeters,
    const glm::dvec3& referenceDirectionUnit, const glm::dvec3& sphereEast, const glm::dvec3& sphereNorth,
    std::uint32_t& triangleHintInOut) noexcept {
    constexpr double dipProbeSpanMeters = 250.0;
    const double probeAngularSpan = dipProbeSpanMeters / planetRadiusMeters;
    const double elevationSphereWest = readInterpolatedMacroElevationMeters(
        planetary, glm::normalize(referenceDirectionUnit - probeAngularSpan * sphereEast), triangleHintInOut);
    const double elevationSphereEast = readInterpolatedMacroElevationMeters(
        planetary, glm::normalize(referenceDirectionUnit + probeAngularSpan * sphereEast), triangleHintInOut);
    const double elevationSphereSouth = readInterpolatedMacroElevationMeters(
        planetary, glm::normalize(referenceDirectionUnit - probeAngularSpan * sphereNorth), triangleHintInOut);
    const double elevationSphereNorth = readInterpolatedMacroElevationMeters(
        planetary, glm::normalize(referenceDirectionUnit + probeAngularSpan * sphereNorth), triangleHintInOut);
    double dipSphereEast = (elevationSphereEast - elevationSphereWest) / (2.0 * dipProbeSpanMeters);
    double dipSphereNorth = (elevationSphereNorth - elevationSphereSouth) / (2.0 * dipProbeSpanMeters);
    const double rawDipMagnitude = std::hypot(dipSphereEast, dipSphereNorth);
    constexpr double maximumBeddingDipGradient = 0.45;
    if (rawDipMagnitude > maximumBeddingDipGradient) {
        const double dipScale = maximumBeddingDipGradient / rawDipMagnitude;
        dipSphereEast *= dipScale;
        dipSphereNorth *= dipScale;
    }
    return dipSphereEast * sphereEast + dipSphereNorth * sphereNorth;
}

[[nodiscard]] inline bool populateStratifiedHorizonProfileFromProcessPoint(
    const engine::surfaceExplorer::SurfaceProcessPointSample& processPoint, double macroReferenceElevationMeters,
    engine::mesoscaleIncision::StratifiedHorizonProfile& profileOut) noexcept {
    using namespace engine::mesoscaleIncision;
    const double fineMeters = std::max(0.0, static_cast<double>(processPoint.fineSiliciclasticThicknessMeters));
    const double coarseMeters = std::max(0.0, static_cast<double>(processPoint.coarseSiliciclasticThicknessMeters));
    const double carbonateMeters = std::max(0.0, static_cast<double>(processPoint.carbonateThicknessMeters));
    const double evaporiteMeters = std::max(0.0, static_cast<double>(processPoint.evaporiteThicknessMeters));
    const double totalStratifiedMeters = fineMeters + coarseMeters + carbonateMeters + evaporiteMeters;
    const float lithification = std::clamp(processPoint.sedimentLithificationFraction, 0.15f, 0.95f);
    const float damage = std::clamp(processPoint.brittleDamage, 0.0f, 1.0f);

    std::uint32_t presentUnitCount = 0U;
    double accumulatedThicknessMeters = 0.0;
    const auto appendConstituentUnit = [&](double thicknessMeters, double coarseShare, double fineShare,
                                           double carbonateShare, double evaporiteShare, float porosity,
                                           float cementation) noexcept {
        if (thicknessMeters < 4.0 || presentUnitCount >= maximumStratigraphicHorizonsPerColumn) {
            return;
        }
        constexpr double referenceGrainDensityKilogramsPerCubicMeter = 2'650.0;
        const double solidMassPerArea =
            thicknessMeters * referenceGrainDensityKilogramsPerCubicMeter * (1.0 - static_cast<double>(porosity));
        StratifiedHorizonDescriptor descriptor{};
        descriptor.coarseClasticMassPerAreaKilogramsPerSquareMeter = solidMassPerArea * coarseShare;
        descriptor.fineClasticMassPerAreaKilogramsPerSquareMeter = solidMassPerArea * fineShare;
        descriptor.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = solidMassPerArea * carbonateShare;
        descriptor.evaporiteMassPerAreaKilogramsPerSquareMeter = solidMassPerArea * evaporiteShare;
        descriptor.porosityFraction = porosity;
        descriptor.cementationFraction = cementation;
        descriptor.brittleDamageFraction = damage;
        descriptor.fabricCoherenceFraction = std::clamp(0.45f + 0.45f * lithification, 0.25f, 0.95f);
        descriptor.basalUnconformitySharpness = 0.70f;
        profileOut.horizons[presentUnitCount++] = descriptor;
        accumulatedThicknessMeters += computeStratifiedHorizonThicknessMeters(descriptor);
    };

    appendConstituentUnit(fineMeters, 0.0, 1.0, 0.0, 0.0, 0.22f, std::clamp(lithification * 0.72f, 0.15f, 0.85f));
    appendConstituentUnit(coarseMeters, 1.0, 0.0, 0.0, 0.0, 0.14f, std::clamp(lithification * 0.96f, 0.25f, 0.96f));
    appendConstituentUnit(carbonateMeters, 0.0, 0.0, 1.0, 0.0, 0.09f, std::clamp(lithification * 0.98f, 0.30f, 0.98f));
    appendConstituentUnit(evaporiteMeters, 0.0, 0.0, 0.0, 1.0, 0.08f, std::clamp(lithification * 0.65f, 0.15f, 0.80f));

    profileOut.horizonCount = presentUnitCount;
    profileOut.baseElevationMeters = macroReferenceElevationMeters - accumulatedThicknessMeters;
    return totalStratifiedMeters >= 12.0 && presentUnitCount >= 2U;
}

[[nodiscard]] inline BandBColumnCleavageAnchor resolveBandBColumnCleavageAnchor(
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, double planetRadiusMeters,
    const glm::dvec3& centerDirectionUnit, const std::array<std::uint32_t, 3U>& triangleVertexIndices) {
    using namespace engine::brittleDiscontinuity;
    using namespace engine::mesoscaleIncision;
    using namespace engine::surfaceExplorer;

    BandBColumnCleavageAnchor anchor{};
    if (!planetary.grid || planetary.grid->cellDirections.empty() || !(planetRadiusMeters > 0.0)) {
        return anchor;
    }

    std::uint32_t nearestColumnIndex = triangleVertexIndices[0U];
    double bestAlignment = -2.0;
    for (const std::uint32_t candidateIndex : triangleVertexIndices) {
        if (candidateIndex >= planetary.grid->cellDirections.size()) {
            continue;
        }
        const auto& candidateDirection = planetary.grid->cellDirections[candidateIndex];
        const double alignment =
            glm::dot(centerDirectionUnit,
                     glm::normalize(glm::dvec3{candidateDirection.coordinateX, candidateDirection.coordinateY,
                                               candidateDirection.coordinateZ}));
        if (alignment > bestAlignment + 1.0e-12 ||
            (std::abs(alignment - bestAlignment) <= 1.0e-12 && candidateIndex < nearestColumnIndex)) {
            bestAlignment = alignment;
            nearestColumnIndex = candidateIndex;
        }
    }
    if (nearestColumnIndex >= planetary.grid->cellDirections.size()) {
        return anchor;
    }

    const auto& columnCellDirection = planetary.grid->cellDirections[nearestColumnIndex];
    const glm::dvec3 columnDirectionUnit = glm::normalize(
        glm::dvec3{columnCellDirection.coordinateX, columnCellDirection.coordinateY, columnCellDirection.coordinateZ});
    glm::dvec3 columnSphereEast{1.0, 0.0, 0.0};
    glm::dvec3 columnSphereNorth{0.0, 0.0, 1.0};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(columnDirectionUnit, columnSphereEast,
                                                                   columnSphereNorth);

    SurfaceProcessPointSample columnProcessPoint{};
    if (planetary.processFields.valid && planetary.processFields.columnCount() == planetary.grid->totalCellCount) {
        const std::array<std::uint32_t, 3U> singleColumnIndices{nearestColumnIndex, nearestColumnIndex,
                                                                nearestColumnIndex};
        const std::array<double, 3U> singleColumnWeights{1.0, 0.0, 0.0};
        columnProcessPoint = interpolateSurfaceProcessPoint(planetary.processFields, planetary.cellPlasticDamages,
                                                            singleColumnIndices, singleColumnWeights, true,
                                                            planetary.grid->cellDirections, &columnDirectionUnit);
    }

    const double rawStrikeEast = static_cast<double>(columnProcessPoint.principalStrikeEast);
    const double rawStrikeNorth = static_cast<double>(columnProcessPoint.principalStrikeNorth);
    const double strikeLength = std::hypot(rawStrikeEast, rawStrikeNorth);
    const glm::dvec3 columnStrikeWorldUnit =
        (std::isfinite(strikeLength) && strikeLength > 1.0e-8)
            ? ((rawStrikeEast * columnSphereEast + rawStrikeNorth * columnSphereNorth) / strikeLength)
            : columnSphereEast;
    const double columnSignedConvergence = static_cast<double>(columnProcessPoint.signedConvergencePerSecond);
    const double columnBrittleDamage =
        nearestColumnIndex < planetary.cellPlasticDamages.size()
            ? std::clamp(static_cast<double>(planetary.cellPlasticDamages[nearestColumnIndex]), 0.0, 1.0)
            : std::clamp(static_cast<double>(columnProcessPoint.brittleDamage), 0.0, 1.0);

    std::uint32_t columnHint = invalidDelaunayTriangleHint;
    const glm::dvec3 columnDipGradientWorld = probePlanetFixedDipGradientWorld(
        planetary, planetRadiusMeters, columnDirectionUnit, columnSphereEast, columnSphereNorth, columnHint);
    const glm::dvec3 columnBeddingNormalWorld = glm::normalize(columnDirectionUnit - columnDipGradientWorld);

    StratifiedHorizonProfile columnProfile{};
    double columnElevationMeters = nearestColumnIndex < planetary.cellElevationsMeters.size()
                                       ? planetary.cellElevationsMeters[nearestColumnIndex]
                                       : 0.0;
    const bool hasRegionalProfile = planetary.processFields.regionalLandscapeCache &&
                                    planetary.processFields.regionalLandscapeCache->sampleAuthoritativeHorizonProfile(
                                        columnDirectionUnit, columnProfile, columnElevationMeters);
    if (!hasRegionalProfile) {
        static_cast<void>(
            populateStratifiedHorizonProfileFromProcessPoint(columnProcessPoint, columnElevationMeters, columnProfile));
    }

    double totalThicknessMeters = 0.0;
    double minimumCompetence = 1.0;
    double maximumCompetence = 0.0;
    double firstCoherenceFraction = 0.5;
    std::uint32_t activeUnitCount = 0U;
    for (std::uint32_t unitIndex = 0U; unitIndex < columnProfile.horizonCount; ++unitIndex) {
        const StratifiedHorizonDescriptor& descriptor = columnProfile.horizons[unitIndex];
        const double thicknessMeters = computeStratifiedHorizonThicknessMeters(descriptor);
        if (!(thicknessMeters > 1.0e-3)) {
            continue;
        }
        const EvaluatedHorizonProperties properties = evaluateStratifiedHorizonProperties(
            descriptor, columnBeddingNormalWorld, columnStrikeWorldUnit, columnSignedConvergence, columnBrittleDamage,
            0.0, 1'000.0, 1.0e-3, 9.81);
        if (activeUnitCount == 0U) {
            firstCoherenceFraction = static_cast<double>(descriptor.fabricCoherenceFraction);
        }
        minimumCompetence = std::min(minimumCompetence, properties.competenceFraction);
        maximumCompetence = std::max(maximumCompetence, properties.competenceFraction);
        totalThicknessMeters += thicknessMeters;
        ++activeUnitCount;
    }

    const double meanBedThicknessMeters =
        activeUnitCount > 0U ? (totalThicknessMeters / static_cast<double>(activeUnitCount)) : 16.0;
    const double meanCompetenceFraction = activeUnitCount > 0U ? (0.5 * (minimumCompetence + maximumCompetence)) : 0.5;
    anchor.columnDirectionUnit = columnDirectionUnit;
    anchor.cleavageTensor = evaluateJointCleavageTensor(
        meanBedThicknessMeters, meanCompetenceFraction, columnBrittleDamage, firstCoherenceFraction,
        columnBeddingNormalWorld, columnStrikeWorldUnit, columnSignedConvergence, 0.0);
    anchor.valid = true;
    return anchor;
}

} // namespace derivean::render::world::detail
