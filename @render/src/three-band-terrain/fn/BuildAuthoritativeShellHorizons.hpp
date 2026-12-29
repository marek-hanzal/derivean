#pragma once

#include "brittle-discontinuity/fn/EvaluateJointCleavageTensor.hpp"
#include "mesoscale-incision/fn/EvaluateHorizonMaterialProperties.hpp"
#include "mesoscale-incision/schema/StratifiedHorizonProfile.hpp"
#include "regional-landscape/service/RegionalLandscapeCache.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world::detail {

struct AuthoritativeColumnHorizonStack {
    engine::mesoscaleIncision::StratifiedHorizonProfile profile{};
    glm::dvec2 beddingDipGradientChart{0.0, 0.0};
    glm::dvec3 beddingNormalWorldUnit{0.0, 1.0, 0.0};
    glm::dvec3 strikeWorldUnit{1.0, 0.0, 0.0};
    double signedHorizontalConvergencePerSecond = 0.0;
    double macroReferenceElevationMeters = 0.0;
    bool hasLayeredStratigraphy = false;
};

// Uniform linear mass-weighted optical reflectance & roughness from conserved constituent fractions (zero per-material
// branches; values derived from USGS Spectral Library v7 mineral endmembers in docs/credits.md).
inline void evaluateUniformConstituentOpticalProperties(
    const engine::mesoscaleIncision::StratifiedHorizonDescriptor& descriptor, const glm::vec3& fallbackSubstrateAlbedo,
    glm::vec3& linearAlbedoOut, float& roughnessOut) noexcept {
    const double mafic = std::max(0.0, descriptor.maficSilicateMassPerAreaKilogramsPerSquareMeter);
    const double felsic = std::max(0.0, descriptor.felsicSilicateMassPerAreaKilogramsPerSquareMeter);
    const double coarse = std::max(0.0, descriptor.coarseClasticMassPerAreaKilogramsPerSquareMeter);
    const double fine = std::max(0.0, descriptor.fineClasticMassPerAreaKilogramsPerSquareMeter);
    const double carbonate = std::max(0.0, descriptor.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter);
    const double evaporite = std::max(0.0, descriptor.evaporiteMassPerAreaKilogramsPerSquareMeter);
    const double iron = std::max(0.0, descriptor.surfaceIronMassPerAreaKilogramsPerSquareMeter);
    const double totalMass = mafic + felsic + coarse + fine + carbonate + evaporite + iron;
    if (!(totalMass > 1.0e-6)) {
        linearAlbedoOut = fallbackSubstrateAlbedo;
        roughnessOut = 0.84f;
        return;
    }
    const double inverseTotal = 1.0 / totalMass;
    const glm::vec3 weightedAlbedo = static_cast<float>(mafic * inverseTotal) * glm::vec3{0.085f, 0.082f, 0.080f} +
                                     static_cast<float>(felsic * inverseTotal) * glm::vec3{0.255f, 0.240f, 0.225f} +
                                     static_cast<float>(coarse * inverseTotal) * glm::vec3{0.310f, 0.235f, 0.165f} +
                                     static_cast<float>(fine * inverseTotal) * glm::vec3{0.175f, 0.155f, 0.135f} +
                                     static_cast<float>(carbonate * inverseTotal) * glm::vec3{0.440f, 0.425f, 0.390f} +
                                     static_cast<float>(evaporite * inverseTotal) * glm::vec3{0.620f, 0.600f, 0.560f} +
                                     static_cast<float>(iron * inverseTotal) * glm::vec3{0.360f, 0.145f, 0.085f};
    linearAlbedoOut = glm::clamp(weightedAlbedo, glm::vec3{0.02f}, glm::vec3{0.92f});
    const double weightedRoughness = (mafic * 0.78 + felsic * 0.76 + coarse * 0.86 + fine * 0.90 + carbonate * 0.74 +
                                      evaporite * 0.62 + iron * 0.84) *
                                     inverseTotal;
    roughnessOut = static_cast<float>(std::clamp(weightedRoughness, 0.35, 0.98));
}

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

// Resolves planet-anchored #572/#573 horizons, bedding dip gradients, and tectonic strike strictly from
// PlanetarySurfaceRelief (RegionalLandscapeCache::sampleAuthoritativeHorizonProfile when available, or conserved
// stratified constituent thicknesses in SurfaceProcessReliefFields). Unstratified massive crystalline columns return
// hasLayeredStratigraphy = false so Band B never invents horizontal contour stripes on uniform igneous terrain.
[[nodiscard]] inline AuthoritativeColumnHorizonStack resolveAuthoritativeBandBHorizonStack(
    const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, double planetRadiusMeters,
    double referenceEastMeters, double referenceSouthMeters) {
    using namespace engine::mesoscaleIncision;
    using namespace engine::surfaceExplorer;

    AuthoritativeColumnHorizonStack stack{};
    if (!planetary.grid || !(planetRadiusMeters > 0.0)) {
        return stack;
    }

    const auto directionAtChart = [&](double eastMeters, double southMeters) noexcept {
        return glm::normalize(surfaceDirectionToWorld(
            explorer, {eastMeters / planetRadiusMeters, 1.0, southMeters / planetRadiusMeters}));
    };
    const glm::dvec3 centerDirectionUnit = directionAtChart(referenceEastMeters, referenceSouthMeters);
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    const auto located = locatePlanetaryDelaunayTriangleWithHint(planetary, centerDirectionUnit, triangleHint, false);

    SurfaceProcessPointSample processPoint{};
    if (located.cachedProcessCorners != nullptr) {
        processPoint =
            interpolateSurfaceProcessCornerSamples(*located.cachedProcessCorners, located.barycentricWeights, true);
    } else if (planetary.processFields.valid &&
               planetary.processFields.columnCount() == planetary.grid->totalCellCount) {
        processPoint = interpolateSurfaceProcessPoint(planetary.processFields, planetary.cellPlasticDamages,
                                                      located.vertexCellIndices, located.barycentricWeights, true,
                                                      planetary.grid->cellDirections, &centerDirectionUnit);
    }

    glm::dvec3 sphereEast{1.0, 0.0, 0.0};
    glm::dvec3 sphereNorth{0.0, 0.0, 1.0};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(centerDirectionUnit, sphereEast, sphereNorth);
    const double rawStrikeEast = static_cast<double>(processPoint.principalStrikeEast);
    const double rawStrikeNorth = static_cast<double>(processPoint.principalStrikeNorth);
    const double strikeLength = std::hypot(rawStrikeEast, rawStrikeNorth);
    stack.strikeWorldUnit = (std::isfinite(strikeLength) && strikeLength > 1.0e-8)
                                ? ((rawStrikeEast * sphereEast + rawStrikeNorth * sphereNorth) / strikeLength)
                                : sphereEast;
    stack.signedHorizontalConvergencePerSecond = static_cast<double>(processPoint.signedConvergencePerSecond);

    // Probe the macro elevation gradient strictly along planet-fixed spherical east/north axes with an isotropic
    // gradient ceiling so beddingNormalWorldUnit and derived joint normals are invariant under explorer re-anchoring.
    constexpr double dipProbeSpanMeters = 250.0;
    const double probeAngularSpan = dipProbeSpanMeters / planetRadiusMeters;
    const double elevationSphereWest = readInterpolatedMacroElevationMeters(
        planetary, glm::normalize(centerDirectionUnit - probeAngularSpan * sphereEast), triangleHint);
    const double elevationSphereEast = readInterpolatedMacroElevationMeters(
        planetary, glm::normalize(centerDirectionUnit + probeAngularSpan * sphereEast), triangleHint);
    const double elevationSphereSouth = readInterpolatedMacroElevationMeters(
        planetary, glm::normalize(centerDirectionUnit - probeAngularSpan * sphereNorth), triangleHint);
    const double elevationSphereNorth = readInterpolatedMacroElevationMeters(
        planetary, glm::normalize(centerDirectionUnit + probeAngularSpan * sphereNorth), triangleHint);
    double dipSphereEast = (elevationSphereEast - elevationSphereWest) / (2.0 * dipProbeSpanMeters);
    double dipSphereNorth = (elevationSphereNorth - elevationSphereSouth) / (2.0 * dipProbeSpanMeters);
    const double rawDipMagnitude = std::hypot(dipSphereEast, dipSphereNorth);
    constexpr double maximumBeddingDipGradient = 0.45;
    if (rawDipMagnitude > maximumBeddingDipGradient) {
        const double dipScale = maximumBeddingDipGradient / rawDipMagnitude;
        dipSphereEast *= dipScale;
        dipSphereNorth *= dipScale;
    }
    const glm::dvec3 dipGradientWorld = dipSphereEast * sphereEast + dipSphereNorth * sphereNorth;
    stack.beddingNormalWorldUnit = glm::normalize(centerDirectionUnit - dipGradientWorld);

    const glm::dvec3 rawLocalEast = explorer.east - centerDirectionUnit * glm::dot(explorer.east, centerDirectionUnit);
    const glm::dvec3 localEast = glm::length(rawLocalEast) > 1.0e-8 ? glm::normalize(rawLocalEast) : sphereEast;
    const glm::dvec3 localSouth = glm::normalize(glm::cross(localEast, centerDirectionUnit));
    stack.beddingDipGradientChart = {glm::dot(dipGradientWorld, localEast), glm::dot(dipGradientWorld, localSouth)};
    stack.macroReferenceElevationMeters =
        readInterpolatedMacroElevationMeters(planetary, centerDirectionUnit, triangleHint);

    if (planetary.processFields.regionalLandscapeCache &&
        planetary.processFields.regionalLandscapeCache->sampleAuthoritativeHorizonProfile(
            centerDirectionUnit, stack.profile, stack.macroReferenceElevationMeters)) {
        std::uint32_t stratifiedUnitCount = 0U;
        for (std::uint32_t unitIndex = 0U; unitIndex < stack.profile.horizonCount; ++unitIndex) {
            const auto& unit = stack.profile.horizons[unitIndex];
            const double layeredMass = unit.coarseClasticMassPerAreaKilogramsPerSquareMeter +
                                       unit.fineClasticMassPerAreaKilogramsPerSquareMeter +
                                       unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter +
                                       unit.evaporiteMassPerAreaKilogramsPerSquareMeter;
            const double totalMass = layeredMass + unit.maficSilicateMassPerAreaKilogramsPerSquareMeter +
                                     unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter +
                                     unit.surfaceIronMassPerAreaKilogramsPerSquareMeter;
            if (totalMass > 1.0e-6 && layeredMass >= 0.05 * totalMass) {
                ++stratifiedUnitCount;
            }
        }
        stack.hasLayeredStratigraphy = stack.profile.horizonCount >= 2U && stratifiedUnitCount >= 2U;
        return stack;
    }

    // Fallback strictly for synthetic planetary relief fixtures lacking PlanetColumns::stratigraphy: assemble ONLY
    // physically present conserved constituent units anchored to planet-fixed macroReferenceElevationMeters.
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
        stack.profile.horizons[presentUnitCount++] = descriptor;
        accumulatedThicknessMeters += computeStratifiedHorizonThicknessMeters(descriptor);
    };

    appendConstituentUnit(fineMeters, 0.0, 1.0, 0.0, 0.0, 0.22f, std::clamp(lithification * 0.72f, 0.15f, 0.85f));
    appendConstituentUnit(coarseMeters, 1.0, 0.0, 0.0, 0.0, 0.14f, std::clamp(lithification * 0.96f, 0.25f, 0.96f));
    appendConstituentUnit(carbonateMeters, 0.0, 0.0, 1.0, 0.0, 0.09f, std::clamp(lithification * 0.98f, 0.30f, 0.98f));
    appendConstituentUnit(evaporiteMeters, 0.0, 0.0, 0.0, 1.0, 0.08f, std::clamp(lithification * 0.65f, 0.15f, 0.80f));

    stack.profile.horizonCount = presentUnitCount;
    stack.profile.baseElevationMeters = stack.macroReferenceElevationMeters - accumulatedThicknessMeters;
    stack.hasLayeredStratigraphy = totalStratifiedMeters >= 12.0 && presentUnitCount >= 2U;
    return stack;
}

} // namespace derivean::render::world::detail
