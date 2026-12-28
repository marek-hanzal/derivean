#include "surface-relief/fn/SampleStratifiedContinuumColumnInput.hpp"

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

stratifiedContinuum::StratifiedCompilationColumnInput sampleStratifiedContinuumColumnInput(
    const PlanetarySurfaceRelief& planetary, const glm::dvec3& unitDirection, double filterWidthMeters,
    std::uint32_t& triangleHintInOut) noexcept {
    stratifiedContinuum::StratifiedCompilationColumnInput input{};
    if (!planetary.grid) {
        return input;
    }

    double sampledElevationMeters = 0.0;
    const SurfaceMaterialSample materialSample =
        samplePlanetarySurfaceWithHint(planetary, unitDirection, triangleHintInOut, &sampledElevationMeters, nullptr,
                                       nullptr, false, nullptr, filterWidthMeters);
    const auto located = locatePlanetaryDelaunayTriangleWithHint(planetary, unitDirection, triangleHintInOut, false);
    SurfaceProcessPointSample processPoint{};
    if (located.cachedProcessCorners != nullptr) {
        processPoint = interpolateSurfaceProcessCornerSamples(*located.cachedProcessCorners, located.barycentricWeights,
                                                              true, nullptr, nullptr);
    } else if (planetary.processFields.valid &&
               planetary.processFields.columnCount() == planetary.grid->totalCellCount) {
        processPoint = interpolateSurfaceProcessPoint(planetary.processFields, planetary.cellPlasticDamages,
                                                      located.vertexCellIndices, located.barycentricWeights, true,
                                                      planetary.grid->cellDirections, &unitDirection);
    }

    input.surfaceElevationMeters = sampledElevationMeters;
    input.temperatureKelvin = std::max<double>(static_cast<double>(materialSample.surfaceTemperatureKelvin), 180.0);
    input.submergedUnderStandingLiquid = materialSample.oceanSurfaceDecomposition.hasWater;
    input.moltenSurfaceActive =
        planetary.hasAuthoritativeMoltenSurface || materialSample.surfaceTemperatureKelvin >= 900.0f;
    input.regolithCoverThicknessMeters = std::max<double>(static_cast<double>(processPoint.soilThicknessMeters), 0.0);
    input.signedHorizontalConvergencePerSecond = static_cast<double>(processPoint.signedConvergencePerSecond);
    input.macroSlopeMagnitude =
        std::max<double>({0.0, static_cast<double>(processPoint.macroSlopeMagnitude),
                          static_cast<double>(materialSample.landformEvaluation.combinedSlopeMagnitude)});

    glm::dvec3 sphereEast{1.0, 0.0, 0.0};
    glm::dvec3 sphereNorth{0.0, 0.0, 1.0};
    detail::computeSphericalEastNorthAxes(unitDirection, sphereEast, sphereNorth);
    const double rawStrikeEast = static_cast<double>(processPoint.principalStrikeEast);
    const double rawStrikeNorth = static_cast<double>(processPoint.principalStrikeNorth);
    const double rawStrikeLength = std::hypot(rawStrikeEast, rawStrikeNorth);
    input.strikeUnit = (std::isfinite(rawStrikeLength) && rawStrikeLength > 1.0e-8)
                           ? ((rawStrikeEast * sphereEast + rawStrikeNorth * sphereNorth) / rawStrikeLength)
                           : sphereEast;
    input.beddingNormalUnit = unitDirection;

    const auto& mesoscale = materialSample.landformEvaluation.mesoscaleStratified;
    if (mesoscale.applied) {
        input.mesoscaleApplied = true;
        input.constituentMassFractions = {
            std::max<double>(mesoscale.exposedHorizonMaficSilicateFraction, 0.0),
            std::max<double>(mesoscale.exposedHorizonFelsicSilicateFraction, 0.0),
            std::max<double>(mesoscale.exposedHorizonCoarseClasticFraction, 0.0),
            std::max<double>(mesoscale.exposedHorizonFineClasticFraction, 0.0),
            std::max<double>(mesoscale.exposedHorizonCarbonateFraction, 0.0),
            std::max<double>(mesoscale.exposedHorizonEvaporiteFraction, 0.0),
            std::max<double>(mesoscale.exposedHorizonSurfaceIronFraction, 0.0),
        };
        input.porosityFraction = std::clamp<double>(mesoscale.exposedHorizonPorosityFraction, 0.02, 0.65);
        input.cementationFraction = std::clamp<double>(mesoscale.exposedHorizonCementationFraction, 0.0, 1.0);
        input.brittleDamageFraction = std::clamp<double>(
            std::max<double>(mesoscale.exposedHorizonBrittleDamageFraction, processPoint.brittleDamage), 0.0, 1.0);
        input.competenceFraction = std::clamp<double>(mesoscale.exposedHorizonCompetenceFraction, 0.05, 1.0);
        input.subsurfaceFluidTableHeadMeters = mesoscale.subsurfaceFluidTableHeadMeters;
        input.subsurfaceSaturatedThicknessMeters = std::max<double>(mesoscale.subsurfaceSaturatedThicknessMeters, 0.0);
        input.seepageDischargeCubicMetersPerSecond =
            std::max<double>(mesoscale.seepageFaceDischargeCubicMetersPerSecond, 0.0);
        input.seepageWetnessFraction = std::clamp<double>(mesoscale.seepageFaceWetnessWeight, 0.0, 1.0);
        input.hasActiveOutcropSeepage = mesoscale.hasActiveOutcropSeepage;
        input.macroSlopeMagnitude = std::max(input.macroSlopeMagnitude, glm::length(mesoscale.gradientEastNorth));
        return input;
    }

    const double coarseClastic = std::max<double>(processPoint.coarseSiliciclasticThicknessMeters, 0.0);
    const double fineClastic = std::max<double>(processPoint.fineSiliciclasticThicknessMeters, 0.0);
    const double carbonate =
        std::max<double>(processPoint.carbonateThicknessMeters + processPoint.biogenicCarbonateThicknessMeters, 0.0);
    const double evaporite = std::max<double>(processPoint.evaporiteThicknessMeters, 0.0);
    const double sedimentTotal = coarseClastic + fineClastic + carbonate + evaporite;
    const double surfaceIron = std::clamp<double>(processPoint.surfaceIronMassFraction, 0.0, 0.5);
    if (sedimentTotal > 1.0) {
        const double scale = (1.0 - surfaceIron) / sedimentTotal;
        input.constituentMassFractions = {
            0.0, 0.0, coarseClastic * scale, fineClastic * scale, carbonate * scale, evaporite * scale, surfaceIron};
    } else {
        const double felsic = std::clamp<double>(processPoint.felsicSilicateFraction, 0.0, 1.0) * (1.0 - surfaceIron);
        const double mafic = std::max(0.0, 1.0 - surfaceIron - felsic);
        input.constituentMassFractions = {mafic, felsic, 0.0, 0.0, 0.0, 0.0, surfaceIron};
    }
    const double lithification = std::clamp<double>(processPoint.sedimentLithificationFraction, 0.0, 1.0);
    input.porosityFraction = std::clamp(0.32 - 0.22 * lithification, 0.04, 0.45);
    input.cementationFraction = lithification;
    input.brittleDamageFraction = std::clamp<double>(processPoint.brittleDamage, 0.0, 1.0);
    input.competenceFraction = std::clamp(0.25 + 0.65 * lithification, 0.1, 0.95);
    input.seepageWetnessFraction = std::clamp<double>(materialSample.opticalProperties.wetness, 0.0, 1.0);
    return input;
}

} // namespace derivean::engine::surfaceExplorer
