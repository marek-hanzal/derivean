#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"

#include "surface-rock-formations/constant/RockFormationConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::surfaceRockFormations {

bool triangleMayActivateRockFormations(const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                       const std::array<std::uint32_t, 3U>& vertexCellIndices) noexcept {
    if (!planetary.processFields.valid) {
        return false;
    }
    const auto& fields = planetary.processFields;
    const std::size_t cellCount = fields.columnCount();
    if (cellCount == 0U) {
        return false;
    }
    const auto triangleMaximum = [&](const std::vector<float>& values) noexcept -> double {
        if (values.size() != cellCount) {
            return 0.0;
        }
        return static_cast<double>(
            std::max({values[vertexCellIndices[0U]], values[vertexCellIndices[1U]], values[vertexCellIndices[2U]]}));
    };
    const auto triangleMinimum = [&](const std::vector<float>& values) noexcept -> double {
        if (values.size() != cellCount) {
            return 0.0;
        }
        return static_cast<double>(
            std::min({values[vertexCellIndices[0U]], values[vertexCellIndices[1U]], values[vertexCellIndices[2U]]}));
    };
    const auto triangleMaximumAbsolute = [&](const std::vector<float>& values) noexcept -> double {
        if (values.size() != cellCount) {
            return 0.0;
        }
        return static_cast<double>(
            std::max({std::abs(values[vertexCellIndices[0U]]), std::abs(values[vertexCellIndices[1U]]),
                      std::abs(values[vertexCellIndices[2U]])}));
    };

    double maximumTemperatureKelvin = 300.0;
    if (planetary.cellSurfaceTemperaturesKelvin.size() == cellCount) {
        maximumTemperatureKelvin = triangleMaximum(planetary.cellSurfaceTemperaturesKelvin);
        if (maximumTemperatureKelvin <= rockFormationCryogenicTemperatureFloorKelvin ||
            triangleMinimum(planetary.cellSurfaceTemperaturesKelvin) >= rockFormationMoltenTemperatureCeilingKelvin) {
            return false;
        }
    }
    if (planetary.cellLiquidMassFractions.size() == cellCount &&
        triangleMinimum(planetary.cellLiquidMassFractions) >= rockFormationMoltenLiquidFractionCeiling) {
        return false;
    }

    bool anyWetCorner = false;
    bool allDeepSubmerged = false;
    if (planetary.hasAuthoritativeSurfaceWater && planetary.hydrosphere.cellWaterDepthMeters.size() == cellCount) {
        allDeepSubmerged = true;
        for (const std::uint32_t cellIndex : vertexCellIndices) {
            const float depthMeters = planetary.hydrosphere.cellWaterDepthMeters[cellIndex];
            anyWetCorner = anyWetCorner || (depthMeters > 0.0f);
            allDeepSubmerged = allDeepSubmerged && (depthMeters > rockFormationAbyssalWaterDepthSkipMeters);
        }
        if (allDeepSubmerged) {
            return false;
        }
    }

    const double maximumReliefSlope = triangleMaximum(fields.cellTopographicReliefSlope);
    double maximumMacroSlope = 0.0;
    if (fields.deformation.topographicGradientEast.size() == cellCount &&
        fields.deformation.topographicGradientNorth.size() == cellCount) {
        for (const std::uint32_t cellIndex : vertexCellIndices) {
            const double slopeMagnitude =
                std::hypot(static_cast<double>(fields.deformation.topographicGradientEast[cellIndex]),
                           static_cast<double>(fields.deformation.topographicGradientNorth[cellIndex]));
            maximumMacroSlope = std::max(maximumMacroSlope, slopeMagnitude);
        }
    }
    const double maximumSlope = std::max(maximumReliefSlope, maximumMacroSlope);

    // Reject completely ice-sheet-buried gentle polar plateaus in O(1) while allowing steep alpine peaks/cirques.
    if (fields.drainage.equilibriumSnowIceFraction.size() == cellCount &&
        fields.drainage.equilibriumGlacierFraction.size() == cellCount &&
        triangleMinimum(fields.drainage.equilibriumSnowIceFraction) >= 0.93 &&
        triangleMinimum(fields.drainage.equilibriumGlacierFraction) >= 0.88 && maximumSlope < 0.08) {
        return false;
    }

    // Reject uniform unlithified desert sand-dune sheets in O(1).
    if (fields.aeolian.sandAccumulationPotential.size() == cellCount &&
        triangleMinimum(fields.aeolian.sandAccumulationPotential) >= 0.88) {
        return false;
    }

    const double maximumLithification = triangleMaximum(fields.cellSedimentLithificationFraction);
    if (maximumTemperatureKelvin > sandstoneTemperatureLowerKelvin &&
        ((maximumLithification > sandstoneLithificationLowerFraction &&
          triangleMaximum(fields.cellCoarseSiliciclasticThicknessMeters) > sandstoneCoarseThicknessLowerMeters) ||
         (maximumLithification > karstLithificationLowerFraction &&
          triangleMaximum(fields.cellCarbonateThicknessMeters) > karstCarbonateThicknessLowerMeters))) {
        return true;
    }
    if (anyWetCorner && !allDeepSubmerged && maximumTemperatureKelvin > seaCliffTemperatureLowerKelvin) {
        return true;
    }

    // Universal steep/rocky bedrock regimes (alpine crags, canyon/volcanic/fault escarpments, rocky outcrops/tors).
    if (maximumSlope > 0.012) {
        return true;
    }
    const double maximumDamage = std::max(triangleMaximum(planetary.cellPlasticDamages),
                                          triangleMaximum(fields.deformation.maximumIncidentEdgeDamage));
    if (maximumDamage > 0.12 || triangleMaximumAbsolute(fields.deformation.signedConvergencePerSecond) > 1.0e-16 ||
        triangleMaximum(fields.deformation.deviatoricShearRatePerSecond) > 1.0e-16) {
        return true;
    }
    if (triangleMaximum(fields.cellMaficVolcanicEdificeThicknessMeters) > 25.0 ||
        triangleMaximum(fields.cellFelsicVolcanicEdificeThicknessMeters) > 25.0 ||
        triangleMaximum(fields.cellGlacialErosionDepthMeters) > 5.0 ||
        triangleMaximum(fields.deformation.crustalThicknessMeters) > 38'000.0) {
        return true;
    }
    if (planetary.cellElevationsMeters.size() == cellCount) {
        const double maximumElevationMeters = std::max({
            planetary.cellElevationsMeters[vertexCellIndices[0U]],
            planetary.cellElevationsMeters[vertexCellIndices[1U]],
            planetary.cellElevationsMeters[vertexCellIndices[2U]],
        });
        if (maximumElevationMeters > 700.0 ||
            (maximumElevationMeters > 80.0 &&
             triangleMaximum(fields.drainage.runoffDischargeCubicMetersPerSecond) > 5.0)) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::engine::surfaceRockFormations
