#include "stratigraphic-subgrid/fn/DisaggregateColumnStratigraphyWeights.hpp"

#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"
#include "stratigraphic-subgrid/constant/StratigraphicSubgridConstants.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::stratigraphicSubgrid {

namespace {

[[nodiscard]] glm::dvec3 readParentColumnMaterialOrigin(const simulation::planetColumns::PlanetColumns& columns,
                                                        std::uint32_t parentColumnIndex,
                                                        const glm::dvec3& fallbackDirection) noexcept {
    const auto& craters = columns.impactCraters;
    if (parentColumnIndex < craters.cellMaterialOriginX.size() &&
        parentColumnIndex < craters.cellMaterialOriginY.size() &&
        parentColumnIndex < craters.cellMaterialOriginZ.size()) {
        if (craters.cellMaterialOriginX[parentColumnIndex] == static_cast<float>(fallbackDirection.x) &&
            craters.cellMaterialOriginY[parentColumnIndex] == static_cast<float>(fallbackDirection.y) &&
            craters.cellMaterialOriginZ[parentColumnIndex] == static_cast<float>(fallbackDirection.z)) {
            return fallbackDirection;
        }
        const glm::dvec3 rawOrigin{
            static_cast<double>(craters.cellMaterialOriginX[parentColumnIndex]),
            static_cast<double>(craters.cellMaterialOriginY[parentColumnIndex]),
            static_cast<double>(craters.cellMaterialOriginZ[parentColumnIndex]),
        };
        const double lengthSquared = glm::dot(rawOrigin, rawOrigin);
        if (std::isfinite(lengthSquared) && lengthSquared > 1.0e-10) {
            return rawOrigin / std::sqrt(lengthSquared);
        }
    }
    return fallbackDirection;
}

void buildLagrangianModulationWaves(double wavelengthMeters, std::uint64_t seed, double& waveNumberOut,
                                    std::array<glm::dvec3, 3U>& waveDirectionsOut,
                                    std::array<double, 3U>& wavePhasesOut) noexcept {
    const double safeWavelength = std::max(wavelengthMeters, 1'000.0);
    waveNumberOut = (2.0 * std::numbers::pi) / safeWavelength;
    std::uint64_t state = brittleDiscontinuity::finalizeDeterministicBitMix(seed);
    for (std::uint32_t waveIndex = 0U; waveIndex < 3U; ++waveIndex) {
        state = brittleDiscontinuity::finalizeDeterministicBitMix(state ^ (0x9E3779B97F4A7C15ULL * (waveIndex + 1U)));
        const double cosinePolar = 2.0 * brittleDiscontinuity::extractNormalizedUnitSample(state, 0U) - 1.0;
        const double sinePolar = std::sqrt(std::max(0.0, 1.0 - cosinePolar * cosinePolar));
        const double azimuthRadians =
            2.0 * std::numbers::pi * brittleDiscontinuity::extractNormalizedUnitSample(state, 16U);
        wavePhasesOut[waveIndex] =
            2.0 * std::numbers::pi * brittleDiscontinuity::extractNormalizedUnitSample(state, 32U);
        waveDirectionsOut[waveIndex] =
            glm::dvec3{sinePolar * std::cos(azimuthRadians), cosinePolar, sinePolar * std::sin(azimuthRadians)};
    }
}

[[nodiscard]] double evaluatePreparedWaveModulation(const glm::dvec3& shellPositionMeters, double waveNumber,
                                                    const std::array<glm::dvec3, 3U>& waveDirections,
                                                    const std::array<double, 3U>& wavePhases) noexcept {
    double sum = 0.0;
    for (std::uint32_t waveIndex = 0U; waveIndex < 3U; ++waveIndex) {
        sum += std::cos(waveNumber * glm::dot(shellPositionMeters, waveDirections[waveIndex]) + wavePhases[waveIndex]);
    }
    return sum / 3.0;
}

} // namespace

glm::dvec3 applyMinimalSphericalRotation(const glm::dvec3& sourceUnit, const glm::dvec3& targetUnit,
                                         const glm::dvec3& vectorToRotate) noexcept {
    const double cosineAngle = std::clamp(glm::dot(sourceUnit, targetUnit), -1.0, 1.0);
    if (cosineAngle > 1.0 - 1.0e-12) {
        return vectorToRotate;
    }
    if (cosineAngle < -1.0 + 1.0e-12) {
        const glm::dvec3 referenceAxis =
            std::abs(sourceUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
        const glm::dvec3 rotationAxis = glm::normalize(glm::cross(sourceUnit, referenceAxis));
        return 2.0 * glm::dot(rotationAxis, vectorToRotate) * rotationAxis - vectorToRotate;
    }
    const glm::dvec3 crossAxis = glm::cross(sourceUnit, targetUnit);
    const double onePlusCosine = 1.0 + cosineAngle;
    const glm::dvec3 crossWithVector = glm::cross(crossAxis, vectorToRotate);
    return vectorToRotate + crossWithVector + glm::cross(crossAxis, crossWithVector) / onePlusCosine;
}

glm::dvec3 computeLagrangianSubcellDirection(const simulation::planetColumns::PlanetColumns& columns,
                                             std::uint32_t parentColumnIndex,
                                             const glm::dvec3& worldUnitDirection) noexcept {
    const glm::dvec3 normalizedWorld =
        brittleDiscontinuity::normalizeDirectionOrFallback(worldUnitDirection, glm::dvec3{0.0, 1.0, 0.0});
    if (!columns.grid || parentColumnIndex >= columns.grid->cellDirections.size()) {
        return normalizedWorld;
    }
    const auto& rawCenter = columns.grid->cellDirections[parentColumnIndex];
    const glm::dvec3 columnCenterUnit = brittleDiscontinuity::normalizeDirectionOrFallback(
        glm::dvec3{rawCenter.coordinateX, rawCenter.coordinateY, rawCenter.coordinateZ}, normalizedWorld);
    const glm::dvec3 columnOriginUnit = readParentColumnMaterialOrigin(columns, parentColumnIndex, columnCenterUnit);
    const glm::dvec3 transportedDirection =
        applyMinimalSphericalRotation(columnCenterUnit, columnOriginUnit, normalizedWorld);
    return brittleDiscontinuity::normalizeDirectionOrFallback(transportedDirection, columnOriginUnit);
}

glm::dvec3 computeContinuousLagrangianDirection(const simulation::planetColumns::PlanetColumns& columns,
                                                const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                const std::array<double, 3U>& barycentricWeights,
                                                const glm::dvec3& worldUnitDirection) noexcept {
    const glm::dvec3 normalizedWorld =
        brittleDiscontinuity::normalizeDirectionOrFallback(worldUnitDirection, glm::dvec3{0.0, 1.0, 0.0});
    if (!columns.grid || columns.grid->cellDirections.empty()) {
        return normalizedWorld;
    }
    // Ray-triangle barycentric weights satisfy normalize(sum w_k * v_k) == x, so normalize(sum w_k * origin_k)
    // is exactly SO(3)-equivariant for arbitrary 3D Euler-pole plate rotations (zero spherical holonomy drift) and
    // strictly C^0-continuous across every Delaunay edge, with suture fallback if opposing plates cancel.
    glm::dvec3 blendedOrigin{0.0, 0.0, 0.0};
    double weightSum = 0.0;
    double bestWeight = -1.0;
    std::uint32_t dominantVertex = vertexCellIndices[0U];
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = std::max(0.0, barycentricWeights[corner]);
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        if (!(weight > 0.0) || cellIndex >= columns.grid->cellDirections.size()) {
            continue;
        }
        const auto& rawCenter = columns.grid->cellDirections[cellIndex];
        const glm::dvec3 fallbackCenter = brittleDiscontinuity::normalizeDirectionOrFallback(
            glm::dvec3{rawCenter.coordinateX, rawCenter.coordinateY, rawCenter.coordinateZ}, normalizedWorld);
        blendedOrigin += weight * readParentColumnMaterialOrigin(columns, cellIndex, fallbackCenter);
        weightSum += weight;
        if (weight > bestWeight) {
            bestWeight = weight;
            dominantVertex = cellIndex;
        }
    }
    if (!(weightSum > 0.0)) {
        return normalizedWorld;
    }
    const double blendedLength = glm::length(blendedOrigin);
    if (std::isfinite(blendedLength) && blendedLength > 0.1 * weightSum) {
        return blendedOrigin / blendedLength;
    }
    return computeLagrangianSubcellDirection(columns, dominantVertex, normalizedWorld);
}

PreparedHorizonDisaggregationBasis prepareHorizonDisaggregationBasis(
    const simulation::columnStratigraphy::StratigraphicHorizonUnit& parentUnit,
    const glm::dvec3& lagrangianColumnOriginDirection, double parentColumnCharacteristicRadiusMeters,
    double planetRadiusMeters, std::uint32_t horizonIndex, std::uint64_t worldSeed) noexcept {
    PreparedHorizonDisaggregationBasis basis{};
    basis.safeRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    basis.safeColumnRadiusMeters = std::max(parentColumnCharacteristicRadiusMeters, 1'000.0);
    const std::uint64_t effectiveSeed = (worldSeed != 0U ? worldSeed : defaultSubgridSeed) ^ subgridLagrangianSeedSalt ^
                                        (static_cast<std::uint64_t>(horizonIndex + 1U) * 0xBF58476D1CE4E5B9ULL) ^
                                        parentUnit.causalHistoryEventIdentifier;

    // Build deterministic local tangent frame anchored strictly in the Lagrangian material-origin frame.
    const glm::dvec3 fallbackStrike =
        std::abs(lagrangianColumnOriginDirection.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    brittleDiscontinuity::buildRightHandedTangentBasis(lagrangianColumnOriginDirection, fallbackStrike, basis.eastUnit,
                                                       basis.northUnit, basis.upUnit);

    const double sourceAzimuthRadians = static_cast<double>(parentUnit.transportSourceAzimuthRadians);
    basis.cosineSourceAzimuth = std::cos(sourceAzimuthRadians);
    basis.sineSourceAzimuth = std::sin(sourceAzimuthRadians);
    basis.localization = std::clamp(static_cast<double>(parentUnit.depositionLocalizationFraction), 0.0, 1.0);
    buildLagrangianModulationWaves(lagrangianFaciesWavelengthMeters, effectiveSeed, basis.primaryWaveNumber,
                                   basis.primaryWaveDirections, basis.primaryWavePhases);
    buildLagrangianModulationWaves(0.62 * lagrangianFaciesWavelengthMeters, effectiveSeed ^ 0x94D049BB133111EBULL,
                                   basis.secondaryWaveNumber, basis.secondaryWaveDirections, basis.secondaryWavePhases);
    return basis;
}

PreparedParentColumnDisaggregationBases prepareParentColumnDisaggregationBases(
    const ParentColumnNormalizationScaleTable& scaleTable, double planetRadiusMeters,
    std::uint64_t worldSeed) noexcept {
    PreparedParentColumnDisaggregationBases prepared{};
    prepared.activeHorizonCount = std::min(scaleTable.activeHorizonCount, maximumSubgridHorizonsPerCell);
    for (std::uint32_t unitIndex = 0U; unitIndex < prepared.activeHorizonCount; ++unitIndex) {
        prepared.horizonBases[unitIndex] = prepareHorizonDisaggregationBasis(
            scaleTable.clampedParentUnits[unitIndex], scaleTable.lagrangianColumnOriginDirection,
            scaleTable.parentCharacteristicRadiusMeters, planetRadiusMeters, unitIndex, worldSeed);
    }
    return prepared;
}

DisaggregationSpatialWeights evaluateDisaggregatedHorizonWeightsWithBasis(
    const PreparedHorizonDisaggregationBasis& basis, const glm::dvec3& lagrangianSubcellDirection,
    double localElevationOffsetMeters) noexcept {
    const glm::dvec3 offsetMeters = (lagrangianSubcellDirection - basis.upUnit) * basis.safeRadiusMeters;
    const double localEastMeters = glm::dot(offsetMeters, basis.eastUnit);
    const double localNorthMeters = glm::dot(offsetMeters, basis.northUnit);
    const double radialDistanceNormalized =
        std::hypot(localEastMeters, localNorthMeters) / basis.safeColumnRadiusMeters;
    const double clampedTransportCoordinate =
        std::clamp((localEastMeters * basis.cosineSourceAzimuth + localNorthMeters * basis.sineSourceAzimuth) /
                       basis.safeColumnRadiusMeters,
                   -1.0, 1.0);
    const glm::dvec3 shellPositionMeters = lagrangianSubcellDirection * basis.safeRadiusMeters;
    const double faciesWave = evaluatePreparedWaveModulation(shellPositionMeters, basis.primaryWaveNumber,
                                                             basis.primaryWaveDirections, basis.primaryWavePhases);
    const double secondaryWave = evaluatePreparedWaveModulation(
        shellPositionMeters, basis.secondaryWaveNumber, basis.secondaryWaveDirections, basis.secondaryWavePhases);
    // Focused emplacement kernel peaks smoothly near localized Lagrangian centers when localization > 0.
    const double focusedKernel =
        std::exp(-localizedEmplacementFocusGain * basis.localization *
                 (0.65 * radialDistanceNormalized * radialDistanceNormalized + 0.35 * (1.0 - faciesWave)));
    const double elevationNormalized =
        std::tanh(localElevationOffsetMeters / std::max(bathymetricModulationScaleMeters, 100.0));
    const auto clampWeight = [](double rawWeight) noexcept -> double {
        return std::clamp(std::isfinite(rawWeight) ? rawWeight : 1.0, minimumDisaggregationSpatialWeight,
                          maximumDisaggregationSpatialWeight);
    };
    return DisaggregationSpatialWeights{
        .channelWeights =
            {
                clampWeight((1.0 - 0.55 * basis.localization + 0.55 * basis.localization * focusedKernel) *
                            (1.0 + 0.18 * faciesWave)),
                clampWeight((1.0 + clasticProximalSortingAmplitude * clampedTransportCoordinate) *
                            (1.0 + 0.15 * faciesWave)),
                clampWeight((1.0 - clasticProximalSortingAmplitude * clampedTransportCoordinate) *
                            (1.0 - 0.25 * bathymetricModulationAmplitude * elevationNormalized) *
                            (1.0 - 0.12 * secondaryWave)),
                clampWeight((1.0 - bathymetricModulationAmplitude * std::abs(elevationNormalized)) *
                            (1.0 + 0.22 * faciesWave)),
                clampWeight((1.0 - bathymetricModulationAmplitude * elevationNormalized) *
                            (1.0 + 0.20 * secondaryWave)),
                clampWeight(focusedKernel * (1.0 + 0.25 * secondaryWave)),
                clampWeight((1.0 - 0.30 * elevationNormalized) * (1.0 + 0.14 * faciesWave)),
            },
    };
}

DisaggregationSpatialWeights evaluateDisaggregatedHorizonWeights(
    const simulation::columnStratigraphy::StratigraphicHorizonUnit& parentUnit,
    const glm::dvec3& lagrangianSubcellDirection, const glm::dvec3& lagrangianColumnOriginDirection,
    double parentColumnCharacteristicRadiusMeters, double planetRadiusMeters, double localElevationOffsetMeters,
    std::uint32_t horizonIndex, std::uint64_t worldSeed) noexcept {
    const PreparedHorizonDisaggregationBasis basis = prepareHorizonDisaggregationBasis(
        parentUnit, lagrangianColumnOriginDirection, parentColumnCharacteristicRadiusMeters, planetRadiusMeters,
        horizonIndex, worldSeed);
    return evaluateDisaggregatedHorizonWeightsWithBasis(basis, lagrangianSubcellDirection, localElevationOffsetMeters);
}

} // namespace derivean::engine::stratigraphicSubgrid
