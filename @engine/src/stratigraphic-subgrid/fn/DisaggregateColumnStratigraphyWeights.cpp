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

[[nodiscard]] double evaluateLagrangianSmoothModulation(const glm::dvec3& lagrangianDirection,
                                                        double planetRadiusMeters, double wavelengthMeters,
                                                        std::uint64_t seed) noexcept {
    const double safeWavelength = std::max(wavelengthMeters, 1'000.0);
    const double waveNumber = (2.0 * std::numbers::pi) / safeWavelength;
    const glm::dvec3 shellPositionMeters = lagrangianDirection * std::max(planetRadiusMeters, 10'000.0);
    double sum = 0.0;
    std::uint64_t state = brittleDiscontinuity::finalizeDeterministicBitMix(seed);
    for (std::uint32_t waveIndex = 0U; waveIndex < 3U; ++waveIndex) {
        state = brittleDiscontinuity::finalizeDeterministicBitMix(state ^ (0x9E3779B97F4A7C15ULL * (waveIndex + 1U)));
        const double cosinePolar = 2.0 * brittleDiscontinuity::extractNormalizedUnitSample(state, 0U) - 1.0;
        const double sinePolar = std::sqrt(std::max(0.0, 1.0 - cosinePolar * cosinePolar));
        const double azimuthRadians =
            2.0 * std::numbers::pi * brittleDiscontinuity::extractNormalizedUnitSample(state, 16U);
        const double phaseRadians =
            2.0 * std::numbers::pi * brittleDiscontinuity::extractNormalizedUnitSample(state, 32U);
        const glm::dvec3 waveDirection{sinePolar * std::cos(azimuthRadians), cosinePolar,
                                       sinePolar * std::sin(azimuthRadians)};
        sum += std::cos(waveNumber * glm::dot(shellPositionMeters, waveDirection) + phaseRadians);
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

DisaggregationSpatialWeights evaluateDisaggregatedHorizonWeights(
    const simulation::columnStratigraphy::StratigraphicHorizonUnit& parentUnit,
    const glm::dvec3& lagrangianSubcellDirection, const glm::dvec3& lagrangianColumnOriginDirection,
    double parentColumnCharacteristicRadiusMeters, double planetRadiusMeters, double localElevationOffsetMeters,
    std::uint32_t horizonIndex, std::uint64_t worldSeed) noexcept {
    const double safeRadiusMeters = std::max(planetRadiusMeters, 10'000.0);
    const double safeColumnRadiusMeters = std::max(parentColumnCharacteristicRadiusMeters, 1'000.0);
    const std::uint64_t effectiveSeed = (worldSeed != 0U ? worldSeed : defaultSubgridSeed) ^ subgridLagrangianSeedSalt ^
                                        (static_cast<std::uint64_t>(horizonIndex + 1U) * 0xBF58476D1CE4E5B9ULL) ^
                                        parentUnit.causalHistoryEventIdentifier;

    // Build deterministic local tangent frame anchored strictly in the Lagrangian material-origin frame.
    glm::dvec3 eastUnit{};
    glm::dvec3 northUnit{};
    glm::dvec3 upUnit{};
    const glm::dvec3 fallbackStrike =
        std::abs(lagrangianColumnOriginDirection.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    brittleDiscontinuity::buildRightHandedTangentBasis(lagrangianColumnOriginDirection, fallbackStrike, eastUnit,
                                                       northUnit, upUnit);

    const glm::dvec3 offsetMeters = (lagrangianSubcellDirection - upUnit) * safeRadiusMeters;
    const double localEastMeters = glm::dot(offsetMeters, eastUnit);
    const double localNorthMeters = glm::dot(offsetMeters, northUnit);
    const double radialDistanceNormalized = std::hypot(localEastMeters, localNorthMeters) / safeColumnRadiusMeters;

    const double sourceAzimuthRadians = static_cast<double>(parentUnit.transportSourceAzimuthRadians);
    const double transportProjection =
        (localEastMeters * std::cos(sourceAzimuthRadians) + localNorthMeters * std::sin(sourceAzimuthRadians)) /
        safeColumnRadiusMeters;
    const double clampedTransportCoordinate = std::clamp(transportProjection, -1.0, 1.0);

    const double localization = std::clamp(static_cast<double>(parentUnit.depositionLocalizationFraction), 0.0, 1.0);
    const double faciesWave = evaluateLagrangianSmoothModulation(lagrangianSubcellDirection, safeRadiusMeters,
                                                                 lagrangianFaciesWavelengthMeters, effectiveSeed);
    const double secondaryWave = evaluateLagrangianSmoothModulation(lagrangianSubcellDirection, safeRadiusMeters,
                                                                    0.62 * lagrangianFaciesWavelengthMeters,
                                                                    effectiveSeed ^ 0x94D049BB133111EBULL);

    // Focused emplacement kernel peaks smoothly near localized Lagrangian centers when localization > 0.
    const double focusedKernel =
        std::exp(-localizedEmplacementFocusGain * localization *
                 (0.65 * radialDistanceNormalized * radialDistanceNormalized + 0.35 * (1.0 - faciesWave)));
    const double elevationNormalized =
        std::tanh(localElevationOffsetMeters / std::max(bathymetricModulationScaleMeters, 100.0));

    const auto clampWeight = [](double rawWeight) noexcept -> double {
        return std::clamp(std::isfinite(rawWeight) ? rawWeight : 1.0, minimumDisaggregationSpatialWeight,
                          maximumDisaggregationSpatialWeight);
    };

    // Channel 0: crystalline silicate remainder (focused emplacement when localized, gentle wave otherwise).
    const double crystallineWeight =
        clampWeight((1.0 - 0.55 * localization + 0.55 * localization * focusedKernel) * (1.0 + 0.18 * faciesWave));
    // Channel 1: coarse clastics thicken proximally toward transportSourceAzimuthRadians.
    const double coarseClasticWeight =
        clampWeight((1.0 + clasticProximalSortingAmplitude * clampedTransportCoordinate) * (1.0 + 0.15 * faciesWave));
    // Channel 2: fine clastics thicken distally away from transportSourceAzimuthRadians and in lower basins.
    const double fineClasticWeight =
        clampWeight((1.0 - clasticProximalSortingAmplitude * clampedTransportCoordinate) *
                    (1.0 - 0.25 * bathymetricModulationAmplitude * elevationNormalized) * (1.0 - 0.12 * secondaryWave));
    // Channel 3: carbonate precipitates favor gentle shallow bathymetric windows & smooth shelf modulation.
    const double carbonateWeight =
        clampWeight((1.0 - bathymetricModulationAmplitude * std::abs(elevationNormalized)) * (1.0 + 0.22 * faciesWave));
    // Channel 4: evaporites concentrate in closed topographic lows.
    const double evaporiteWeight =
        clampWeight((1.0 - bathymetricModulationAmplitude * elevationNormalized) * (1.0 + 0.20 * secondaryWave));
    // Channel 5: surface iron follows localized/hydrothermal emplacement modulation.
    const double surfaceIronWeight = clampWeight(focusedKernel * (1.0 + 0.25 * secondaryWave));
    // Channel 6: pore fluid tracks porous coarse/low-elevation storage without exceeding physical bounds.
    const double poreFluidWeight = clampWeight((1.0 - 0.30 * elevationNormalized) * (1.0 + 0.14 * faciesWave));

    return DisaggregationSpatialWeights{
        .channelWeights =
            {
                crystallineWeight,
                coarseClasticWeight,
                fineClasticWeight,
                carbonateWeight,
                evaporiteWeight,
                surfaceIronWeight,
                poreFluidWeight,
            },
    };
}

} // namespace derivean::engine::stratigraphicSubgrid
