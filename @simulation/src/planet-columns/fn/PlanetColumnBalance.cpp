// Cohesive PlanetColumns conservation ledger and full state validator (~999 lines): computes exact deterministic
// chunked-compensated mass, enthalpy, and topography totals and enforces per-constituent mass/energy/bolide-partition
// closure, ImpactCraterCatalog structural integrity, and finiteness invariants with bitwise 1T == NT parity.
#include "planet-columns/fn/PlanetColumnBalance.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::planetColumns {
namespace {

[[nodiscard]] bool isFiniteVector3(const core::Vector3Double& vector) noexcept {
    return std::isfinite(vector.coordinateX) && std::isfinite(vector.coordinateY) && std::isfinite(vector.coordinateZ);
}

[[nodiscard]] std::expected<void, std::string> validateImpactCraterCatalogState(
    const crustalImpacts::ImpactCraterCatalog& catalog, std::size_t cellCount) {
    if (!std::isfinite(catalog.elapsedBombardmentSeconds) || catalog.elapsedBombardmentSeconds < 0.0 ||
        catalog.elapsedBombardmentWholeSeconds < 0 || !std::isfinite(catalog.elapsedBombardmentFractionalSeconds) ||
        catalog.elapsedBombardmentFractionalSeconds < 0.0 || catalog.elapsedBombardmentFractionalSeconds >= 1.0 ||
        !std::isfinite(catalog.referenceGravityMetersPerSecondSquared) ||
        !(catalog.referenceGravityMetersPerSecondSquared > 0.0) ||
        !std::isfinite(catalog.cumulativeImpactorAccretedMassKilograms) ||
        catalog.cumulativeImpactorAccretedMassKilograms < 0.0 ||
        !std::isfinite(catalog.cumulativeImpactorDeliveredKineticEnergyJoules) ||
        catalog.cumulativeImpactorDeliveredKineticEnergyJoules < 0.0 ||
        !std::isfinite(catalog.cumulativeImpactMeltVolumeCubicMeters) ||
        catalog.cumulativeImpactMeltVolumeCubicMeters < 0.0) {
        return std::unexpected("PlanetColumns ImpactCraterCatalog scalar header fields are invalid");
    }
    if (catalog.cellImpactFluencePerSquareKilometer.size() != cellCount ||
        catalog.cellImpactBurialDepthMeters.size() != cellCount ||
        catalog.cellImpactBurialFluenceFloor.size() != cellCount ||
        catalog.cellImpactBurialFluenceCeiling.size() != cellCount ||
        catalog.cellImpactDegradation.size() != cellCount || catalog.cellImpactHistoryTracks.size() != cellCount ||
        catalog.cellBakedImpactReliefMeters.size() != cellCount ||
        catalog.cellSurfaceGenerationId.size() != cellCount || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return std::unexpected("PlanetColumns ImpactCraterCatalog per-cell array sizes do not match carrier grid");
    }
    for (std::size_t index = 0U; index < catalog.macroCraters.size(); ++index) {
        const auto& crater = catalog.macroCraters[index];
        const double directionLengthSquared =
            static_cast<double>(crater.centerDirectionX) * static_cast<double>(crater.centerDirectionX) +
            static_cast<double>(crater.centerDirectionY) * static_cast<double>(crater.centerDirectionY) +
            static_cast<double>(crater.centerDirectionZ) * static_cast<double>(crater.centerDirectionZ);
        if (crater.hostCellIndex >= cellCount || !std::isfinite(crater.centerDirectionX) ||
            !std::isfinite(crater.centerDirectionY) || !std::isfinite(crater.centerDirectionZ) ||
            !(directionLengthSquared >= 0.98 && directionLengthSquared <= 1.02) ||
            !std::isfinite(crater.rimRadiusMeters) || !(crater.rimRadiusMeters > 0.0F) ||
            !std::isfinite(crater.excavationDepthMeters) || crater.excavationDepthMeters < 0.0F ||
            !std::isfinite(crater.rimHeightMeters) || crater.rimHeightMeters < 0.0F ||
            !std::isfinite(crater.centralUpliftHeightMeters) || crater.centralUpliftHeightMeters < 0.0F ||
            !std::isfinite(crater.burialFillMeters) || crater.burialFillMeters < 0.0F ||
            !std::isfinite(crater.degradationFraction) || crater.degradationFraction < 0.0F ||
            crater.degradationFraction > 1.0F || !std::isfinite(crater.complexityBlend) ||
            crater.complexityBlend < 0.0F || crater.complexityBlend > 1.0F ||
            !std::isfinite(crater.impactAngleRadians) || !(crater.impactAngleRadians > 0.0F) ||
            crater.impactAngleRadians > static_cast<float>(0.5 * std::numbers::pi) + 1.0e-5F ||
            !std::isfinite(crater.impactAzimuthRadians)) {
            return std::unexpected(std::format("PlanetColumns ImpactCraterCatalog invalid macro crater {}", index));
        }
    }
    return {};
}

} // namespace

PlanetColumnBalance computePlanetColumnBalance(const PlanetColumns& columns, core::WorkQueue* workQueue) noexcept {
    PlanetColumnBalance balance{};
    balance.coreMassKilograms = columns.core.massKilograms;
    balance.coreInternalEnergyJoules = columns.core.internalEnergyJoules;
    balance.cumulativeRadiatedEnergyJoules = columns.cumulativeRadiatedEnergyJoules;
    balance.cumulativeRadiatedEnergyCompensationJoules = columns.cumulativeRadiatedEnergyCompensationJoules;
    balance.cumulativeSolarInputEnergyJoules = columns.cumulativeSolarInputEnergyJoules;
    balance.cumulativeSolarInputEnergyCompensationJoules = columns.cumulativeSolarInputEnergyCompensationJoules;
    balance.cumulativeRadiogenicHeatJoules = columns.cumulativeRadiogenicHeatJoules;
    balance.cumulativeRadiogenicHeatCompensationJoules = columns.cumulativeRadiogenicHeatCompensationJoules;
    balance.bolideLedger = columns.bolideLedger;

    const std::uint32_t count = columns.columnCount();
    if (count == 0U) {
        balance.totalMassKilograms = balance.coreMassKilograms;
        balance.totalInternalEnergyJoules = balance.coreInternalEnergyJoules;
        return balance;
    }

    struct ChunkBalanceTotals {
        double mantleMass = 0.0;
        double basaltMass = 0.0;
        double felsicMass = 0.0;
        double surfaceIronMass = 0.0;
        double waterMass = 0.0;
        double mantleEnergy = 0.0;
        double crustEnergy = 0.0;
        double weightedSurfaceTemperature = 0.0;
        double weightedMantleTemperature = 0.0;
        double solidAngle = 0.0;
        double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
        double maximumSurfaceTemperature = -std::numeric_limits<double>::infinity();
        double minimumElevation = std::numeric_limits<double>::infinity();
        double maximumElevation = -std::numeric_limits<double>::infinity();
    };

    const std::size_t chunkCount = computeDeterministicChunkCount(count, deterministicColumnChunkSize);
    std::vector<ChunkBalanceTotals> chunkTotals(chunkCount);
    const auto& solidAngles = columns.grid->cellSolidAnglesSteradians;

    dispatchDeterministicChunks(
        count, deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum mantleMass{};
            world::CompensatedSum basaltMass{};
            world::CompensatedSum felsicMass{};
            world::CompensatedSum surfaceIronMass{};
            world::CompensatedSum waterMass{};
            world::CompensatedSum mantleEnergy{};
            world::CompensatedSum crustEnergy{};
            world::CompensatedSum weightedSurfaceTemperature{};
            world::CompensatedSum weightedMantleTemperature{};
            world::CompensatedSum solidAngleSum{};
            double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
            double maximumSurfaceTemperature = -std::numeric_limits<double>::infinity();
            double minimumElevation = std::numeric_limits<double>::infinity();
            double maximumElevation = -std::numeric_limits<double>::infinity();

            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                world::accumulate(mantleMass, columns.mantleMassKilograms[columnIndex]);
                world::accumulate(basaltMass, columns.basaltMassKilograms[columnIndex]);
                world::accumulate(felsicMass, columns.felsicMassKilograms[columnIndex]);
                world::accumulate(surfaceIronMass, columns.surfaceIronMassKilograms[columnIndex]);
                world::accumulate(waterMass, columns.waterMassKilograms[columnIndex]);
                world::accumulate(mantleEnergy, columns.mantleInternalEnergyJoules[columnIndex]);
                world::accumulate(crustEnergy, columns.crustInternalEnergyJoules[columnIndex]);

                const double solidAngle = solidAngles[columnIndex];
                const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
                const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
                const double elevation = columns.elevationMeters[columnIndex];
                world::accumulate(weightedSurfaceTemperature, solidAngle * surfaceTemperature);
                world::accumulate(weightedMantleTemperature, solidAngle * mantleTemperature);
                world::accumulate(solidAngleSum, solidAngle);

                minimumSurfaceTemperature = std::min(minimumSurfaceTemperature, surfaceTemperature);
                maximumSurfaceTemperature = std::max(maximumSurfaceTemperature, surfaceTemperature);
                minimumElevation = std::min(minimumElevation, elevation);
                maximumElevation = std::max(maximumElevation, elevation);
            }

            chunkTotals[chunkIndex] = ChunkBalanceTotals{
                .mantleMass = world::combined(mantleMass),
                .basaltMass = world::combined(basaltMass),
                .felsicMass = world::combined(felsicMass),
                .surfaceIronMass = world::combined(surfaceIronMass),
                .waterMass = world::combined(waterMass),
                .mantleEnergy = world::combined(mantleEnergy),
                .crustEnergy = world::combined(crustEnergy),
                .weightedSurfaceTemperature = world::combined(weightedSurfaceTemperature),
                .weightedMantleTemperature = world::combined(weightedMantleTemperature),
                .solidAngle = world::combined(solidAngleSum),
                .minimumSurfaceTemperature = minimumSurfaceTemperature,
                .maximumSurfaceTemperature = maximumSurfaceTemperature,
                .minimumElevation = minimumElevation,
                .maximumElevation = maximumElevation,
            };
        });

    world::CompensatedSum mantleMass{};
    world::CompensatedSum basaltMass{};
    world::CompensatedSum felsicMass{};
    world::CompensatedSum surfaceIronMass{};
    world::CompensatedSum waterMass{};
    world::CompensatedSum mantleEnergy{};
    world::CompensatedSum crustEnergy{};
    world::CompensatedSum weightedSurfaceTemperature{};
    world::CompensatedSum weightedMantleTemperature{};
    world::CompensatedSum solidAngleSum{};
    double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
    double maximumSurfaceTemperature = -std::numeric_limits<double>::infinity();
    double minimumElevation = std::numeric_limits<double>::infinity();
    double maximumElevation = -std::numeric_limits<double>::infinity();

    for (const auto& chunk : chunkTotals) {
        world::accumulate(mantleMass, chunk.mantleMass);
        world::accumulate(basaltMass, chunk.basaltMass);
        world::accumulate(felsicMass, chunk.felsicMass);
        world::accumulate(surfaceIronMass, chunk.surfaceIronMass);
        world::accumulate(waterMass, chunk.waterMass);
        world::accumulate(mantleEnergy, chunk.mantleEnergy);
        world::accumulate(crustEnergy, chunk.crustEnergy);
        world::accumulate(weightedSurfaceTemperature, chunk.weightedSurfaceTemperature);
        world::accumulate(weightedMantleTemperature, chunk.weightedMantleTemperature);
        world::accumulate(solidAngleSum, chunk.solidAngle);
        minimumSurfaceTemperature = std::min(minimumSurfaceTemperature, chunk.minimumSurfaceTemperature);
        maximumSurfaceTemperature = std::max(maximumSurfaceTemperature, chunk.maximumSurfaceTemperature);
        minimumElevation = std::min(minimumElevation, chunk.minimumElevation);
        maximumElevation = std::max(maximumElevation, chunk.maximumElevation);
    }

    balance.mantleMassKilograms = world::combined(mantleMass);
    balance.basaltMassKilograms = world::combined(basaltMass);
    balance.felsicMassKilograms = world::combined(felsicMass);
    balance.surfaceIronMassKilograms = world::combined(surfaceIronMass);
    balance.waterMassKilograms = world::combined(waterMass);

    const auto& atmosphere = columns.atmosphere;
    balance.atmosphereGasMassKilograms = atmosphere.totalAtmosphericGasMassKilograms();
    balance.atmosphericSilicateVaporMassKilograms = atmosphere.atmosphericSilicateVaporMassKilograms;
    balance.mantleVolatileMassKilograms = atmosphere.mantleWaterMassKilograms +
                                          atmosphere.mantleCarbonDioxideMassKilograms +
                                          atmosphere.mantleNitrogenMassKilograms;
    balance.crustCarbonateMassKilograms = atmosphere.crustCarbonateCarbonDioxideMassKilograms;
    balance.condensedSurfaceWaterMassKilograms = atmosphere.condensedSurfaceWaterMassKilograms;
    balance.totalConservedWaterMassKilograms = balance.waterMassKilograms + atmosphere.mantleWaterMassKilograms +
                                               atmosphere.condensedSurfaceWaterMassKilograms +
                                               atmosphere.atmosphericWaterVaporMassKilograms;
    balance.totalConservedCarbonDioxideMassKilograms = atmosphere.mantleCarbonDioxideMassKilograms +
                                                       atmosphere.crustCarbonateCarbonDioxideMassKilograms +
                                                       atmosphere.atmosphericCarbonDioxideMassKilograms;
    balance.totalConservedNitrogenMassKilograms =
        atmosphere.mantleNitrogenMassKilograms + atmosphere.atmosphericNitrogenMassKilograms;
    balance.cumulativeEscapedWaterMassKilograms = atmosphere.cumulativeEscapedWaterMassKilograms;
    balance.cumulativeEscapedCarbonDioxideMassKilograms = atmosphere.cumulativeEscapedCarbonDioxideMassKilograms;
    balance.cumulativeEscapedNitrogenMassKilograms = atmosphere.cumulativeEscapedNitrogenMassKilograms;
    balance.cumulativeEscapedSilicateVaporMassKilograms = atmosphere.cumulativeEscapedSilicateVaporMassKilograms;
    balance.cumulativeBolideDeliveredWaterMassKilograms = atmosphere.cumulativeBolideDeliveredWaterMassKilograms;
    balance.cumulativeBolideDeliveredCarbonDioxideMassKilograms =
        atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms;
    balance.cumulativeBolideDeliveredNitrogenMassKilograms = atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms;
    balance.volatileAndAtmosphereInternalEnergyJoules = atmosphere.volatileAndAtmosphereInternalEnergyJoules;
    balance.cumulativeEscapedAtmosphericEnergyJoules = atmosphere.cumulativeEscapedAtmosphericEnergyJoules;
    balance.surfaceAtmosphericPressurePascals = atmosphere.surfacePressurePascals;

    world::CompensatedSum totalMass{};
    world::accumulate(totalMass, balance.coreMassKilograms);
    world::accumulate(totalMass, balance.surfaceIronMassKilograms);
    world::accumulate(totalMass, balance.mantleMassKilograms);
    world::accumulate(totalMass, balance.basaltMassKilograms);
    world::accumulate(totalMass, balance.felsicMassKilograms);
    world::accumulate(totalMass, balance.waterMassKilograms);
    world::accumulate(totalMass, balance.atmosphereGasMassKilograms);
    world::accumulate(totalMass, balance.mantleVolatileMassKilograms);
    world::accumulate(totalMass, balance.crustCarbonateMassKilograms);
    world::accumulate(totalMass, balance.condensedSurfaceWaterMassKilograms);
    balance.totalMassKilograms = world::combined(totalMass);

    balance.mantleInternalEnergyJoules = world::combined(mantleEnergy);
    balance.crustInternalEnergyJoules = world::combined(crustEnergy);

    world::CompensatedSum totalEnergy{};
    world::accumulate(totalEnergy, balance.coreInternalEnergyJoules);
    world::accumulate(totalEnergy, balance.mantleInternalEnergyJoules);
    world::accumulate(totalEnergy, balance.crustInternalEnergyJoules);
    world::accumulate(totalEnergy, balance.volatileAndAtmosphereInternalEnergyJoules);
    balance.totalInternalEnergyJoules = world::combined(totalEnergy);

    const double totalSolidAngle = world::combined(solidAngleSum);
    balance.minimumSurfaceTemperatureKelvin = minimumSurfaceTemperature;
    balance.maximumSurfaceTemperatureKelvin = maximumSurfaceTemperature;
    balance.meanSurfaceTemperatureKelvin =
        totalSolidAngle > 0.0 ? (world::combined(weightedSurfaceTemperature) / totalSolidAngle) : 0.0;
    balance.meanMantleTemperatureKelvin =
        totalSolidAngle > 0.0 ? (world::combined(weightedMantleTemperature) / totalSolidAngle) : 0.0;
    balance.minimumElevationMeters = minimumElevation;
    balance.maximumElevationMeters = maximumElevation;
    return balance;
}

world::SurfaceReference computeSurfaceReference(const PlanetColumns& columns) noexcept {
    world::SurfaceReference reference{};
    const double baseRadius = columns.parameters.referenceRadiusMeters;
    const std::uint32_t count = columns.columnCount();
    if (!(baseRadius > 0.0) || count == 0U || columns.elevationMeters.size() != count) {
        return reference;
    }

    const auto& solidAngles = columns.grid->cellSolidAnglesSteradians;
    double minimumRadius = std::numeric_limits<double>::infinity();
    double maximumRadius = -std::numeric_limits<double>::infinity();
    world::CompensatedSum weightedRadiusSum{};
    world::CompensatedSum volumeSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
        const double radius = std::max(1.0, baseRadius + columns.elevationMeters[columnIndex]);
        const double solidAngle = solidAngles[columnIndex];
        minimumRadius = std::min(minimumRadius, radius);
        maximumRadius = std::max(maximumRadius, radius);
        world::accumulate(weightedRadiusSum, solidAngle * radius);
        world::accumulate(volumeSum, (solidAngle / 3.0) * radius * radius * radius);
        world::accumulate(solidAngleSum, solidAngle);
    }

    const double totalSolidAngle = world::combined(solidAngleSum);
    reference.minimumSurfaceRadiusMeters = minimumRadius;
    reference.maximumSurfaceRadiusMeters = maximumRadius;
    reference.meanSurfaceRadiusMeters =
        totalSolidAngle > 0.0 ? (world::combined(weightedRadiusSum) / totalSolidAngle) : baseRadius;
    reference.totalVolumeCubicMeters = world::combined(volumeSum);
    reference.equalVolumeRadiusMeters = std::cbrt((3.0 * reference.totalVolumeCubicMeters) / (4.0 * std::numbers::pi));
    return reference;
}

std::expected<void, std::string> validatePlanetColumnsState(const PlanetColumns& columns, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.grid->totalCellCount == 0U) {
        return std::unexpected("PlanetColumns requires a non-empty neutral VoronoiSphereGrid");
    }
    const std::size_t count = columns.grid->totalCellCount;
    const std::size_t edges = columns.grid->edges.size();
    const auto hasColumnCount = [&](const std::vector<double>& array) noexcept {
        return array.size() == count;
    };
    if (!hasColumnCount(columns.mantleMassKilograms) || !hasColumnCount(columns.mantleTemperatureKelvin) ||
        !hasColumnCount(columns.mantleInternalEnergyJoules) || !hasColumnCount(columns.surfaceTemperatureKelvin) ||
        !hasColumnCount(columns.surfaceHeatFluxWattsPerSquareMeter) ||
        !hasColumnCount(columns.basalHeatFluxWattsPerSquareMeter) ||
        !hasColumnCount(columns.lithosphereThicknessMeters) || !hasColumnCount(columns.surfaceLiquidFraction) ||
        !hasColumnCount(columns.solidificationTimeSeconds) || !hasColumnCount(columns.basaltMassKilograms) ||
        !hasColumnCount(columns.felsicMassKilograms) || !hasColumnCount(columns.surfaceIronMassKilograms) ||
        !hasColumnCount(columns.cratonicKeelThicknessMeters) || !hasColumnCount(columns.crustTemperatureKelvin) ||
        !hasColumnCount(columns.crustInternalEnergyJoules) || !hasColumnCount(columns.crustAgeSeconds) ||
        !hasColumnCount(columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter) ||
        !hasColumnCount(columns.waterMassKilograms) || !hasColumnCount(columns.basaltThicknessMeters) ||
        !hasColumnCount(columns.felsicThicknessMeters) || !hasColumnCount(columns.flexuralDeflectionMeters) ||
        !hasColumnCount(columns.elevationMeters) || !hasColumnCount(columns.mantleVelocityEastMetersPerSecond) ||
        !hasColumnCount(columns.mantleVelocityNorthMetersPerSecond) ||
        !hasColumnCount(columns.basalTractionEastPascals) || !hasColumnCount(columns.basalTractionNorthPascals) ||
        !hasColumnCount(columns.plateVelocityEastMetersPerSecond) ||
        !hasColumnCount(columns.plateVelocityNorthMetersPerSecond) || !hasColumnCount(columns.tectonicStressPascals) ||
        !hasColumnCount(columns.strainRatePerSecond) || !hasColumnCount(columns.brittleDamage) ||
        !hasColumnCount(columns.lithosphereFabric) || !hasColumnCount(columns.slabPullLoadKilogramsPerSquareMeter) ||
        !hasColumnCount(columns.slabPullForceNewtonsPerMeter) || !hasColumnCount(columns.slabPullDirectionEast) ||
        !hasColumnCount(columns.slabPullDirectionNorth) || columns.edgeFractureTimeSeconds.size() != edges ||
        columns.edgeDamage.size() != edges) {
        return std::unexpected("PlanetColumns SoA array sizes do not match carrier grid");
    }
    if (!std::isfinite(columns.core.massKilograms) || !(columns.core.massKilograms > 0.0) ||
        !std::isfinite(columns.core.temperatureKelvin) || !(columns.core.temperatureKelvin > 0.0) ||
        !std::isfinite(columns.core.internalEnergyJoules) || !(columns.core.internalEnergyJoules >= 0.0) ||
        !std::isfinite(columns.cumulativeRadiatedEnergyJoules) ||
        !std::isfinite(columns.cumulativeRadiatedEnergyCompensationJoules) ||
        !std::isfinite(columns.cumulativeSolarInputEnergyJoules) ||
        !std::isfinite(columns.cumulativeSolarInputEnergyCompensationJoules) ||
        !std::isfinite(columns.cumulativeRadiogenicHeatJoules) ||
        !std::isfinite(columns.cumulativeRadiogenicHeatCompensationJoules) ||
        !std::isfinite(columns.bolideLedger.incomingMassKilograms) ||
        columns.bolideLedger.incomingMassKilograms < 0.0 ||
        !std::isfinite(columns.bolideLedger.coreAccretedMassKilograms) ||
        columns.bolideLedger.coreAccretedMassKilograms < 0.0 ||
        !std::isfinite(columns.bolideLedger.ironAccretedMassKilograms) ||
        columns.bolideLedger.ironAccretedMassKilograms < 0.0 ||
        !std::isfinite(columns.bolideLedger.silicateAccretedMassKilograms) ||
        columns.bolideLedger.silicateAccretedMassKilograms < 0.0 ||
        !std::isfinite(columns.bolideLedger.volatileAccretedMassKilograms) ||
        columns.bolideLedger.volatileAccretedMassKilograms < 0.0 ||
        !std::isfinite(columns.bolideLedger.escapedMassKilograms) || columns.bolideLedger.escapedMassKilograms < 0.0 ||
        !std::isfinite(columns.bolideLedger.atmosphericEscapeMassKilograms) ||
        columns.bolideLedger.atmosphericEscapeMassKilograms < 0.0 ||
        !std::isfinite(columns.bolideLedger.incomingEnthalpyJoules) ||
        columns.bolideLedger.incomingEnthalpyJoules < 0.0 ||
        !std::isfinite(columns.bolideLedger.shockThermalEnergyJoules) ||
        columns.bolideLedger.shockThermalEnergyJoules < 0.0 ||
        !std::isfinite(columns.bolideLedger.seismicEnergyJoules) || columns.bolideLedger.seismicEnergyJoules < 0.0 ||
        !std::isfinite(columns.bolideLedger.ejectaWorkEnergyJoules) ||
        columns.bolideLedger.ejectaWorkEnergyJoules < 0.0 || !std::isfinite(columns.bolideLedger.escapedEnergyJoules) ||
        columns.bolideLedger.escapedEnergyJoules < 0.0 ||
        !std::isfinite(columns.bolideLedger.atmosphericEscapeKineticEnergyJoules) ||
        columns.bolideLedger.atmosphericEscapeKineticEnergyJoules < 0.0 ||
        !std::isfinite(columns.bolideLedger.deliveredKineticEnergyJoules) ||
        columns.bolideLedger.deliveredKineticEnergyJoules < 0.0 ||
        !isFiniteVector3(columns.bolideLedger.incomingLinearMomentumKilogramMetersPerSecond) ||
        !isFiniteVector3(columns.bolideLedger.deliveredLinearMomentumKilogramMetersPerSecond) ||
        !isFiniteVector3(columns.bolideLedger.escapedLinearMomentumKilogramMetersPerSecond) ||
        !std::isfinite(columns.bolideLedger.escapedLinearMomentumBoundKilogramMetersPerSecond) ||
        columns.bolideLedger.escapedLinearMomentumBoundKilogramMetersPerSecond < 0.0 ||
        !isFiniteVector3(columns.bolideLedger.incomingAngularMomentumKilogramMetersSquaredPerSecond) ||
        !isFiniteVector3(columns.bolideLedger.deliveredAngularMomentumKilogramMetersSquaredPerSecond) ||
        !isFiniteVector3(columns.bolideLedger.escapedAngularMomentumKilogramMetersSquaredPerSecond)) {
        return std::unexpected("PlanetColumns core reservoir or external ledger is invalid");
    }
    if (auto validCatalog = validateImpactCraterCatalogState(columns.impactCraters, count); !validCatalog) {
        return validCatalog;
    }
    const auto& atmosphere = columns.atmosphere;
    if (!std::isfinite(atmosphere.mantleWaterMassKilograms) || atmosphere.mantleWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.mantleCarbonDioxideMassKilograms) ||
        atmosphere.mantleCarbonDioxideMassKilograms < 0.0 || !std::isfinite(atmosphere.mantleNitrogenMassKilograms) ||
        atmosphere.mantleNitrogenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.crustCarbonateCarbonDioxideMassKilograms) ||
        atmosphere.crustCarbonateCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.condensedSurfaceWaterMassKilograms) ||
        atmosphere.condensedSurfaceWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericWaterVaporMassKilograms) ||
        atmosphere.atmosphericWaterVaporMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericCarbonDioxideMassKilograms) ||
        atmosphere.atmosphericCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericNitrogenMassKilograms) ||
        atmosphere.atmosphericNitrogenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.atmosphericSilicateVaporMassKilograms) ||
        atmosphere.atmosphericSilicateVaporMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.volatileAndAtmosphereInternalEnergyJoules) ||
        atmosphere.volatileAndAtmosphereInternalEnergyJoules < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedWaterMassKilograms) ||
        atmosphere.cumulativeEscapedWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedCarbonDioxideMassKilograms) ||
        atmosphere.cumulativeEscapedCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedNitrogenMassKilograms) ||
        atmosphere.cumulativeEscapedNitrogenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedSilicateVaporMassKilograms) ||
        atmosphere.cumulativeEscapedSilicateVaporMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeEscapedAtmosphericEnergyJoules) ||
        atmosphere.cumulativeEscapedAtmosphericEnergyJoules < 0.0 ||
        !std::isfinite(atmosphere.cumulativeBolideDeliveredWaterMassKilograms) ||
        atmosphere.cumulativeBolideDeliveredWaterMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms) ||
        atmosphere.cumulativeBolideDeliveredCarbonDioxideMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms) ||
        atmosphere.cumulativeBolideDeliveredNitrogenMassKilograms < 0.0 ||
        !std::isfinite(atmosphere.surfacePressurePascals) || atmosphere.surfacePressurePascals < 0.0 ||
        !std::isfinite(atmosphere.waterVaporPartialPressurePascals) ||
        atmosphere.waterVaporPartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.carbonDioxidePartialPressurePascals) ||
        atmosphere.carbonDioxidePartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.nitrogenPartialPressurePascals) || atmosphere.nitrogenPartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.silicateVaporPartialPressurePascals) ||
        atmosphere.silicateVaporPartialPressurePascals < 0.0 ||
        !std::isfinite(atmosphere.meanMolarMassKilogramsPerMole) || !(atmosphere.meanMolarMassKilogramsPerMole > 0.0) ||
        !std::isfinite(atmosphere.scaleHeightMeters) || !(atmosphere.scaleHeightMeters > 0.0) ||
        !std::isfinite(atmosphere.infraredOpticalDepth) || atmosphere.infraredOpticalDepth < 0.0 ||
        !std::isfinite(atmosphere.greenhouseBlanketingFactor) || !(atmosphere.greenhouseBlanketingFactor >= 1.0) ||
        !std::isfinite(atmosphere.effectiveBondAlbedo) || atmosphere.effectiveBondAlbedo < 0.0 ||
        atmosphere.effectiveBondAlbedo > 1.0 || !std::isfinite(atmosphere.meridionalHeatTransportFactor) ||
        atmosphere.meridionalHeatTransportFactor < 0.0 || atmosphere.meridionalHeatTransportFactor > 1.0 ||
        !std::isfinite(atmosphere.steamSaturationFraction) || atmosphere.steamSaturationFraction < 0.0 ||
        atmosphere.steamSaturationFraction > 1.0 || !std::isfinite(atmosphere.hazeOpticalFraction) ||
        atmosphere.hazeOpticalFraction < 0.0 || atmosphere.hazeOpticalFraction > 1.0 ||
        !std::isfinite(atmosphere.silicateCondensateFraction) || atmosphere.silicateCondensateFraction < 0.0 ||
        atmosphere.silicateCondensateFraction > 1.0 || !std::isfinite(atmosphere.minimumObservedMagmaOceanFraction) ||
        atmosphere.minimumObservedMagmaOceanFraction < 0.0 || atmosphere.minimumObservedMagmaOceanFraction > 1.0) {
        return std::unexpected("PlanetColumns atmospheric & volatile state is invalid");
    }

    // Enforce exact hydrostatic and Dalton partial-pressure agreement between authoritative gas masses and derived
    // pressures/mean molar mass so internally contradictory atmospheric states can never be published.
    const double totalGasMassKilograms = atmosphere.totalAtmosphericGasMassKilograms();
    if (!columns.parameters.enableAtmosphere) {
        if (totalGasMassKilograms > 0.0 || atmosphere.surfacePressurePascals > 0.0 ||
            atmosphere.waterVaporPartialPressurePascals > 0.0 || atmosphere.carbonDioxidePartialPressurePascals > 0.0 ||
            atmosphere.nitrogenPartialPressurePascals > 0.0 || atmosphere.silicateVaporPartialPressurePascals > 0.0) {
            return std::unexpected("Airless PlanetColumns carries non-zero atmospheric gas or pressure");
        }
    } else {
        const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
        const double planetRadius = std::max(columns.parameters.referenceRadiusMeters, 1.0);
        const double surfaceArea = 4.0 * std::numbers::pi * planetRadius * planetRadius;
        const double expectedSurfacePressure = totalGasMassKilograms * (gravity / surfaceArea);
        const double pressureTolerance = 1.0e-8 * std::max(expectedSurfacePressure, 1.0) + 1.0e-6;
        if (std::abs(atmosphere.surfacePressurePascals - expectedSurfacePressure) > pressureTolerance) {
            return std::unexpected("PlanetColumns surfacePressurePascals disagrees with hydrostatic gas mass");
        }
        if (!(totalGasMassKilograms > 0.0)) {
            if (atmosphere.waterVaporPartialPressurePascals > 1.0e-6 ||
                atmosphere.carbonDioxidePartialPressurePascals > 1.0e-6 ||
                atmosphere.nitrogenPartialPressurePascals > 1.0e-6 ||
                atmosphere.silicateVaporPartialPressurePascals > 1.0e-6) {
                return std::unexpected("Empty PlanetColumns atmosphere carries non-zero species partial pressure");
            }
        } else {
            const double waterMoles =
                atmosphere.atmosphericWaterVaporMassKilograms / columnAtmosphere::waterMolarMassKilogramsPerMole;
            const double carbonDioxideMoles = atmosphere.atmosphericCarbonDioxideMassKilograms /
                                              columnAtmosphere::carbonDioxideMolarMassKilogramsPerMole;
            const double nitrogenMoles =
                atmosphere.atmosphericNitrogenMassKilograms / columnAtmosphere::nitrogenMolarMassKilogramsPerMole;
            const double silicateMoles = atmosphere.atmosphericSilicateVaporMassKilograms /
                                         columnAtmosphere::silicateVaporMolarMassKilogramsPerMole;
            const double totalMoles = waterMoles + carbonDioxideMoles + nitrogenMoles + silicateMoles;
            const double expectedMeanMolarMass = totalMoles > 0.0
                                                     ? std::clamp(totalGasMassKilograms / totalMoles, 0.002, 0.10)
                                                     : columnAtmosphere::earthReferenceAirMolarMassKilogramsPerMole;
            if (std::abs(atmosphere.meanMolarMassKilogramsPerMole - expectedMeanMolarMass) >
                1.0e-8 * expectedMeanMolarMass + 1.0e-12) {
                return std::unexpected("PlanetColumns meanMolarMassKilogramsPerMole disagrees with gas mole fractions");
            }
            const double expectedWaterPressure =
                totalMoles > 0.0 ? ((waterMoles / totalMoles) * expectedSurfacePressure) : 0.0;
            const double expectedCarbonDioxidePressure =
                totalMoles > 0.0 ? ((carbonDioxideMoles / totalMoles) * expectedSurfacePressure) : 0.0;
            const double expectedNitrogenPressure =
                totalMoles > 0.0 ? ((nitrogenMoles / totalMoles) * expectedSurfacePressure) : 0.0;
            const double expectedSilicatePressure =
                totalMoles > 0.0 ? ((silicateMoles / totalMoles) * expectedSurfacePressure) : 0.0;
            if (std::abs(atmosphere.waterVaporPartialPressurePascals - expectedWaterPressure) > pressureTolerance ||
                std::abs(atmosphere.carbonDioxidePartialPressurePascals - expectedCarbonDioxidePressure) >
                    pressureTolerance ||
                std::abs(atmosphere.nitrogenPartialPressurePascals - expectedNitrogenPressure) > pressureTolerance ||
                std::abs(atmosphere.silicateVaporPartialPressurePascals - expectedSilicatePressure) >
                    pressureTolerance) {
                return std::unexpected("PlanetColumns species partial pressures disagree with Dalton mole fractions");
            }
        }
    }

    const auto& catalog = columns.impactCraters;
    const std::size_t columnChunkCount = computeDeterministicChunkCount(count, deterministicColumnChunkSize);
    std::vector<std::size_t> chunkFirstFailedColumn(columnChunkCount, count);
    dispatchDeterministicChunks(
        count, deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto& track = catalog.cellImpactHistoryTracks[index];
                bool invalidTrack = track.knotCount > crustalImpacts::maximumCellImpactHistoryKnotCount;
                for (std::uint8_t knot = 0U; !invalidTrack && knot < track.knotCount; ++knot) {
                    const auto& entry = track.knots[knot];
                    if (!std::isfinite(entry.fluencePerSquareKilometer) || entry.fluencePerSquareKilometer < 0.0F ||
                        !std::isfinite(entry.cumulativeBurialDepthMeters) || entry.cumulativeBurialDepthMeters < 0.0F ||
                        !std::isfinite(entry.cumulativeDegradationOpticalDepth) ||
                        entry.cumulativeDegradationOpticalDepth < 0.0F) {
                        invalidTrack = true;
                        break;
                    }
                    if (knot > 0U) {
                        const auto& prior = track.knots[knot - 1U];
                        if (entry.fluencePerSquareKilometer < prior.fluencePerSquareKilometer ||
                            entry.cumulativeBurialDepthMeters < prior.cumulativeBurialDepthMeters ||
                            entry.cumulativeDegradationOpticalDepth < prior.cumulativeDegradationOpticalDepth) {
                            invalidTrack = true;
                            break;
                        }
                    }
                }
                const float burialFluenceFloor = catalog.cellImpactBurialFluenceFloor[index];
                const float burialFluenceCeiling = catalog.cellImpactBurialFluenceCeiling[index];
                const bool invalidBurialFluenceBounds =
                    !std::isfinite(burialFluenceFloor) || burialFluenceFloor < 0.0F ||
                    !std::isfinite(burialFluenceCeiling) || burialFluenceCeiling < 0.0F ||
                    burialFluenceFloor > burialFluenceCeiling;
                const double materialOriginLengthSquared = static_cast<double>(catalog.cellMaterialOriginX[index]) *
                                                               static_cast<double>(catalog.cellMaterialOriginX[index]) +
                                                           static_cast<double>(catalog.cellMaterialOriginY[index]) *
                                                               static_cast<double>(catalog.cellMaterialOriginY[index]) +
                                                           static_cast<double>(catalog.cellMaterialOriginZ[index]) *
                                                               static_cast<double>(catalog.cellMaterialOriginZ[index]);
                const bool invalidMaterialOrigin =
                    !std::isfinite(catalog.cellMaterialOriginX[index]) ||
                    !std::isfinite(catalog.cellMaterialOriginY[index]) ||
                    !std::isfinite(catalog.cellMaterialOriginZ[index]) ||
                    !(materialOriginLengthSquared >= 0.98 && materialOriginLengthSquared <= 1.02);
                if (invalidTrack || invalidBurialFluenceBounds || invalidMaterialOrigin ||
                    !std::isfinite(columns.mantleMassKilograms[index]) || !(columns.mantleMassKilograms[index] > 0.0) ||
                    !std::isfinite(columns.basaltMassKilograms[index]) || columns.basaltMassKilograms[index] < 0.0 ||
                    !std::isfinite(columns.felsicMassKilograms[index]) || columns.felsicMassKilograms[index] < 0.0 ||
                    !std::isfinite(columns.surfaceIronMassKilograms[index]) ||
                    columns.surfaceIronMassKilograms[index] < 0.0 ||
                    !std::isfinite(columns.waterMassKilograms[index]) || columns.waterMassKilograms[index] < 0.0 ||
                    !std::isfinite(columns.mantleTemperatureKelvin[index]) ||
                    !(columns.mantleTemperatureKelvin[index] > 0.0) ||
                    !std::isfinite(columns.crustTemperatureKelvin[index]) ||
                    !(columns.crustTemperatureKelvin[index] > 0.0) ||
                    !std::isfinite(columns.surfaceTemperatureKelvin[index]) ||
                    !(columns.surfaceTemperatureKelvin[index] > 0.0) ||
                    !std::isfinite(columns.mantleInternalEnergyJoules[index]) ||
                    !std::isfinite(columns.crustInternalEnergyJoules[index]) ||
                    !std::isfinite(columns.surfaceHeatFluxWattsPerSquareMeter[index]) ||
                    !std::isfinite(columns.basalHeatFluxWattsPerSquareMeter[index]) ||
                    !std::isfinite(columns.lithosphereThicknessMeters[index]) ||
                    !(columns.lithosphereThicknessMeters[index] > 0.0) ||
                    !std::isfinite(columns.elevationMeters[index]) ||
                    !std::isfinite(columns.cratonicKeelThicknessMeters[index]) ||
                    columns.cratonicKeelThicknessMeters[index] < 0.0 ||
                    !std::isfinite(columns.crustAgeSeconds[index]) || columns.crustAgeSeconds[index] < 0.0 ||
                    !std::isfinite(columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[index]) ||
                    columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[index] < 0.0 ||
                    !std::isfinite(columns.flexuralDeflectionMeters[index]) ||
                    !std::isfinite(columns.brittleDamage[index]) || columns.brittleDamage[index] < 0.0 ||
                    columns.brittleDamage[index] > maximumBrittleDamageValue ||
                    !std::isfinite(columns.lithosphereFabric[index]) || columns.lithosphereFabric[index] < -1.0 ||
                    columns.lithosphereFabric[index] > 1.0 ||
                    !std::isfinite(columns.slabPullLoadKilogramsPerSquareMeter[index]) ||
                    columns.slabPullLoadKilogramsPerSquareMeter[index] < 0.0 ||
                    !std::isfinite(columns.slabPullForceNewtonsPerMeter[index]) ||
                    columns.slabPullForceNewtonsPerMeter[index] < 0.0 ||
                    !std::isfinite(columns.plateVelocityEastMetersPerSecond[index]) ||
                    !std::isfinite(columns.plateVelocityNorthMetersPerSecond[index]) ||
                    !std::isfinite(columns.mantleVelocityEastMetersPerSecond[index]) ||
                    !std::isfinite(columns.mantleVelocityNorthMetersPerSecond[index]) ||
                    !std::isfinite(columns.surfaceLiquidFraction[index]) ||
                    columns.surfaceLiquidFraction[index] < 0.0 || columns.surfaceLiquidFraction[index] > 1.0 ||
                    !std::isfinite(catalog.cellImpactFluencePerSquareKilometer[index]) ||
                    catalog.cellImpactFluencePerSquareKilometer[index] < 0.0F ||
                    !std::isfinite(catalog.cellImpactBurialDepthMeters[index]) ||
                    catalog.cellImpactBurialDepthMeters[index] < 0.0F ||
                    !std::isfinite(catalog.cellImpactDegradation[index]) ||
                    catalog.cellImpactDegradation[index] < 0.0F || catalog.cellImpactDegradation[index] > 1.0F ||
                    !std::isfinite(catalog.cellBakedImpactReliefMeters[index]) ||
                    !std::isfinite(catalog.cellMaterialOriginX[index]) ||
                    !std::isfinite(catalog.cellMaterialOriginY[index]) ||
                    !std::isfinite(catalog.cellMaterialOriginZ[index])) {
                    chunkFirstFailedColumn[chunkIndex] = index;
                    return;
                }
            }
        });
    for (const std::size_t failedIndex : chunkFirstFailedColumn) {
        if (failedIndex < count) {
            return std::unexpected(std::format("PlanetColumns validation failed at column {}", failedIndex));
        }
    }
    const std::size_t edgeChunkCount = computeDeterministicChunkCount(edges, deterministicEdgeChunkSize);
    std::vector<std::size_t> chunkFirstFailedEdge(edgeChunkCount, edges);
    dispatchDeterministicChunks(edges, deterministicEdgeChunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                                    for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                                        if (!std::isfinite(columns.edgeDamage[edgeIndex]) ||
                                            columns.edgeDamage[edgeIndex] < 0.0 ||
                                            columns.edgeDamage[edgeIndex] > maximumBrittleDamageValue) {
                                            chunkFirstFailedEdge[chunkIndex] = edgeIndex;
                                            return;
                                        }
                                    }
                                });
    for (const std::size_t failedEdge : chunkFirstFailedEdge) {
        if (failedEdge < edges) {
            return std::unexpected(std::format("PlanetColumns validation failed at edge {}", failedEdge));
        }
    }
    return {};
}

std::expected<void, std::string> verifyPlanetColumnStepFromBalance(const PlanetColumnBalance& beforeBalance,
                                                                   const PlanetColumns& after,
                                                                   core::WorkQueue* workQueue,
                                                                   PlanetColumnBalance* outAfterBalance) {
    if (auto valid = validatePlanetColumnsState(after, workQueue); !valid) {
        return valid;
    }
    const auto afterBalance = computePlanetColumnBalance(after, workQueue);

    // Verify conserved constituent families individually (metallic iron = core + surfaceIron, core subset,
    // total silicates = mantle + basalt + felsic, water) plus total mass, accounting for external bolide accretion.
    const auto& beforeBolide = beforeBalance.bolideLedger;
    const auto& afterBolide = afterBalance.bolideLedger;
    const double incomingMassDelta = afterBolide.incomingMassKilograms - beforeBolide.incomingMassKilograms;
    const double expectedCoreAccretion = afterBolide.coreAccretedMassKilograms - beforeBolide.coreAccretedMassKilograms;
    const double expectedIronAccretion = afterBolide.ironAccretedMassKilograms - beforeBolide.ironAccretedMassKilograms;
    const double expectedSilicateAccretion =
        afterBolide.silicateAccretedMassKilograms - beforeBolide.silicateAccretedMassKilograms;
    const double expectedVolatileAccretion =
        afterBolide.volatileAccretedMassKilograms - beforeBolide.volatileAccretedMassKilograms;
    const double escapedMassDelta = afterBolide.escapedMassKilograms - beforeBolide.escapedMassKilograms;
    const double atmosphericEscapeMassDelta =
        afterBolide.atmosphericEscapeMassKilograms - beforeBolide.atmosphericEscapeMassKilograms;
    const double escapedMomentumBoundDelta = afterBolide.escapedLinearMomentumBoundKilogramMetersPerSecond -
                                             beforeBolide.escapedLinearMomentumBoundKilogramMetersPerSecond;
    if (incomingMassDelta < -1.0 || expectedCoreAccretion < -1.0 || expectedIronAccretion < -1.0 ||
        expectedSilicateAccretion < -1.0 || expectedVolatileAccretion < -1.0 || escapedMassDelta < -1.0 ||
        atmosphericEscapeMassDelta < -1.0 || escapedMomentumBoundDelta < -1.0) {
        return std::unexpected("Cumulative bolide mass or momentum-bound ledger decreased across a step");
    }

    // Verify complete incoming projectile mass closure (incoming == accretedIron + accretedSilicate + accretedVolatile
    // + escaped) both cumulatively and across this step so clearing escaped mass is immediately rejected.
    const double cumulativeAccountedBolideMass =
        afterBolide.ironAccretedMassKilograms + afterBolide.silicateAccretedMassKilograms +
        afterBolide.volatileAccretedMassKilograms + afterBolide.escapedMassKilograms;
    const double cumulativeBolideMassScale =
        std::max({afterBolide.incomingMassKilograms, cumulativeAccountedBolideMass, 1.0});
    const double cumulativeBolideMassResidual =
        std::abs(afterBolide.incomingMassKilograms - cumulativeAccountedBolideMass);
    const double stepAccountedBolideMass =
        expectedIronAccretion + expectedSilicateAccretion + expectedVolatileAccretion + escapedMassDelta;
    const double stepBolideMassResidual = std::abs(incomingMassDelta - stepAccountedBolideMass);
    const double stepBolideMassTolerance =
        massConservationRelativeTolerance * std::max({incomingMassDelta, stepAccountedBolideMass, 1.0}) +
        1.0e-13 * cumulativeBolideMassScale;
    if (cumulativeBolideMassResidual > massConservationRelativeTolerance * cumulativeBolideMassScale ||
        stepBolideMassResidual > stepBolideMassTolerance) {
        return std::unexpected(std::format(
            "Bolide projectile mass partition violated: step residual {:.6e} kg, cumulative residual {:.6e} kg",
            stepBolideMassResidual, cumulativeBolideMassResidual));
    }

    // Verify complete linear and angular momentum closure (incoming == delivered + escaped) and Cauchy-Schwarz
    // escaping ejecta impulse bound |p_escaped| <= sum(sqrt(2 * m_escaped * E_escaped)) cumulatively and per step.
    const auto cumulativeLinearClosure =
        core::subtractVectors(afterBolide.incomingLinearMomentumKilogramMetersPerSecond,
                              core::addVectors(afterBolide.deliveredLinearMomentumKilogramMetersPerSecond,
                                               afterBolide.escapedLinearMomentumKilogramMetersPerSecond));
    const double cumulativeLinearScale =
        std::max({core::computeVectorLength(afterBolide.incomingLinearMomentumKilogramMetersPerSecond),
                  core::computeVectorLength(afterBolide.deliveredLinearMomentumKilogramMetersPerSecond),
                  core::computeVectorLength(afterBolide.escapedLinearMomentumKilogramMetersPerSecond), 1.0});
    const auto stepIncomingLinear = core::subtractVectors(afterBolide.incomingLinearMomentumKilogramMetersPerSecond,
                                                          beforeBolide.incomingLinearMomentumKilogramMetersPerSecond);
    const auto stepDeliveredLinear = core::subtractVectors(afterBolide.deliveredLinearMomentumKilogramMetersPerSecond,
                                                           beforeBolide.deliveredLinearMomentumKilogramMetersPerSecond);
    const auto stepEscapedLinear = core::subtractVectors(afterBolide.escapedLinearMomentumKilogramMetersPerSecond,
                                                         beforeBolide.escapedLinearMomentumKilogramMetersPerSecond);
    const auto stepLinearClosure =
        core::subtractVectors(stepIncomingLinear, core::addVectors(stepDeliveredLinear, stepEscapedLinear));
    const double stepLinearScale =
        std::max({core::computeVectorLength(stepIncomingLinear), core::computeVectorLength(stepDeliveredLinear),
                  core::computeVectorLength(stepEscapedLinear), 1.0});
    const double cumulativeLinearResidual = core::computeVectorLength(cumulativeLinearClosure);
    const double stepLinearResidual = core::computeVectorLength(stepLinearClosure);
    const double stepLinearTolerance =
        energyConservationRelativeTolerance * stepLinearScale + 1.0e-12 * cumulativeLinearScale;
    const double stepEscapedLinearMagnitude = core::computeVectorLength(stepEscapedLinear);
    const double cumulativeEscapedLinearMagnitude =
        core::computeVectorLength(afterBolide.escapedLinearMomentumKilogramMetersPerSecond);
    const double bolideEscapedEnergyForMomentum =
        std::max(0.0, (afterBolide.escapedEnergyJoules - beforeBolide.escapedEnergyJoules) +
                          (afterBolide.atmosphericEscapeKineticEnergyJoules -
                           beforeBolide.atmosphericEscapeKineticEnergyJoules));
    const double cumulativeTotalEscapedMassForMomentum =
        afterBolide.escapedMassKilograms + afterBolide.atmosphericEscapeMassKilograms;
    const double cumulativeTotalEscapedEnergyForMomentum =
        afterBolide.escapedEnergyJoules + afterBolide.atmosphericEscapeKineticEnergyJoules;
    const double independentCumulativeEscapedMomentumLimit =
        std::sqrt(std::max(0.0, 2.0 * cumulativeTotalEscapedMassForMomentum * cumulativeTotalEscapedEnergyForMomentum));
    const double independentStepEscapedMomentumLimit = std::sqrt(std::max(
        0.0, 2.0 * std::max(0.0, escapedMassDelta + atmosphericEscapeMassDelta) * bolideEscapedEnergyForMomentum));
    const double effectiveCumulativeEscapedLimit = std::min(
        afterBolide.escapedLinearMomentumBoundKilogramMetersPerSecond, independentCumulativeEscapedMomentumLimit);
    const double effectiveStepEscapedLimit =
        std::min(std::max(0.0, escapedMomentumBoundDelta), independentStepEscapedMomentumLimit);
    const double cumulativeEscapedAllowance =
        independentCumulativeEscapedMomentumLimit > 0.0 ? (1.0e-12 * cumulativeLinearScale) : 0.0;
    const double beforeEscapedLinearScale =
        std::max(core::computeVectorLength(beforeBolide.escapedLinearMomentumKilogramMetersPerSecond),
                 beforeBolide.escapedLinearMomentumBoundKilogramMetersPerSecond);
    const double stepEscapedAllowance =
        independentStepEscapedMomentumLimit > 0.0 ? (1.0e-12 * beforeEscapedLinearScale) : 0.0;
    if (cumulativeLinearResidual > energyConservationRelativeTolerance * cumulativeLinearScale ||
        stepLinearResidual > stepLinearTolerance ||
        afterBolide.escapedLinearMomentumBoundKilogramMetersPerSecond >
            independentCumulativeEscapedMomentumLimit * (1.0 + 1.0e-10) + cumulativeEscapedAllowance ||
        escapedMomentumBoundDelta > independentStepEscapedMomentumLimit * (1.0 + 1.0e-10) + stepEscapedAllowance ||
        cumulativeEscapedLinearMagnitude >
            effectiveCumulativeEscapedLimit * (1.0 + 1.0e-10) + cumulativeEscapedAllowance ||
        stepEscapedLinearMagnitude > effectiveStepEscapedLimit * (1.0 + 1.0e-10) + stepEscapedAllowance) {
        return std::unexpected(std::format(
            "Bolide linear momentum conservation violated: step residual {:.6e}, cumulative residual {:.6e} kg*m/s",
            stepLinearResidual, cumulativeLinearResidual));
    }

    const auto cumulativeAngularClosure =
        core::subtractVectors(afterBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                              core::addVectors(afterBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                                               afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond));
    const double cumulativeAngularScale =
        std::max({core::computeVectorLength(afterBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond),
                  core::computeVectorLength(afterBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond),
                  core::computeVectorLength(afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond), 1.0});
    const auto stepIncomingAngular =
        core::subtractVectors(afterBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond,
                              beforeBolide.incomingAngularMomentumKilogramMetersSquaredPerSecond);
    const auto stepDeliveredAngular =
        core::subtractVectors(afterBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond,
                              beforeBolide.deliveredAngularMomentumKilogramMetersSquaredPerSecond);
    const auto stepEscapedAngular =
        core::subtractVectors(afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond,
                              beforeBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond);
    const auto stepAngularClosure =
        core::subtractVectors(stepIncomingAngular, core::addVectors(stepDeliveredAngular, stepEscapedAngular));
    const double stepAngularScale =
        std::max({core::computeVectorLength(stepIncomingAngular), core::computeVectorLength(stepDeliveredAngular),
                  core::computeVectorLength(stepEscapedAngular), 1.0});
    const double cumulativeAngularResidual = core::computeVectorLength(cumulativeAngularClosure);
    const double stepAngularResidual = core::computeVectorLength(stepAngularClosure);
    const double stepAngularTolerance =
        energyConservationRelativeTolerance * stepAngularScale + 1.0e-12 * cumulativeAngularScale;
    const double planetRadiusMeters = std::max(after.parameters.referenceRadiusMeters, 1.0);
    const double cumulativeEscapedAngularMagnitude =
        core::computeVectorLength(afterBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond);
    const double stepEscapedAngularMagnitude = core::computeVectorLength(stepEscapedAngular);
    const double independentCumulativeEscapedAngularLimit =
        planetRadiusMeters * independentCumulativeEscapedMomentumLimit;
    const double independentStepEscapedAngularLimit = planetRadiusMeters * independentStepEscapedMomentumLimit;
    const double cumulativeEscapedAngularAllowance =
        independentCumulativeEscapedAngularLimit > 0.0 ? (1.0e-12 * cumulativeAngularScale) : 0.0;
    const double beforeEscapedAngularScale =
        core::computeVectorLength(beforeBolide.escapedAngularMomentumKilogramMetersSquaredPerSecond);
    const double stepEscapedAngularAllowance =
        independentStepEscapedAngularLimit > 0.0 ? (1.0e-12 * beforeEscapedAngularScale) : 0.0;
    if (cumulativeAngularResidual > energyConservationRelativeTolerance * cumulativeAngularScale ||
        stepAngularResidual > stepAngularTolerance ||
        cumulativeEscapedAngularMagnitude >
            independentCumulativeEscapedAngularLimit * (1.0 + 1.0e-10) + cumulativeEscapedAngularAllowance ||
        stepEscapedAngularMagnitude >
            independentStepEscapedAngularLimit * (1.0 + 1.0e-10) + stepEscapedAngularAllowance) {
        return std::unexpected(std::format(
            "Bolide angular momentum conservation violated: step residual {:.6e}, cumulative residual {:.6e} kg*m^2/s",
            stepAngularResidual, cumulativeAngularResidual));
    }

    const double escapedWaterDelta =
        afterBalance.cumulativeEscapedWaterMassKilograms - beforeBalance.cumulativeEscapedWaterMassKilograms;
    const double escapedCarbonDioxideDelta = afterBalance.cumulativeEscapedCarbonDioxideMassKilograms -
                                             beforeBalance.cumulativeEscapedCarbonDioxideMassKilograms;
    const double escapedNitrogenDelta =
        afterBalance.cumulativeEscapedNitrogenMassKilograms - beforeBalance.cumulativeEscapedNitrogenMassKilograms;
    const double escapedSilicateVaporDelta = afterBalance.cumulativeEscapedSilicateVaporMassKilograms -
                                             beforeBalance.cumulativeEscapedSilicateVaporMassKilograms;
    const double bolideWaterDelta = afterBalance.cumulativeBolideDeliveredWaterMassKilograms -
                                    beforeBalance.cumulativeBolideDeliveredWaterMassKilograms;
    const double bolideCarbonDioxideDelta = afterBalance.cumulativeBolideDeliveredCarbonDioxideMassKilograms -
                                            beforeBalance.cumulativeBolideDeliveredCarbonDioxideMassKilograms;
    const double bolideNitrogenDelta = afterBalance.cumulativeBolideDeliveredNitrogenMassKilograms -
                                       beforeBalance.cumulativeBolideDeliveredNitrogenMassKilograms;
    if (escapedWaterDelta < -1.0 || escapedCarbonDioxideDelta < -1.0 || escapedNitrogenDelta < -1.0 ||
        escapedSilicateVaporDelta < -1.0 || bolideWaterDelta < -1.0 || bolideCarbonDioxideDelta < -1.0 ||
        bolideNitrogenDelta < -1.0) {
        return std::unexpected("Cumulative atmospheric escape or volatile delivery ledger decreased across a step");
    }
    const double cumulativeBolideVolatileSpeciesSum = afterBalance.cumulativeBolideDeliveredWaterMassKilograms +
                                                      afterBalance.cumulativeBolideDeliveredCarbonDioxideMassKilograms +
                                                      afterBalance.cumulativeBolideDeliveredNitrogenMassKilograms;
    const double cumulativeBolideVolatileScale =
        std::max({afterBolide.volatileAccretedMassKilograms, cumulativeBolideVolatileSpeciesSum, 1.0});
    const double stepBolideVolatileSpeciesSum = bolideWaterDelta + bolideCarbonDioxideDelta + bolideNitrogenDelta;
    const double stepBolideVolatileTolerance =
        massConservationRelativeTolerance * std::max({expectedVolatileAccretion, stepBolideVolatileSpeciesSum, 1.0}) +
        1.0e-13 * cumulativeBolideVolatileScale;
    if (std::abs(cumulativeBolideVolatileSpeciesSum - afterBolide.volatileAccretedMassKilograms) >
            massConservationRelativeTolerance * cumulativeBolideVolatileScale ||
        std::abs(stepBolideVolatileSpeciesSum - expectedVolatileAccretion) > stepBolideVolatileTolerance) {
        return std::unexpected("Bolide volatile accretion ledger does not match per-species volatile delivery sum");
    }

    const double beforeIron = beforeBalance.coreMassKilograms + beforeBalance.surfaceIronMassKilograms;
    const double afterIron = afterBalance.coreMassKilograms + afterBalance.surfaceIronMassKilograms;
    const double coreDrift =
        std::abs((afterBalance.coreMassKilograms - beforeBalance.coreMassKilograms) - expectedCoreAccretion);
    const double ironDrift = std::abs((afterIron - beforeIron) - expectedIronAccretion);
    const double beforeSilicate = beforeBalance.mantleMassKilograms + beforeBalance.basaltMassKilograms +
                                  beforeBalance.felsicMassKilograms +
                                  beforeBalance.atmosphericSilicateVaporMassKilograms;
    const double afterSilicate = afterBalance.mantleMassKilograms + afterBalance.basaltMassKilograms +
                                 afterBalance.felsicMassKilograms + afterBalance.atmosphericSilicateVaporMassKilograms;
    const double silicateDrift =
        std::abs((afterSilicate - beforeSilicate) + escapedSilicateVaporDelta - expectedSilicateAccretion);
    const double waterDrift =
        std::abs((afterBalance.totalConservedWaterMassKilograms - beforeBalance.totalConservedWaterMassKilograms) +
                 escapedWaterDelta - bolideWaterDelta);
    const double carbonDioxideDrift = std::abs((afterBalance.totalConservedCarbonDioxideMassKilograms -
                                                beforeBalance.totalConservedCarbonDioxideMassKilograms) +
                                               escapedCarbonDioxideDelta - bolideCarbonDioxideDelta);
    const double nitrogenDrift = std::abs(
        (afterBalance.totalConservedNitrogenMassKilograms - beforeBalance.totalConservedNitrogenMassKilograms) +
        escapedNitrogenDelta - bolideNitrogenDelta);
    const double totalAtmosphericEscapedMassDelta =
        escapedWaterDelta + escapedCarbonDioxideDelta + escapedNitrogenDelta + escapedSilicateVaporDelta;
    const double massDriftKilograms = std::abs(
        (afterBalance.totalMassKilograms - beforeBalance.totalMassKilograms) + totalAtmosphericEscapedMassDelta -
        (expectedIronAccretion + expectedSilicateAccretion + expectedVolatileAccretion));
    const double massScaleKilograms = std::max(beforeBalance.totalMassKilograms, 1.0);
    if (coreDrift > massConservationRelativeTolerance * std::max(beforeBalance.coreMassKilograms, 1.0) ||
        ironDrift > massConservationRelativeTolerance * std::max(beforeIron, 1.0) ||
        silicateDrift > massConservationRelativeTolerance * std::max(beforeSilicate, 1.0) ||
        waterDrift > massConservationRelativeTolerance *
                         std::max({beforeBalance.totalConservedWaterMassKilograms, bolideWaterDelta, 1.0}) ||
        carbonDioxideDrift >
            massConservationRelativeTolerance *
                std::max({beforeBalance.totalConservedCarbonDioxideMassKilograms, bolideCarbonDioxideDelta, 1.0}) ||
        nitrogenDrift > massConservationRelativeTolerance *
                            std::max({beforeBalance.totalConservedNitrogenMassKilograms, bolideNitrogenDelta, 1.0}) ||
        massDriftKilograms > massConservationRelativeTolerance * massScaleKilograms) {
        return std::unexpected(std::format(
            "Constituent mass conservation violated: core={:.3e} iron={:.3e} silicate={:.3e} water={:.3e} co2={:.3e} "
            "n2={:.3e} total={:.3e} kg",
            coreDrift, ironDrift, silicateDrift, waterDrift, carbonDioxideDrift, nitrogenDrift, massDriftKilograms));
    }

    const double radiogenicInput =
        (afterBalance.cumulativeRadiogenicHeatJoules - beforeBalance.cumulativeRadiogenicHeatJoules) +
        (afterBalance.cumulativeRadiogenicHeatCompensationJoules -
         beforeBalance.cumulativeRadiogenicHeatCompensationJoules);
    const double solarInput =
        (afterBalance.cumulativeSolarInputEnergyJoules - beforeBalance.cumulativeSolarInputEnergyJoules) +
        (afterBalance.cumulativeSolarInputEnergyCompensationJoules -
         beforeBalance.cumulativeSolarInputEnergyCompensationJoules);
    const double bolideIncomingEnthalpy = afterBolide.incomingEnthalpyJoules - beforeBolide.incomingEnthalpyJoules;
    const double bolideShockThermal = afterBolide.shockThermalEnergyJoules - beforeBolide.shockThermalEnergyJoules;
    const double bolideSeismic = afterBolide.seismicEnergyJoules - beforeBolide.seismicEnergyJoules;
    const double bolideEjectaWork = afterBolide.ejectaWorkEnergyJoules - beforeBolide.ejectaWorkEnergyJoules;
    const double bolideEscapedEnergy = afterBolide.escapedEnergyJoules - beforeBolide.escapedEnergyJoules;
    const double bolideAtmosphericEscapeKineticEnergy =
        afterBolide.atmosphericEscapeKineticEnergyJoules - beforeBolide.atmosphericEscapeKineticEnergyJoules;
    const double bolideDeliveredKineticEnergy =
        afterBolide.deliveredKineticEnergyJoules - beforeBolide.deliveredKineticEnergyJoules;
    const double radiatedOutput =
        (afterBalance.cumulativeRadiatedEnergyJoules - beforeBalance.cumulativeRadiatedEnergyJoules) +
        (afterBalance.cumulativeRadiatedEnergyCompensationJoules -
         beforeBalance.cumulativeRadiatedEnergyCompensationJoules);
    const double escapedAtmosphericEnergy =
        afterBalance.cumulativeEscapedAtmosphericEnergyJoules - beforeBalance.cumulativeEscapedAtmosphericEnergyJoules;
    if (radiogenicInput < -1.0 || solarInput < -1.0 || bolideIncomingEnthalpy < -1.0 || bolideShockThermal < -1.0 ||
        bolideSeismic < -1.0 || bolideEjectaWork < -1.0 || bolideEscapedEnergy < -1.0 ||
        bolideAtmosphericEscapeKineticEnergy < -1.0 || bolideDeliveredKineticEnergy < -1.0 || radiatedOutput < -1.0 ||
        escapedAtmosphericEnergy < -1.0) {
        return std::unexpected("Cumulative planetary energy ledger decreased across a step");
    }

    // Reconcile impact-driven atmospheric escape mass against both constituent escape ledgers (must not exceed total
    // escaped atmospheric gas) and gravitational mechanical escape work (E_atm == m_atm * g * R_p).
    const double cumulativeEscapedGasConstituents =
        afterBalance.cumulativeEscapedWaterMassKilograms + afterBalance.cumulativeEscapedCarbonDioxideMassKilograms +
        afterBalance.cumulativeEscapedNitrogenMassKilograms + afterBalance.cumulativeEscapedSilicateVaporMassKilograms;
    const double stepEscapedGasConstituents =
        escapedWaterDelta + escapedCarbonDioxideDelta + escapedNitrogenDelta + escapedSilicateVaporDelta;
    if (afterBolide.atmosphericEscapeMassKilograms >
            cumulativeEscapedGasConstituents * (1.0 + massConservationRelativeTolerance) + 1.0e-6 ||
        atmosphericEscapeMassDelta > stepEscapedGasConstituents * (1.0 + massConservationRelativeTolerance) +
                                         1.0e-12 * std::max(cumulativeEscapedGasConstituents, 1.0)) {
        return std::unexpected("Bolide impact atmospheric escape mass exceeds escaped gas constituent ledgers");
    }
    const double specificEscapeEnergyJoulesPerKilogram =
        std::clamp(after.parameters.surfaceGravityMetersPerSecondSquared, 0.1, 100.0) * planetRadiusMeters;
    const double expectedCumulativeAtmosphericEscapeWork =
        afterBolide.atmosphericEscapeMassKilograms * specificEscapeEnergyJoulesPerKilogram;
    const double expectedStepAtmosphericEscapeWork = atmosphericEscapeMassDelta * specificEscapeEnergyJoulesPerKilogram;
    const double cumulativeAtmosphericEscapeWorkScale =
        std::max({afterBolide.atmosphericEscapeKineticEnergyJoules, expectedCumulativeAtmosphericEscapeWork, 1.0});
    const double stepAtmosphericEscapeWorkScale =
        std::max({bolideAtmosphericEscapeKineticEnergy, expectedStepAtmosphericEscapeWork, 1.0});
    if (std::abs(afterBolide.atmosphericEscapeKineticEnergyJoules - expectedCumulativeAtmosphericEscapeWork) >
            energyConservationRelativeTolerance * cumulativeAtmosphericEscapeWorkScale + 1.0 ||
        std::abs(bolideAtmosphericEscapeKineticEnergy - expectedStepAtmosphericEscapeWork) >
            energyConservationRelativeTolerance * stepAtmosphericEscapeWorkScale +
                1.0e-12 * cumulativeAtmosphericEscapeWorkScale + 1.0) {
        return std::unexpected("Bolide impact atmospheric escape mass disagrees with mechanical escape work ledger");
    }

    // Verify 100% bolide kinetic-energy partition closure on both the cumulative ledger (free of subtraction noise)
    // and the step increment (accounting for IEEE-754 ULP cancellation when step KE << cumulative Hadean KE).
    const double cumulativePartitionedBolideKineticEnergy =
        afterBolide.shockThermalEnergyJoules + afterBolide.seismicEnergyJoules + afterBolide.ejectaWorkEnergyJoules +
        afterBolide.escapedEnergyJoules + afterBolide.atmosphericEscapeKineticEnergyJoules;
    const double cumulativeBolideKineticResidual =
        std::abs(afterBolide.deliveredKineticEnergyJoules - cumulativePartitionedBolideKineticEnergy);
    const double cumulativeBolideKineticScale =
        std::max({afterBolide.deliveredKineticEnergyJoules, cumulativePartitionedBolideKineticEnergy, 1.0});
    const double partitionedBolideKineticEnergy = bolideShockThermal + bolideSeismic + bolideEjectaWork +
                                                  bolideEscapedEnergy + bolideAtmosphericEscapeKineticEnergy;
    const double bolideKineticResidual = std::abs(bolideDeliveredKineticEnergy - partitionedBolideKineticEnergy);
    const double bolideKineticTolerance =
        energyConservationRelativeTolerance *
            std::max({bolideDeliveredKineticEnergy, partitionedBolideKineticEnergy, 1.0}) +
        1.0e-13 * cumulativeBolideKineticScale;
    if (cumulativeBolideKineticResidual > energyConservationRelativeTolerance * cumulativeBolideKineticScale ||
        bolideKineticResidual > bolideKineticTolerance) {
        return std::unexpected(std::format(
            "Bolide kinetic-energy partition violated: step residual {:.6e} J (tol {:.6e} J), cumulative residual "
            "{:.6e} J",
            bolideKineticResidual, bolideKineticTolerance, cumulativeBolideKineticResidual));
    }

    const double internalEnergyChange =
        afterBalance.totalInternalEnergyJoules - beforeBalance.totalInternalEnergyJoules;
    const double expectedInternalEnergyChange = radiogenicInput + solarInput + bolideIncomingEnthalpy +
                                                bolideShockThermal - radiatedOutput - escapedAtmosphericEnergy;
    const double energyResidualJoules = std::abs(internalEnergyChange - expectedInternalEnergyChange);
    const double energyScaleJoules =
        std::max({std::abs(beforeBalance.totalInternalEnergyJoules), std::abs(afterBalance.totalInternalEnergyJoules),
                  std::abs(radiogenicInput) + std::abs(solarInput) + std::abs(bolideIncomingEnthalpy) +
                      std::abs(bolideShockThermal) + std::abs(radiatedOutput) + std::abs(escapedAtmosphericEnergy),
                  1.0});
    if (energyResidualJoules > energyConservationRelativeTolerance * energyScaleJoules) {
        return std::unexpected(std::format("Energy conservation violated: residual {:.6e} J (scale {:.6e} J)",
                                           energyResidualJoules, energyScaleJoules));
    }
    if (outAfterBalance != nullptr) {
        *outAfterBalance = afterBalance;
    }
    return {};
}

std::expected<void, std::string> verifyPlanetColumnStep(const PlanetColumns& before, const PlanetColumns& after,
                                                        core::WorkQueue* workQueue,
                                                        PlanetColumnBalance* outAfterBalance) {
    if (before.grid != after.grid || before.columnCount() != after.columnCount()) {
        return std::unexpected("PlanetColumns carrier grid changed across a committed step");
    }
    const auto beforeBalance = computePlanetColumnBalance(before, workQueue);
    return verifyPlanetColumnStepFromBalance(beforeBalance, after, workQueue, outAfterBalance);
}

} // namespace derivean::simulation::planetColumns
