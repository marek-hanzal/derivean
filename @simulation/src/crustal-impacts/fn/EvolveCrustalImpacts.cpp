// Cohesive crustal impact evolution orchestrator (~810 lines): coordinates material-bound advection, smooth
// solid-crust competence and remelt generation transitions, monotonic arrival-fluence cohort history (K1),
// dt-independent resurfacing survival, impact overprinting, absolute-time physical bolide impacts, and global baking.
#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/AdvectImpactCatalogState.hpp"
#include "crustal-impacts/fn/BakeImpactCraterOnGrid.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/EmitBolideSurfaceFeedback.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "crustal-impacts/fn/UpdateSurvivingMacroCraters.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "rheology/constant/RheologyConstants.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace derivean::simulation::crustalImpacts {
namespace {

constexpr std::uint64_t fallbackNonZeroBombardmentSeed = 0x517CC1B727220A95ULL;

void ensureCatalogArraysSized(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                              ImpactCraterCatalog& catalog) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (catalog.cellImpactFluencePerSquareKilometer.size() != cellCount) {
        catalog.cellImpactFluencePerSquareKilometer.assign(cellCount, 0.0F);
    }
    if (catalog.cellImpactBurialDepthMeters.size() != cellCount) {
        catalog.cellImpactBurialDepthMeters.assign(cellCount, 0.0F);
    }
    if (catalog.cellImpactBurialFluenceFloor.size() != cellCount) {
        catalog.cellImpactBurialFluenceFloor.assign(cellCount, 0.0F);
    }
    if (catalog.cellImpactBurialFluenceCeiling.size() != cellCount) {
        catalog.cellImpactBurialFluenceCeiling.assign(cellCount, 0.0F);
    }
    if (catalog.cellImpactDegradation.size() != cellCount) {
        catalog.cellImpactDegradation.assign(cellCount, 0.0F);
    }
    if (catalog.cellImpactHistoryTracks.size() != cellCount) {
        catalog.cellImpactHistoryTracks.assign(cellCount, CellImpactHistoryTrack{});
    }
    if (catalog.cellBakedImpactReliefMeters.size() != cellCount) {
        catalog.cellBakedImpactReliefMeters.assign(cellCount, 0.0F);
    }
    if (catalog.cellSurfaceGenerationId.size() != cellCount) {
        catalog.cellSurfaceGenerationId.assign(cellCount, 0U);
    }
    if (catalog.cellMaterialOriginX.size() != cellCount || catalog.cellMaterialOriginY.size() != cellCount ||
        catalog.cellMaterialOriginZ.size() != cellCount) {
        catalog.cellMaterialOriginX.resize(cellCount);
        catalog.cellMaterialOriginY.resize(cellCount);
        catalog.cellMaterialOriginZ.resize(cellCount);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = surfaceGrid.cellDirections[cellIndex];
            catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(direction.coordinateX);
            catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(direction.coordinateY);
            catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(direction.coordinateZ);
        }
    }
}

[[nodiscard]] BolideSpeciesCatalog resolveEffectiveSpeciesCatalog(const BolideSpeciesCatalog& supplied) noexcept {
    BolideSpeciesCatalog resolved = supplied;
    if (resolved.silicateChondriticSpeciesKey == 0U && resolved.metallicIronSpeciesKey == 0U) {
        resolved.silicateChondriticSpeciesKey = 2U;
        resolved.silicateChondriticDensityKilogramsPerCubicMeter = 3300.0;
        resolved.metallicIronSpeciesKey = 1U;
        resolved.metallicIronDensityKilogramsPerCubicMeter = 7874.0;
    }
    return resolved;
}

[[nodiscard]] std::uint64_t computeImpactFractureSeed(std::uint64_t bombardmentSeed,
                                                      const PhysicalBolideImpactEvent& bolide) noexcept {
    std::uint64_t hash =
        advanceDeterministicImpactHash(bombardmentSeed ^ std::bit_cast<std::uint64_t>(bolide.impactTimeSeconds));
    hash = advanceDeterministicImpactHash(hash ^ std::bit_cast<std::uint64_t>(bolide.impactDirectionUnit.coordinateX));
    hash = advanceDeterministicImpactHash(hash ^ std::bit_cast<std::uint64_t>(bolide.impactDirectionUnit.coordinateY));
    return advanceDeterministicImpactHash(hash ^ std::bit_cast<std::uint64_t>(bolide.projectileMassKilograms));
}

} // namespace

CrustalImpactEvolutionSummary evolveCrustalImpacts(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                   const CrustalImpactEvolutionInputs& inputs,
                                                   ImpactCraterCatalog& catalogInOut,
                                                   CrustalImpactSurfaceFeedback* surfaceFeedbackOut,
                                                   core::WorkQueue* workQueue) {
    CrustalImpactEvolutionSummary summary{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || !(inputs.stepDurationSeconds > 0.0) || !(inputs.planetRadiusMeters > 0.0)) {
        return summary;
    }
    ensureCatalogArraysSized(surfaceGrid, catalogInOut);
    if (catalogInOut.bombardmentSeed == 0U) {
        catalogInOut.bombardmentSeed = fallbackNonZeroBombardmentSeed;
    }
    if (surfaceFeedbackOut != nullptr) {
        *surfaceFeedbackOut = CrustalImpactSurfaceFeedback{};
        surfaceFeedbackOut->cellPlasticDamageBoost.assign(cellCount, 0.0F);
        surfaceFeedbackOut->cellImpactMeltThicknessMeters.assign(cellCount, 0.0F);
        surfaceFeedbackOut->cellShockHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
        surfaceFeedbackOut->cellShockThermalEnergyJoules.assign(cellCount, 0.0);
    }

    const double beginSeconds = std::max(catalogInOut.elapsedBombardmentSeconds, 0.0);
    const double endSeconds = beginSeconds + inputs.stepDurationSeconds;
    const double stepFluence = inputs.enableBackgroundBolideFlux
                                   ? integrateBombardmentFluencePerSquareKilometer(beginSeconds, endSeconds)
                                   : 0.0;

    // 1. Advect material-bound per-cell impact state (Lagrangian origins, remelt generations, baked relief, fluence).
    advectImpactCatalogPerCellState(surfaceGrid, inputs.planetRadiusMeters, inputs.stepDurationSeconds,
                                    inputs.plateVelocityEastMetersPerSecond, inputs.plateVelocityNorthMetersPerSecond,
                                    catalogInOut, workQueue);

    // 2. Update per-cell solid/molten generation transitions, continuous monotonic burial ramp, and tectonic strain
    // in fixed chunks with deterministic chunk-order reduction (exact 1T == NT bitwise parity).
    struct ImpactCellChunkReduction {
        double weightedGravitySum = 0.0;
        double solidAngleSum = 0.0;
        double solidCrustAngleSum = 0.0;
        double weightedFluenceSum = 0.0;
    };

    constexpr std::size_t impactUpdateChunkSize = 4096U;
    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + impactUpdateChunkSize - 1U) / impactUpdateChunkSize);
    std::vector<ImpactCellChunkReduction> chunkReductions(chunkCount);

    const auto updateCellChunk = [&](std::size_t chunkIndex) noexcept {
        const auto beginCell = static_cast<std::uint32_t>(chunkIndex * impactUpdateChunkSize);
        const auto endCell = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginCell) + impactUpdateChunkSize, cellCount));
        ImpactCellChunkReduction local{};
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            local.solidAngleSum += solidAngle;
            const double gravity = cellIndex < inputs.surfaceGravityMetersPerSecondSquared.size()
                                       ? std::clamp(inputs.surfaceGravityMetersPerSecondSquared[cellIndex], 0.1, 100.0)
                                       : earthReferenceSurfaceGravityMetersPerSecondSquared;
            local.weightedGravitySum += solidAngle * gravity;

            const double skinKelvin = cellIndex < inputs.surfaceSkinTemperatureKelvin.size()
                                          ? static_cast<double>(inputs.surfaceSkinTemperatureKelvin[cellIndex])
                                          : 300.0;
            const double solidusKelvin =
                cellIndex < inputs.structuralCrustSolidusTemperatureKelvin.size()
                    ? std::max(inputs.structuralCrustSolidusTemperatureKelvin[cellIndex], 500.0)
                    : 1320.0;
            const double liquidusKelvin =
                cellIndex < inputs.structuralCrustLiquidusTemperatureKelvin.size()
                    ? std::max(inputs.structuralCrustLiquidusTemperatureKelvin[cellIndex], solidusKelvin + 50.0)
                    : (solidusKelvin + 200.0);
            const double fluidMobility = cellIndex < inputs.surfaceFluidMobilityFactors.size()
                                             ? std::clamp(inputs.surfaceFluidMobilityFactors[cellIndex], 0.0, 1.0)
                                             : 0.0;
            const double solidCrustCompetenceFactor =
                computeSolidCrustCompetenceFactor(skinKelvin, solidusKelvin, liquidusKelvin, fluidMobility);

            if (!(solidCrustCompetenceFactor > 0.0)) {
                catalogInOut.cellImpactFluencePerSquareKilometer[cellIndex] = 0.0F;
                catalogInOut.cellImpactBurialDepthMeters[cellIndex] = 0.0F;
                catalogInOut.cellImpactBurialFluenceFloor[cellIndex] = 0.0F;
                catalogInOut.cellImpactBurialFluenceCeiling[cellIndex] = 0.0F;
                catalogInOut.cellImpactDegradation[cellIndex] = 0.0F;
                catalogInOut.cellImpactHistoryTracks[cellIndex] = CellImpactHistoryTrack{};
                catalogInOut.cellBakedImpactReliefMeters[cellIndex] = 0.0F;
                const auto& direction = surfaceGrid.cellDirections[cellIndex];
                catalogInOut.cellMaterialOriginX[cellIndex] = static_cast<float>(direction.coordinateX);
                catalogInOut.cellMaterialOriginY[cellIndex] = static_cast<float>(direction.coordinateY);
                catalogInOut.cellMaterialOriginZ[cellIndex] = static_cast<float>(direction.coordinateZ);
                if ((catalogInOut.cellSurfaceGenerationId[cellIndex] & 1U) == 0U) {
                    catalogInOut.cellSurfaceGenerationId[cellIndex] += 1U;
                }
                continue;
            }
            if ((catalogInOut.cellSurfaceGenerationId[cellIndex] & 1U) == 1U) {
                catalogInOut.cellSurfaceGenerationId[cellIndex] += 1U;
            }
            local.solidCrustAngleSum += solidAngle * solidCrustCompetenceFactor;

            const double subductedFraction =
                cellIndex < inputs.stepSubductedCrustFraction.size()
                    ? std::clamp(static_cast<double>(inputs.stepSubductedCrustFraction[cellIndex]), 0.0, 1.0)
                    : 0.0;
            const double seafloorCreationFraction =
                cellIndex < inputs.stepSeafloorCreationFraction.size()
                    ? std::clamp(static_cast<double>(inputs.stepSeafloorCreationFraction[cellIndex]), 0.0, 1.0)
                    : 0.0;
            const double resurfacingSurvivalFraction = (1.0 - subductedFraction) * (1.0 - seafloorCreationFraction);
            auto& historyTrack = catalogInOut.cellImpactHistoryTracks[cellIndex];

            // Complete 100% crustal replacement starts a brand-new even solid generation (zero zombie craters or
            // stale host degradation carried onto newly formed crust; K1). Partial resurfacing NEVER rewinds
            // monotonic arrival fluence F; instead it adds -ln(survival) to unclamped degradation optical depth.
            double priorFluence =
                std::max(static_cast<double>(catalogInOut.cellImpactFluencePerSquareKilometer[cellIndex]), 0.0);
            double priorBurial =
                std::max(static_cast<double>(catalogInOut.cellImpactBurialDepthMeters[cellIndex]), 0.0);
            double priorOpticalDepth = 0.0;
            if (resurfacingSurvivalFraction <= 1.0e-9) {
                catalogInOut.cellSurfaceGenerationId[cellIndex] += 2U;
                const auto& direction = surfaceGrid.cellDirections[cellIndex];
                catalogInOut.cellMaterialOriginX[cellIndex] = static_cast<float>(direction.coordinateX);
                catalogInOut.cellMaterialOriginY[cellIndex] = static_cast<float>(direction.coordinateY);
                catalogInOut.cellMaterialOriginZ[cellIndex] = static_cast<float>(direction.coordinateZ);
                catalogInOut.cellImpactFluencePerSquareKilometer[cellIndex] = 0.0F;
                catalogInOut.cellImpactBurialDepthMeters[cellIndex] = 0.0F;
                catalogInOut.cellImpactBurialFluenceFloor[cellIndex] = 0.0F;
                catalogInOut.cellImpactBurialFluenceCeiling[cellIndex] = 0.0F;
                catalogInOut.cellImpactDegradation[cellIndex] = 0.0F;
                catalogInOut.cellBakedImpactReliefMeters[cellIndex] = 0.0F;
                historyTrack = CellImpactHistoryTrack{};
                priorFluence = 0.0;
                priorBurial = 0.0;
                priorOpticalDepth = 0.0;
            } else {
                if (historyTrack.knotCount > 0U) {
                    priorOpticalDepth = static_cast<double>(
                        historyTrack.knots[historyTrack.knotCount - 1U].cumulativeDegradationOpticalDepth);
                } else {
                    const double priorDegradation =
                        std::clamp(static_cast<double>(catalogInOut.cellImpactDegradation[cellIndex]), 0.0, 1.0);
                    priorOpticalDepth =
                        priorDegradation >= 1.0 ? 40.0 : -std::log(std::max(1.0 - priorDegradation, 1.0e-12));
                    if (priorFluence > 0.0 || priorBurial > 0.0 || priorOpticalDepth > 0.0) {
                        appendCellImpactHistoryKnot(historyTrack, 0.0, 0.0, 0.0);
                        const double legacyFloor =
                            std::clamp(static_cast<double>(catalogInOut.cellImpactBurialFluenceFloor[cellIndex]), 0.0,
                                       priorFluence);
                        const double legacyCeiling =
                            std::clamp(static_cast<double>(catalogInOut.cellImpactBurialFluenceCeiling[cellIndex]),
                                       legacyFloor, priorFluence);
                        if (priorBurial > 0.0 && legacyCeiling > legacyFloor) {
                            appendCellImpactHistoryKnot(historyTrack, legacyFloor, 0.0, 0.0);
                            appendCellImpactHistoryKnot(historyTrack, legacyCeiling, priorBurial, priorOpticalDepth);
                        }
                        appendCellImpactHistoryKnot(historyTrack, priorFluence, priorBurial, priorOpticalDepth);
                    }
                }
            }

            if (historyTrack.knotCount == 0U) {
                appendCellImpactHistoryKnot(historyTrack, 0.0, 0.0, 0.0);
            }

            const double effectiveStepFluence = stepFluence * solidCrustCompetenceFactor;
            const double updatedFluence = priorFluence + effectiveStepFluence;
            if (resurfacingSurvivalFraction > 1.0e-9 && resurfacingSurvivalFraction < 1.0 &&
                catalogInOut.cellBakedImpactReliefMeters[cellIndex] != 0.0F) {
                catalogInOut.cellBakedImpactReliefMeters[cellIndex] =
                    static_cast<float>(static_cast<double>(catalogInOut.cellBakedImpactReliefMeters[cellIndex]) *
                                       resurfacingSurvivalFraction);
            }
            const double depositedFluidMeters =
                cellIndex < inputs.stepDepositedSurfaceFluidThicknessMeters.size()
                    ? std::max(static_cast<double>(inputs.stepDepositedSurfaceFluidThicknessMeters[cellIndex]), 0.0)
                    : 0.0;
            // Store the unclamped monotonic cumulative burial depth in cell history tracks so craters formed AFTER
            // > 20 km of ancient volcanic plains still measure post-arrival lava burial accurately; the per-crater
            // maximumCumulativeBurialDepthMeters cap is applied strictly on the difference B_now - B(F_arrival).
            const double updatedBurial = priorBurial + depositedFluidMeters;
            if (depositedFluidMeters > 0.0) {
                const double priorFloor = static_cast<double>(catalogInOut.cellImpactBurialFluenceFloor[cellIndex]);
                const double priorCeiling = static_cast<double>(catalogInOut.cellImpactBurialFluenceCeiling[cellIndex]);
                if (!(priorBurial > 0.0)) {
                    catalogInOut.cellImpactBurialFluenceFloor[cellIndex] = static_cast<float>(priorFluence);
                    catalogInOut.cellImpactBurialFluenceCeiling[cellIndex] = static_cast<float>(updatedFluence);
                } else {
                    const double dryGap = std::max(0.0, priorFluence - priorCeiling);
                    const double updatedFloor =
                        priorFloor +
                        (depositedFluidMeters / std::max(priorBurial + depositedFluidMeters, 1.0e-12)) * dryGap;
                    catalogInOut.cellImpactBurialFluenceFloor[cellIndex] =
                        static_cast<float>(std::clamp(updatedFloor, 0.0, updatedFluence));
                    catalogInOut.cellImpactBurialFluenceCeiling[cellIndex] = static_cast<float>(updatedFluence);
                }
                catalogInOut.cellImpactBurialDepthMeters[cellIndex] = static_cast<float>(updatedBurial);
            }

            const double strainRate =
                cellIndex < inputs.strainRateInvariantPerSecond.size()
                    ? std::max(static_cast<double>(inputs.strainRateInvariantPerSecond[cellIndex]), 0.0)
                    : 0.0;
            const double damage = cellIndex < inputs.plasticDamage.size()
                                      ? std::clamp(static_cast<double>(inputs.plasticDamage[cellIndex]), 0.0, 1.0)
                                      : 0.0;
            const double finiteStrainIncrement =
                (strainRate * inputs.stepDurationSeconds) * (1.0 + 1.5 * damage) / craterTectonicDegradationStrainScale;
            const double resurfacingOpticalDepthIncrement =
                (resurfacingSurvivalFraction > 1.0e-9 && resurfacingSurvivalFraction < 1.0)
                    ? -std::log(resurfacingSurvivalFraction)
                    : 0.0;
            double thermalViscousOpticalDepthIncrement = 0.0;
            {
                // Continuous Arrhenius + Costa et al. (2009) viscous crater relaxation across T_solidus (zero cliff
                // when solidCrustCompetenceFactor crosses 1.0): cold rock naturally evaluates to eta ~ 1e30 Pa*s
                // (dt / tau ~ 1e-9), while warm/hot rock relaxes smoothly on physical Stokes timescales.
                const double rockDensity =
                    cellIndex < inputs.targetRockDensityKilogramsPerCubicMeter.size()
                        ? std::max(inputs.targetRockDensityKilogramsPerCubicMeter[cellIndex], 500.0)
                        : 2950.0;
                const double flowDepthMeters = craterViscousRelaxationDepthToDiameterRatio *
                                               craterMesoscaleThermalRelaxationReferenceDiameterMeters;
                const double effectiveViscosityPascalSeconds = computeCrustalRelaxationViscosityPascalSeconds(
                    rockDensity, rockDensity * gravity * flowDepthMeters, skinKelvin, solidusKelvin, liquidusKelvin,
                    fluidMobility);
                const double relaxationTimescaleSeconds =
                    (4.0 * std::numbers::pi * effectiveViscosityPascalSeconds) /
                    std::max(rockDensity * gravity * craterMesoscaleThermalRelaxationReferenceDiameterMeters, 1.0);
                if (effectiveViscosityPascalSeconds < 0.99 * rheology::maximumShearViscosityPascalSeconds &&
                    relaxationTimescaleSeconds > 0.0 && std::isfinite(relaxationTimescaleSeconds)) {
                    const double rawOpticalIncrement = inputs.stepDurationSeconds / relaxationTimescaleSeconds;
                    if (rawOpticalIncrement > 1.0e-8) {
                        thermalViscousOpticalDepthIncrement = std::min(rawOpticalIncrement, 60.0);
                    }
                }
            }

            const double totalOpticalDepthIncrement =
                finiteStrainIncrement + resurfacingOpticalDepthIncrement + thermalViscousOpticalDepthIncrement;
            const double updatedOpticalDepth = priorOpticalDepth + totalOpticalDepthIncrement;
            const double updatedDegradation =
                updatedOpticalDepth >= 40.0
                    ? maximumCraterDegradationFraction
                    : std::clamp(-std::expm1(-updatedOpticalDepth), 0.0, maximumCraterDegradationFraction);
            catalogInOut.cellImpactDegradation[cellIndex] = static_cast<float>(updatedDegradation);
            if ((finiteStrainIncrement > 0.0 || thermalViscousOpticalDepthIncrement > 0.0) &&
                catalogInOut.cellBakedImpactReliefMeters[cellIndex] != 0.0F) {
                catalogInOut.cellBakedImpactReliefMeters[cellIndex] = static_cast<float>(
                    static_cast<double>(catalogInOut.cellBakedImpactReliefMeters[cellIndex]) *
                    std::exp(-std::min(0.5 * finiteStrainIncrement + thermalViscousOpticalDepthIncrement, 40.0)));
            }

            appendCellImpactHistoryKnot(historyTrack, updatedFluence, updatedBurial, updatedOpticalDepth);
            catalogInOut.cellImpactFluencePerSquareKilometer[cellIndex] = static_cast<float>(updatedFluence);
            local.weightedFluenceSum += solidAngle * updatedFluence;
        }
        chunkReductions[chunkIndex] = local;
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, updateCellChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            updateCellChunk(chunkIndex);
        }
    }

    double weightedGravitySum = 0.0;
    double solidAngleSum = 0.0;
    double solidCrustAngleSum = 0.0;
    double weightedFluenceSum = 0.0;
    for (const auto& local : chunkReductions) {
        weightedGravitySum += local.weightedGravitySum;
        solidAngleSum += local.solidAngleSum;
        solidCrustAngleSum += local.solidCrustAngleSum;
        weightedFluenceSum += local.weightedFluenceSum;
    }

    if (solidAngleSum > 0.0) {
        catalogInOut.referenceGravityMetersPerSecondSquared = weightedGravitySum / solidAngleSum;
        summary.stepSolidCrustAreaFraction = solidCrustAngleSum / solidAngleSum;
        summary.meanImpactFluencePerSquareKilometer = weightedFluenceSum / solidAngleSum;
    }

    history::PagedHistoryChannel<ImpactCraterRecord> retainedMacroCraters =
        updateSurvivingMacroCraters(surfaceGrid, inputs, catalogInOut.macroCraters);

    struct ActiveMacroCraterFootprint {
        double centerDirectionX = 0.0;
        double centerDirectionY = 0.0;
        double centerDirectionZ = 0.0;
        double rimRadiusMeters = 0.0;
        std::size_t channelIndex = 0U;
        bool retired = false;
    };

    // Exact Euclidean-chord 3D spatial grid over unit-sphere coordinates [-1, 1]^3 eliminates O(N^2) overprinting
    // scans on multi-100k crater bombardment steps while preserving bit-for-bit identical retirement decisions.
    constexpr int overprintGridDimension = 32;
    constexpr std::size_t overprintGridBinCount =
        static_cast<std::size_t>(overprintGridDimension) * overprintGridDimension * overprintGridDimension;
    constexpr double overprintGridInverseWidth = 0.5 * static_cast<double>(overprintGridDimension);
    const auto computeOverprintAxisBin = [](double coordinate) noexcept {
        return std::clamp(static_cast<int>(std::floor((coordinate + 1.0) * overprintGridInverseWidth)), 0,
                          overprintGridDimension - 1);
    };
    const auto flattenOverprintBin = [](int binX, int binY, int binZ) noexcept {
        return static_cast<std::size_t>((binZ * overprintGridDimension + binY) * overprintGridDimension + binX);
    };

    std::vector<ActiveMacroCraterFootprint> activeFootprints;
    std::vector<std::int32_t> overprintBinHeads(overprintGridBinCount, -1);
    std::vector<std::int32_t> overprintNextInBin;
    activeFootprints.reserve(retainedMacroCraters.size() + 64U);
    overprintNextInBin.reserve(retainedMacroCraters.size() + 64U);
    const auto registerActiveFootprint = [&](const ActiveMacroCraterFootprint& footprint) {
        const auto footprintIndex = static_cast<std::int32_t>(activeFootprints.size());
        const std::size_t binIndex = flattenOverprintBin(computeOverprintAxisBin(footprint.centerDirectionX),
                                                         computeOverprintAxisBin(footprint.centerDirectionY),
                                                         computeOverprintAxisBin(footprint.centerDirectionZ));
        activeFootprints.push_back(footprint);
        overprintNextInBin.push_back(overprintBinHeads[binIndex]);
        overprintBinHeads[binIndex] = footprintIndex;
    };

    for (std::size_t index = 0U; index < retainedMacroCraters.size(); ++index) {
        const auto& existing = retainedMacroCraters[index];
        registerActiveFootprint(ActiveMacroCraterFootprint{
            .centerDirectionX = static_cast<double>(existing.centerDirectionX),
            .centerDirectionY = static_cast<double>(existing.centerDirectionY),
            .centerDirectionZ = static_cast<double>(existing.centerDirectionZ),
            .rimRadiusMeters = static_cast<double>(existing.rimRadiusMeters),
            .channelIndex = index,
            .retired = false,
        });
    }
    bool anyMacroCraterOverprinted = false;

    // 3. Enumerate absolute-time dt-invariant physical bolide stream over [beginSeconds, endSeconds).
    const double resolvedEscapeVelocity =
        inputs.escapeVelocityMetersPerSecond > 0.0
            ? inputs.escapeVelocityMetersPerSecond
            : std::sqrt(2.0 * std::max(catalogInOut.referenceGravityMetersPerSecondSquared, 0.1) *
                        inputs.planetRadiusMeters);
    const BolideSpeciesCatalog speciesCatalog = resolveEffectiveSpeciesCatalog(inputs.bolideSpeciesCatalog);

    std::vector<PhysicalBolideImpactEvent> incomingBolides;
    if (inputs.enableBackgroundBolideFlux) {
        incomingBolides = generateBolideImpactStream(catalogInOut.bombardmentSeed, beginSeconds, endSeconds,
                                                     inputs.planetRadiusMeters, resolvedEscapeVelocity, speciesCatalog);
    }
    if (!inputs.explicitInjectedBolides.empty()) {
        incomingBolides.insert(incomingBolides.end(), inputs.explicitInjectedBolides.begin(),
                               inputs.explicitInjectedBolides.end());
        std::ranges::sort(incomingBolides,
                          [](const PhysicalBolideImpactEvent& left, const PhysicalBolideImpactEvent& right) noexcept {
                              return std::tie(left.impactTimeSeconds, left.impactDirectionUnit.coordinateX,
                                              left.projectileMassKilograms) <
                                     std::tie(right.impactTimeSeconds, right.impactDirectionUnit.coordinateX,
                                              right.projectileMassKilograms);
                          });
    }

    const double characteristicCellSpacingMeters =
        inputs.planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const double bakedResolutionDiameterMeters =
        std::max(inputs.bakedResolutionDiameterFactor, 0.5) * characteristicCellSpacingMeters;

    struct LocalCandidateTransactionGuard {
        history::CausalHistoryLedger* ledger = nullptr;
        bool openedLedgerCandidate = false;
        history::PagedHistoryChannel<ImpactCraterRecord>* birthRecords = nullptr;
        bool openedBirthCandidate = false;
        bool committed = false;

        ~LocalCandidateTransactionGuard() noexcept {
            if (committed) {
                return;
            }
            if (openedBirthCandidate && birthRecords != nullptr) {
                birthRecords->rollbackCandidate();
            }
            if (openedLedgerCandidate && ledger != nullptr) {
                ledger->rollbackCandidate();
            }
        }

        void commit() noexcept {
            if (openedBirthCandidate && birthRecords != nullptr) {
                birthRecords->commitCandidate();
            }
            if (openedLedgerCandidate && ledger != nullptr) {
                ledger->commitCandidate();
            }
            committed = true;
        }
    };

    LocalCandidateTransactionGuard transactionGuard{};
    if (inputs.historyLedger != nullptr && !inputs.historyLedger->hasActiveCandidate()) {
        inputs.historyLedger->beginCandidate();
        transactionGuard.ledger = inputs.historyLedger;
        transactionGuard.openedLedgerCandidate = true;
    }
    if (!catalogInOut.craterBirthRecords.hasActiveCandidate()) {
        catalogInOut.craterBirthRecords.beginCandidate();
        transactionGuard.birthRecords = &catalogInOut.craterBirthRecords;
        transactionGuard.openedBirthCandidate = true;
    }

    ImpactFootprintScratch footprintScratch{};
    std::uint32_t locationHint = std::numeric_limits<std::uint32_t>::max();
    for (const PhysicalBolideImpactEvent& bolide : incomingBolides) {
        const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
            surfaceGrid, bolide.impactDirectionUnit, locationHint);
        const std::uint32_t hostCell = location.nearestCellIndex;
        if (hostCell >= cellCount) {
            continue;
        }
        const double localGravity = hostCell < inputs.surfaceGravityMetersPerSecondSquared.size()
                                        ? std::clamp(inputs.surfaceGravityMetersPerSecondSquared[hostCell], 0.1, 100.0)
                                        : catalogInOut.referenceGravityMetersPerSecondSquared;
        const double skinKelvin = hostCell < inputs.surfaceSkinTemperatureKelvin.size()
                                      ? static_cast<double>(inputs.surfaceSkinTemperatureKelvin[hostCell])
                                      : 300.0;
        const double solidusKelvin = hostCell < inputs.structuralCrustSolidusTemperatureKelvin.size()
                                         ? std::max(inputs.structuralCrustSolidusTemperatureKelvin[hostCell], 500.0)
                                         : 1320.0;
        const double liquidusKelvin =
            hostCell < inputs.structuralCrustLiquidusTemperatureKelvin.size()
                ? std::max(inputs.structuralCrustLiquidusTemperatureKelvin[hostCell], solidusKelvin)
                : (solidusKelvin + 200.0);
        const LocalImpactTargetProperties target{
            .surfaceGravityMetersPerSecondSquared = localGravity,
            .escapeVelocityMetersPerSecond = resolvedEscapeVelocity,
            .planetRadiusMeters = inputs.planetRadiusMeters,
            .targetDensityKilogramsPerCubicMeter =
                hostCell < inputs.targetRockDensityKilogramsPerCubicMeter.size()
                    ? std::max(inputs.targetRockDensityKilogramsPerCubicMeter[hostCell], 500.0)
                    : 2950.0,
            .surfaceSkinTemperatureKelvin = skinKelvin,
            .structuralSolidusTemperatureKelvin = solidusKelvin,
            .structuralLiquidusTemperatureKelvin = liquidusKelvin,
            .targetSpecificHeatJoulesPerKilogramKelvin =
                hostCell < inputs.targetSpecificHeatJoulesPerKilogramKelvin.size()
                    ? std::max(inputs.targetSpecificHeatJoulesPerKilogramKelvin[hostCell], 100.0)
                    : 1250.0,
            .targetLatentHeatJoulesPerKilogram = hostCell < inputs.targetLatentHeatJoulesPerKilogram.size()
                                                     ? std::max(inputs.targetLatentHeatJoulesPerKilogram[hostCell], 0.0)
                                                     : 5.5e5,
            .targetCohesionPascals = hostCell < inputs.targetCohesionPascals.size()
                                         ? std::max(inputs.targetCohesionPascals[hostCell], 1.0e5)
                                         : 20.0e6,
            .localPlasticDamage = hostCell < inputs.plasticDamage.size()
                                      ? std::clamp(static_cast<double>(inputs.plasticDamage[hostCell]), 0.0, 1.0)
                                      : 0.0,
            .lithosphereThicknessMeters = hostCell < inputs.lithosphereThicknessMeters.size()
                                              ? std::max(inputs.lithosphereThicknessMeters[hostCell], 1000.0)
                                              : 40'000.0,
            .surfaceFluidMobilityFactor = hostCell < inputs.surfaceFluidMobilityFactors.size()
                                              ? std::clamp(inputs.surfaceFluidMobilityFactors[hostCell], 0.0, 1.0)
                                              : 0.0,
        };

        const BolideImpactSurfaceResponse response = computeBolideImpactResponse(bolide, target);
        ++summary.stepBolideCount;
        summary.stepImpactorAccretedMassKilograms += response.accretedMassKilograms;
        summary.stepImpactorDeliveredKineticEnergyJoules += response.deliveredKineticEnergyJoules;
        summary.stepImpactMeltVolumeCubicMeters += response.impactMeltVolumeCubicMeters;

        if (surfaceFeedbackOut != nullptr) {
            const std::uint64_t fractureSeed = computeImpactFractureSeed(catalogInOut.bombardmentSeed, bolide);
            const double lithosphericYieldStressPascals =
                (hostCell < inputs.lithosphereYieldStressPascals.size() &&
                 inputs.lithosphereYieldStressPascals[hostCell] > 0.0)
                    ? std::max(inputs.lithosphereYieldStressPascals[hostCell], target.targetCohesionPascals)
                    : target.targetCohesionPascals;
            emitBolidePhysicalSurfaceFeedback(surfaceGrid, inputs.planetRadiusMeters, inputs.stepDurationSeconds,
                                              hostCell, bolide, response, lithosphericYieldStressPascals, fractureSeed,
                                              *surfaceFeedbackOut, &footprintScratch);
        }

        const time::ExactSeconds exactImpactTimeSeconds =
            history::makeExactSecondsFromDoubleSeconds(bolide.impactTimeSeconds);
        std::uint64_t bolideEventIdentifier = history::invalidHistoryEventIdentifier;
        if (inputs.historyLedger != nullptr) {
            // BolideEntry marks physical impact arrival at bolide.impactTimeSeconds with sub-second ExactSeconds
            // precision.
            const history::HistoryEventRecord bolideEvent{
                .domainKind = history::HistoryDomainKind::CrustalImpacts,
                .eventKind = history::HistoryEventKind::BolideEntry,
                .position =
                    history::HistoryPosition{
                        .runIdentifier = inputs.historyRunIdentifier,
                        .publishSequence = inputs.historyPublishSequence,
                        .exactTimeSeconds = exactImpactTimeSeconds,
                        .phaseIdentifier = 1U,
                        .substepIndex = summary.stepBolideCount,
                    },
                .carrier =
                    history::CarrierReference{
                        .carrierKind = history::CarrierKind::BolideBody,
                        .gridLevel = surfaceGrid.subdivisionLevel,
                        .localIndex = hostCell,
                        .speciesIndex = bolide.projectileSpeciesKey,
                    },
                .primaryQuantity = bolide.projectileMassKilograms,
                .secondaryQuantity = response.deliveredKineticEnergyJoules,
            };
            const auto recordedBolide = inputs.historyLedger->recordEvent(bolideEvent);
            if (!recordedBolide) {
                throw std::runtime_error(recordedBolide.error());
            }
            bolideEventIdentifier = *recordedBolide;
        }

        if (!response.hitSolidCrust || !(response.finalRimDiameterMeters >= minimumMacroCraterDiameterMeters)) {
            continue;
        }
        const auto dimensions = computeVolumeConservingCraterDimensions(response.finalRimDiameterMeters, localGravity);
        ImpactCraterRecord record{
            .centerDirectionX = static_cast<float>(bolide.impactDirectionUnit.coordinateX),
            .centerDirectionY = static_cast<float>(bolide.impactDirectionUnit.coordinateY),
            .centerDirectionZ = static_cast<float>(bolide.impactDirectionUnit.coordinateZ),
            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
            .burialFillMeters = 0.0F,
            .degradationFraction = 0.0F,
            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
            .impactAngleRadians = static_cast<float>(bolide.impactAngleRadians),
            .impactAzimuthRadians = static_cast<float>(bolide.impactAzimuthRadians),
            .hostCellIndex = hostCell,
            .historyEventIdentifier = history::invalidHistoryEventIdentifier,
            .causeEventIdentifier = bolideEventIdentifier,
        };

        const bool bakeDirectly = (response.finalRimDiameterMeters >= bakedResolutionDiameterMeters);
        if (!bakeDirectly) {
            if (retainedMacroCraters.size() >= retainedMacroCraters.maximumRecordCount()) {
                throw std::runtime_error("ImpactCraterCatalog retained macro-crater channel limit exceeded");
            }
            if (inputs.historyLedger != nullptr &&
                catalogInOut.craterBirthRecords.size() >= catalogInOut.craterBirthRecords.maximumRecordCount()) {
                throw std::runtime_error("ImpactCraterCatalog crater-birth record channel limit exceeded");
            }
        }
        const std::uint64_t assignedBirthPayloadIndex =
            !bakeDirectly ? static_cast<std::uint64_t>(catalogInOut.craterBirthRecords.size())
                          : history::invalidHistoryPayloadIndex;

        if (inputs.historyLedger != nullptr) {
            const history::HistoryEventRecord craterEvent{
                .causeEventIdentifier = bolideEventIdentifier,
                .domainKind = history::HistoryDomainKind::CrustalImpacts,
                .eventKind = history::HistoryEventKind::CraterFormation,
                .position =
                    history::HistoryPosition{
                        .runIdentifier = inputs.historyRunIdentifier,
                        .publishSequence = inputs.historyPublishSequence,
                        .exactTimeSeconds = exactImpactTimeSeconds,
                        .phaseIdentifier = 2U,
                        .substepIndex = summary.stepBolideCount,
                    },
                .carrier =
                    history::CarrierReference{
                        .carrierKind = history::CarrierKind::PlanetaryCell,
                        .gridLevel = surfaceGrid.subdivisionLevel,
                        .localIndex = hostCell,
                        .speciesIndex = bolide.projectileSpeciesKey,
                    },
                .primaryQuantity = response.finalRimDiameterMeters,
                .secondaryQuantity = dimensions.excavationDepthMeters,
                .payloadChannelIndex = assignedBirthPayloadIndex,
            };
            const auto recordedCrater = inputs.historyLedger->recordEvent(craterEvent);
            if (!recordedCrater) {
                throw std::runtime_error(recordedCrater.error());
            }
            record.historyEventIdentifier = *recordedCrater;
            if (!bakeDirectly) {
                if (auto appendedBirth = catalogInOut.craterBirthRecords.append(record); !appendedBirth) {
                    throw std::runtime_error(appendedBirth.error());
                }
            }
        }

        // Physical impact overprinting: any older smaller retained crater whose center lies strictly inside this
        // newer larger crater's rim cavity (centerDistance < newRimRadius && oldRimRadius < newRimRadius) is erased.
        const double newCenterX = static_cast<double>(record.centerDirectionX);
        const double newCenterY = static_cast<double>(record.centerDirectionY);
        const double newCenterZ = static_cast<double>(record.centerDirectionZ);
        const double newRimRadiusMeters = static_cast<double>(record.rimRadiusMeters);
        const double overprintHalfArcRadians =
            0.5 * std::min(newRimRadiusMeters / std::max(inputs.planetRadiusMeters, 1.0), std::numbers::pi);
        const double maximumOverprintChord = 2.0 * std::sin(overprintHalfArcRadians);
        const double maximumOverprintChordSquared = maximumOverprintChord * maximumOverprintChord;
        const double queryChordWithMargin = maximumOverprintChord + 1.0e-12;
        const int minimumBinX = computeOverprintAxisBin(newCenterX - queryChordWithMargin);
        const int maximumBinX = computeOverprintAxisBin(newCenterX + queryChordWithMargin);
        const int minimumBinY = computeOverprintAxisBin(newCenterY - queryChordWithMargin);
        const int maximumBinY = computeOverprintAxisBin(newCenterY + queryChordWithMargin);
        const int minimumBinZ = computeOverprintAxisBin(newCenterZ - queryChordWithMargin);
        const int maximumBinZ = computeOverprintAxisBin(newCenterZ + queryChordWithMargin);
        for (int binZ = minimumBinZ; binZ <= maximumBinZ; ++binZ) {
            for (int binY = minimumBinY; binY <= maximumBinY; ++binY) {
                for (int binX = minimumBinX; binX <= maximumBinX; ++binX) {
                    for (std::int32_t candidateIndex = overprintBinHeads[flattenOverprintBin(binX, binY, binZ)];
                         candidateIndex >= 0;
                         candidateIndex = overprintNextInBin[static_cast<std::size_t>(candidateIndex)]) {
                        auto& active = activeFootprints[static_cast<std::size_t>(candidateIndex)];
                        if (active.retired || !(active.rimRadiusMeters < newRimRadiusMeters)) {
                            continue;
                        }
                        const double deltaX = active.centerDirectionX - newCenterX;
                        const double deltaY = active.centerDirectionY - newCenterY;
                        const double deltaZ = active.centerDirectionZ - newCenterZ;
                        if ((deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ) < maximumOverprintChordSquared) {
                            active.retired = true;
                            anyMacroCraterOverprinted = true;
                        }
                    }
                }
            }
        }

        if (bakeDirectly) {
            bakeImpactCraterIntoSurfaceGrid(surfaceGrid, inputs.planetRadiusMeters, record, catalogInOut,
                                            surfaceFeedbackOut, &footprintScratch);
            ++summary.newlyBakedBasinCount;
        } else {
            const std::size_t appendedIndex = retainedMacroCraters.size();
            const auto appendedRetained = retainedMacroCraters.append(record);
            if (!appendedRetained) {
                throw std::runtime_error(appendedRetained.error());
            }
            registerActiveFootprint(ActiveMacroCraterFootprint{
                .centerDirectionX = newCenterX,
                .centerDirectionY = newCenterY,
                .centerDirectionZ = newCenterZ,
                .rimRadiusMeters = newRimRadiusMeters,
                .channelIndex = appendedIndex,
                .retired = false,
            });
            ++summary.newlyFormedMacroCraterCount;
        }
    }

    if (anyMacroCraterOverprinted) {
        history::PagedHistoryChannel<ImpactCraterRecord> compactedMacroCraters{};
        compactedMacroCraters.setMaximumRecordCount(retainedMacroCraters.maximumRecordCount());
        for (const auto& active : activeFootprints) {
            if (!active.retired && active.channelIndex < retainedMacroCraters.size()) {
                if (auto compacted = compactedMacroCraters.append(retainedMacroCraters[active.channelIndex]);
                    !compacted) {
                    throw std::runtime_error(compacted.error());
                }
            }
        }
        retainedMacroCraters = std::move(compactedMacroCraters);
    }

    // 4. Enforce explicit retention cap only when requested below the high technical safety guard.
    const std::uint32_t retentionLimit =
        std::min(inputs.maximumMacroCraterRetentionCount, defaultMaximumTechnicalMacroCraterCount);
    const std::vector<ImpactCraterRecord> evictedCraters =
        extractExcessMacroCratersForBaking(retainedMacroCraters, retentionLimit, characteristicCellSpacingMeters);
    for (const ImpactCraterRecord& evictedCrater : evictedCraters) {
        bakeImpactCraterIntoSurfaceGrid(surfaceGrid, inputs.planetRadiusMeters, evictedCrater, catalogInOut,
                                        surfaceFeedbackOut, &footprintScratch);
        ++summary.evictedAndBakedMacroCraterCount;
    }

    transactionGuard.commit();
    catalogInOut.cumulativeBolideCount += summary.stepBolideCount;
    catalogInOut.cumulativeImpactorAccretedMassKilograms += summary.stepImpactorAccretedMassKilograms;
    catalogInOut.cumulativeImpactorDeliveredKineticEnergyJoules += summary.stepImpactorDeliveredKineticEnergyJoules;
    catalogInOut.cumulativeImpactMeltVolumeCubicMeters += summary.stepImpactMeltVolumeCubicMeters;
    catalogInOut.macroCraters = std::move(retainedMacroCraters);
    catalogInOut.elapsedBombardmentSeconds = endSeconds;
    ++catalogInOut.completedStepCount;
    summary.survivingMacroCraterCount = static_cast<std::uint32_t>(catalogInOut.macroCraters.size());
    return summary;
}

const ImpactCraterRecord* findSurvivingMacroCraterByEventIdentifier(const ImpactCraterCatalog& catalog,
                                                                    std::uint64_t historyEventIdentifier) noexcept {
    if (historyEventIdentifier == history::invalidHistoryEventIdentifier) {
        return nullptr;
    }
    for (std::size_t index = 0U; index < catalog.macroCraters.size(); ++index) {
        const ImpactCraterRecord& candidate = catalog.macroCraters[index];
        if (candidate.historyEventIdentifier == historyEventIdentifier) {
            return &candidate;
        }
    }
    return nullptr;
}

const ImpactCraterRecord* findCraterBirthRecordByEventIdentifier(const ImpactCraterCatalog& catalog,
                                                                 std::uint64_t historyEventIdentifier) noexcept {
    if (historyEventIdentifier == history::invalidHistoryEventIdentifier || catalog.craterBirthRecords.empty()) {
        return nullptr;
    }
    const std::size_t index = catalog.craterBirthRecords.lowerBoundByKey(historyEventIdentifier,
                                                                         [](const ImpactCraterRecord& record) noexcept {
                                                                             return record.historyEventIdentifier;
                                                                         });
    if (index >= catalog.craterBirthRecords.size()) {
        return nullptr;
    }
    const ImpactCraterRecord& candidate = catalog.craterBirthRecords[index];
    return candidate.historyEventIdentifier == historyEventIdentifier ? &candidate : nullptr;
}

const ImpactCraterRecord* findCraterBirthRecordByPayloadIndex(const ImpactCraterCatalog& catalog,
                                                              std::uint64_t payloadChannelIndex) noexcept {
    if (payloadChannelIndex == history::invalidHistoryPayloadIndex ||
        payloadChannelIndex >= catalog.craterBirthRecords.size()) {
        return nullptr;
    }
    return &catalog.craterBirthRecords[static_cast<std::size_t>(payloadChannelIndex)];
}

} // namespace derivean::simulation::crustalImpacts
