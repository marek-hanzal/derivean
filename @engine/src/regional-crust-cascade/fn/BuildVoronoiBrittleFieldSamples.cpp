// Cohesive single-owner Voronoi neighborhood sample builder (~302 lines): collects the 3-ring stress frames, fits
// 1-ring weighted least-squares tangent gradients and symmetric tangent Hessians for quadratic-exact Shepard fields.
#include "regional-crust-cascade/fn/EvaluateSmoothVoronoiScalarField.hpp"

#include "regional-crust-cascade/fn/EvaluateVoronoiCellStressFrame.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"
#include "regional-crust-cascade/fn/RegionalVoronoiNeighborhoodHelpers.hpp"
#include "vector/fn/GeographicTangents.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::engine::regionalCrustCascade {
namespace {

struct CachedVoronoiCellSummary {
    std::uint32_t cellIndex = 0U;
    double elevationMeters = 0.0;
    double crustalThicknessMeters = 12'000.0;
    double compressionActivity = 0.0;
    double riftActivity = 0.0;
    double compressionThrowActivity = 0.0;
    double riftThrowActivity = 0.0;
    double plasticDamage = 0.0;
    double escarpmentActivity = 0.0;
    double throwCapacityMeters = 0.0;
    double flexuralSpacingMeters = 4'800.0;
    double caprockCompetence = 0.75;
    core::Vector3Double eastUnit{0.0, 1.0, 0.0};
    core::Vector3Double northUnit{0.0, 0.0, 1.0};
    core::Vector3Double elevationGradient{0.0, 0.0, 0.0};
    core::Vector3Double crustalThicknessGradient{0.0, 0.0, 0.0};
    core::Vector3Double compressionActivityGradient{0.0, 0.0, 0.0};
    core::Vector3Double riftActivityGradient{0.0, 0.0, 0.0};
};

struct LocalGramSystem2D {
    double gramEastEast = 0.0;
    double gramEastNorth = 0.0;
    double gramNorthNorth = 0.0;
    double determinant = 0.0;
    std::uint8_t neighborCount = 0U;
    std::array<std::uint32_t, 6U> neighborIndices{};
    std::array<double, 6U> offsetEast{};
    std::array<double, 6U> offsetNorth{};
    std::array<double, 6U> weight{};
};

[[nodiscard]] LocalGramSystem2D buildLocalGramSystem(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                     std::uint32_t cellIndex, const core::Vector3Double& eastUnit,
                                                     const core::Vector3Double& northUnit,
                                                     double planetRadiusMeters) noexcept {
    LocalGramSystem2D system{};
    const core::Vector3Double cellDirection = surfaceGrid.cellDirections[cellIndex];
    const std::uint8_t rawCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < rawCount; ++slot) {
        const std::uint32_t neighborIndex = surfaceGrid.cellNeighborIndices[cellIndex][slot];
        if (neighborIndex >= surfaceGrid.totalCellCount) {
            continue;
        }
        const core::Vector3Double chordMeters = core::scaleVector(
            core::subtractVectors(surfaceGrid.cellDirections[neighborIndex], cellDirection), planetRadiusMeters);
        const double east = core::computeDotProduct(chordMeters, eastUnit);
        const double north = core::computeDotProduct(chordMeters, northUnit);
        const double distanceSquared = east * east + north * north;
        if (!(distanceSquared > 1.0)) {
            continue;
        }
        const double inverseDistanceSquared = 1.0 / distanceSquared;
        const std::uint8_t outSlot = system.neighborCount++;
        system.neighborIndices[outSlot] = neighborIndex;
        system.offsetEast[outSlot] = east;
        system.offsetNorth[outSlot] = north;
        system.weight[outSlot] = inverseDistanceSquared;
        system.gramEastEast += inverseDistanceSquared * east * east;
        system.gramEastNorth += inverseDistanceSquared * east * north;
        system.gramNorthNorth += inverseDistanceSquared * north * north;
    }
    system.determinant = system.gramEastEast * system.gramNorthNorth - system.gramEastNorth * system.gramEastNorth;
    return system;
}

inline void solveGramPair(const LocalGramSystem2D& system, double rightEast, double rightNorth, double& gradientEastOut,
                          double& gradientNorthOut) noexcept {
    if (!(system.determinant > 1.0e-24)) {
        gradientEastOut = 0.0;
        gradientNorthOut = 0.0;
        return;
    }
    const double inverseDeterminant = 1.0 / system.determinant;
    gradientEastOut = (system.gramNorthNorth * rightEast - system.gramEastNorth * rightNorth) * inverseDeterminant;
    gradientNorthOut = (-system.gramEastNorth * rightEast + system.gramEastEast * rightNorth) * inverseDeterminant;
}

} // namespace

VoronoiBrittleSampleBuildResult buildVoronoiBrittleFieldSamples(
    const RegionalCrustSourceView& sourceView, const simulation::crustalSurface::SpeciesPropertyLookup& speciesLookup,
    std::span<const std::uint32_t> touchedVoronoiCells) {
    VoronoiBrittleSampleBuildResult result{};
    if (sourceView.surfaceGrid == nullptr || touchedVoronoiCells.empty()) {
        return result;
    }

    const auto& surfaceGrid = *sourceView.surfaceGrid;
    const auto candidateCells = collectExpandedVoronoiNeighborhood(surfaceGrid, touchedVoronoiCells);
    if (candidateCells.empty()) {
        return result;
    }
    const auto gradientRingCells = collectExpandedVoronoiNeighborhood(surfaceGrid, candidateCells);
    const auto valueRingCells = collectExpandedVoronoiNeighborhood(surfaceGrid, gradientRingCells);

    std::vector<CachedVoronoiCellSummary> cachedSummaries;
    cachedSummaries.reserve(valueRingCells.size());
    for (const std::uint32_t cellIndex : valueRingCells) {
        const auto cellFields = readRegionalCrustSourceCell(sourceView, speciesLookup, cellIndex);
        const auto stressFrame = evaluateVoronoiCellIntrinsicStressFrame(sourceView, speciesLookup, cellIndex);
        const double compressionFraction = std::max(0.0, stressFrame.smoothConvergence);
        const double extensionFraction = std::max(0.0, -stressFrame.smoothConvergence);
        const double throwCapacityMeters =
            std::clamp(0.055 * stressFrame.totalCrustalThicknessMeters * (0.45 + 0.55 * stressFrame.caprockCompetence),
                       360.0, 1'050.0);
        core::Vector3Double eastUnit{};
        core::Vector3Double northUnit{};
        core::computeGeographicEastNorthTangents(surfaceGrid.cellDirections[cellIndex], eastUnit, northUnit);
        cachedSummaries.push_back(CachedVoronoiCellSummary{
            .cellIndex = cellIndex,
            .elevationMeters = cellFields.elevationMeters,
            .crustalThicknessMeters = stressFrame.totalCrustalThicknessMeters,
            // Purely kinematic non-clipping convergence/extension jets locate plate sutures & rift axes without
            // amplifying local micro-damage perturbations through Hessian inversion; brittleActivity scales throw.
            .compressionActivity = stressFrame.kinematicStrainDrive * compressionFraction,
            .riftActivity = stressFrame.kinematicStrainDrive * extensionFraction,
            .compressionThrowActivity = stressFrame.brittleActivity * compressionFraction,
            .riftThrowActivity = stressFrame.brittleActivity * extensionFraction,
            .plasticDamage = stressFrame.plasticDamage,
            .escarpmentActivity = stressFrame.brittleActivity,
            .throwCapacityMeters = throwCapacityMeters,
            .flexuralSpacingMeters = stressFrame.faultSpacingMeters,
            .caprockCompetence = stressFrame.caprockCompetence,
            .eastUnit = eastUnit,
            .northUnit = northUnit,
        });
    }

    const auto findSummary = [&](std::uint32_t cellIndex) noexcept -> CachedVoronoiCellSummary* {
        const auto iterator =
            std::lower_bound(cachedSummaries.begin(), cachedSummaries.end(), cellIndex,
                             [](const CachedVoronoiCellSummary& entry, std::uint32_t target) noexcept {
                                 return entry.cellIndex < target;
                             });
        return (iterator != cachedSummaries.end() && iterator->cellIndex == cellIndex) ? &(*iterator) : nullptr;
    };

    const double radiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);

    // Pass 1: 1-ring least-squares tangent gradients across the 2-ring neighborhood.
    for (const std::uint32_t cellIndex : gradientRingCells) {
        auto* center = findSummary(cellIndex);
        if (center == nullptr) {
            continue;
        }
        const auto system =
            buildLocalGramSystem(surfaceGrid, cellIndex, center->eastUnit, center->northUnit, radiusMeters);
        double momentElevationEast = 0.0;
        double momentElevationNorth = 0.0;
        double momentThicknessEast = 0.0;
        double momentThicknessNorth = 0.0;
        double momentCompressionEast = 0.0;
        double momentCompressionNorth = 0.0;
        double momentRiftEast = 0.0;
        double momentRiftNorth = 0.0;
        for (std::uint8_t slot = 0U; slot < system.neighborCount; ++slot) {
            const auto* neighbor = findSummary(system.neighborIndices[slot]);
            if (neighbor == nullptr) {
                continue;
            }
            const double weightEast = system.weight[slot] * system.offsetEast[slot];
            const double weightNorth = system.weight[slot] * system.offsetNorth[slot];
            const double deltaElevation = neighbor->elevationMeters - center->elevationMeters;
            const double deltaThickness = neighbor->crustalThicknessMeters - center->crustalThicknessMeters;
            const double deltaCompression = neighbor->compressionActivity - center->compressionActivity;
            const double deltaRift = neighbor->riftActivity - center->riftActivity;
            momentElevationEast += weightEast * deltaElevation;
            momentElevationNorth += weightNorth * deltaElevation;
            momentThicknessEast += weightEast * deltaThickness;
            momentThicknessNorth += weightNorth * deltaThickness;
            momentCompressionEast += weightEast * deltaCompression;
            momentCompressionNorth += weightNorth * deltaCompression;
            momentRiftEast += weightEast * deltaRift;
            momentRiftNorth += weightNorth * deltaRift;
        }
        const auto reconstructGradient = [&](double rightEast, double rightNorth) noexcept {
            double gradientEast = 0.0;
            double gradientNorth = 0.0;
            solveGramPair(system, rightEast, rightNorth, gradientEast, gradientNorth);
            return core::addVectors(core::scaleVector(center->eastUnit, gradientEast),
                                    core::scaleVector(center->northUnit, gradientNorth));
        };
        center->elevationGradient = reconstructGradient(momentElevationEast, momentElevationNorth);
        center->crustalThicknessGradient = reconstructGradient(momentThicknessEast, momentThicknessNorth);
        center->compressionActivityGradient = reconstructGradient(momentCompressionEast, momentCompressionNorth);
        center->riftActivityGradient = reconstructGradient(momentRiftEast, momentRiftNorth);
    }

    // Pass 2: 1-ring symmetric tangent Hessians for candidate cells (exact quadratic reproduction across cell centers).
    result.samples.reserve(candidateCells.size());
    for (const std::uint32_t cellIndex : candidateCells) {
        const auto* center = findSummary(cellIndex);
        if (center == nullptr) {
            continue;
        }
        const double elevationGradientMagnitude = core::computeVectorLength(center->elevationGradient);
        const double elevationStepEstimateMeters =
            elevationGradientMagnitude *
            (sourceView.characteristicCellSpacingMeters > 1'000.0
                 ? sourceView.characteristicCellSpacingMeters
                 : radiusMeters * std::sqrt((4.0 * std::numbers::pi) /
                                            static_cast<double>(std::max(surfaceGrid.totalCellCount, 1U))));
        result.anyActiveBrittleCell = result.anyActiveBrittleCell || (center->escarpmentActivity > 1.0e-5) ||
                                      (elevationStepEstimateMeters > 30.0);
        const auto system =
            buildLocalGramSystem(surfaceGrid, cellIndex, center->eastUnit, center->northUnit, radiusMeters);

        const auto fitHessian = [&](const auto& readGradient) noexcept -> VoronoiTangentHessian2D {
            const core::Vector3Double centerGradient = readGradient(*center);
            const double centerEast = core::computeDotProduct(centerGradient, center->eastUnit);
            const double centerNorth = core::computeDotProduct(centerGradient, center->northUnit);
            double momentEastAlongEast = 0.0;
            double momentEastAlongNorth = 0.0;
            double momentNorthAlongEast = 0.0;
            double momentNorthAlongNorth = 0.0;
            for (std::uint8_t slot = 0U; slot < system.neighborCount; ++slot) {
                const auto* neighbor = findSummary(system.neighborIndices[slot]);
                if (neighbor == nullptr) {
                    continue;
                }
                const core::Vector3Double neighborGradient = readGradient(*neighbor);
                const double deltaEast = core::computeDotProduct(neighborGradient, center->eastUnit) - centerEast;
                const double deltaNorth = core::computeDotProduct(neighborGradient, center->northUnit) - centerNorth;
                const double weightEast = system.weight[slot] * system.offsetEast[slot];
                const double weightNorth = system.weight[slot] * system.offsetNorth[slot];
                momentEastAlongEast += weightEast * deltaEast;
                momentEastAlongNorth += weightNorth * deltaEast;
                momentNorthAlongEast += weightEast * deltaNorth;
                momentNorthAlongNorth += weightNorth * deltaNorth;
            }
            double hessianEastEast = 0.0;
            double hessianEastNorth = 0.0;
            double hessianNorthEast = 0.0;
            double hessianNorthNorth = 0.0;
            solveGramPair(system, momentEastAlongEast, momentEastAlongNorth, hessianEastEast, hessianEastNorth);
            solveGramPair(system, momentNorthAlongEast, momentNorthAlongNorth, hessianNorthEast, hessianNorthNorth);
            return VoronoiTangentHessian2D{
                .eastEast = hessianEastEast,
                .northNorth = hessianNorthNorth,
                .eastNorth = 0.5 * (hessianEastNorth + hessianNorthEast),
            };
        };

        result.samples.push_back(VoronoiBrittleFieldSample{
            .cellIndex = cellIndex,
            .unitDirection = surfaceGrid.cellDirections[cellIndex],
            .eastUnit = center->eastUnit,
            .northUnit = center->northUnit,
            .elevationMeters = center->elevationMeters,
            .elevationGradient = center->elevationGradient,
            .elevationHessian = fitHessian([](const CachedVoronoiCellSummary& entry) noexcept {
                return entry.elevationGradient;
            }),
            .crustalThicknessMeters = center->crustalThicknessMeters,
            .crustalThicknessGradient = center->crustalThicknessGradient,
            .crustalThicknessHessian = fitHessian([](const CachedVoronoiCellSummary& entry) noexcept {
                return entry.crustalThicknessGradient;
            }),
            .compressionActivity = center->compressionActivity,
            .compressionActivityGradient = center->compressionActivityGradient,
            .compressionActivityHessian = fitHessian([](const CachedVoronoiCellSummary& entry) noexcept {
                return entry.compressionActivityGradient;
            }),
            .riftActivity = center->riftActivity,
            .riftActivityGradient = center->riftActivityGradient,
            .riftActivityHessian = fitHessian([](const CachedVoronoiCellSummary& entry) noexcept {
                return entry.riftActivityGradient;
            }),
            .compressionThrowActivity = center->compressionThrowActivity,
            .riftThrowActivity = center->riftThrowActivity,
            .plasticDamage = center->plasticDamage,
            .escarpmentActivity = center->escarpmentActivity,
            .throwCapacityMeters = center->throwCapacityMeters,
            .flexuralSpacingMeters = center->flexuralSpacingMeters,
            .caprockCompetence = center->caprockCompetence,
        });
    }
    return result;
}

} // namespace derivean::engine::regionalCrustCascade
