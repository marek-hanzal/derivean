#include "column-fracture/fn/EvolveColumnFracture.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnFracture {
namespace {

// Exact positive depth-integrated Gravitational Potential Energy U_GPE [N/m] down to common compensation depth Z_c:
//   1. Pratt mantle buoyancy:  +0.5 * rho_m * g * alpha_V * (T_m - T_ref) * Z_c^2
//   2. Linear conductive lid:  -1/6 * rho_m * g * alpha_V * max(0, T_m - T_s) * H_L^2  (Turcotte & Schubert Eq. 6.382)
//   3. Airy crustal spreading: +0.5 * g * sum_k Delta_rho_k * (1 - Delta_rho_k/rho_m) * H_k^2 (Artyushkov 1973)
// Higher U_GPE pushes outward toward lower U_GPE (hot plumes, thin ridges, and thick felsic continents spread outward).
[[nodiscard]] double computeColumnGravitationalPotentialEnergyNewtonsPerMeter(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    double referenceMantleTemperatureKelvin) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double alpha = planetColumns::mantleThermalExpansionCoefficientPerKelvin;
    constexpr double compensationDepth = planetColumns::isostaticCompensationDepthMeters;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;

    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double coolingContrast = std::max(0.0, mantleTemperature - columns.surfaceTemperatureKelvin[columnIndex]);
    const double lithosphereThickness = std::min(columns.lithosphereThicknessMeters[columnIndex], compensationDepth);

    const double mantlePrattPotential = 0.5 * mantleDensity * gravity * alpha *
                                        (mantleTemperature - referenceMantleTemperatureKelvin) * compensationDepth *
                                        compensationDepth;
    const double conductiveLidPotential =
        -(1.0 / 6.0) * mantleDensity * gravity * alpha * coolingContrast * lithosphereThickness * lithosphereThickness;

    const double basaltDeficit = mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const double felsicDeficit = mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const double keelDeficit = planetColumns::cratonicKeelDensityDeficitKilogramsPerCubicMeter;
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const double keelThickness = columns.cratonicKeelThicknessMeters[columnIndex];

    const double crustalSpreadingPotential =
        0.5 * gravity *
        (basaltDeficit * (1.0 - basaltDeficit / mantleDensity) * basaltThickness * basaltThickness +
         felsicDeficit * (1.0 - felsicDeficit / mantleDensity) * felsicThickness * felsicThickness +
         keelDeficit * (1.0 - keelDeficit / mantleDensity) * keelThickness * keelThickness);
    return mantlePrattPotential + conductiveLidPotential + crustalSpreadingPotential;
}

} // namespace

std::expected<ColumnFractureStepSummary, std::string> evolveColumnFracture(
    planetColumns::PlanetColumns& columns, std::span<const double> previousBrittleThicknessMeters,
    std::span<const double> previousBrittleStrainIntegralsMeters, const time::PhysicalInterval& interval,
    std::stop_token cancellation, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column fracture evolution requires initialized PlanetColumns");
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    if (previousBrittleThicknessMeters.size() != cellCount ||
        previousBrittleStrainIntegralsMeters.size() != cellCount) {
        return std::unexpected("Column fracture evolution requires matching previous brittle state arrays");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column fracture evolution requires a positive step duration");
    }
    const double endSeconds = interval.beginSeconds.toDouble() + durationSeconds;

    // 1. Compute solid-angle-weighted mean mantle temperature for common-depth Pratt GPE reference.
    world::CompensatedSum weightedMantleSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
        world::accumulate(weightedMantleSum, solidAngle * columns.mantleTemperatureKelvin[cellIndex]);
        world::accumulate(solidAngleSum, solidAngle);
    }
    const double totalSolidAngle = world::combined(solidAngleSum);
    const double referenceMantleTemperature =
        totalSolidAngle > 0.0 ? (world::combined(weightedMantleSum) / totalSolidAngle) : 1600.0;

    // 2. Evaluate smooth brittle thickness, exact depth-integrated thermal strain, GPE, and dt-free shell foundation.
    std::vector<double> brittleThicknessMeters(cellCount, 0.0);
    std::vector<double> currentBrittleStrainIntegralsMeters(cellCount, 0.0);
    std::vector<double> relaxationTemperaturesKelvin(cellCount, brittleDuctileTransitionTemperatureKelvin);
    std::vector<double> columnCrustThicknessMeters(cellCount, 0.0);
    std::vector<double> columnCrustDensity(cellCount, planetColumns::referenceBasaltDensityKilogramsPerCubicMeter);
    std::vector<double> columnGpePotential(cellCount, 0.0);
    std::vector<double> cellFoundationStiffness(cellCount, 0.0);

    const double transferLengthMeters =
        std::max(1.0, membraneTransferLengthRadiusFraction * columns.parameters.referenceRadiusMeters);
    const double inverseTransferLengthSquared = 1.0 / (transferLengthMeters * transferLengthMeters);

    double maximumBrittleThickness = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double thickness = computeBrittleLithosphereThicknessMeters(
            columns.lithosphereThicknessMeters[cellIndex], columns.surfaceTemperatureKelvin[cellIndex],
            columns.mantleTemperatureKelvin[cellIndex], columns.surfaceLiquidFraction[cellIndex]);
        brittleThicknessMeters[cellIndex] = thickness;
        maximumBrittleThickness = std::max(maximumBrittleThickness, thickness);
        currentBrittleStrainIntegralsMeters[cellIndex] =
            computeBrittleThermalStrainIntegralMeters(thickness, columns.surfaceTemperatureKelvin[cellIndex]);
        relaxationTemperaturesKelvin[cellIndex] = computeBrittleRelaxationTemperatureKelvin(
            columns.surfaceTemperatureKelvin[cellIndex], columns.mantleTemperatureKelvin[cellIndex],
            columns.surfaceLiquidFraction[cellIndex]);

        const double basaltThickness = columns.basaltThicknessMeters[cellIndex];
        const double felsicThickness = columns.felsicThicknessMeters[cellIndex];
        const double crustThickness = basaltThickness + felsicThickness;
        columnCrustThicknessMeters[cellIndex] = crustThickness;
        if (crustThickness > 0.0) {
            const double crustMass = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex];
            const double area = grid.cellAreasSquareMeters[cellIndex];
            columnCrustDensity[cellIndex] = area > 0.0 ? (crustMass / (crustThickness * area))
                                                       : planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        }

        columnGpePotential[cellIndex] =
            computeColumnGravitationalPotentialEnergyNewtonsPerMeter(columns, cellIndex, referenceMantleTemperature);
        // dt-independent spherical-shell membrane foundation stiffness k_shell * A = (E * H_b / l_shell^2) * A.
        cellFoundationStiffness[cellIndex] = lithosphereYoungModulusPascals * std::max(thickness, 1.0) *
                                             inverseTransferLengthSquared * grid.cellAreasSquareMeters[cellIndex];
    }

    if (!(maximumBrittleThickness > 1.0)) {
        std::fill(columns.edgeElasticStrain.begin(), columns.edgeElasticStrain.end(), 0.0);
        std::fill(columns.edgeDamage.begin(), columns.edgeDamage.end(), 0.0);
        std::fill(columns.edgeFractureTimeSeconds.begin(), columns.edgeFractureTimeSeconds.end(), -1.0);
        std::fill(columns.tectonicStressPascals.begin(), columns.tectonicStressPascals.end(), 0.0);
        std::fill(columns.strainRatePerSecond.begin(), columns.strainRatePerSecond.end(), 0.0);
        std::fill(columns.brittleDamage.begin(), columns.brittleDamage.end(), 0.0);
        return ColumnFractureStepSummary{};
    }

    // 3. Smooth dt-independent Maxwell exponential integration of thermal eigenstrain & Zener-pinned damage annealing.
    std::vector<double> edgeBrittleThickness(edgeCount, 0.0);
    std::vector<double> edgeYieldStrengthPascals(edgeCount, 0.0);
    std::vector<double> edgeInitialDamage(columns.edgeDamage);
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t first = edge.firstCellIndex;
        const std::uint32_t second = edge.secondCellIndex;
        const double thickness = 0.5 * (brittleThicknessMeters[first] + brittleThicknessMeters[second]);
        edgeBrittleThickness[edgeIndex] = thickness;

        const double meanRelaxTemp = 0.5 * (relaxationTemperaturesKelvin[first] + relaxationTemperaturesKelvin[second]);
        const double maxwellSeconds = computeMaxwellRelaxationSeconds(meanRelaxTemp);
        const double dimensionlessMaxwell = durationSeconds / std::max(maxwellSeconds, 1.0);
        const double relaxationDecay = std::exp(-dimensionlessMaxwell);
        const double phiOne = evaluateExponentialIntegratorPhiOne(dimensionlessMaxwell);

        // Exact telescoping depth-integrated thermal strain increment (smoothly reversible on warming or thinning).
        const double previousEdgeThickness =
            0.5 * (previousBrittleThicknessMeters[first] + previousBrittleThicknessMeters[second]);
        const double deltaStrainIntegral =
            0.5 * ((currentBrittleStrainIntegralsMeters[first] - previousBrittleStrainIntegralsMeters[first]) +
                   (currentBrittleStrainIntegralsMeters[second] - previousBrittleStrainIntegralsMeters[second]));
        const double previousIntegral = columns.edgeElasticStrain[edgeIndex] * previousEdgeThickness;
        const double nextIntegral = previousIntegral * relaxationDecay + deltaStrainIntegral * phiOne;
        columns.edgeElasticStrain[edgeIndex] = thickness > 1.0 ? (nextIntegral / thickness) : 0.0;

        // Smooth Bercovici & Ricard (2012, 2014) thermally activated damage healing with Zener pinning (no hard
        // zeroing).
        const double healingSeconds =
            computeDamageHealingTimescaleSeconds(meanRelaxTemp, columns.edgeDamage[edgeIndex]);
        columns.edgeDamage[edgeIndex] =
            std::clamp(columns.edgeDamage[edgeIndex] * std::exp(-durationSeconds / std::max(healingSeconds, 1.0)), 0.0,
                       maximumDamageValue);

        const double edgeCrustThickness =
            0.5 * (columnCrustThicknessMeters[first] + columnCrustThicknessMeters[second]);
        const double edgeCrustDensity = 0.5 * (columnCrustDensity[first] + columnCrustDensity[second]);
        const double baseByerleeStrength =
            computeLayeredByerleeNormalFaultStrengthPascals(thickness, edgeCrustThickness, edgeCrustDensity, gravity);
        edgeYieldStrengthPascals[edgeIndex] = baseByerleeStrength * columns.edgeStrengthFactor[edgeIndex];
    }

    // 4. Staggered elastic-brittle fracture cascade with Kachanov/Bourdin-Francfort-Marigo undamaged driving stress.
    MembraneSolverWorkspace workspace{};
    workspace.initializeGeometry(grid);
    std::vector<double> edgeSpringStiffness(edgeCount, 0.0);
    std::vector<double> edgeUndamagedStressPascals(edgeCount, 0.0);
    std::vector<double> edgeMacroscopicStressPascals(edgeCount, 0.0);
    std::vector<double> edgeOpeningStrain(edgeCount, 0.0);
    std::vector<std::pair<double, std::size_t>> failingEdges;
    failingEdges.reserve(edgeCount / 8U);

    // 1D crack-front scaling: proportional to sqrt(edgeCount) (~1/dx), resolution-consistent across L1..L7.
    const std::size_t maximumEdgesPerPass =
        std::max<std::size_t>(1U, static_cast<std::size_t>(std::ceil(oneDimensionalCrackBatchFactor *
                                                                     std::sqrt(static_cast<double>(edgeCount)))));

    ColumnFractureStepSummary summary{};
    for (std::uint32_t cascadePass = 0U; cascadePass < maximumFractureCascadePasses; ++cascadePass) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Column fracture evolution cancelled");
        }
        summary.cascadePassesExecuted = cascadePass + 1U;

        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const double stiffnessFactor = computeDegradedStiffnessFactor(columns.edgeDamage[edgeIndex]);
            edgeSpringStiffness[edgeIndex] = biaxialMembraneFactor * stiffnessFactor * lithosphereYoungModulusPascals *
                                             edgeBrittleThickness[edgeIndex] *
                                             (edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0));
        }

        // Exact variational driving forces: thermoelastic pre-strain + outward GPE gradient (U_self - U_neighbor).
        detail::dispatchCellChunks(
            cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
                for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
                    core::Vector3Double force{};
                    const double potentialSelf = columnGpePotential[cellIndex];
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        const auto& edge = grid.edges[edgeIndex];
                        const bool isFirst = (edge.firstCellIndex == cellIndex);
                        const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
                        const auto& tangent = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;

                        const double thermalPullNewtons = edgeSpringStiffness[edgeIndex] * edge.centerDistanceMeters *
                                                          columns.edgeElasticStrain[edgeIndex];
                        const double gpePushNewtons =
                            0.5 * (potentialSelf - columnGpePotential[neighborIndex]) * edge.edgeLengthMeters;
                        force =
                            core::addVectors(force, core::scaleVector(tangent, thermalPullNewtons + gpePushNewtons));
                    }
                    const auto& normal = grid.cellDirections[cellIndex];
                    const double normalProjection = core::computeDotProduct(force, normal);
                    workspace.rightHandSideNewtons[cellIndex] =
                        core::subtractVectors(force, core::scaleVector(normal, normalProjection));
                }
            });

        const double solveTolerance = (cascadePass + 1U == maximumFractureCascadePasses)
                                          ? membraneSolverFinalTolerance
                                          : membraneSolverCascadeTolerance;
        const auto solveReport =
            solveMatrixFreeMembraneEquilibrium(grid, cellFoundationStiffness, edgeSpringStiffness, workspace,
                                               maximumMembraneSolverIterations, solveTolerance, workQueue);
        summary.totalLinearSolverIterations += solveReport.iterations;

        // Evaluate exact variational AT1 phase-field fracture driving force (Pham, Amor, Marigo & Maurini 2011;
        // Bourdin, Francfort & Marigo 2008):
        //   W(eps, D) = 0.5 * (1 - D)^2 * E_eff * eps^2 + (sigma_y^2 / (2 E_eff)) * D
        //   dW/dD < 0  <==>  eta = (1 - D) * (sigma_tilde / sigma_y)^2 > 1
        //   Equilibrium damage D*(eps) = 1 - (sigma_y / sigma_tilde)^2 (C^0 continuous at yield, zero hardening).
        failingEdges.clear();
        double maximumDrivingRatio = 0.0;
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const double openingMeters =
                computeEdgeNormalOpeningMeters(edge, workspace.displacementMeters[edge.firstCellIndex],
                                               workspace.displacementMeters[edge.secondCellIndex]);
            const double openingStrain = openingMeters / std::max(edge.centerDistanceMeters, 1.0);
            edgeOpeningStrain[edgeIndex] = openingStrain;

            const double totalStrain = openingStrain + columns.edgeElasticStrain[edgeIndex];
            const double undamagedStress = biaxialMembraneFactor * lithosphereYoungModulusPascals * totalStrain;
            const double stiffnessFactor = computeDegradedStiffnessFactor(columns.edgeDamage[edgeIndex]);
            edgeUndamagedStressPascals[edgeIndex] = undamagedStress;
            edgeMacroscopicStressPascals[edgeIndex] = stiffnessFactor * undamagedStress;

            const double yieldStrength = edgeYieldStrengthPascals[edgeIndex];
            const double currentDamage = columns.edgeDamage[edgeIndex];
            if (currentDamage < maximumDamageValue - 1.0e-3 && edgeBrittleThickness[edgeIndex] > 1.0 &&
                yieldStrength > 1.0 && undamagedStress > yieldStrength) {
                const double stressRatio = undamagedStress / yieldStrength;
                const double variationalDrivingRatio = (1.0 - currentDamage) * stressRatio * stressRatio;
                if (variationalDrivingRatio > 1.0 + 1.0e-4) {
                    const double equilibriumDamage =
                        std::clamp(1.0 - 1.0 / (stressRatio * stressRatio), 0.0, maximumDamageValue);
                    if (equilibriumDamage > currentDamage + 1.0e-4) {
                        maximumDrivingRatio = std::max(maximumDrivingRatio, variationalDrivingRatio);
                        failingEdges.emplace_back(variationalDrivingRatio, edgeIndex);
                    }
                }
            }
        }

        if (failingEdges.empty()) {
            break;
        }

        // Uniform failure check: if all unstable edges sit within the top localization band (e.g. uniform sphere),
        // advance symmetrically together without any seed == 0 special-casing; otherwise localize to peak crack tips.
        const double thresholdRatio = std::max(1.0, fractureLocalizationBandFraction * maximumDrivingRatio);
        const bool allWithinLocalizationBand =
            std::all_of(failingEdges.begin(), failingEdges.end(), [thresholdRatio](const auto& item) noexcept {
                return item.first >= thresholdRatio;
            });

        if (!allWithinLocalizationBand) {
            std::ranges::sort(failingEdges, [](const auto& left, const auto& right) noexcept {
                if (left.first != right.first) {
                    return left.first > right.first;
                }
                return left.second < right.second;
            });
        }

        std::size_t appliedFailures = 0U;
        for (const auto& [drivingRatio, edgeIndex] : failingEdges) {
            if (!allWithinLocalizationBand &&
                (drivingRatio < thresholdRatio || appliedFailures >= maximumEdgesPerPass)) {
                break;
            }
            const double previousDamage = columns.edgeDamage[edgeIndex];
            const double stressRatio = edgeUndamagedStressPascals[edgeIndex] / edgeYieldStrengthPascals[edgeIndex];
            const double equilibriumDamage =
                std::clamp(1.0 - 1.0 / (stressRatio * stressRatio), previousDamage, maximumDamageValue);
            if (equilibriumDamage > previousDamage + 1.0e-5) {
                columns.edgeDamage[edgeIndex] = equilibriumDamage;
                if (columns.edgeFractureTimeSeconds[edgeIndex] < 0.0 && equilibriumDamage >= 0.50) {
                    columns.edgeFractureTimeSeconds[edgeIndex] = endSeconds;
                    ++summary.newlyFracturedEdgeCount;
                }
                ++appliedFailures;
            }
        }
        if (appliedFailures == 0U) {
            break;
        }
    }

    // 5. Project macroscopic stress, damage, and active strain rate (damage change + fault opening) onto columns.
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        if (columns.edgeDamage[edgeIndex] >= 0.10) {
            ++summary.activeDamagedEdgeCount;
        }
        summary.maximumEdgeDamage = std::max(summary.maximumEdgeDamage, columns.edgeDamage[edgeIndex]);
        summary.maximumTensileStressPascals =
            std::max(summary.maximumTensileStressPascals, edgeMacroscopicStressPascals[edgeIndex]);
    }

    detail::dispatchCellChunks(cellCount, workQueue, [&](std::size_t, std::uint32_t begin, std::uint32_t end) noexcept {
        for (std::uint32_t cellIndex = begin; cellIndex < end; ++cellIndex) {
            double peakStress = 0.0;
            double peakDamage = 0.0;
            double peakInelasticStrain = 0.0;
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                peakStress = std::max(peakStress, std::abs(edgeMacroscopicStressPascals[edgeIndex]));
                peakDamage = std::max(peakDamage, columns.edgeDamage[edgeIndex]);
                const double damageDelta = std::max(0.0, columns.edgeDamage[edgeIndex] - edgeInitialDamage[edgeIndex]);
                const double activeOpening =
                    columns.edgeDamage[edgeIndex] * std::max(0.0, edgeOpeningStrain[edgeIndex]);
                const double plasticRelease = damageDelta * std::max(0.0, columns.edgeElasticStrain[edgeIndex]);
                peakInelasticStrain = std::max(peakInelasticStrain, std::max(activeOpening, plasticRelease));
            }
            columns.tectonicStressPascals[cellIndex] = peakStress;
            columns.brittleDamage[cellIndex] = peakDamage;
            columns.strainRatePerSecond[cellIndex] = peakInelasticStrain / durationSeconds;
        }
    });
    for (const double strainRate : columns.strainRatePerSecond) {
        summary.maximumStrainRatePerSecond = std::max(summary.maximumStrainRatePerSecond, strainRate);
    }
    return summary;
}

} // namespace derivean::simulation::columnFracture
