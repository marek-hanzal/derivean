#include "planet/initialization/fn/ResolveInitialMantleTemperatureField.hpp"

#include "sphere/type/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::planet {

// Solves the exact SPD screened Helmholtz equilibrium (M + L^2 * L_scvt) x = M * rhs via Conjugate Gradient
// so initial broadUpperMantleDeltaKelvin starts in exact equilibrium with the runtime Helmholtz PDE (~24 iterations).
void resolveInitialMantleTemperatureField(
    const sphere::VoronoiSphereGrid& grid,
    const std::vector<double>& seedFieldKelvin,
    double screeningLengthMeters,
    std::vector<double>& equilibriumFieldKelvin
) {
    const std::uint32_t cellCount = grid.totalCellCount;
    equilibriumFieldKelvin = seedFieldKelvin;
    if (screeningLengthMeters <= 0.0 || cellCount == 0U || seedFieldKelvin.size() < cellCount) {
        return;
    }
    const double lengthSquared = screeningLengthMeters * screeningLengthMeters;
    auto applyOperator = [&](const std::vector<double>& inputField, std::vector<double>& operatorField) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            operatorField[cellIndex] = grid.cellAreasSquareMeters[cellIndex] * inputField[cellIndex];
        }
        for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
            const double weight = lengthSquared * (edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0));
            const double difference = weight * (inputField[edge.firstCellIndex] - inputField[edge.secondCellIndex]);
            operatorField[edge.firstCellIndex] += difference;
            operatorField[edge.secondCellIndex] -= difference;
        }
    };

    // Start from the exact area-weighted global mean (zero-frequency exact eigenmode).
    double weightedSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        weightedSum += seedFieldKelvin[cellIndex] * grid.cellAreasSquareMeters[cellIndex];
    }
    const double globalMean =
        (grid.totalSurfaceAreaSquareMeters > 0.0) ? (weightedSum / grid.totalSurfaceAreaSquareMeters) : 0.0;
    std::fill(equilibriumFieldKelvin.begin(), equilibriumFieldKelvin.end(), globalMean);

    std::vector<double> residual(cellCount, 0.0);
    std::vector<double> direction(cellCount, 0.0);
    std::vector<double> operatorDirection(cellCount, 0.0);
    double residualNormSquared = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        residual[cellIndex] = grid.cellAreasSquareMeters[cellIndex] * (seedFieldKelvin[cellIndex] - globalMean);
        direction[cellIndex] = residual[cellIndex];
        residualNormSquared += residual[cellIndex] * residual[cellIndex];
    }
    const double initialNormSquared = residualNormSquared;
    if (initialNormSquared <= 1.0e-30) {
        return;
    }

    for (int iterationIndex = 0; iterationIndex < 48; ++iterationIndex) {
        applyOperator(direction, operatorDirection);
        double directionOperatorProduct = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            directionOperatorProduct += direction[cellIndex] * operatorDirection[cellIndex];
        }
        if (directionOperatorProduct <= 1.0e-30) {
            break;
        }
        const double stepScale = residualNormSquared / directionOperatorProduct;
        double nextResidualNormSquared = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            equilibriumFieldKelvin[cellIndex] += stepScale * direction[cellIndex];
            residual[cellIndex] -= stepScale * operatorDirection[cellIndex];
            nextResidualNormSquared += residual[cellIndex] * residual[cellIndex];
        }
        if (nextResidualNormSquared <= initialNormSquared * 1.0e-12) {
            break;
        }
        const double directionScale = nextResidualNormSquared / residualNormSquared;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            direction[cellIndex] = residual[cellIndex] + directionScale * direction[cellIndex];
        }
        residualNormSquared = nextResidualNormSquared;
    }
}

} // namespace derivean::simulation::planet
