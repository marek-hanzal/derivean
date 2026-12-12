#pragma once

#include "mantle-solve/schema/Stencil.hpp"
#include "planet/schema/StepProgress.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <span>

namespace derivean::simulation::mantle {

using Levels = std::vector<Stencil>;
using Field = std::vector<double>;

[[nodiscard]] inline bool validSide(const sphere::VoronoiSphereEdge& edge, std::size_t columns) {
    return edge.firstCellIndex < columns && edge.secondCellIndex < columns &&
           edge.firstCellIndex != edge.secondCellIndex;
}

void assignColumnTeam(Stencil& level, const std::shared_ptr<ColumnTeam>& team);
[[nodiscard]] Levels makeLevels(const sphere::VoronoiSphereGrid& grid, std::size_t depths);
[[nodiscard]] bool factor(Levels& levels, bool pressure);
void multiply(const Stencil& matrix, const Field& input, Field& output);
void precondition(std::span<Stencil> levels, const Field& load, Field& result);
// Factor once for all right-hand sides of the same pressure operator.
[[nodiscard]] bool solvePressure(Levels& levels, const Field& load, Field& pressure, planet::StepProgress* progress);
[[nodiscard]] bool solveTransport(Levels& levels, const Field& load, Field& result, planet::StepProgress* progress);

} // namespace derivean::simulation::mantle
