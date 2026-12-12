#include "mantle-flow/fn/Flow.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::mantle {

// Resolve residual roundoff on a spanning tree. Sum the discarded
// divergence from leaves toward the root, never through an external face.
bool balanceFluxes(FlowState& state) {
    const auto& matrix = state.levels.front();
    const auto depths = matrix.depths;
    const auto columns = matrix.firstSide.size() - 1;
    Field residual(columns * depths);
    double maximum = 0.0;
    for (std::size_t side = 0; side < matrix.sides.size(); side += 2) {
        const auto first = matrix.neighbour[side + 1] * depths;
        const auto second = matrix.neighbour[side] * depths;
        for (std::size_t depth = 0; depth < depths; ++depth) {
            const double flow = state.lateral[side / 2 * depths + depth];
            if (!std::isfinite(flow)) {
                return false;
            }
            maximum = std::max(maximum, std::abs(flow));
            residual[first + depth] += flow;
            residual[second + depth] -= flow;
        }
    }
    std::vector<std::size_t> order{0};
    std::vector<std::size_t> parent(columns, matrix.sides.size());
    for (std::size_t index = 0; index < order.size(); ++index) {
        const auto column = order[index];
        for (auto cursor = matrix.firstSide[column]; cursor < matrix.firstSide[column + 1]; ++cursor) {
            const auto side = matrix.sides[cursor];
            const auto neighbour = matrix.neighbour[side];
            if (neighbour != 0 && parent[neighbour] == matrix.sides.size()) {
                order.push_back(neighbour);
                parent[neighbour] = side;
            }
        }
    }
    if (order.size() != columns) {
        return false;
    }
    // A cross-column correction uses the most conductive depth on the edge.
    double correction = 0;
    for (auto count = columns; count > 1; --count) {
        const auto column = order[count - 1];
        const auto side = parent[column];
        const auto target = matrix.neighbour[side ^ 1U];
        const auto begin = matrix.incoming.begin() + side * depths;
        const auto depth = std::max_element(begin, begin + depths) - begin;
        double total = 0;
        for (std::size_t layer = 0; layer < depths; ++layer) {
            total += residual[column * depths + layer];
        }
        state.lateral[side / 2 * depths + depth] += (side % 2 == 0 ? total : -total);
        residual[column * depths + depth] -= total;
        residual[target * depths + depth] += total;
        correction = std::max(correction, std::abs(total));
    }
    for (std::size_t column = 0; column < columns; ++column) {
        double flow = 0;
        for (std::size_t depth = 0; depth + 1 < depths; ++depth) {
            const auto row = column * depths + depth;
            flow += residual[row];
            correction = std::max(correction, std::abs(state.outward[row] - flow));
            state.outward[row] = flow;
        }
    }
    return std::isfinite(correction) && correction <= 1e-6 * maximum;
}

} // namespace derivean::simulation::mantle
