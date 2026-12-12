#include "mantle-solve/fn/LayeredSystem.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::mantle {
namespace {

void accumulate(const Field& fine, Field& coarse, std::size_t depths, const std::vector<std::size_t>& parent) {
    std::ranges::fill(coarse, 0.0);
    for (std::size_t column = 0; column < parent.size(); ++column) {
        const auto offset = parent[column] * depths;
        if (offset >= coarse.size()) {
            continue;
        }
        for (std::size_t depth = 0; depth < depths; ++depth) {
            coarse[offset + depth] += fine[column * depths + depth];
        }
    }
}

// One Thomas factorization per column. Form the positive remainder directly
// to avoid cancellation across highly conducting radial interfaces.
bool factorLines(Stencil& level, bool pressure) {
    const auto depths = level.depths;
    const auto columns = level.firstSide.size() - 1;
    auto& diagonal = level.inversePivot;
    diagonal = level.storage;
    for (std::size_t column = 0; column < columns; ++column) {
        const auto start = column * depths;
        for (auto cursor = level.firstSide[column]; cursor < level.firstSide[column + 1]; ++cursor) {
            const auto offset = level.sides[cursor] * depths;
            for (std::size_t depth = 0; depth < depths; ++depth) {
                diagonal[start + depth] += level.incoming[offset + depth];
            }
        }
        double retained = 0;
        for (auto row = start; row < start + depths; ++row) {
            const auto remainder = diagonal[row] + level.above[row] * retained;
            const auto pivot = remainder + level.below[row];
            if (pressure && columns == 1 && row + 1 == depths) {
                diagonal[row] = 0.0; // Fix the coarsest pressure gauge at the bottom.
                level.upperFactor[row] = level.lowerFactor[row] = 0.0;
                continue;
            }
            if (!(pivot > 0.0 && std::isfinite(pivot))) {
                return false;
            }
            diagonal[row] = 1.0 / pivot;
            level.upperFactor[row] = level.below[row] / pivot;
            level.lowerFactor[row] = row == start ? 0.0 : level.above[row] * diagonal[row - 1];
            retained = remainder / pivot;
        }
    }
    return true;
}

void sweep(const Stencil& level, const Field& load, Field& value, bool reverse) {
    const auto depths = level.depths;
    const auto columns = level.firstSide.size() - 1;
    for (std::size_t index = 0; index < columns; ++index) {
        const auto column = reverse ? columns - 1 - index : index;
        const auto start = column * depths;
        const auto end = start + depths;
        std::copy_n(load.data() + start, depths, value.data() + start);
        for (auto cursor = level.firstSide[column]; cursor < level.firstSide[column + 1]; ++cursor) {
            const auto side = level.sides[cursor];
            const auto offset = side * depths;
            const auto neighbour = level.neighbour[side] * depths;
            for (std::size_t depth = 0; depth < depths; ++depth) {
                value[start + depth] += level.incoming[offset + depth] * value[neighbour + depth];
            }
        }
        for (auto row = start + 1; row < end; ++row) {
            value[row] += level.lowerFactor[row] * value[row - 1];
        }
        value[end - 1] *= level.inversePivot[end - 1];
        for (auto row = end - 1; row > start; --row) {
            value[row - 1] = value[row - 1] * level.inversePivot[row - 1] + level.upperFactor[row - 1] * value[row];
        }
    }
}

} // namespace

bool factor(Levels& levels, bool pressure) {
    for (std::size_t index = 0; index < levels.size(); ++index) {
        auto& current = levels[index];
        if (index > 0) {
            const auto& fine = levels[index - 1];
            accumulate(fine.storage, current.storage, fine.depths, fine.parentColumn);
            accumulate(fine.above, current.above, fine.depths, fine.parentColumn);
            accumulate(fine.below, current.below, fine.depths, fine.parentColumn);
            accumulate(fine.incoming, current.incoming, fine.depths, fine.parentSide);
        }
        if (!factorLines(current, pressure)) {
            return false;
        }
    }
    return true;
}

void multiply(const Stencil& matrix, const Field& input, Field& output) {
    const auto depths = matrix.depths;
    for (std::size_t column = 0; column + 1 < matrix.firstSide.size(); ++column) {
        const auto start = column * depths;
        for (auto row = start; row < start + depths; ++row) {
            output[row] = matrix.storage[row] * input[row];
        }
        for (auto row = start; row + 1 < start + depths; ++row) {
            const auto difference = input[row] - input[row + 1];
            output[row] += matrix.below[row] * difference;
            output[row + 1] -= matrix.above[row + 1] * difference;
        }
        for (auto cursor = matrix.firstSide[column]; cursor < matrix.firstSide[column + 1]; ++cursor) {
            const auto side = matrix.sides[cursor];
            const auto neighbour = matrix.neighbour[side] * depths;
            for (std::size_t depth = 0; depth < depths; ++depth) {
                output[start + depth] +=
                    matrix.incoming[side * depths + depth] * (input[start + depth] - input[neighbour + depth]);
            }
        }
    }
}

void precondition(std::span<Stencil> levels, const Field& load, Field& result) {
    auto& fine = levels.front();
    std::ranges::fill(result, 0.0);
    sweep(fine, load, result, false);
    if (levels.size() == 1) {
        return;
    }
    multiply(fine, result, fine.residual);
    for (std::size_t row = 0; row < load.size(); ++row) {
        fine.residual[row] = load[row] - fine.residual[row];
    }
    auto& coarse = levels[1];
    accumulate(fine.residual, coarse.load, fine.depths, fine.parentColumn);
    precondition(levels.subspan(1), coarse.load, coarse.correction);
    for (std::size_t column = 0; column < fine.parentColumn.size(); ++column) {
        for (std::size_t depth = 0; depth < fine.depths; ++depth) {
            result[column * fine.depths + depth] += coarse.correction[fine.parentColumn[column] * fine.depths + depth];
        }
    }
    sweep(fine, load, result, true);
}

} // namespace derivean::simulation::mantle
