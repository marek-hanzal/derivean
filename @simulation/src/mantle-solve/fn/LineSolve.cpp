#include "mantle-solve/fn/LayeredSystem.hpp"

#include "mantle-solve/fn/Distribute.hpp"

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
    std::atomic<bool> valid{true};
    distribute(level, columns, [&](std::size_t begin, std::size_t end) noexcept {
        std::copy(level.storage.begin() + begin * depths, level.storage.begin() + end * depths,
                  diagonal.begin() + begin * depths);
        for (auto column = begin; column < end; ++column) {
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
                    valid.store(false, std::memory_order_relaxed);
                    return;
                }
                diagonal[row] = 1.0 / pivot;
                level.upperFactor[row] = level.below[row] / pivot;
                level.lowerFactor[row] = row == start ? 0.0 : level.above[row] * diagonal[row - 1];
                retained = remainder / pivot;
            }
        }
    });
    return valid.load(std::memory_order_relaxed);
}

// Each side joins distinct columns. Expose that disjointness to the
// vectorizer while retaining the original sum order around each column.
inline void addNeighbour(double* __restrict destination, const double* weights, const double* neighbour,
                         std::size_t depths) {
    for (std::size_t depth = 0; depth < depths; ++depth) {
        destination[depth] += weights[depth] * neighbour[depth];
    }
}

void sweep(const Stencil& level, const Field& load, Field& value, bool reverse) {
    const auto depths = level.depths;
    const auto columns = level.firstSide.size() - 1;
    const auto solveColumn = [&](std::size_t column) {
        const auto start = column * depths;
        const auto end = start + depths;
        std::copy_n(load.data() + start, depths, value.data() + start);
        for (auto cursor = level.firstSide[column]; cursor < level.firstSide[column + 1]; ++cursor) {
            const auto side = level.sides[cursor];
            const auto offset = side * depths;
            const auto neighbour = level.neighbour[side] * depths;
            // The forward sweep starts at zero. Higher columns still have
            // that value, so they need neither clearing nor reading.
            if (reverse || neighbour < start) {
                addNeighbour(value.data() + start, level.incoming.data() + offset, value.data() + neighbour, depths);
            }
        }
        for (auto row = start + 1; row < end; ++row) {
            value[row] += level.lowerFactor[row] * value[row - 1];
        }
        value[end - 1] *= level.inversePivot[end - 1];
        for (auto row = end - 1; row > start; --row) {
            value[row - 1] = value[row - 1] * level.inversePivot[row - 1] + level.upperFactor[row - 1] * value[row];
        }
    };
    if (!level.team) {
        for (std::size_t index = 0; index < columns; ++index) {
            solveColumn(reverse ? columns - 1 - index : index);
        }
        return;
    }
    level.team->run([&](std::size_t worker, std::size_t participants) noexcept {
        const auto waves = level.waveStarts.size() - 1;
        for (std::size_t index = 0; index < waves; ++index) {
            if (index != 0) {
                level.team->finishWave(worker);
            }
            const auto wave = reverse ? waves - 1 - index : index;
            const auto first = level.waveStarts[wave];
            const auto count = level.waveStarts[wave + 1] - first;
            const auto end = first + count * (worker + 1) / participants;
            for (auto cursor = first + count * worker / participants; cursor < end; ++cursor) {
                solveColumn(level.sweepColumns[cursor]);
            }
        }
    });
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

namespace {

void columnProduct(const Stencil& matrix, const double* values, double* __restrict result, std::size_t column) {
    const auto depths = matrix.depths;
    const auto start = column * depths;
    const auto end = start + depths;
    for (auto row = start; row < end; ++row) {
        result[row] = matrix.storage[row] * values[row];
    }
    // Keep above before below in each row. Separate loops remove
    // the adjacent-row write dependency across a radial interface.
    for (auto row = start + 1; row < end; ++row) {
        result[row] -= matrix.above[row] * (values[row - 1] - values[row]);
    }
    for (auto row = start; row + 1 < end; ++row) {
        result[row] += matrix.below[row] * (values[row] - values[row + 1]);
    }
    for (auto cursor = matrix.firstSide[column]; cursor < matrix.firstSide[column + 1]; ++cursor) {
        const auto side = matrix.sides[cursor];
        const auto neighbour = matrix.neighbour[side] * depths;
        for (std::size_t depth = 0; depth < depths; ++depth) {
            result[start + depth] +=
                matrix.incoming[side * depths + depth] * (values[start + depth] - values[neighbour + depth]);
        }
    }
}

// Each task owns whole parent sums. Consume a child's product while
// it is hot and apply its residual in the same order as serial restriction.
void restrictResidual(Stencil& fine, const Field& load, const Field& result, Field& coarse) {
    const auto depths = fine.depths;
    distribute(fine, fine.firstChild.size() - 1, [&](std::size_t begin, std::size_t end) noexcept {
        for (auto parent = begin; parent < end; ++parent) {
            auto* destination = coarse.data() + parent * depths;
            std::fill_n(destination, depths, 0.0);
            for (auto child = fine.firstChild[parent]; child < fine.firstChild[parent + 1]; ++child) {
                const auto column = fine.children[child];
                columnProduct(fine, result.data(), fine.residual.data(), column);
                const auto offset = column * depths;
                for (std::size_t depth = 0; depth < depths; ++depth) {
                    destination[depth] += load[offset + depth] - fine.residual[offset + depth];
                }
            }
        }
    });
}

} // namespace

void multiply(const Stencil& matrix, const Field& input, Field& output) {
    distribute(matrix, matrix.firstSide.size() - 1, [&](std::size_t begin, std::size_t end) noexcept {
        for (auto column = begin; column < end; ++column) {
            columnProduct(matrix, input.data(), output.data(), column);
        }
    });
}

void precondition(std::span<Stencil> levels, const Field& load, Field& result) {
    auto& fine = levels.front();
    sweep(fine, load, result, false);
    if (levels.size() == 1) {
        return;
    }
    auto& coarse = levels[1];
    restrictResidual(fine, load, result, coarse.load);
    precondition(levels.subspan(1), coarse.load, coarse.correction);
    distribute(fine, fine.parentColumn.size(), [&](std::size_t begin, std::size_t end) noexcept {
        for (auto column = begin; column < end; ++column) {
            for (std::size_t depth = 0; depth < fine.depths; ++depth) {
                result[column * fine.depths + depth] +=
                    coarse.correction[fine.parentColumn[column] * fine.depths + depth];
            }
        }
    });
    sweep(fine, load, result, true);
}

} // namespace derivean::simulation::mantle
