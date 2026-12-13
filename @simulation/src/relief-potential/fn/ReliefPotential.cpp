#include "relief-potential/fn/ReliefPotential.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::simulation::planet {
namespace {

using Pair = std::array<double, 2>;
using Entry = std::pair<std::uint32_t, double>;
using Row = std::vector<Entry>;

// X = I - 2L / bound. Ground the last cell, retaining its contribution to the other
// diagonals. Conservation makes the omitted equation redundant for centered inputs.
bool assemble(const BuoyancyOperator& transform, std::span<Row> rows) {
    const auto count = rows.size() + 1;
    if (!(transform.bound > 0.) || !std::isfinite(transform.bound) || transform.starts.front() != 0 ||
        transform.starts.back() != transform.weights.size() || transform.weights.size() != transform.indices.size()) {
        return false;
    }
    std::vector<std::uint32_t> seen(count, count);
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        const auto start = transform.starts[cell];
        const auto end = transform.starts[cell + 1];
        if (start >= end || end > transform.weights.size() || transform.indices[start] != cell) {
            return false;
        }
        double sum{};
        for (auto index = start; index < end; ++index) {
            const auto column = transform.indices[index];
            const double weight = transform.weights[index];
            if (column >= count || seen[column] == cell || !std::isfinite(weight)) {
                return false;
            }
            seen[column] = cell;
            sum += weight;
            if (cell < rows.size() && column < rows.size()) {
                rows[cell].emplace_back(column,
                                        (static_cast<double>(column == cell) - weight) * (0.5 * transform.bound));
            }
        }
        if (!(transform.weights[start] < 1.) || !(std::abs(sum - 1.) <= 32. * std::numeric_limits<double>::epsilon())) {
            return false;
        }
    }
    // Complete the undirected elimination graph without symmetrizing the coefficients.
    for (std::uint32_t cell = 0; cell < rows.size(); ++cell) {
        for (const auto& entry : rows[cell]) {
            auto& opposite = rows[entry.first];
            if (std::ranges::find(opposite, cell, &Entry::first) == opposite.end()) {
                opposite.emplace_back(cell, 0.);
            }
        }
    }
    return true;
}

double eliminate(Row& row, std::uint32_t pivot, std::span<const Entry> normalized, std::span<std::uint32_t> positions) {
    const auto element = std::ranges::find(row, pivot, &Entry::first);
    const double lower = element->second;
    *element = row.back();
    row.pop_back();
    for (std::uint32_t position = 0; position < row.size(); ++position) {
        positions[row[position].first] = position;
    }
    for (const auto& [column, upper] : normalized) {
        if (positions[column] == positions.size()) {
            row.emplace_back(column, -lower * upper);
        } else {
            row[positions[column]].second -= lower * upper;
        }
    }
    for (const auto& entry : row) {
        positions[entry.first] = positions.size();
    }
    return lower;
}

void substitute(const ReliefFactors& factors, std::span<Pair> values) {
    values.back() = {};
    for (std::size_t step = 0; step < factors.pivots.size(); ++step) {
        auto& pivot = values[factors.pivots[step]];
        for (double& value : pivot) {
            value *= factors.inverseDiagonal[step];
        }
        for (auto entry = factors.starts[step]; entry < factors.starts[step + 1]; ++entry) {
            auto& neighbor = values[factors.neighbors[entry]];
            for (unsigned field = 0; field < pivot.size(); ++field) {
                neighbor[field] -= factors.lower[entry] * pivot[field];
            }
        }
    }
    for (auto step = factors.pivots.size(); step-- > 0;) {
        auto& pivot = values[factors.pivots[step]];
        for (auto entry = factors.starts[step]; entry < factors.starts[step + 1]; ++entry) {
            const auto neighbor = values[factors.neighbors[entry]];
            for (unsigned field = 0; field < pivot.size(); ++field) {
                pivot[field] -= factors.upper[entry] * neighbor[field];
            }
        }
    }
}

bool center(std::span<const double> areas, std::span<const Pair> input, std::span<Pair> output) {
    Pair mean{};
    // Relative to one sample so a constant gives exactly zero even for unequal areas.
    const auto origin = input.front();
    double total{};
    for (std::size_t cell = 0; cell < areas.size(); ++cell) {
        if (!(areas[cell] > 0.)) {
            return false;
        }
        total += areas[cell];
        for (unsigned field = 0; field < mean.size(); ++field) {
            mean[field] += areas[cell] * (input[cell][field] - origin[field]);
        }
    }
    for (double& value : mean) {
        value /= total;
        if (!std::isfinite(value)) {
            return false;
        }
    }
    for (std::size_t cell = 0; cell < areas.size(); ++cell) {
        for (unsigned field = 0; field < mean.size(); ++field) {
            output[cell][field] = (input[cell][field] - origin[field]) - mean[field];
        }
    }
    return true;
}

bool accurate(const world::WorldGrid& grid, const BuoyancyOperator& transform, std::span<const Pair> input,
              std::span<const Pair> potential) {
    Pair error{}, scale{};
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        Pair product{};
        for (auto index = transform.starts[cell] + 1; index < transform.starts[cell + 1]; ++index) {
            const auto neighbor = potential[transform.indices[index]];
            for (unsigned field = 0; field < product.size(); ++field) {
                product[field] += transform.weights[index] * (potential[cell][field] - neighbor[field]);
            }
        }
        for (unsigned field = 0; field < product.size(); ++field) {
            const double value = input[cell][field];
            const double residual = (0.5 * transform.bound) * product[field] - value;
            const double area = grid.cellAreasSquareMeters[cell];
            error[field] += area * residual * residual;
            scale[field] += area * value * value;
        }
    }
    // Check both complete equations including the grounded cell. Accept at most
    // 0.1 percent relative area-weighted root mean square error in either field.
    for (unsigned field = 0; field < scale.size(); ++field) {
        if (!std::isfinite(scale[field]) || !(error[field] <= 1.e-6 * scale[field])) {
            return false;
        }
    }
    return true;
}

} // namespace

// Tinney and Walker (1967), equations 8–11 and ordering scheme 2. At every pivot
// choose the shortest remaining row, including fill from all earlier eliminations.
std::shared_ptr<const ReliefFactors> prepareReliefFactors(const BuoyancyOperator& transform) {
    if (transform.starts.size() < 2 || transform.starts.size() > world::planetSurfaceCellCount + 1) {
        return {};
    }
    const auto count = static_cast<std::uint32_t>(transform.starts.size() - 1);
    const auto width = static_cast<std::uint32_t>(std::sqrt(count / 6));
    if (count != world::surfaceCellCount(width)) {
        return {};
    }
    std::vector<Row> rows(count - 1);
    if (!assemble(transform, rows)) {
        return {};
    }
    auto result = std::make_shared<ReliefFactors>();
    result->starts.push_back(0);
    std::vector<std::uint32_t> positions(count, count);
    std::vector<std::uint32_t> lengths(rows.size());
    std::ranges::transform(rows, lengths.begin(), &Row::size);
    for (std::size_t step = 0; step < rows.size(); ++step) {
        const auto shortest = std::min_element(lengths.begin(), lengths.end());
        const auto pivot = static_cast<std::uint32_t>(shortest - lengths.begin());
        *shortest = count;
        auto row = std::move(rows[pivot]);
        const double diagonal = row.front().second;
        if (!(diagonal >= std::numeric_limits<double>::min()) || !std::isfinite(diagonal)) {
            return {};
        }
        const double inverse = 1. / diagonal;
        result->pivots.push_back(pivot);
        result->inverseDiagonal.push_back(inverse);
        auto trailing = std::span(row).subspan(1);
        for (auto& entry : trailing) {
            entry.second *= inverse;
        }
        for (const auto& [neighbor, upper] : trailing) {
            auto& target = rows[neighbor];
            const double lower = eliminate(target, pivot, trailing, positions);
            lengths[neighbor] = target.size();
            result->neighbors.push_back(neighbor);
            result->lower.push_back(lower);
            result->upper.push_back(upper);
        }
        result->starts.push_back(result->neighbors.size());
    }
    result->transform = transform;
    return result;
}

bool reliefPotential(const world::WorldGrid& grid, const BuoyancyOperator& transform, std::span<const Pair> input,
                     ReliefWorkspace& workspace) {
    const auto count = grid.totalCellCount;
    if (!grid.panelWidth || grid.panelWidth > world::planetPanelWidth ||
        count != world::surfaceCellCount(grid.panelWidth) || grid.cellAreasSquareMeters.size() != count ||
        input.size() != count || transform.starts.size() != count + 1) {
        return false;
    }
    workspace.centered.resize(count);
    if (!center(grid.cellAreasSquareMeters, input, workspace.centered)) {
        return false;
    }
    auto factors = workspace.factors;
    if (!factors ||
        (&factors->transform != &transform &&
         (factors->transform.bound != transform.bound || factors->transform.starts != transform.starts ||
          factors->transform.indices != transform.indices || factors->transform.weights != transform.weights))) {
        factors = prepareReliefFactors(transform);
        if (!factors) {
            return false;
        }
    }
    workspace.candidate = workspace.centered;
    substitute(*factors, workspace.candidate);
    if (!center(grid.cellAreasSquareMeters, workspace.candidate, workspace.candidate) ||
        !accurate(grid, transform, workspace.centered, workspace.candidate)) {
        return false;
    }
    workspace.factors = std::move(factors);
    workspace.potential.swap(workspace.candidate);
    return true;
}

} // namespace derivean::simulation::planet
