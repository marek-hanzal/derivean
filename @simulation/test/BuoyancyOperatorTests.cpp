#include "SimulationTestSupport.hpp"
#include "buoyancy-spectrum/fn/BuoyancyOperator.hpp"
#include "mantle-circulation/fn/CirculationGeometry.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using namespace planet;

constexpr double rounding = std::numeric_limits<double>::epsilon();

bool validRows(const BuoyancyOperator& matrix, std::uint32_t count) {
    if (!(matrix.bound > 0.) || !std::isfinite(matrix.bound) || matrix.starts.size() != count + 1 ||
        matrix.starts.front() != 0 || matrix.starts.back() != matrix.weights.size() ||
        matrix.indices.size() != matrix.weights.size()) {
        return false;
    }
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        const auto start = matrix.starts[cell];
        const auto end = matrix.starts[cell + 1];
        if (start >= end || end > matrix.indices.size() || matrix.indices[start] != cell) {
            return false;
        }
        for (auto entry = start; entry < end; ++entry) {
            const auto column = matrix.indices[entry];
            if (column >= count || !std::isfinite(matrix.weights[entry]) ||
                std::find(matrix.indices.begin() + start, matrix.indices.begin() + entry, column) !=
                    matrix.indices.begin() + entry) {
                return false;
            }
        }
    }
    return true;
}

// D is the area diagonal. Constant preservation and area conservation give
// the null vector of D - Xᵀ D X. Ground the last cell and factor the rest
// to check contraction on the entire complementary space, including seams.
// This implies a nonnegative quadratic form for L even when X is not symmetric.
bool contractsInArea(const world::WorldGrid& grid, const BuoyancyOperator& matrix) {
    const auto size = grid.totalCellCount - 1;
    std::vector<double> difference(size * size);
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        const double area = grid.cellAreasSquareMeters[cell];
        if (cell < size) {
            difference[cell * size + cell] += area;
        }
        for (auto first = matrix.starts[cell]; first < matrix.starts[cell + 1]; ++first) {
            for (auto second = matrix.starts[cell]; second < matrix.starts[cell + 1]; ++second) {
                const auto row = matrix.indices[first];
                const auto column = matrix.indices[second];
                if (row < size && column < size) {
                    difference[row * size + column] -= area * matrix.weights[first] * matrix.weights[second];
                }
            }
        }
    }
    for (unsigned row = 0; row < size; ++row) {
        for (unsigned column = 0; column <= row; ++column) {
            auto& value = difference[row * size + column];
            for (unsigned previous = 0; previous < column; ++previous) {
                value -= difference[row * size + previous] * difference[column * size + previous];
            }
            if (column == row && !(value > 0.)) {
                return false;
            }
            value = column == row ? std::sqrt(value) : value / difference[column * size + column];
        }
    }
    return true;
}

void checkGrid(int& failures, const world::WorldGrid& grid, std::vector<MantleEdge>& edges) {
    const auto width = grid.panelWidth;
    const auto count = grid.totalCellCount;
    const auto label = std::format("W={} ", width);
    // Compare with direct fluxes using the independent 3D face areas and
    // normal projections from @world, including rotated panel neighbours.
    const auto signal = [](std::uint32_t cell) {
        return std::sin(static_cast<double>(cell));
    };
    std::vector<double> outward(count);
    const auto collect = [&](const MantleEdge& edge, const CirculationEdge& face) {
        edges.push_back(edge);
        const double drop = sampleFaceNormal(face.first, signal) - sampleFaceNormal(face.second, signal);
        const double flux = drop * face.edgeAngle / (face.firstProjection + face.secondProjection);
        outward[edge.first] += flux;
        outward[edge.second] -= flux;
        return true;
    };
    if (!visitCirculationEdges(grid, circulationScale(count), collect, [](auto, const auto&) {
            return true;
        })) {
        throw std::runtime_error(label + "missing reference flux");
    }
    const auto result = buildBuoyancyOperator(grid, edges);
    const bool valid = result && validRows(*result, count);
    requireSimulationCondition(failures, valid, (label + "finite rows with diagonal first and unique columns").c_str());
    if (!valid) {
        return;
    }
    const auto& matrix = *result;
    if (width <= 7) {
        requireSimulationCondition(failures, contractsInArea(grid, matrix), (label + "area contraction").c_str());
    }
    if (width == 1) {
        // Four edges per octahedron vertex. Unit arc acos(1/3), separation
        // sqrt(2), area 4 pi / 6. The absolute row sum is twice the diagonal.
        const double expected = 8. * std::acos(1. / 3.) / (std::sqrt(2.) * (2. * std::numbers::pi / 3.));
        requireSimulationNear(failures, "W=1 exact row bound", matrix.bound, expected, 32. * rounding * expected, "1");
    }
    // Dunster, DLMF 14.30.1, 11 and 12. A tilted degree-two harmonic
    // has eigenvalue six independently of all panel orientations.
    const auto axis = world::normalizeVector({2., -3., 5.});
    const auto harmonic = [&](std::uint32_t cell) {
        const double cosine = world::computeDotProduct(grid.cellDirections[cell], axis);
        return (3. * cosine * cosine - 1.) * 0.5;
    };
    std::vector<double> received(count);
    double constantError{}, conservationError{}, maximumRowSum{}, maximumFluxError{};
    double squareError{}, squareReference{}, seamError{};
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        const double area = grid.cellAreasSquareMeters[cell];
        double sum{}, rowSum{}, projection{}, reflected{};
        for (auto entry = matrix.starts[cell]; entry < matrix.starts[cell + 1]; ++entry) {
            const auto column = matrix.indices[entry];
            const double weight = matrix.weights[entry];
            sum += weight;
            received[column] += area * weight;
            rowSum += std::abs((column == cell ? 1. : 0.) - weight);
            projection += weight * signal(column);
            reflected += weight * harmonic(column);
        }
        constantError = std::max(constantError, std::abs(sum - 1.));
        maximumRowSum = std::max(maximumRowSum, rowSum);
        const double flux = outward[cell] * grid.planetRadiusMeters * grid.planetRadiusMeters / area;
        maximumFluxError = std::max(maximumFluxError, std::abs(projection - (signal(cell) - 2. * flux / matrix.bound)));
        const double expected = 6. * harmonic(cell);
        const double error = 0.5 * matrix.bound * (harmonic(cell) - reflected) - expected;
        squareError += area * error * error;
        squareReference += area * expected * expected;
        const auto border = [width](unsigned coordinate) {
            return coordinate == 0 || coordinate + 1 == width;
        };
        if (border(cell % width) || border(cell / width % width)) {
            seamError = std::max(seamError, std::abs(error) / 6.);
        }
    }
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        conservationError =
            std::max(conservationError, std::abs(received[cell] / grid.cellAreasSquareMeters[cell] - 1.));
    }
    const auto check = [&](const char* description, double error, double tolerance) {
        requireSimulationNear(failures, (label + description).c_str(), error, 0., tolerance, "relative");
    };
    // Two three-point samples on four faces, then scaling and accumulation.
    check("constant", constantError, 32. * rounding);
    check("area balance for every column", conservationError, 32. * rounding);
    check("excess over the bound on each absolute row sum", std::max(0., maximumRowSum - 2.), 32. * rounding);
    // Subtracting unit directions to recover a chord loses O(width) in relative precision.
    check("largest difference from direct face integration", maximumFluxError, 32. * rounding * width);
    if (width >= 7) {
        // Compare with one squared angular step globally and half a step at
        // the worst seam, where one-sided reconstruction loses one order.
        const double angle = std::numbers::pi / (2. * width);
        check("degree two area-weighted root mean square", std::sqrt(squareError / squareReference), angle * angle);
        check("degree two seam peak relative to full amplitude", seamError, 0.5 * angle);
    }
}

void checkRejections(int& failures, world::WorldGrid grid, std::vector<MantleEdge> edges) {
    const auto reject = [&](const char* description) {
        requireSimulationCondition(failures, !buildBuoyancyOperator(grid, edges), description);
    };
    const auto original = edges.front();
    edges.front().second = grid.totalCellCount;
    reject("Reject a column outside the surface");
    edges.front() = original;
    edges.front().firstSide = 4;
    reject("Reject an invalid side before sampling its corners");
    edges.front() = edges[1];
    reject("Reject a repeated face");
    edges.front() = original;
    grid.cellAreasSquareMeters.front() = std::numeric_limits<double>::denorm_min();
    reject("Reject overflow of the inverse solid angle");
    grid.cellAreasSquareMeters.front() = 0.;
    reject("Reject a missing solid angle");
    grid.cellAreasSquareMeters.pop_back();
    reject("Reject a truncated area table");
}

} // namespace

int runBuoyancyOperatorTests() {
    int failures{};
    for (unsigned width : {1u, 2u, 7u, 15u, 31u, 42u}) {
        const auto grid = world::buildWorldGrid(width, referenceRadiiMeters, planetReferenceRadiusMeters);
        std::vector<MantleEdge> edges;
        checkGrid(failures, *grid, edges);
        if (width == 7) {
            checkRejections(failures, *grid, edges);
        }
    }
    return failures;
}

} // namespace derivean::simulation::test
