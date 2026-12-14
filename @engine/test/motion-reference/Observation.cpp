#include "Observation.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include <numeric>

namespace derivean::engine::test::motionReference {
namespace {
using Matrix = std::vector<std::vector<double>>;
using Corners = std::array<std::size_t, 4>;

// The symmetric positive mass matrix is tiny in this study. Eliminate directly, in observation space.
// No production corner assembly, acceleration, convergence criterion or mechanical solve is reused.
std::vector<double> dualWeights(const world::MaterialFields& fields, std::span<const Corners> elements,
                                std::size_t vertices, std::size_t target, const std::array<double, 4>& coefficients) {
    Matrix matrix(vertices, std::vector<double>(vertices));
    for (std::size_t point = 0; point < elements.size(); ++point) {
        const double unit = massKilograms(fields, point) / 20;
        for (auto row : elements[point]) {
            for (auto column : elements[point]) {
                matrix[row][column] += row == column ? 2 * unit : unit;
            }
        }
    }
    std::vector<double> right(vertices);
    for (std::size_t local = 0; local < 4; ++local) {
        right[elements[target][local]] = massKilograms(fields, target) * coefficients[local];
    }
    const auto original = matrix;
    const auto expected = right;
    for (std::size_t pivot = 0; pivot < vertices; ++pivot) {
        require(matrix[pivot][pivot] > 0, "singular test mass matrix");
        for (std::size_t row = pivot + 1; row < vertices; ++row) {
            const double scale = matrix[row][pivot] / matrix[pivot][pivot];
            right[row] -= scale * right[pivot];
            for (std::size_t column = pivot + 1; column < vertices; ++column) {
                matrix[row][column] -= scale * matrix[pivot][column];
            }
        }
    }
    for (std::size_t row = vertices; row-- > 0;) {
        for (std::size_t column = row + 1; column < vertices; ++column) {
            right[row] -= matrix[row][column] * right[column];
        }
        right[row] /= matrix[row][row];
    }
    double residualKilograms = 0;
    for (std::size_t row = 0; row < vertices; ++row) {
        residualKilograms +=
            std::abs(std::inner_product(original[row].begin(), original[row].end(), right.begin(), -expected[row]));
    }
    compare(residualKilograms, 0, "dual mass residual kg",
            massKilograms(fields, target) * 1.e-12 * std::abs(std::ranges::max(coefficients, {}, [](double value) {
                return std::abs(value);
            })));
    return right;
}

// Integrate the linear test function over every face. The outward sign comes from the opposite corner.
Vector3Double pressureArea(const world::MaterialVolume& volume, const std::array<double, 4>& weights) {
    Vector3Double area{};
    const auto& corners = volume.cornersMeters;
    for (std::size_t opposite = 0; opposite < 4; ++opposite) {
        const auto first = (opposite + 1) % 4;
        const auto second = (opposite + 2) % 4;
        const auto third = (opposite + 3) % 4;
        const auto twiceArea = computeCrossProduct(subtractVectors(corners[second], corners[first]),
                                                   subtractVectors(corners[third], corners[first]));
        const auto inward = subtractVectors(corners[opposite], corners[first]);
        const double orientation = computeDotProduct(twiceArea, inward) > 0 ? -1 : 1;
        const double mean = (weights[first] + weights[second] + weights[third]) / 3;
        area = addVectors(area, scaleVector(twiceArea, orientation * mean / 2));
    }
    return area;
}
} // namespace

Observation observe(const world::MatterView& matter) {
    auto reading = world::readPosition(matter, positionMeters);
    require(reading && reading->material.has_value(), "fixed S09f probe is outside matter");
    const auto point = reading->material->point;
    const auto& fields = *matter->fields;
    const auto& target = fields.extents.at(point);
    for (const auto& plane : volumePlanes(target)) {
        require(planeEvaluation(plane, positionMeters) > 0, "probe must be strictly inside one volume");
    }
    const double kilograms = massKilograms(fields, point);
    std::println("site-m={} owner={} centroid-m={} mass-kg={:.17g} volume-m^3={:.17g}", coordinates(positionMeters),
                 point, coordinates(volumeCentroid(target)), kilograms, materialVolumeCubicMeters(target));
    return observeFunctional(fields, point, {.25, .25, .25, .25});
}

Observation observeFunctional(const world::MaterialFields& fields, std::size_t point,
                              const std::array<double, 4>& coefficients) {
    std::vector<Vector3Double> vertices;
    std::vector<Corners> elements;
    for (const auto& extent : fields.extents) {
        auto& corners = elements.emplace_back();
        for (std::size_t local = 0; local < 4; ++local) {
            const auto corner = extent.cornersMeters[local];
            const auto found = std::ranges::find(vertices, corner);
            corners[local] = static_cast<std::size_t>(found - vertices.begin());
            if (found == vertices.end()) {
                vertices.push_back(corner);
            }
        }
    }
    const auto dual = dualWeights(fields, elements, vertices.size(), point, coefficients);
    Observation result{point, massKilograms(fields, point), {}, {}};
    for (std::size_t index = 0; index < elements.size(); ++index) {
        auto& weights = result.weights.emplace_back();
        for (std::size_t local = 0; local < 4; ++local) {
            weights[local] = dual[elements[index][local]];
        }
        result.pressureAreasSquareMeters.push_back(pressureArea(fields.extents[index], weights));
    }
    return result;
}

Vector3Double pressureForceNewtons(const Observation& observation,
                                   std::span<const simulation::thermodynamics::ThermodynamicState> states) {
    require(states.size() == observation.weights.size(), "wrong S04 state count");
    Vector3Double result{};
    for (std::size_t point = 0; point < states.size(); ++point) {
        result = addVectors(result,
                            scaleVector(observation.pressureAreasSquareMeters[point], states[point].pressurePascals));
    }
    return result;
}
} // namespace derivean::engine::test::motionReference
