#include "world-body/fn/Motion.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/Panel.hpp"
#include <numeric>

namespace derivean::world {
namespace {

using Tensor = std::array<Vector3Double, 3>;

bool finite(Vector3Double value) {
    return std::isfinite(value.coordinateX) && std::isfinite(value.coordinateY) && std::isfinite(value.coordinateZ);
}

double patchMass(const MovingPart& body, const MaterialPatch& patch) {
    double mass = 0.;
    for (auto ordinal : patch.fill.ordinals) {
        mass += massKilograms(body.portions[ordinal].portion.balance) *
                (patch.occupiedCubicMeters / body.layout.supportCubicMeters[ordinal]);
    }
    return mass;
}

Vector3Double patchCenter(const MaterialPatch& patch) {
    const auto& bounds = patch.boundsMeters;
    return {std::midpoint(bounds.lower[0], bounds.upper[0]), std::midpoint(bounds.lower[1], bounds.upper[1]),
            std::midpoint(bounds.lower[2], bounds.upper[2])};
}

// Integrate each box about the common centroid. Use transverse squares directly,
// avoiding subtraction of two large, nearly equal axial moments (Baraff §2.10, §5.1).
Tensor inertia(const MovingPart& body, Vector3Double center) {
    Tensor tensor{};
    for (const auto& patch : body.layout.patches) {
        const auto displacement = subtractVectors(patchCenter(patch), center);
        const auto mass = patchMass(body, patch);
        std::array<double, 3> second{};
        for (int axis = 0; axis < 3; ++axis) {
            const auto length = patch.boundsMeters.upper[axis] - patch.boundsMeters.lower[axis];
            const auto offset = projectAxis(displacement, axis + 1);
            second[axis] = mass * (length * length / 12. + offset * offset);
        }
        const auto product = [&](int first, int last) {
            return -mass * projectAxis(displacement, first) * projectAxis(displacement, last);
        };
        tensor[0] = addVectors(tensor[0], {second[1] + second[2], product(1, 2), product(1, 3)});
        tensor[1] = addVectors(tensor[1], {product(1, 2), second[0] + second[2], product(2, 3)});
        tensor[2] = addVectors(tensor[2], {product(1, 3), product(2, 3), second[0] + second[1]});
    }
    return tensor;
}

// Solve in the local frame with a scaled positive definite factorization.
std::optional<Vector3Double> solve(const Tensor& tensor, Vector3Double momentum) {
    const auto largest = std::max({tensor[0].coordinateX, tensor[1].coordinateY, tensor[2].coordinateZ});
    if (!(largest > 0. && std::isfinite(largest))) {
        return {};
    }
    std::array<std::array<double, 3>, 3> factor{};
    std::array<double, 3> speed{};
    for (int row = 0; row < 3; ++row) {
        for (int column = 0; column <= row; ++column) {
            auto entry = projectAxis(tensor[column], row + 1) / largest;
            for (int inner = 0; inner < column; ++inner) {
                entry -= factor[row][inner] * factor[column][inner];
            }
            if (row == column && !(entry > 0.)) {
                return {};
            }
            factor[row][column] = row == column ? std::sqrt(entry) : entry / factor[column][column];
        }
        double value = projectAxis(momentum, row + 1) / largest;
        for (int column = 0; column < row; ++column) {
            value -= factor[row][column] * speed[column];
        }
        speed[row] = value / factor[row][row];
    }
    for (int row = 2; row >= 0; --row) {
        for (int column = row + 1; column < 3; ++column) {
            speed[row] -= factor[column][row] * speed[column];
        }
        speed[row] /= factor[row][row];
    }
    return Vector3Double{speed[0], speed[1], speed[2]};
}

// Within one frame the integer shares account for common translation.
// Spin is accounted for once, in angular momentum about the centre of mass.
bool commonTranslation(const MovingPart& body, const MaterialBalance& total) {
    const auto momentum = momentumKilogramMetersPerSecond(total);
    const auto quantum = std::ldexp(1., -momentumFractionBits);
    for (const auto& contribution : body.portions) {
        const auto& balance = contribution.portion.balance;
        const auto fraction = massKilograms(balance) / massKilograms(total);
        const auto assigned = momentumKilogramMetersPerSecond(balance);
        for (int axis = 1; axis <= 3; ++axis) {
            const double expected = projectAxis(momentum, axis) * fraction;
            // Allow rounding one share to an integer and projecting counts to binary64.
            if (std::abs(projectAxis(assigned, axis) - expected) > quantum + projectionRoundoff * std::abs(expected)) {
                return false;
            }
        }
    }
    return true;
}
} // namespace

std::optional<PartMotion> partMotion(const MovingPart& body) {
    if (body.layout.supportCubicMeters.size() != body.portions.size()) {
        return {};
    }
    for (const auto& patch : body.layout.patches) {
        if (patch.fill.ordinals.empty() || !(patch.occupiedCubicMeters > 0.)) {
            return {};
        }
        for (auto ordinal : patch.fill.ordinals) {
            if (ordinal >= body.portions.size() || !(body.layout.supportCubicMeters[ordinal] > 0.)) {
                return {};
            }
        }
    }
    MaterialBalance total{};
    for (const auto& contribution : body.portions) {
        const auto& balance = contribution.portion.balance;
        if (__builtin_add_overflow(total.mass, balance.mass, &total.mass)) {
            return {};
        }
        for (unsigned axis = 0; axis < 3; ++axis) {
            if (__builtin_add_overflow(total.momentum[axis], balance.momentum[axis], &total.momentum[axis])) {
                return {};
            }
        }
    }
    if (total.mass <= 0 || body.layout.patches.empty() || !commonTranslation(body, total)) {
        return {};
    }
    const auto mass = massKilograms(total);
    const auto anchor = patchCenter(body.layout.patches.front());
    Vector3Double center{};
    for (const auto& patch : body.layout.patches) {
        center =
            addVectors(center, scaleVector(subtractVectors(patchCenter(patch), anchor), patchMass(body, patch) / mass));
    }
    center = addVectors(center, anchor);
    const MaterialFrame frame{body.layout.originMeters, body.layout.axes};
    const auto tensor = inertia(body, center);
    const auto speed =
        solve(tensor, localVector(frame, angularMomentumKilogramSquareMetersPerSecond(body.angularMomentum)));
    if (!speed) {
        return {};
    }
    const MaterialFrame columns{{}, tensor};
    Tensor rotated{};
    const auto basis = bodyFrame({}, {}).axes;
    for (unsigned index = 0; index < 3; ++index) {
        rotated[index] = planetVector(frame, planetVector(columns, localVector(frame, basis[index])));
        if (!finite(rotated[index])) {
            return {};
        }
    }
    PartMotion result{mass, planetPosition(frame, center), rotated, momentumKilogramMetersPerSecond(total),
                      planetVector(frame, *speed)};
    if (!finite(result.centerOfMassMeters) || !finite(result.angularVelocityRadiansPerSecond)) {
        return {};
    }
    // Integrate the affine velocity at each patch centroid. Subtract the
    // common centre in local coordinates to retain short planetary lever arms.
    auto& momenta = result.portionMomentaKilogramMetersPerSecond;
    momenta.resize(body.portions.size());
    for (const auto& patch : body.layout.patches) {
        const auto offset = planetVector(frame, subtractVectors(patchCenter(patch), center));
        const auto spin = computeCrossProduct(result.angularVelocityRadiansPerSecond, offset);
        for (auto ordinal : patch.fill.ordinals) {
            const auto weight = patch.occupiedCubicMeters / body.layout.supportCubicMeters[ordinal];
            momenta[ordinal] = addVectors(momenta[ordinal], scaleVector(spin, weight));
        }
    }
    for (std::size_t ordinal = 0; ordinal < momenta.size(); ++ordinal) {
        const auto& balance = body.portions[ordinal].portion.balance;
        momenta[ordinal] =
            addVectors(momentumKilogramMetersPerSecond(balance), scaleVector(momenta[ordinal], massKilograms(balance)));
        if (!finite(momenta[ordinal])) {
            return {};
        }
    }
    return result;
}
} // namespace derivean::world
