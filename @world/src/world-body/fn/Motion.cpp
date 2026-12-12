#include "world-body/fn/Motion.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/PatchMoments.hpp"
#include "world-grid/fn/Panel.hpp"

namespace derivean::world {
namespace {

using Tensor = std::array<Vector3Double, 3>;

bool finite(Vector3Double value) {
    return std::isfinite(value.coordinateX) && std::isfinite(value.coordinateY) && std::isfinite(value.coordinateZ);
}

// Rotate each local inertia only after the sum, using Baraff §2.10.
bool visitMasses(const MovingPart& body, const auto& visitor) {
    for (const auto& patch : body.layout.patches) {
        if (!visitPatchMoments(patch, [&](const MaterialFill& fill, Vector3Double center, const CutMoments& moments) {
                for (auto ordinal : fill.ordinals) {
                    const double fraction = moments.volumeCubicMeters / body.layout.supportCubicMeters.at(ordinal);
                    const double mass = massKilograms(body.portions.at(ordinal).portion.balance) * fraction;
                    visitor(ordinal, center, moments.inertiaPerKilogram, mass);
                }
            })) {
            return false;
        }
    }
    return true;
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
        for (const auto* fill : {&patch.fill, &patch.other}) {
            for (auto ordinal : fill->ordinals) {
                if (ordinal >= body.portions.size() || !(body.layout.supportCubicMeters[ordinal] > 0.)) {
                    return {};
                }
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
    const auto anchor = body.layout.patches.front().centerInFrameMeters;
    Vector3Double center{};
    if (!visitMasses(body, [&](std::size_t, Vector3Double point, const Tensor&, double weight) {
            center = addVectors(center, scaleVector(subtractVectors(point, anchor), weight / mass));
        })) {
        return {};
    }
    center = addVectors(center, anchor);
    const MaterialFrame frame{body.layout.originMeters, body.layout.axes};
    Tensor tensor{};
    const auto basis = bodyFrame({}, {}).axes;
    if (!visitMasses(body, [&](std::size_t, Vector3Double point, const Tensor& local, double weight) {
            const auto displacement = subtractVectors(point, center);
            for (unsigned axis = 0; axis < 3; ++axis) {
                const auto term = computeCrossProduct(displacement, computeCrossProduct(basis[axis], displacement));
                tensor[axis] = addVectors(tensor[axis], scaleVector(addVectors(local[axis], term), weight));
            }
        })) {
        return {};
    }
    const auto speed =
        solve(tensor, localVector(frame, angularMomentumKilogramSquareMetersPerSecond(body.angularMomentum)));
    if (!speed) {
        return {};
    }
    const MaterialFrame columns{{}, tensor};
    Tensor rotated{};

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
    if (!visitMasses(body, [&](std::size_t ordinal, Vector3Double point, const Tensor&, double weight) {
            const auto offset = planetVector(frame, subtractVectors(point, center));
            const auto spin = computeCrossProduct(result.angularVelocityRadiansPerSecond, offset);
            momenta[ordinal] = addVectors(momenta[ordinal], scaleVector(spin, weight));
        })) {
        return {};
    }
    for (std::size_t ordinal = 0; ordinal < momenta.size(); ++ordinal) {
        const auto& balance = body.portions[ordinal].portion.balance;
        momenta[ordinal] = addVectors(momentumKilogramMetersPerSecond(balance), momenta[ordinal]);
        if (!finite(momenta[ordinal])) {
            return {};
        }
    }
    return result;
}
} // namespace derivean::world
