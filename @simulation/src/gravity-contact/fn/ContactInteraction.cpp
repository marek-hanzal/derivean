#include "gravity-contact/fn/ContactInteraction.hpp"
#include "gravity-contact/fn/ContactPatches.hpp"
#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "gravity/fn/TetrahedronGravity.hpp"
#include <boost/math/quadrature/gauss.hpp>
#include <span>

namespace derivean::simulation::gravity {
namespace {
using world::Vector3Double;
using Coordinate = std::pair<double, double>;
using Rule = std::span<const Coordinate>;
using Estimates = std::vector<GravityInteraction>;

// Gauss-Legendre on [0,1]. Vanishing endpoint derivatives on the two projected
// coordinates concentrate samples near the source edges (docs/gravity-contact.md).
template <unsigned order, bool graded> auto coordinates() {
    using Gaussian = boost::math::quadrature::gauss<double, order>;
    std::array<Coordinate, order> result{};
    for (std::size_t index = 0; index < order; ++index) {
        const auto reflected = std::min(index, order - index - 1);
        const auto slot = (order - 1) / 2 - reflected;
        const double node = Gaussian::abscissa()[slot];
        const double weight = Gaussian::weights()[slot] * 0.5;
        const double value = 0.5 * (index < order / 2 ? 1 - node : 1 + node);
        if constexpr (graded) {
            result[index] = {value * value * (3 - 2 * value), weight * 6 * value * (1 - value)};
        } else {
            result[index] = {value, weight};
        }
    }
    return result;
}

Vector3Double interpolate(Vector3Double first, Vector3Double second, double fraction) {
    return addVectors(first, scaleVector(subtractVectors(second, first), fraction));
}

std::expected<GravityInteraction, std::string> integratePatch(const GravityBody& target, const GravityBody& source,
                                                              const ContactPatch& patch, Rule surface, Rule depth) {
    GravityInteraction result{};
    const auto offset = subtractVectors(target.centroidMeters, source.centroidMeters);
    const auto& vertices = patch.vertices;
    for (const auto& [along, firstWeight] : surface) {
        const auto rim = interpolate(vertices[1], vertices[2], along);
        for (const auto& [inward, secondWeight] : surface) {
            const auto [thickness, left, right] = interpolate(rim, vertices[0], inward);
            const auto base = addVectors(scaleVector(patch.rim[0], left), scaleVector(patch.rim[1], right));
            const double fraction = 6 * patch.fraction * thickness * (1 - inward) * firstWeight * secondWeight;
            for (const auto& [level, weight] : depth) {
                const auto point = interpolate(patch.depth[0], patch.depth[1], level);
                const auto arm = addVectors(base, scaleVector(point, thickness));
                const auto position = addVectors(arm, offset);
                const auto sample = tetrahedronGravity(source.centeredVolume, source.massKilograms, position);
                if (!sample) {
                    return std::unexpected(sample.error());
                }
                const double mass = target.massKilograms * fraction * weight;
                result.energyJoules += mass * sample->potentialJoulesPerKilogram;
                accumulateForce(result, scaleVector(sample->accelerationMetersPerSecondSquared, mass), arm, position);
            }
        }
    }
    return result;
}

std::expected<GravityInteraction, std::string> estimate(const GravityBody& target, const GravityBody& source,
                                                        const std::vector<ContactPatch>& patches, Rule surface,
                                                        Rule depth, Estimates& previous, double& change) {
    GravityInteraction total{};
    Estimates current;
    current.reserve(patches.size());
    for (const auto& patch : patches) {
        const auto value = integratePatch(target, source, patch, surface, depth);
        if (!value) {
            return std::unexpected(value.error());
        }
        accumulateInteraction(total, *value);
        current.push_back(*value);
    }
    if (!resolvedNumbers(total)) {
        return std::unexpected("Unrepresentable gravity integral across thin volumes");
    }
    change = 0;
    for (std::size_t index = 0; index < previous.size(); ++index) {
        change += interactionDifference(previous[index], current[index], target, source, total);
    }
    previous.swap(current);
    return total;
}
} // namespace

std::expected<std::optional<GravityInteraction>, std::string> contactInteraction(const GravityBody& first,
                                                                                 const GravityBody& second) {
    const auto firstDirection = contactDirection(first);
    const auto secondDirection = contactDirection(second);
    if (!firstDirection || !secondDirection || std::abs(computeDotProduct(*firstDirection, *secondDirection)) < 0.9) {
        return std::nullopt;
    }
    const auto forward = contactPatches(first, second, *firstDirection);
    const auto reverse = contactPatches(second, first, *secondDirection);
    const auto lower = coordinates<7, false>();
    const auto middle = coordinates<10, false>();
    const auto upper = coordinates<15, false>();
    const auto coarse = coordinates<10, true>();
    const auto medium = coordinates<15, true>();
    const auto fine = coordinates<20, true>();
    const auto finest = coordinates<30, true>();
    const std::array<std::pair<Rule, Rule>, 4> rules{
        {{coarse, lower}, {medium, middle}, {fine, middle}, {finest, upper}}};
    Estimates left;
    Estimates right;
    for (const auto& [surface, depth] : rules) {
        const bool refining = !left.empty();
        double firstChange = 0;
        double secondChange = 0;
        const auto direct = estimate(first, second, forward, surface, depth, left, firstChange);
        if (!direct) {
            return std::unexpected(direct.error());
        }
        const auto reaction =
            estimate(second, first, reverse, surface, depth, right, secondChange).transform(exchanged);
        if (!reaction) {
            return std::unexpected(reaction.error());
        }
        GravityInteraction mean{};
        accumulateInteraction(mean, *direct, 0.5);
        accumulateInteraction(mean, *reaction, 0.5);
        if (refining && firstChange <= integrationTolerance && secondChange <= integrationTolerance &&
            interactionDifference(*direct, *reaction, first, second, mean) <= integrationTolerance) {
            return mean;
        }
    }
    return std::unexpected("Gravity integration across thin volumes did not converge within the refinement budget");
}
} // namespace derivean::simulation::gravity
