#include "gravity-interaction/fn/InteractionArithmetic.hpp"
#include "gravity-tree/fn/Multipoles.hpp"

namespace derivean::simulation::gravity::tree {
namespace {
using world::Vector3Double;
using Derivatives = std::array<Complex, (expansionDegree + 2) * (expansionDegree + 2)>;

bool resolvedTail(const GravityNode& first, const GravityNode& second, double distance) {
    if (first.radiusMeters == 0 || second.radiusMeters == 0 || !(distance > 0 && distance <= 0x1p34)) {
        return false;
    }
    const double ratio = (first.radiusMeters + second.radiusMeters) / distance;
    if (!(ratio < 1)) {
        return false;
    }
    // Majorize the first omitted gradient by the integrated binomial, then bound
    // all subsequent orders geometrically. Include the moving-center derivative.
    double meanPower = 0;
    double binomial = 1;
    double distancePower = 1;
    for (int degree = 0; degree <= expansionDegree; ++degree) {
        meanPower += binomial * first.maximumMeans[degree] * second.maximumMeans[expansionDegree - degree];
        binomial *= double(expansionDegree - degree) / (degree + 1);
        if (degree < expansionDegree) {
            distancePower *= distance;
        }
    }
    const double gap = 1 - ratio;
    const double gradientTail = (1 + expansionDegree * gap) / (gap * gap);
    const double bound = (1 + ratio) * (1 + ratio) * (gradientTail + expansionDegree + 1);
    return bound * meanPower < integrationTolerance * distancePower;
}

// Conjugate irregular solid harmonics, Dehnen (2014), equations 41, 47 and 52.
Derivatives reciprocalDistance(Vector3Double separation, double distance) {
    Derivatives derivatives{};
    derivatives[0] = 1 / distance;
    const double inverseSquared = 1 / (distance * distance);
    const Complex diagonal{separation.coordinateX, -separation.coordinateY};
    for (int degree = 1; degree <= expansionDegree + 1; ++degree) {
        const auto center = middle(degree);
        const auto previous = middle(degree - 1);
        const double factor = (2 * degree - 1) * inverseSquared;
        derivatives[center + degree] = factor * diagonal * derivatives[previous + degree - 1];
        for (int mode = 0; mode < degree; ++mode) {
            derivatives[center + mode] = factor * separation.coordinateZ * derivatives[previous + mode];
            if (mode < degree - 1) {
                const double weight = (degree - 1) * (degree - 1) - mode * mode;
                derivatives[center + mode] -= weight * inverseSquared * derivatives[middle(degree - 2) + mode];
            }
        }
        for (int mode = 1; mode <= degree; ++mode) {
            const auto conjugate = std::conj(derivatives[center + mode]);
            derivatives[center - mode] = mode % 2 == 0 ? conjugate : -conjugate;
        }
    }
    return derivatives;
}

void translate(const Expansion& moments, const Derivatives& derivatives, Expansion& field, bool reversed) {
    for (int degree = 0; degree <= expansionDegree; ++degree) {
        for (int mode = 0; mode <= degree; ++mode) {
            Complex sum{};
            for (int order = 0; order <= expansionDegree - degree; ++order) {
                const auto source = middle(order);
                const auto target = middle(degree + order) + mode;
                Complex row{};
                for (int offset = -order; offset <= order; ++offset) {
                    row += moments[source + offset] * derivatives[target + offset];
                }
                sum += (reversed ? degree : order) % 2 == 0 ? row : -row;
            }
            field[middle(degree) + mode] += sum;
            if (mode != 0) {
                field[middle(degree) - mode] += mode % 2 == 0 ? std::conj(sum) : -std::conj(sum);
            }
        }
    }
}

// Differentiating the expansion centers leaves only total degree p. This term
// is shared by the two nodes before either field reaches the material volumes.
Vector3Double centerForce(const Expansion& first, const Expansion& second, const Derivatives& derivatives) {
    std::array<Complex, 2 * expansionDegree + 1> shell{};
    for (int degree = 0; degree <= expansionDegree; ++degree) {
        const int order = expansionDegree - degree;
        for (int mode = -degree; mode <= degree; ++mode) {
            const auto value = first[middle(degree) + mode];
            const auto signedValue = order % 2 == 0 ? value : -value;
            for (int offset = -order; offset <= order; ++offset) {
                shell[expansionDegree + mode + offset] += signedValue * second[middle(order) + offset];
            }
        }
    }
    Vector3Double force{};
    for (int mode = -expansionDegree; mode <= expansionDegree; ++mode) {
        const auto index = middle(expansionDegree + 1) + mode;
        const auto product = shell[expansionDegree + mode];
        force.coordinateX += 0.5 * std::real(product * (derivatives[index + 1] - derivatives[index - 1]));
        force.coordinateY -= 0.5 * std::imag(product * (derivatives[index + 1] + derivatives[index - 1]));
        force.coordinateZ += std::real(product * derivatives[index]);
    }
    return force;
}
} // namespace

bool interactIfSeparated(GravityNode& first, GravityNode& second) {
    const auto separation = addVectors(subtractVectors(second.anchorMeters, first.anchorMeters),
                                       subtractVectors(second.centerOffsetMeters, first.centerOffsetMeters));
    const auto distance = computeVectorLength(separation);
    if (!resolvedTail(first, second, distance)) {
        return false;
    }
    const auto derivatives = reciprocalDistance(separation, distance);
    translate(second.moments, derivatives, first.localField, false);
    translate(first.moments, derivatives, second.localField, true);
    const auto force = centerForce(first.moments, second.moments, derivatives);
    first.centerDerivative = addVectors(first.centerDerivative, scaleVector(force, 1 / first.moments[0].real()));
    second.centerDerivative =
        subtractVectors(second.centerDerivative, scaleVector(force, 1 / second.moments[0].real()));
    first.active = true;
    second.active = true;
    return true;
}
} // namespace derivean::simulation::gravity::tree
