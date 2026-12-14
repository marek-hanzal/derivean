#include "refinement-flux/fn/CombinePointFluxes.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "refinement-flux/schema/AffineFluxChange.hpp"
#include "refinement-flux/schema/PointFluxChange.hpp"
#include <cstddef>

namespace derivean::simulation::transfer::detail {
namespace {
void combineField(AffineFluxChange& total, const AffineFluxChange& contribution,
                  const world::ExactMaterialFieldNumber& scale) {
    if (contribution == AffineFluxChange{}) {
        return;
    }
    total.amount += scale * contribution.amount;
    total.absoluteContributions += scale * contribution.absoluteContributions;
    for (std::size_t axis = 0; axis < total.gradient.size(); ++axis) {
        total.gradient[axis] += scale * contribution.gradient[axis];
        total.firstMoment[axis] += scale * contribution.firstMoment[axis];
    }
}
} // namespace

void combinePointFluxes(PointFluxChange& total, const PointFluxChange& contribution,
                        const world::ExactMaterialFieldNumber& scale) {
    for (const auto& [component, contributionField] : contribution.components) {
        auto& accumulated = total.components[component];
        combineField(accumulated, contributionField, scale);
        if (accumulated == AffineFluxChange{}) {
            total.components.erase(component);
        }
    }
    for (std::size_t axis = 0; axis < total.momentum.size(); ++axis) {
        combineField(total.momentum[axis], contribution.momentum[axis], scale);
    }
    combineField(total.internalEnergy, contribution.internalEnergy, scale);
    combineField(total.kineticEnergy, contribution.kineticEnergy, scale);
}
} // namespace derivean::simulation::transfer::detail
