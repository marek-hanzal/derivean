#pragma once
#include "calculation-graph/schema/CalculationContext.hpp"
#include "refinement-budget/schema/RefinementCandidate.hpp"
#include "refinement-graph/schema/RefinementFluxBatch.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace derivean::simulation::thermodynamics {
struct ThermodynamicState;
}

namespace derivean::simulation::gravity {
struct GravityMechanics;
}

namespace derivean::simulation::refinement {
using RefinementRequestLaw = std::function<std::expected<std::vector<RefinementCandidate>, std::string>(
    const world::MatterView&, const graph::CalculationContext&)>;
using RefinementFluxLaw = std::function<std::expected<RefinementFluxBatch, std::string>(
    const world::MatterView&, const graph::CalculationContext&)>;

template <class Output>
using RefinementDerivedLaw =
    std::function<std::expected<std::shared_ptr<const Output>, std::string>(const world::MatterView&)>;

struct RefinementInputs {
    RefinementRequestLaw requests{};
    RefinementFluxLaw flux{};
    RefinementDerivedLaw<std::vector<thermodynamics::ThermodynamicState>> recoverMaterial{};
    RefinementDerivedLaw<gravity::GravityMechanics> integrateGravity{};
};
} // namespace derivean::simulation::refinement
